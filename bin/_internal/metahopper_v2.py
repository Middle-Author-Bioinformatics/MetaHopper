"""Curation-first orchestration. The V1 entry point and scientific stages stay intact."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from bin._internal.metahopper_layout import run_path
from bin._internal import metahopper_pipeline as legacy
from bin import metahopper_binning as b
from bin._internal.metahopper_state import digest, output_lock, report_path
from bin._internal import metahopper_v2_quality as quality
from bin._internal.metahopper_v2_import import import_initial, read_source, source_lock, verify_import, preliminary_reference
from bin._internal.metahopper_v2_comebin import recover_no_seeds, read_skip

VERSION = '2.0.0-dev17'
RANKS = ('genus',)
PROFILES = {'sensitive': (99, 50, 400), 'standard': (95, 60, 200), 'specific': (90, 75, 100)}


def load_config(path):
    path = Path(path).expanduser().resolve()
    config = json.loads(path.read_text())
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db', 'annotation_metadata', 'pathwaygenie_script', 'pathwaygenie_hmm_dir', 'pathwaygenie_config', 'scg_hmm'):
        if config.get(key): config[key] = str((path.parent / Path(os.path.expandvars(config[key])).expanduser()).resolve())
    return config


def valid_record(path, signature):
    try:
        record = json.loads(path.read_text())
        return (record['status'] == 'completed' and record['signature'] == signature and
                all(b.sha(path.parent / name) == value for name, value in record['files'].items()))
    except (OSError, ValueError, KeyError):
        return False


def archive_directory(path):
    if path.exists():
        destination = path.with_name(path.name + '.previous-' + str(time.time_ns()))
        path.rename(destination)


def metabat_profiles(work, tools, threads, seed=42, minimum_bin=50000):
    prepared = b.load_inputs(work)
    mapping = json.loads((work / 'mapping.json').read_text()); b.verify_bams(work, mapping)
    identities = b.check_method(tools, 'metabat2')
    bams = sorted((work / 'bams').glob('*.bam'))
    if not bams: raise ValueError('No coverage BAM for MetaBAT2')
    common = dict(inputs=prepared['files'], bams=mapping['bam_files'], tools=identities, seed=seed, minimum_bin=minimum_bin)
    for name, (maxp, mins, edges) in PROFILES.items():
        method = 'metabat2_' + name; folder = work / method
        signature = digest(dict(common, profile=(maxp, mins, edges)))
        if valid_record(folder / 'result.json', signature):
            print('Reuse candidate bins: ' + method, flush=True); continue
        archive_directory(folder); (folder / 'raw').mkdir(parents=True)
        record = dict(status='running', signature=signature, profile=name, parameters=dict(maxP=maxp, minS=mins, maxEdges=edges))
        b.atomic_json(folder / 'result.json', record)
        try:
            # Each result records a depth table and the exact BAM/FASTA identities it used.
            depth = folder / 'depth.tsv'
            commands = [b.prefix(tools, 'jgi_summarize_bam_contig_depths') + ['--outputDepth', str(depth), *map(str, bams)],
                        b.prefix(tools, 'metabat2') + ['-i', str(work / 'contigs.fasta'), '-a', str(depth), '-o', str(folder / 'raw/bin'),
                        '-m', str(prepared['context']['min_contig_length']), '-s', str(minimum_bin), '-t', str(threads), '--seed', str(seed),
                        '--maxP', str(maxp), '--minS', str(mins), '--maxEdges', str(edges)]]
            for command in commands: b.run_command(command, folder / 'run.log', work / 'commands.jsonl')
            b.load_inputs(work); b.verify_bams(work, mapping)
            counts = b.normalize(work, method, minimum_bin)
            files = [folder / n for n in ('depth.tsv', 'membership.tsv', 'summary.tsv', 'unbinned.fasta')]
            files += sorted((folder / 'bins').glob('*.fasta'))
            record.update(status='completed', counts=counts, commands=commands,
                          files={p.relative_to(folder).as_posix(): b.sha(p) for p in files})
        except BaseException as exc:
            record.update(status='failed', error=str(exc)); raise
        finally:
            b.atomic_json(folder / 'result.json', record)


def candidate_registry(root):
    from bin._internal.metahopper_layout import state as load_state,analysis_root,binning_work
    state=load_state(root)
    flat=state.get('workflow')=='curation'
    methods = legacy.saved_binning(state)
    tax_ranks = state.get('taxonomy_ranks', b.RANKS[1:] if state.get('binning_schema', 1) < 2 else RANKS)
    initial=run_path(analysis_root(root), 'final')
    catalogue = run_path(analysis_root(root),'final/assembly/consolidated_contigs.fasta')
    seqs = dict(b.fasta(catalogue))
    calls = {r['contig']: r for r in b.read_table(initial/'classification/contig_classification.tsv', ['contig'])}
    bins = []
    folders = [(f'taxonomy_{rank}', rank, (root/'bins/spraynpray' if flat else initial/'bins')/rank) for rank in tax_ranks] if 'spraynpray' in methods else []
    work=binning_work(root)
    folders += [(p.name,'',(root/'bins'/p.name) if flat else p/'bins') for p in sorted(work.glob('*'))
                if p.is_dir() and '.previous-' not in p.name and (p/'result.json').is_file()
                and ('metabat2' if p.name.startswith('metabat2_') else p.name) in methods
                and json.loads((p/'result.json').read_text()).get('status')=='completed'] if work.exists() else []
    for set_id, rank, folder in folders:
        for n, path in enumerate(sorted(folder.glob('*.fasta')), 1):
            records = list(b.fasta(path)); members = [cid for cid, _ in records]
            if not records: raise ValueError('Empty candidate bin: ' + str(path))
            if len(set(members)) != len(members): raise ValueError('Duplicate candidate member: ' + str(path))
            if any(seqs.get(cid, '').upper() != seq.upper() for cid, seq in records): raise ValueError('Candidate sequence differs from catalogue')
            domains = {calls[cid].get('domain', '') for cid in members}
            unclassified = path.stem == 'Unclassified' or path.stem.startswith('unclassified_')
            evaluate = (not rank) or (rank == 'genus' and not unclassified and domains <= {'Bacteria', 'Archaea'})
            reason = '' if evaluate else ('Taxonomic quality assessment is genus-only' if rank != 'genus' else
                                         'Unclassified or domain-only catch-all bin' if unclassified else 'Outside prokaryotic quality scope')
            bins.append(dict(id=f'{set_id}__{n:05d}', set=set_id, rank=rank, label=path.stem,
                             fasta=str(path.resolve()), members=members, evaluate=evaluate, quality_note=reason,
                             domains=sorted(domains), input_sha256=b.sha(path)))
    # A set is a partition, even though the same contig can occur in different candidate sets.
    seen = set()
    for row in bins:
        for cid in row['members']:
            key = (row['set'], cid)
            if key in seen: raise ValueError('Overlapping bins within candidate set: ' + row['set'])
            seen.add(key)
    record = dict(schema=1, catalogue=str(catalogue.resolve()), catalogue_sha256=b.sha(catalogue), bins=bins,
                  classification=str((initial/'classification/contig_classification.tsv').resolve()),
                  classification_sha256=b.sha(initial/'classification/contig_classification.tsv'),
                  sets=[name for name, _, _ in folders])
    if state.get('skipped_binning'): record['backend_status'] = state['skipped_binning']
    skipped=read_skip(work) if 'comebin' in methods else None
    if skipped:
        record.setdefault('backend_status', []).append({key: skipped[key] for key in ('method', 'status', 'reason_code', 'reason', 'marker_evidence')})
    record['signature'] = digest(record)
    b.atomic_json(root / 'candidate_bins.json', record)
    return record


def parser():
    return legacy.argument_parser(supervised=True, version=VERSION)


def completed_initial(initial, ranks):
    """Resume downstream work from saved results, without reopening original inputs."""
    try:
        b.completed_run(initial)
        required = [run_path(initial, 'final') / name for name in (
            'assembly/consolidated_contigs.fasta', 'classification/contig_classification.tsv',
            'binarena/binarena_input.tsv')]
        if not all(path.is_file() and path.stat().st_size for path in required): return False
        if any(not any((run_path(initial, 'final/bins') / rank).glob('*.fasta')) for rank in ranks): return False
        b.read_libraries([initial])  # Validate the retained QC/host-filtered reads used by binning.
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def retryable_initial(root):
    """Recognize an interrupted first analysis without removing any outputs."""
    try:
        record = json.loads((root / 'v2_run.json').read_text())
        if record.get('schema') != 'metahopper-v2-1' or record.get('status') not in ('running', 'failed'):
            return False
        if record.get('source_run'): return False
        if report_path(root).exists() or any((root / name).exists() for name in ('binning', 'quality', 'candidate_bins.json', 'metahopper_report.html')):
            return False
        initial = root / 'initial/run.json'
        if initial.exists():
            return json.loads(initial.read_text()).get('status') in ('running', 'failed')
        return True
    except (OSError, ValueError, TypeError, AttributeError):
        return False


def run(args, supplied):
    if args.refresh_report:
        if supplied - {'refresh_report'}:
            raise ValueError('--refresh-report accepts only the completed V2 run directory')
        from bin._internal.metahopper_v2_report import refresh_report
        return refresh_report(args.refresh_report)
    supplied = legacy.ignore_resume_reads(args, supplied)
    requested_source = Path(args.resume).expanduser().resolve() if args.resume else None
    destination = Path(args.out).expanduser().resolve() if args.out else None
    resuming = bool(requested_source and (destination is None or destination == requested_source))
    retrying_initial = False
    if resuming:
        allowed = {'resume', 'out', 'config', 'threads', 'memory', 'binning', 'seed', 'checkm', 'kraken2_profile_db'}
        if supplied - allowed:
            raise ValueError('Resume reuses saved initial-analysis settings; start a new run for different inputs/settings')
        root = requested_source
        if not (root / 'v2_run.json').is_file():
            raise ValueError('To reuse an existing analysis, use --resume RUN -o NEW_DIR; continuing in place requires a supervised run')
        saved = json.loads((root / 'v2_run.json').read_text())
        if saved.get('schema') != 'metahopper-v2-1': raise ValueError('Not a supervised candidate run')
        config_path = args.config or saved['config']
        source_run = Path(saved['source_run']) if saved.get('source_run') else None
        initial_args = None
        if not source_run:
            if (root / 'initial/run.json').is_file():
                initial_args = legacy.parse_args(['-o', str(root / 'initial'), '-c', config_path])
            elif saved.get('initial_arguments'):
                initial_args = legacy.argument_parser().parse_args([])
                vars(initial_args).update(saved['initial_arguments'])
                initial_args.config = config_path
                initial_args.out = str(root / 'initial')
            else:
                raise ValueError('Initial analysis never started and this older run has no saved inputs; rerun the original command with the same -o directory')
    else:
        if not args.out or not (args.read1 or args.assembly or requested_source):
            raise ValueError('-o plus either -1, --assembly, or --resume RUN are required')
        root = destination
        if root.exists() and any(p.name != 'pipeline.lock' for p in root.iterdir()):
            retrying_initial = not requested_source and retryable_initial(root)
            if not retrying_initial:
                raise ValueError('Use a new empty V2 output directory, or --resume an existing V2 run')
        source_run = requested_source
        if source_run:
            allowed = {'resume', 'out', 'config', 'threads', 'memory', 'binning', 'seed', 'checkm', 'kraken2_profile_db'}
            if supplied - allowed: raise ValueError('--resume RUN -o NEW_DIR inherits saved QC/taxonomy settings; omit read and initial-analysis options')
            if (source_run / 'v2_run.json').is_file():
                source_record = json.loads((source_run / 'v2_run.json').read_text())
                if source_record.get('status') != 'completed': raise ValueError('Finish the source supervised run before reusing it')
                config_path = args.config or source_record['config']
                source_run = read_source(source_run).resolve()
            else:
                source_record = b.completed_run(source_run)
                config_path = args.config or source_record.get('arguments', {}).get('config')
                if not args.config and config_path and not Path(config_path).is_absolute():
                    config_path = None
            if any(root == source or root.is_relative_to(source) or source.is_relative_to(root)
                   for source in (requested_source, source_run)):
                raise ValueError('New curation output must be separate from the source run')
            initial_args = None
        else:
            config_path = args.config
            # Copy already-parsed shared settings onto the engine's complete defaults.
            # No forwarding/reparsing of unknown command-line options.
            initial_args = legacy.argument_parser().parse_args([])
            vars(initial_args).update({key: value for key, value in vars(args).items()
                                       if hasattr(initial_args, key)})
            initial_args.out = str(root / 'initial')
            initial_args.config = config_path
            legacy.validate_options(initial_args)
        if not config_path: raise ValueError('Provide -c CONFIG; the source run has no saved absolute configuration path')
        saved = dict(schema='metahopper-v2-1', version=VERSION, config=config_path, source_run=str(source_run) if source_run else None)
    threads = args.threads if 'threads' in supplied else saved.get('threads', args.threads)
    memory = args.memory if 'memory' in supplied else saved.get('memory', args.memory)
    if threads < 1 or memory < 1: raise ValueError('Threads and memory must be positive')
    saved_methods = legacy.saved_binning(saved) if resuming else args.binning
    requested_methods = args.binning if 'binning' in supplied else saved.get('requested_binning', saved_methods)
    has_reads = bool(b.read_libraries([source_run])[0]['reads']) if source_run else bool(initial_args.read1)
    methods, skipped_binning = legacy.available_binning(requested_methods, has_reads)
    tax_ranks = list(saved.get('taxonomy_ranks', RANKS)) if 'spraynpray' in methods else []
    if resuming and saved.get('binning_schema', 1) < 2 and 'spraynpray' in methods:
        tax_ranks = json.loads((root / 'initial/run.json').read_text())['arguments']['ranks']
    device = saved.get('device', 'cpu')
    seed = args.seed if 'seed' in supplied else saved.get('seed', args.seed)
    if not 0 <= seed < 2**31: raise ValueError('Seed must be within 0..2147483647')
    if resuming and (not set(methods).issubset(saved_methods) or device != saved.get('device') or seed != saved.get('seed')):
        raise ValueError('Adding candidate methods or changing device/seed requires a new V2 output directory; methods may be removed on resume')
    config = load_config(config_path)
    profile_db = (args.kraken2_profile_db if 'kraken2_profile_db' in supplied else
                  saved.get('kraken2_profile_db') or getattr(initial_args, 'kraken2_profile_db', None))
    if profile_db:
        from bin._internal.metahopper_profiles import preflight_kraken
        profile_db = str(preflight_kraken(config, profile_db))
    # COMEbin uses CheckM markers internally, independently of candidate QC.
    if (args.checkm and methods) or 'comebin' in methods:
        tools, identities = quality.preflight(config)
    else:
        tools, identities = dict(config.get('tools', {})), {}
    config = dict(config, tools=tools)
    for method in methods:
        if method != 'spraynpray': b.check_method(tools, method)
    root.mkdir(parents=True, exist_ok=True)
    with output_lock(root), source_lock(source_run):
        if retrying_initial:
            if not retryable_initial(root):
                raise ValueError('The initial analysis has finished; use --resume ' + str(root))
            print('Retry unfinished initial analysis; reuse valid completed steps and keep existing files.', flush=True)
        saved.update(version=VERSION, status='running', config=str(Path(config_path).resolve()), threads=threads, memory=memory,
                     binning=methods, requested_binning=requested_methods, skipped_binning=skipped_binning,
                     binning_schema=2, taxonomy_ranks=tax_ranks, device=device, seed=seed)
        if profile_db: saved['kraken2_profile_db'] = profile_db
        if initial_args is not None:
            saved['initial_arguments'] = dict(vars(initial_args))
            for name in ('read1', 'read2', 'assembly', 'diamond_hits', 'scg_hmm', 'host', 'references', 'host_cache_dir'):
                value = saved['initial_arguments'].get(name)
                if value: saved['initial_arguments'][name] = str(Path(value).expanduser().resolve())
        b.atomic_json(root / 'v2_run.json', saved)
        try:
            if source_run:
                import_initial(source_run, root / 'initial', tax_ranks)
            elif resuming and completed_initial(root / 'initial', tax_ranks):
                print('Reuse completed initial analysis and retained reads.', flush=True)
            else:
                initial_args.threads = threads; initial_args.memory = memory; initial_args.ranks = list(tax_ranks or RANKS)
                if initial_args.reassemble_rank not in initial_args.ranks: initial_args.ranks.append(initial_args.reassemble_rank)
                initial_args.bounded_kmer_walk = False
                initial_args.supervised_no_expansion = True
                initial_args.rescue_eukarya = True
                initial_args.checkm = False; initial_args.annotate = None; initial_args.pathways = None
                initial_args.skip_report = True; initial_args.skip_portable = True; initial_args.inspect = 'off'
                # The first SprayNPray pass supplies seeds even when final output
                # is restricted to composition/coverage binners.
                initial_args.binning = ['spraynpray'] if methods else []
                initial_args.requested_binning = list(initial_args.binning)
                assembly = ('one pooled Unicycler second assembly followed by fresh candidate binning'
                            if legacy.unicycler_requested(initial_args) else
                            'binning the initial assembly; additional Unicycler assembly off (enable with --add-unicycler)')
                print('Supervised mode: coding-density rescue enabled; ' + assembly + '; manual expansion remains separate.', flush=True)
                legacy.main(initial_args)
            if profile_db:
                from bin._internal.metahopper_profiles import run_kraken
                source = read_source(root)
                retained = b.read_libraries([source])[0]['reads']
                run_kraken(legacy.Runner(config, root / 'initial', memory), profile_db, retained,
                           preliminary_reference(source), root / 'initial', threads,
                           log=legacy.note)
            if any(method != 'spraynpray' for method in methods):
                work = root / 'binning'
                with b.locked(work):
                    b.prepare(root / 'initial', work, minimum=2500, include_unclassified=True)
                    b.map_reads(work, tools, [read_source(root)], threads)
                    if 'metabat2' in methods: metabat_profiles(work, tools, threads, seed)
                    for method in ('comebin', 'taxvamb'):
                        if method in methods:
                            folder = work / method
                            method_threads = threads
                            if (folder / 'result.json').is_file():
                                completed = json.loads((folder / 'result.json').read_text())
                                command = completed.get('context', {}).get('commands', [[]])[0]
                                flag = '-t' if method == 'comebin' else '-p'
                                if flag in command:
                                    # Native options follow launcher options, including conda -p PREFIX.
                                    index = max(i for i, value in enumerate(command) if value == flag)
                                    method_threads = int(command[index + 1])
                            if method == 'comebin':
                                skipped = recover_no_seeds(work, tools, method_threads, device, seed, 50000)
                                if skipped:
                                    print(skipped['reason'] + ' Continuing remaining candidate methods.', flush=True)
                                    continue
                            if (folder / 'result.json').exists() and json.loads((folder / 'result.json').read_text()).get('status') != 'completed':
                                archive_directory(folder)
                                method_threads = threads
                            if method == 'comebin':
                                context_path = folder / 'v2_context.json'
                                expected = dict(checkm_root=identities['checkm_root'], checkm_database=identities.get('checkm_database'))
                                if context_path.exists() and json.loads(context_path.read_text()) != expected:
                                    raise ValueError('COMEbin marker database changed; use a new V2 output directory')
                                folder.mkdir(exist_ok=True); b.atomic_json(context_path, expected)
                            previous_db = os.environ.get('CHECKM_DATA_PATH')
                            try:
                                if method == 'comebin': os.environ['CHECKM_DATA_PATH'] = identities['checkm_root']
                                try:
                                    b.execute_method(work, method, tools, method_threads, device, seed, 50000, export_package=False)
                                except subprocess.CalledProcessError:
                                    skipped = recover_no_seeds(work, tools, method_threads, device, seed, 50000) if method == 'comebin' else None
                                    if not skipped: raise
                                    print(skipped['reason'] + ' Continuing remaining candidate methods.', flush=True)
                            finally:
                                if previous_db is None: os.environ.pop('CHECKM_DATA_PATH', None)
                                else: os.environ['CHECKM_DATA_PATH'] = previous_db
            registry = candidate_registry(root)
            metrics = {}
            if args.checkm and registry['bins']:
                print('Assessing candidate bins with CheckM and QUAST.', flush=True)
                metrics = quality.assess(registry['bins'], root / 'quality', config, threads, memory, identities)
            else:
                print('Candidate binning complete; skipping optional CheckM/QUAST and writing report.' if methods else
                      'Binning skipped (--binning none); writing the contig report.', flush=True)
            if source_run: verify_import(root)
            from bin._internal.metahopper_v2_report import write_report
            write_report(root, registry, metrics)
            saved.update(status='completed', phase='awaiting_curation', candidate_signature=registry['signature'],
                         candidate_quality=bool(args.checkm and registry['bins']))
            saved.pop('error', None)
            if registry.get('backend_status'): saved['backend_status'] = registry['backend_status']
        except BaseException as exc:
            saved.update(status='failed', error=str(exc)); raise
        finally:
            b.atomic_json(root / 'v2_run.json', saved)
    print('V2 candidate report: ' + str(report_path(root)), flush=True)
    print('Export bin assignments (.tsv), use helper_scripts/metahopper_export.py to recover a FASTA directory, '
          'then pass that directory to helper_scripts/metahopper_expand.py with --bins FASTA_DIR.', flush=True)


def cli(argv=None):
    p = parser()
    tokens = list(sys.argv[1:] if argv is None else argv)
    args=p.parse_args(tokens)
    if args.out and (Path(args.out)/'v2_run.json').is_file():
        try:saved=json.loads((Path(args.out)/'v2_run.json').read_text())
        except ValueError:saved={}
        startup_retry=retryable_initial(Path(args.out)) and not saved.get('initial_arguments') and (args.read1 or args.assembly)
        if not startup_retry:args.resume=str(Path(args.out).resolve())
    try:
        from bin._internal.metahopper_phyloflash import prepare,run as run_survey
        survey=prepare(args,legacy.supplied_options(p,tokens),p)
        if survey is not None:return run_survey(survey)
        return run(args, legacy.supplied_options(p, tokens))
    except (ValueError, OSError, RuntimeError, KeyError, subprocess.SubprocessError) as exc: raise SystemExit('ERROR: ' + str(exc)) from None
