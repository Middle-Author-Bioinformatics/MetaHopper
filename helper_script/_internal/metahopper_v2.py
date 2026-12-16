"""Curation-first orchestration. The V1 entry point and scientific stages stay intact."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

import MetaHopper as legacy
from helper_script import metahopper_binning as b
from helper_script._internal.metahopper_state import digest, output_lock
from helper_script._internal import metahopper_v2_quality as quality
from helper_script._internal.metahopper_v2_import import import_initial, read_source, source_lock, verify_import
from helper_script._internal.metahopper_v2_comebin import recover_no_seeds, read_skip

VERSION = '2.0.0-dev11'
RANKS = ('phylum', 'class', 'order', 'family', 'genus', 'species')
PROFILES = {'sensitive': (99, 50, 400), 'standard': (95, 60, 200), 'specific': (90, 75, 100)}


def load_config(path):
    path = Path(path).expanduser().resolve()
    config = json.loads(path.read_text())
    for key in ('diamond_db', 'taxdump', 'phyloflash_db', 'bakta_db', 'annotation_metadata', 'pathwaygenie_script', 'pathwaygenie_hmm_dir', 'pathwaygenie_config'):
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
    initial = root / 'initial/final'
    catalogue = initial / 'assembly/consolidated_contigs.fasta'
    seqs = dict(b.fasta(catalogue))
    calls = {r['contig']: r for r in b.read_table(initial / 'classification/contig_classification.tsv', ['contig'])}
    bins = []
    folders = [(f'taxonomy_{rank}', rank, initial / 'bins' / rank) for rank in RANKS]
    folders += [(p.name, '', p / 'bins') for p in sorted((root / 'binning').glob('*'))
                if p.is_dir() and '.previous-' not in p.name and (p / 'result.json').is_file()
                and json.loads((p / 'result.json').read_text()).get('status') == 'completed'] if (root / 'binning').exists() else []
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
                  classification=str((initial / 'classification/contig_classification.tsv').resolve()),
                  classification_sha256=b.sha(initial / 'classification/contig_classification.tsv'),
                  sets=[name for name, _, _ in folders])
    skipped = read_skip(root / 'binning')
    if skipped:
        record['backend_status'] = [{key: skipped[key] for key in ('method', 'status', 'reason_code', 'reason', 'marker_evidence')}]
    record['signature'] = digest(record)
    b.atomic_json(root / 'candidate_bins.json', record)
    return record


class HelpAllAction(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        full_help_parser(prog=parser.prog).print_help()
        parser.exit()


def parser():
    p = argparse.ArgumentParser(description='MetaHopper V2: evaluate candidate bins and stop for manual curation. V1 remains MetaHopper-unsupervised.py.',
                                epilog='Use --help_all for shared initial-assembly/taxonomy/QC options and supervised restrictions. Expansion: helper_script/metahopper_expand.py.')
    p.add_argument('--help_all', '--help-all', action=HelpAllAction, nargs=0,
                   help='Show all options, including shared settings and supervised restrictions, then exit')
    p.add_argument('--version', action='version', version='MetaHopper V2 ' + VERSION)
    p.add_argument('-1', '--read1'); p.add_argument('-2', '--read2'); p.add_argument('-o', '--out'); p.add_argument('-c', '--config')
    p.add_argument('--from-run', type=Path, help='Import completed V1 preliminary results read-only; requires a separate empty -o directory')
    p.add_argument('--resume', metavar='V2_RUN'); p.add_argument('-t', '--threads', type=int); p.add_argument('--memory', type=int)
    p.add_argument('--refresh-report', metavar='V2_RUN', help='Refresh an existing completed candidate HTML from saved results; no analysis tools run')
    p.add_argument('--binning', nargs='+', choices=['none', *b.METHODS], help='Default: metabat2 comebin taxvamb; none enables taxonomy-only curation')
    p.add_argument('--binning-device', choices=['cpu', 'cuda']); p.add_argument('--seed', type=int)
    p.add_argument('--checkm', action='store_true', help='Optional candidate CheckM and QUAST before exit')
    return p


def full_help_parser(prog=None):
    """Compose a help-only reference from the actual option definitions."""
    p = argparse.ArgumentParser(
        prog=prog, parents=[legacy.argument_parser(), parser()], conflict_handler='resolve',
        description='MetaHopper supervised: complete option reference. '
                    'Shared initial-analysis options apply to new runs from reads. '
                    '[fixed] settings are enforced, [inactive] settings do not run in this phase, '
                    'and [unavailable] flags are rejected.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog='--resume and --from-run reuse saved initial-analysis settings; omit shared '
               'preprocessing/taxonomy overrides. Supervised mode stops for manual curation. '
               'Expand exported bins with helper_script/metahopper_expand.py.')
    notes = {
        'ranks': '[unavailable] Taxonomy ranks are fixed to phylum, class, order, family, genus and species.',
        'force_overwrite': '[unavailable] Use --resume to continue, or a new output directory for changed inputs/settings.',
        'bounded_kmer_walk': '[unavailable] Initial supervised runs do not expand bins.',
        'annotate': '[unavailable] Bakta annotation is a separate downstream step after curation.',
        'pathways': '[unavailable] Pathway analysis is a separate downstream step after curation.',
        'rescue_eukarya': '[fixed] Eukaryotic coding-density rescue is enabled; --no-rescue-eukarya is overridden.',
        'skip_reassembly': '[fixed] Automatic reassembly/expansion is disabled before curation.',
        'reassemble_rank': '[fixed] The initial bin display rank is genus; this option is overridden.',
        'inspect': '[fixed] Initial inspection is disabled (off).',
        'references': '[inactive] Reference trees are not run during the initial supervised phase.',
        'report_max_points': '[inactive] The supervised report uses the full catalogue, not this legacy point limit.',
        'skip_report': '[inactive] Does not skip the supervised curation report; the legacy report is disabled.',
        'skip_portable': '[fixed] The initial legacy portable ZIP is disabled; the supervised HTML is self-contained.',
    }
    inactive = {action.dest for group in p._action_groups
                if group.title in ('reassembly', 'per-bin annotation') for action in group._group_actions}
    for action in p._actions:
        if action.dest in notes:
            action.help = notes[action.dest]
            action.default = argparse.SUPPRESS
        elif action.dest in inactive:
            action.help = '[inactive] Not used during the initial supervised run. ' + (action.help or '')
            action.default = argparse.SUPPRESS
        elif action.default is None:
            # Wrapper defaults are resolved from the run state; do not print misleading None defaults.
            action.default = argparse.SUPPRESS
        if '--no-host' in action.option_strings:
            action.help = 'Disable host-reference subtraction on a new run; resume reuses saved settings.'
        if '--no-kraken2' in action.option_strings:
            action.help = 'Disable Kraken2 filtering on a new run; resume reuses saved settings.'
    return p


def run(args, extra):
    if args.refresh_report:
        if extra or any((args.resume, args.out, args.read1, args.read2, args.from_run, args.binning)):
            raise ValueError('--refresh-report accepts only the completed V2 run directory')
        from helper_script._internal.metahopper_v2_report import refresh_report
        return refresh_report(args.refresh_report)
    if args.resume:
        root = Path(args.resume).expanduser().resolve()
        saved = json.loads((root / 'v2_run.json').read_text())
        if saved.get('schema') != 'metahopper-v2-1': raise ValueError('Not a V2 candidate run')
        if extra or args.read1 or args.read2 or args.out or args.from_run: raise ValueError('Resume accepts configuration and resource overrides; start a new run for different inputs')
        config_path = args.config or saved['config']
        source_run = Path(saved['source_run']) if saved.get('source_run') else None
        initial_args = None if source_run else legacy.parse_args(['--resume', str(root / 'initial'), '-c', config_path])
    else:
        if not args.out or not args.config or not (args.read1 or args.from_run): raise ValueError('-o and -c plus either -1 or --from-run are required')
        root = Path(args.out).expanduser().resolve(); config_path = str(Path(args.config).expanduser().resolve())
        if root.exists() and any(p.name != 'pipeline.lock' for p in root.iterdir()): raise ValueError('Use a new empty V2 output directory, or --resume an existing V2 run')
        source_run = args.from_run.expanduser().resolve() if args.from_run else None
        if source_run:
            if args.read1 or args.read2 or extra: raise ValueError('--from-run inherits saved QC/taxonomy settings; omit read and initial-analysis options')
            if root == source_run or root.is_relative_to(source_run) or source_run.is_relative_to(root): raise ValueError('V2 import output must be separate from the source run')
            initial_args = None
        else:
            forbidden = {'--checkm', '--annotate', '--pathways', '--bounded-kmer-walk', '--ranks', '--force-overwrite'}
            if any(token.split('=')[0] in forbidden for token in extra): raise ValueError('V2 controls rank, quality and downstream stages; omit V1 analysis-stage flags')
            initial_args = legacy.parse_args(['-1', args.read1, '-o', str(root / 'initial'), '-c', config_path,
                                            *(['-2', args.read2] if args.read2 else []), *extra])
        saved = dict(schema='metahopper-v2-1', version=VERSION, config=config_path, source_run=str(source_run) if source_run else None)
    threads = args.threads if args.threads is not None else saved.get('threads', 16)
    memory = args.memory if args.memory is not None else saved.get('memory', 64)
    if threads < 1 or memory < 1: raise ValueError('Threads and memory must be positive')
    methods = args.binning if args.binning is not None else saved.get('binning', list(b.METHODS))
    if 'none' in methods:
        if len(methods) != 1: raise ValueError('none cannot be combined with binning methods')
        methods = []
    methods = list(dict.fromkeys(methods)); device = args.binning_device or saved.get('device', 'cpu')
    seed = args.seed if args.seed is not None else saved.get('seed', 42)
    if not 0 <= seed < 2**31: raise ValueError('Seed must be within 0..2147483647')
    if args.resume and (methods != saved.get('binning') or device != saved.get('device') or seed != saved.get('seed')):
        raise ValueError('Changing candidate methods/device/seed requires a new V2 output directory')
    config = load_config(config_path)
    # COMEbin uses CheckM markers internally, independently of candidate QC.
    if args.checkm or 'comebin' in methods:
        tools, identities = quality.preflight(config)
    else:
        tools, identities = dict(config.get('tools', {})), {}
    config = dict(config, tools=tools)
    for method in methods: b.check_method(tools, method)
    root.mkdir(parents=True, exist_ok=True)
    with output_lock(root), source_lock(source_run):
        saved.update(version=VERSION, status='running', config=str(Path(config_path).resolve()), threads=threads, memory=memory, binning=methods, device=device, seed=seed)
        b.atomic_json(root / 'v2_run.json', saved)
        try:
            if source_run:
                import_initial(source_run, root / 'initial', RANKS)
            else:
                initial_args.threads = threads; initial_args.memory = memory; initial_args.ranks = list(RANKS)
                initial_args.reassemble_rank = 'genus'; initial_args.bounded_kmer_walk = False
                initial_args.supervised_no_expansion = True
                initial_args.rescue_eukarya = True
                initial_args.skip_reassembly = True; initial_args.checkm = False; initial_args.annotate = None; initial_args.pathways = None
                initial_args.skip_report = True; initial_args.skip_portable = True; initial_args.inspect = 'off'; initial_args.binning = []
                print('Supervised mode: eukaryotic coding-density rescue enabled; automatic genome expansion disabled.', flush=True)
                legacy.main(initial_args)
            if methods:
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
                                if flag in command: method_threads = int(command[command.index(flag) + 1])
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
            if args.checkm:
                metrics = quality.assess(registry['bins'], root / 'quality', config, threads, memory, identities)
            else:
                print('Candidate binning complete; skipping optional CheckM/QUAST and writing report.', flush=True)
            if source_run: verify_import(root)
            from helper_script._internal.metahopper_v2_report import write_report
            write_report(root, registry, metrics)
            saved.update(status='completed', phase='awaiting_curation', candidate_signature=registry['signature'], candidate_quality=bool(args.checkm))
            saved.pop('error', None)
            if registry.get('backend_status'): saved['backend_status'] = registry['backend_status']
        except BaseException as exc:
            saved.update(status='failed', error=str(exc)); raise
        finally:
            b.atomic_json(root / 'v2_run.json', saved)
    print('V2 candidate report: ' + str(root / 'metahopper_report.html'), flush=True)
    print('Export bin assignments (.tsv), then run helper_script/metahopper_expand.py with --bins FILE.tsv.', flush=True)


def cli(argv=None):
    args, extra = parser().parse_known_args(argv)
    try: run(args, extra)
    except (ValueError, OSError, RuntimeError, KeyError, subprocess.SubprocessError) as exc: raise SystemExit('ERROR: ' + str(exc)) from None
