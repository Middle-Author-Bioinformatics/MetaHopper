#!/usr/bin/env python3
"""Annotate genome bins with Bakta and profile amino-acid and B-vitamin pathways."""
from __future__ import annotations

# Allow direct execution from any working directory.
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from bin._internal.metahopper_layout import run_path
from bin._internal.metahopper_pathway_view import read_results, safe_name, safe_path, sha256

from bin._internal.metahopper_layout import bins_directory

HERE = Path(__file__).resolve().parents[1]
MANAGED = {'-bin_dir', '--bin-dir', '-bin_ext', '--bin-ext', '-out', '--out', '-t', '--threads',
           '-j', '--jobs', '--hmm-dir', '--config', '--force', '--recursive', '--bakta-annotations'}


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode='w', dir=path.parent, prefix='.' + path.name, delete=False) as handle:
        temporary = Path(handle.name)
        json.dump(data, handle, indent=2)
        handle.write('\n')
    temporary.replace(path)


def utc():
    return datetime.now(timezone.utc).isoformat()


def resolve_config(path):
    path = Path(path).expanduser().resolve()
    config = json.loads(path.read_text())
    for key in ('pathwaygenie_script','pathwaygenie_hmm_dir','pathwaygenie_config','bakta_db','annotation_metadata'):
        if config.get(key):
            value = Path(os.path.expandvars(config[key])).expanduser()
            config[key] = str((path.parent / value).resolve())
    return config


def runtime_config(config, threads=16, jobs=3):
    if threads < 1 or not 1 <= jobs <= threads:
        raise ValueError('PathwayGenie requires 1 <= jobs <= threads')
    script = Path(config.get('pathwaygenie_script') or HERE / 'pathwaygenie/PathwayGenie.py').expanduser().resolve()
    hmm = Path(config.get('pathwaygenie_hmm_dir') or script.parent / 'Pathway_Gene_HMMs').expanduser().resolve()
    rules = Path(config.get('pathwaygenie_config') or script.parent / 'pathwaygenie_config.json').expanduser().resolve()
    if not script.is_file():
        raise ValueError('PathwayGenie script not found: ' + str(script))
    if not (hmm / 'download_manifest.json').is_file():
        raise ValueError('PathwayGenie HMM panel is incomplete: expected ' + str(hmm / 'download_manifest.json')
                         + '. Copy the complete MetaHopper/pathwaygenie directory from the update.')
    if not rules.is_file():
        raise ValueError('PathwayGenie pathway configuration not found: ' + str(rules))
    prefix = config.get('tools', {}).get('pathwaygenie')
    if prefix is None:
        env = config.get('pathwaygenie_env')
        prefix = ['conda', 'run', '--no-capture-output', '-n', env, 'python', str(script)] if env else [sys.executable, str(script)]
    if not isinstance(prefix, list) or not prefix or not all(isinstance(x, str) and x for x in prefix):
        raise ValueError('tools.pathwaygenie must be a complete executable/script prefix array')
    if shutil.which(prefix[0]) is None:
        raise ValueError('PathwayGenie launcher not found: ' + prefix[0])
    extra = config.get('pathwaygenie_args', [])
    if not isinstance(extra, list) or not all(isinstance(x, str) for x in extra):
        raise ValueError('pathwaygenie_args must be an array of strings')
    if any(x.split('=', 1)[0] in MANAGED for x in extra):
        raise ValueError('pathwaygenie_args cannot override managed input, output, configuration, resources or force options')
    return prefix, hmm, rules, extra


def validate_panel(script, hmm, rules, extra=()):
    """Validate the actual bundled profiles, their provenance and search libraries."""
    name = '_metahopper_pathwaygenie_' + hashlib.sha256(str(script).encode()).hexdigest()[:16]
    spec = importlib.util.spec_from_file_location(name, script)
    if spec is None or spec.loader is None:
        raise ValueError('Cannot load the bundled PathwayGenie panel validator: ' + str(script))
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
        configuration = json.loads(rules.read_text())
        module.validate_config(configuration)
        models, _, libraries, manifest = module.load_panel(hmm, configuration, '--skip-context' not in extra)
    except (OSError, KeyError, AttributeError, ValueError) as exc:
        raise ValueError('PathwayGenie HMM panel validation failed: ' + str(exc)) from exc
    return dict(profiles=len(models), libraries=len(libraries), panel_profiles=len(manifest['models']),
                hmm_dir=str(hmm), config=str(rules), script=str(script))


def preflight_runtime(config, threads=16, jobs=3):
    prefix, hmm, rules, extra = runtime_config(config, threads, jobs)
    script = Path(config.get('pathwaygenie_script') or HERE / 'pathwaygenie/PathwayGenie.py').expanduser().resolve()
    validate_panel(script, hmm, rules, extra)
    try:
        subprocess.run(prefix + ['--version'], text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=60, check=True)
        if len(prefix) >= 2 and prefix[-1].endswith('.py') and Path(prefix[-2]).name.startswith('python'):
            tools = {'hmmsearch':'hmmsearch'}
            for i, token in enumerate(extra):
                name = token.split('=', 1)[0]
                if name == '--hmmsearch':
                    tools[name[2:]] = token.split('=', 1)[1] if '=' in token else extra[i + 1]
            probe = (
                'import shlex,shutil,sys\n'
                'print("PathwayGenie Python: "+sys.executable)\n'
                'try:\n'
                '    from Bio import SeqIO\n'
                'except ImportError as exc:\n'
                '    print("Biopython (Bio) could not be imported: "+str(exc))\n'
                '    print("Install it in this Python environment: "+shlex.join([sys.executable,"-m","pip","install","biopython"]))\n'
                '    sys.exit(1)\n'
                'names=' + repr(tools) + '\n'
                'missing=[k+": "+v for k,v in names.items() if not shutil.which(v)]\n'
                'if missing: print("Missing PathwayGenie tools: "+", ".join(missing))\n'
                'sys.exit(bool(missing))\n')
            subprocess.run(prefix[:-1] + ['-c', probe], text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=60, check=True)
    except (subprocess.SubprocessError, OSError, IndexError) as exc:
        detail = getattr(exc, 'stdout', '') or str(exc)
        if isinstance(detail, bytes):
            detail = detail.decode(errors='replace')
        raise ValueError('PathwayGenie environment/dependency check failed: ' + detail[-2000:]) from exc
    return prefix, hmm, rules, extra


def target_directory(root, rank='genus', stage='final'):
    root = Path(root).resolve()
    rank = safe_name(rank)
    base = run_path(root, 'final') if stage == 'final' else run_path(root,'preliminary')
    if not (bins_directory(root,rank,stage)).is_dir():
        raise ValueError('No ' + stage + ' bins at rank ' + rank + ': ' + str(bins_directory(root,rank,stage)))
    for path in (bins_directory(root,rank,stage)).glob('*.fasta'):
        safe_path(path, root)
    return base / 'pathways' / rank


@contextmanager
def result_lock(directory):
    directory.parent.mkdir(parents=True, exist_ok=True)
    path = directory.parent / ('.' + directory.name + '.metahopper-pathways.lock')
    with path.open('a+') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('Another pathway run/import is using ' + str(directory)) from exc
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def bakta_inputs(root, config, rank, stage, threads, force=False, log=print):
    """Keep failed/skipped annotations explicit; never substitute Prodigal silently."""
    from bin.metahopper_annotate import annotate_run
    base = run_path(root, 'final') if stage == 'final' else run_path(root,'preliminary')
    result = annotate_run(root, config, rank=rank, stage=stage, threads=threads, force=force,
                          assume_bacterial=(root/'standalone_inputs.json').is_file(),log=log)
    db = json.loads((Path(config['bakta_db'])/'version.json').read_text())
    assessment = ('not_assessed_light_database' if db.get('type')=='light' else
                  'not_assessed_skip_pseudo' if '--skip-pseudo' in config.get('bakta_args',[]) else 'Bakta_reported_flags')
    bins = {}
    for row in result['bins']:
        name = row['bin']
        entry = dict(status=row['status'],reason=row.get('reason',''),
                     input_sha256=sha256(bins_directory(root,rank,stage)/(name+'.fasta')))
        if row['status']=='completed':
            directory=root/row['output_directory']
            entry.update(genbank=str(directory/'annotation.gbff'),faa=str(directory/'annotation.faa'),
                         json=str(directory/'annotation.json'),pseudogene_assessment=assessment)
            entry['sha256']={k:sha256(entry[k]) for k in ('genbank','faa','json')}
        bins[name]=entry
    manifest=base/'annotation'/rank/'pathway_inputs.json'
    atomic_json(manifest,dict(schema='metahopper-bakta-pathways-1',bins=bins))
    return manifest


def run_pathways(root, config=None, rank='genus', stage='final', threads=16, jobs=3, force=False, log=print, report_directory=None):
    root = Path(root).resolve()
    config = config or {}
    output = target_directory(root, rank, stage)
    prefix, hmm, rules, extra = preflight_runtime(config, threads, jobs)
    base = run_path(root, 'final') if stage == 'final' else run_path(root,'preliminary')
    annotation_manifest = base/'annotation'/rank/'pathway_inputs.json'
    command = prefix + ['--bakta-annotations',str(annotation_manifest),'--bin-dir', str(bins_directory(root,rank,stage)), '--bin-ext', 'fasta', '--out', str(output),
                        '--hmm-dir', str(hmm), '--config', str(rules), '-t', str(threads), '-j', str(jobs)] + extra
    if force:
        command.append('--force')
    logfile = run_path(root, 'logs') / ('pathwaygenie.' + rank + '.log')
    statusfile = root / ('pathwaygenie.' + rank + '.status.json')
    logfile.parent.mkdir(parents=True, exist_ok=True)
    record = dict(schema=1, module='pathwaygenie', rank=rank, stage=stage, status='running',
                  started_utc=utc(), output=output.relative_to(root).as_posix(), command=command,
                  log=logfile.relative_to(root).as_posix())
    started = time.monotonic()
    with result_lock(output):
        atomic_json(statusfile, record)
        log('PathwayGenie: ' + rank + ' bins. Log: ' + str(logfile))
        try:
            bakta_inputs(root,config,rank,stage,threads,force,log)
            with logfile.open('a') as handle:
                handle.write('\nSTART ' + record['started_utc'] + '\nCOMMAND ' + json.dumps(command) + '\n')
                handle.flush()
                result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
            if result.returncode not in (0, 1):
                raise RuntimeError('PathwayGenie exited ' + str(result.returncode) + '; see ' + str(logfile))
            data = read_results(output, root, stage, rank, check_wrapper=False)
            failed = [b['bin_id'] for b in data['bins'] if b['status'] == 'failed']
            if result.returncode and not failed:
                raise RuntimeError('PathwayGenie returned an error without finished failed-bin records; see ' + str(logfile))
            record.update(status='partial' if failed else 'completed', failed_bins=failed,
                          exit_code=result.returncode, finished_utc=utc(), elapsed_seconds=round(time.monotonic() - started, 2))
            from bin._internal.metahopper_pathway_reports import sample_report
            report=sample_report(data,output,root,report_directory)
            record['report']=str(report)
            atomic_json(statusfile,record)
            log('Pathway report: '+str(report))
            log('PathwayGenie ' + record['status'] + ': ' + str(output))
            return dict(status=record['status'], failed_bins=failed, output=output,
                        manifest=output / 'run_manifest.json', warnings=data['warnings'])
        except BaseException as exc:
            record.update(status='failed', error=str(exc), finished_utc=utc(), elapsed_seconds=round(time.monotonic() - started, 2))
            atomic_json(statusfile, record)
            raise


def import_results(root, source, rank='genus', stage='final', force=False):
    root, source = Path(root).resolve(), Path(source).expanduser().resolve()
    output = target_directory(root, rank, stage)
    if not (source / 'pathway_summary.long.csv').is_file():
        raise ValueError('Select the extracted PathwayGenie output directory containing pathway_summary.long.csv')
    if (source / '.pathwaygenie.lock').exists():
        raise ValueError('Source PathwayGenie output is locked; finish its run before importing')
    if source == output:
        return read_results(output, root, stage, rank)
    if source.is_relative_to(output) or output.is_relative_to(source):
        raise ValueError('Import source and destination cannot contain one another')
    with result_lock(output):
        if output.exists() and not force:
            raise ValueError(str(output) + ' already exists; use --force-overwrite to import over it (a backup is kept)')
        original_manifest = sha256(source / 'run_manifest.json')
        temporary = Path(tempfile.mkdtemp(prefix='.pathway-import-', dir=output.parent))
        backup = None
        try:
            for path in source.rglob('*'):
                relative = path.relative_to(source)
                if any(part.startswith('.') for part in relative.parts):
                    continue
                if path.is_symlink():
                    raise ValueError('Import source contains a symlink: ' + str(path))
                if path.is_file():
                    destination = temporary / relative
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(path, destination)
            if (source / '.pathwaygenie.lock').exists() or sha256(source / 'run_manifest.json') != original_manifest:
                raise ValueError('Source results changed during import; retry after the run finishes')
            data = read_results(temporary, root, stage, rank, check_wrapper=False)
            if not any(b['source_state'] == 'current' for b in data['bins']):
                raise ValueError('No PathwayGenie input checksums match this sample/rank; results were not imported')
            if output.exists():
                backup = output.with_name(output.name + '.before-import-' + str(time.time_ns()))
                output.replace(backup)
            try:
                temporary.replace(output)
            except BaseException:
                if backup is not None and not output.exists():
                    backup.replace(output)
                raise
            atomic_json(root / ('pathwaygenie.' + rank + '.status.json'), dict(schema=1,module='pathwaygenie',
                        status='imported',rank=rank,stage=stage,finished_utc=utc(),output=output.relative_to(root).as_posix()))
        finally:
            if temporary.exists():
                shutil.rmtree(temporary)
    return read_results(output, root, stage, rank)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',nargs='?',default='run',choices=['run','import','check'])
    source = parser.add_mutually_exclusive_group()
    source.add_argument('-i', '--input', type=Path, help='Folder of bin FASTAs (with -o), or saved MetaHopper run')
    source.add_argument('--bins-dir', type=Path)
    parser.add_argument('-o', '--out', type=Path)
    parser.add_argument('-c', '--config', type=Path, help='Config with bakta_db and tools.bakta')
    parser.add_argument('--rank', default='genus')
    parser.add_argument('--bin-set', choices=['final', 'preliminary'], default='final')
    parser.add_argument('--results-dir', type=Path, help='Existing extracted PathwayGenie output folder to import')
    parser.add_argument('--pathwaygenie-dir', type=Path, help='Existing installation with PathwayGenie.py, rules and Pathway_Gene_HMMs')
    parser.add_argument('--hmm-dir', type=Path)
    parser.add_argument('--pathway-config', type=Path)
    parser.add_argument('--conda-env', help='Optional separate environment; omitted uses the active Python environment')
    parser.add_argument('--panel-only', action='store_true', help='With check: validate bundled HMMs/rules without checking external tools')
    parser.add_argument('-t', '--threads', type=int, default=16)
    parser.add_argument('-j', '--jobs', type=int, default=3)
    parser.add_argument('--force-overwrite', action='store_true', help='Run: rerun external stages. Import: retain a backup and replace existing results.')
    args = parser.parse_args(argv)
    if args.bins_dir and (args.action != 'run' or not args.out):
        parser.error('--bins-dir requires run and -o')
    if args.out and args.input:
        if args.action != 'run': parser.error('-o is for a new pathway analysis from bin FASTAs')
        args.bins_dir,args.input=args.input,None
    if args.out and not args.bins_dir: parser.error('-o requires an input FASTA folder')
    if args.action != 'check' and args.input is None and args.bins_dir is None:
        parser.error('run/import requires -i pointing to a MetaHopper sample directory')
    if args.panel_only and args.action != 'check':
        parser.error('--panel-only is only valid with check')
    try:
        if args.action == 'import':
            if args.results_dir is None:
                raise ValueError('import requires --results-dir')
            data = import_results(args.input, args.results_dir, args.rank, args.bin_set, args.force_overwrite)
            print('Imported ' + str(len(data['bins'])) + ' bins into ' + data['directory'])
            return 1 if any(b['status'] == 'failed' for b in data['bins']) else 0
        config = resolve_config(args.config) if args.config else {}
        if args.pathwaygenie_dir:
            directory = args.pathwaygenie_dir.expanduser().resolve()
            config.update(pathwaygenie_script=str(directory / 'PathwayGenie.py'),
                          pathwaygenie_hmm_dir=str(directory / 'Pathway_Gene_HMMs'),
                          pathwaygenie_config=str(directory / 'pathwaygenie_config.json'))
        if args.hmm_dir:
            config['pathwaygenie_hmm_dir'] = str(args.hmm_dir.expanduser().resolve())
        if args.pathway_config:
            config['pathwaygenie_config'] = str(args.pathway_config.expanduser().resolve())
        if args.conda_env is not None:
            config['pathwaygenie_env'] = args.conda_env
        if args.action == 'check':
            prefix, hmm, rules, extra = runtime_config(config, args.threads, args.jobs)
            script = Path(config.get('pathwaygenie_script') or HERE / 'pathwaygenie/PathwayGenie.py').expanduser().resolve()
            info = validate_panel(script, hmm, rules, extra)
            print(str(info['profiles']) + ' HMM profiles in ' + str(info['libraries']) + ' libraries: metadata, model bodies and checksums verified.')
            print('HMM directory: ' + str(hmm))
            print('Python/launcher: ' + ' '.join(prefix))
            if not args.panel_only:
                preflight_runtime(config, args.threads, args.jobs)
                from bin.metahopper_annotate import validate_config
                validate_config(config)
                print('PathwayGenie, Biopython, HMMER and Bakta configuration checks passed.')
            return 0
        if args.bins_dir:
            from bin._internal.metahopper_standalone import standalone
            with standalone(args.bins_dir,args.out) as root:
                from bin._internal.metahopper_pathway_reports import labels_from
                source_dir=args.bins_dir.resolve()
                labels=labels_from(source_dir.parent);labels.update(labels_from(source_dir))
                atomic_json(root/'input_labels.json',labels)
                result = run_pathways(root, config, 'curated', 'final', args.threads,args.jobs,args.force_overwrite,report_directory=root)
                return 1 if result['status'] != 'completed' else 0
        result = run_pathways(args.input, config, args.rank, args.bin_set, args.threads, args.jobs, args.force_overwrite)
        return 1 if result['status'] != 'completed' else 0
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as exc:
        parser.exit(1, 'ERROR: ' + str(exc) + '\n')


if __name__ == '__main__':
    raise SystemExit(main())
