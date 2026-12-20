"""QUAST and CheckM for explicit V2 bin FASTAs; no taxonomic-rank inference."""
from __future__ import annotations
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess

from helper_scripts import metahopper_binning as b
from helper_scripts._internal.metahopper_state import fingerprint, digest


def quast_tools(config):
    tools = dict(config.get('tools', {}))
    tools.setdefault('quast', [shutil.which('quast.py') or shutil.which('quast') or 'quast'])
    return tools


def preflight(config):
    tools = quast_tools(config)
    identities = {
        'quast': b.probe(tools, 'quast', ['--help'], ['--min-contig', '--threads']),
        'checkm': b.probe(tools, 'checkm', ['lineage_wf', '-h'], ['--tab_table', '--reduced_tree']),
    }
    # Registration is environment-local; record the effective DB, not just the launcher.
    command = b.prefix(tools, 'checkm')
    python = command[:-1] + ['python'] if len(command) > 1 else [str(Path(shutil.which(command[0]) or command[0]).parent / 'python')]
    probe = ('import os,json,importlib.util;from pathlib import Path;'
             'p=Path(importlib.util.find_spec("checkm").origin).parent/"DATA_CONFIG";'
             'print(os.environ.get("CHECKM_DATA_PATH") or json.loads(p.read_text())["dataRoot"])')
    result = subprocess.run(python + ['-c', probe], text=True, capture_output=True, timeout=120)
    if result.returncode: raise ValueError('Cannot read CheckM database registration: ' + result.stderr[-2500:])
    root = Path(result.stdout.strip().splitlines()[-1]).expanduser().resolve()
    if not (root / 'hmms/checkm.hmm').is_file() or not (root / 'hmms/checkm.hmm').stat().st_size:
        raise ValueError('CheckM marker database is missing: ' + str(root))
    identities['checkm_database'] = fingerprint(root / 'hmms/checkm.hmm')
    identities['checkm_root'] = str(root)
    return tools, identities


def number(value, label):
    value = float(value)
    if not math.isfinite(value) or value < 0:
        raise ValueError('Invalid quality value for ' + label)
    return value


def assess_external_candidates(root, methods, config, threads=16, memory=64, identities=None):
    """Use the same assessment for native candidate sets in an unsupervised run."""
    root = Path(root); requested = []
    for folder in sorted((root / 'binning').glob('*')):
        method = 'metabat2' if folder.name.startswith('metabat2_') else folder.name
        proof = folder / 'result.json'
        if method not in methods or not proof.is_file(): continue
        if json.loads(proof.read_text()).get('status') != 'completed': continue
        requested += [dict(id=f'{folder.name}__{n:05d}', fasta=str(path))
                      for n, path in enumerate(sorted((folder / 'bins').glob('*.fasta')), 1)]
    if not requested: return {}
    return assess(requested, root / 'binning/quality', config, threads, memory, identities)


def quast_metrics(runner, fasta, output, threads=16, label='quast'):
    """Measure the exact submitted FASTA with QUAST, including every contig."""
    fasta, output = Path(fasta), Path(output)
    source = b.sha(fasta)
    if output.exists(): shutil.rmtree(output)
    runner.run('quast', [fasta, '-o', output, '--threads', threads,
                        '--min-contig', '0', '--no-html', '--no-plots', '--no-icarus'], label)
    report = output / 'report.tsv'
    with report.open() as handle: parsed = list(csv.reader(handle, delimiter='\t'))
    if not parsed or len(parsed[0]) != 2: raise ValueError('Unexpected QUAST report: ' + str(report))
    values = {row[0]: row[1] for row in parsed[1:] if len(row) == 2}
    names = {'# contigs': 'num_contigs', 'Total length': 'total_length_bp',
             'Largest contig': 'largest_contig_bp', 'N50': 'N50', 'L50': 'L50', 'GC (%)': 'GC_percent'}
    if any(key not in values for key in names): raise ValueError('QUAST report lacks required assembly metrics')
    metrics = {name: number(values[key], key) for key, name in names.items()}
    records = list(b.fasta(fasta))
    if (metrics['num_contigs'] != len(records) or
            metrics['total_length_bp'] != sum(len(seq) for _, seq in records)):
        raise ValueError('QUAST statistics do not describe submitted FASTA: ' + str(fasta))
    if b.sha(fasta) != source: raise ValueError('FASTA changed during QUAST assessment: ' + str(fasta))
    return dict(metrics, input_sha256=source, quast_report=str(report), report_sha256=b.sha(report))


def assess(bins, output, config, threads=16, memory=64, identities=None):
    """One CheckM batch and independent QUAST reports; exact submitted IDs required."""
    from helper_scripts._internal import metahopper_pipeline as legacy
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    if identities is None:
        tools, identities = preflight(config)
    else:
        tools = quast_tools(config)
    requested = [row for row in bins if row.get('evaluate', True)]
    if len({r['id'] for r in requested}) != len(requested): raise ValueError('Duplicate bin quality identifier')
    source = {r['id']: b.sha(r['fasta']) for r in requested}
    signature = digest(dict(schema=1, bins=source, tools=identities, min_contig=0))
    record_path = output / 'quality_manifest.json'
    if record_path.is_file():
        try: old = json.loads(record_path.read_text())
        except (ValueError, OSError): old = {}
        if old.get('status') == 'completed' and old.get('signature') == signature:
            try:
                if all(b.sha(b.within(output / name, output)) == sha for name, sha in old['files'].items()):
                    return json.loads((output / 'quality.json').read_text())
            except (OSError, KeyError, ValueError):
                pass
    b.atomic_json(record_path, dict(status='running', signature=signature, inputs=source))
    work = output / 'work'
    if work.exists(): shutil.rmtree(work)
    work.mkdir()
    runner = legacy.Runner(dict(config, tools=tools), output, memory)
    runner.env['CHECKM_DATA_PATH'] = identities.get('checkm_root', os.environ.get('CHECKM_DATA_PATH', ''))
    metrics, produced = {}, []
    try:
        submitted = work / 'checkm_input'; submitted.mkdir()
        keymap = {}
        for n, row in enumerate(requested):
            key = f'bin_{n:06d}'; keymap[key] = row['id']
            shutil.copyfile(row['fasta'], submitted / (key + '.fasta'))
        if keymap:
            checkm = output / 'checkm.tsv'
            checkm.unlink(missing_ok=True)
            runner.run('checkm', ['lineage_wf', '-x', 'fasta', '-t', threads,
                       '--pplacer_threads', min(threads, 4), '--reduced_tree', '--tab_table',
                       '-f', checkm, submitted, work / 'checkm'], 'checkm')
            rows = b.read_table(checkm, ['Bin Id', 'Completeness', 'Contamination'])
            if len(rows) != len(keymap) or {r['Bin Id'] for r in rows} != set(keymap):
                raise ValueError('CheckM did not report every submitted V2 bin exactly once')
            for row in rows:
                metrics[keymap[row['Bin Id']]] = dict(
                    completeness_percent=number(row['Completeness'], 'completeness'),
                    contamination_percent=number(row['Contamination'], 'contamination'))
            produced.append(checkm)
        for n, row in enumerate(requested):
            folder = output / 'quast' / f'bin_{n:06d}'
            measured = quast_metrics(runner, row['fasta'], folder, threads, 'quast_' + f'{n:06d}')
            report = folder / 'report.tsv'
            metrics[row['id']].update(measured, status='completed', quast_report=str(report.relative_to(output)))
            produced.append(report)
        if source != {r['id']: b.sha(r['fasta']) for r in requested}:
            raise ValueError('Bin FASTAs changed during quality assessment')
        b.atomic_json(output / 'quality.json', metrics); produced.append(output / 'quality.json')
        fields = ['bin_id', 'status', 'input_sha256', 'num_contigs', 'total_length_bp', 'N50', 'L50',
                  'largest_contig_bp', 'GC_percent', 'completeness_percent', 'contamination_percent', 'quast_report']
        b.table(output / 'quality.tsv', [dict(bin_id=k, **v) for k, v in metrics.items()], fields)
        produced.append(output / 'quality.tsv')
        b.atomic_json(record_path, dict(status='completed', signature=signature, inputs=source,
                      files={p.relative_to(output).as_posix(): b.sha(p) for p in produced}))
        return metrics
    except BaseException as exc:
        b.atomic_json(record_path, dict(status='failed', signature=signature, error=str(exc)))
        raise
    finally:
        shutil.rmtree(work, ignore_errors=True)
