"""Read-only import of completed V1 preliminary results into a separate V2 run."""
from __future__ import annotations
from contextlib import contextmanager
import fcntl
import json
from pathlib import Path

from bin._internal.metahopper_layout import run_path
from bin._internal import metahopper_pipeline as legacy
from bin import metahopper_binning as b
from bin._internal import taxbin as tb
from bin._internal.metahopper_state import digest
from bin._internal.metahopper_reads import load_legacy_paired_qc


@contextmanager
def source_lock(source):
    """Honor the V1 writer lock without creating or changing any source files."""
    path = run_path(source,'pipeline.lock') if source else None
    if path is None or not path.exists():
        yield; return
    with path.open('r') as handle:
        try: fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError: raise ValueError('Source pipeline is running; finish it before importing') from None
        try: yield
        finally: fcntl.flock(handle, fcntl.LOCK_UN)


def read_source(root):
    from bin._internal.metahopper_layout import analysis_root,state
    root=Path(root);record=state(root)
    return Path(record['source_run']) if record.get('source_run') else analysis_root(root)


def preliminary_reference(source):
    source = Path(source)
    args = b.completed_run(source)['arguments']
    path = run_path(source, 'assembly/preliminary_contigs.fasta' if args.get('assembly') else 'megahit/final.contigs.fa')
    if not path.is_file(): raise ValueError('Missing original preliminary assembly: ' + str(path))
    return b.within(path, source)


def source_context(source):
    source = Path(source).resolve()
    record = b.completed_run(source)
    membership = next((source / 'bins' / rank / 'bin_membership.tsv' for rank in ('genus', *tb.DEFAULT_BIN_RANKS)
                       if (source / 'bins' / rank / 'bin_membership.tsv').is_file()), None)
    paths = dict(assembly=preliminary_reference(source), classification=run_path(source, 'classification/contig_classification.tsv'),
                 features=run_path(source, 'binarena/binarena_input.tsv'), run=source / 'run.json')
    if membership is not None: paths['membership'] = membership
    for key, path in paths.items():
        if not b.within(path, source).is_file(): raise ValueError('Missing source ' + key + ': ' + str(path))
    libraries = b.read_libraries([source])
    if libraries[0].get('kraken_metadata'):
        paths['kraken_metadata'] = Path(libraries[0]['kraken_metadata']['path'])
    if libraries[0].get('legacy_qc_metadata'):
        paths['legacy_qc_metadata'] = Path(libraries[0]['legacy_qc_metadata']['path'])
    if any(row['size'] == 0 for lib in libraries for row in lib['files']): raise ValueError('An imported retained-read file is empty')
    context = dict(source_run=str(source), inputs={key:dict(path=str(path),sha256=b.sha(path)) for key,path in paths.items()},
                   reads=[dict(files=lib['files'],host_filtered=lib['host_filtered']) for lib in libraries],
                   min_bin_length=record['arguments'].get('min_bin_length', 50000),
                   min_bin_contigs=record['arguments'].get('min_bin_contigs', 1))
    return context, paths, record


def verify_import(root):
    """Recheck original inputs before reporting success or expanding an imported run."""
    from bin._internal.metahopper_layout import analysis_root
    initial=analysis_root(root)
    path = initial / 'import_manifest.json'
    if not path.exists():
        if read_source(root) != initial: raise ValueError('Missing import manifest for imported source run')
        return
    record = json.loads(path.read_text())
    if read_source(root).resolve() != Path(record['context']['source_run']).resolve(): raise ValueError('Imported source association changed')
    if record.get('status') != 'completed': raise ValueError('Imported initial results are incomplete')
    context, _, _ = source_context(record['context']['source_run'])
    context['ranks'] = record['context']['ranks']
    if context != record['context']: raise ValueError('Imported source changed; use a new V2 output directory')
    if not all(b.sha(b.within(initial / name, initial)) == value for name,value in record['files'].items()):
        raise ValueError('Imported catalogue changed; regenerate the V2 import before expansion')


def import_initial(source, initial, ranks):
    source, initial = Path(source).resolve(), Path(initial).resolve()
    context, paths, source_record = source_context(source)
    context['ranks'] = list(ranks)
    manifest = initial / 'import_manifest.json'
    if manifest.is_file():
        previous = json.loads(manifest.read_text())
        if previous.get('status') == 'completed' and previous.get('context') != context: raise ValueError('Imported source/settings changed; use a new V2 output directory')
        if previous.get('status') == 'completed' and all((initial / name).is_file() and b.sha(initial / name) == value for name,value in previous['files'].items()):
            legacy.note('reuse: imported preliminary assembly, taxonomy, coverage and ordination'); return
    initial.mkdir(parents=True, exist_ok=True)
    record = dict(schema='metahopper-v2-import-1', status='running', context=context, signature=digest(context))
    b.atomic_json(manifest, record)
    try:
        if 'legacy_qc_metadata' in paths:
            legacy.note('Validating legacy paired QC FASTQs against fastp.json (read-only; one full scan)')
            load_legacy_paired_qc(source, paired=bool(source_record['arguments'].get('read2')), validate=True)
            legacy.note('Legacy paired QC FASTQ validation passed')
        sequences = {}
        for cid, seq in b.fasta(paths['assembly']):
            if cid in sequences: raise ValueError('Duplicate original assembly identifier: ' + cid)
            sequences[cid] = seq.upper()
        rows = b.read_table(paths['classification'], ['contig','length_bp',*tb.ORDER])
        calls = {row['contig']:row for row in rows}
        if len(calls) != len(rows) or set(calls) != set(sequences): raise ValueError('Preliminary assembly/classification identifiers differ or repeat')
        if any(int(calls[cid]['length_bp']) != len(seq) for cid,seq in sequences.items()): raise ValueError('Preliminary assembly/classification lengths differ')
        if 'membership' in paths:
            membership = b.read_table(paths['membership'], ['contig','bin'])
            ids = [row['contig'] for row in membership]
        else:
            retained = b.read_table(paths['features'], ['ID', 'retained'])
            if any(row['retained'].lower() not in ('true', 'false') for row in retained):
                raise ValueError('Invalid retained-contig flags in source BinaRena table')
            ids = [row['ID'] for row in retained if row['retained'].lower() == 'true']
        if len(ids) != len(set(ids)) or not set(ids) <= set(sequences): raise ValueError('Invalid preliminary bin membership')
        if not ids: raise ValueError('No retained preliminary contigs to import')
        seqs = {cid:sequences[cid] for cid in ids}; lengths = {cid:len(seq) for cid,seq in seqs.items()}
        votes = {cid:{rank:(calls[cid][rank] or tb.UNCLASSIFIED, 0.0) for rank in tb.ORDER} for cid in ids}
        partitions = {rank:tb.partition(votes, rank, lengths, context['min_bin_length'], context['min_bin_contigs']) for rank in ranks}
        base = run_path(initial, 'final')
        for name in ('assembly','classification','binarena'): (base / name).mkdir(parents=True, exist_ok=True)
        legacy.write_fasta(base / 'assembly/consolidated_contigs.fasta', seqs.items())
        b.table(base / 'classification/contig_classification.tsv', [calls[cid] for cid in ids], list(rows[0]))
        b.table(base / 'assembly/contig_provenance.tsv', [dict(final_contig=cid,source_rank='genus' if ranks else '',
                source_bin=tb.sanitize(tb.fallback_label(votes[cid],'genus')) if ranks else '', source_type='original',
                source_fasta=str(paths['assembly']), source_record=cid) for cid in ids],
                ['final_contig','source_rank','source_bin','source_type','source_fasta','source_record'])
        if ranks:
            legacy.write_rank_bins(base / 'bins', ranks, partitions, seqs, base / 'classification/unclassified_contigs.fasta')
        features = b.read_table(paths['features'], ['ID','length','GC','coverage','coding_density'])
        by_id = {row['ID']:row for row in features}
        if len(by_id) != len(features) or not set(ids) <= set(by_id) or not set(by_id) <= set(sequences): raise ValueError('Invalid preliminary scatter-feature identifiers')
        if any(int(by_id[cid]['length']) != lengths[cid] for cid in ids): raise ValueError('Preliminary scatter-feature lengths differ')
        feature_fields = list(features[0]) + ['taxon_'+rank for rank in ranks if 'taxon_'+rank not in features[0]]
        imported_features = [dict(by_id[cid], **{'taxon_'+rank:tb.fallback_label(votes[cid],rank) for rank in ranks}) for cid in ids]
        b.table(base / 'binarena/binarena_input.tsv', imported_features, feature_fields)
        arguments = dict(source_record['arguments'], add_spades=False, checkm=False, annotate=None, pathways=None,
                         ranks=list(ranks), binning=['spraynpray'] if ranks else [], binning_schema=2)
        b.atomic_json(initial / 'run.json', dict(schema='metahopper-v2-imported-initial-1', status='completed',
                      arguments=arguments, source_run=str(source), original_version=source_record.get('version')))
        # Raw reads/BAMs, expanded final/ contigs and annotations stay in the source run.
        produced = [initial / 'run.json', *sorted(base.rglob('*'))]
        record.update(status='completed', retained_contigs=len(ids), retained_bp=sum(lengths.values()),
                      files={p.relative_to(initial).as_posix():b.sha(p) for p in produced if p.is_file()})
        b.atomic_json(manifest, record)
        legacy.note(f'imported {len(ids):,} original contigs; QC, MEGAHIT, DIAMOND and ordination were not rerun')
    except BaseException as exc:
        record.update(status='failed', error=str(exc)); b.atomic_json(manifest,record); raise
