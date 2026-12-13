"""Optional, conservative Kraken2 eukaryotic-fragment depletion after read QC."""
from collections import Counter
from contextlib import ExitStack
import gzip
import itertools
import json
from pathlib import Path
import tempfile
import time

from helper_script._internal.metahopper_reads import ReadSet, fastq, read_set
from helper_script._internal.metahopper_state import atomic_json, fingerprint

DB_FILES = ('hash.k2d', 'opts.k2d', 'taxo.k2d')


def database_identity(database):
    root = Path(database).resolve()
    paths = [root / name for name in DB_FILES]
    if any(not path.is_file() or path.stat().st_size == 0 for path in paths):
        raise ValueError('Kraken2 database requires nonempty hash.k2d, opts.k2d and taxo.k2d: ' + str(root))
    return [fingerprint(path) for path in paths]


def filter_outputs(out):
    root = Path(out) / 'kraken_filter'
    return [root / name for name in ('retained.R1.fq.gz', 'retained.R2.fq.gz', 'retained.single.fq.gz', 'summary.json')]


def load_filtered_reads(out):
    paths = filter_outputs(out)
    record = json.loads(paths[-1].read_text())
    if record.get('schema') != 'metahopper-kraken-filter-1': raise ValueError('Incompatible Kraken2 read-filter summary')
    counts = record['counts']
    return ReadSet(paired=tuple(paths[:2]) if counts['retained_pairs'] else (),
                   singles=(paths[2],) if counts['retained_singles'] else ())


def eukaryotic_taxa(report):
    """Use Kraken's own report hierarchy, avoiding a different taxdump release."""
    stack, euk, roots = [], set(), set()
    with Path(report).open() as handle:
        for line in handle:
            if not line.strip(): continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 6: raise ValueError('Expected a standard six-column Kraken2 report')
            taxid = int(fields[4]); name = fields[5]
            depth = len(name) - len(name.lstrip(' '))
            while stack and stack[-1][0] >= depth: stack.pop()
            is_euk = taxid == 2759 or bool(stack and stack[-1][1])
            stack.append((depth, is_euk))
            if is_euk: euk.add(taxid)
            roots.add(taxid)
    if 2759 not in roots or not roots.intersection({2, 2157}):
        raise ValueError('Kraken2 DB must contain Eukaryota and Bacteria/Archaea; choose a mixed NCBI-taxonomy database with relevant host genomes')
    return euk


def name_of(record):
    name = record[0][1:].split()[0]
    return name[:-2] if name.endswith(('/1', '/2')) else name


def route_lane(lane, classifications, euk, writers, counts):
    """Kraken2 preserves input order; verify IDs and cardinality while streaming.

    Paired mode assigns one combined classification to a fragment. Retain both
    mates unless that combined assignment is within Eukaryota. Merged fragments
    and passing QC orphans are classified independently as single streams.
    """
    paired = len(lane) == 2
    records = itertools.zip_longest(*(fastq(path) for path in lane))
    with Path(classifications).open() as handle:
        for pair, line in itertools.zip_longest(records, handle):
            if pair is None or line is None or any(record is None for record in pair):
                raise ValueError('Kraken2 classifications and retained FASTQs have different record counts')
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) < 5 or fields[0] not in ('C', 'U') or not fields[2].isdigit():
                raise ValueError('Malformed Kraken2 classification record')
            label = fields[1][:-2] if fields[1].endswith(('/1', '/2')) else fields[1]
            if any(name_of(record) != label for record in pair):
                raise ValueError('Kraken2 classification/read identifiers or mate ordering differ')
            taxid = int(fields[2])
            if (fields[0] == 'U') != (taxid == 0): raise ValueError('Inconsistent Kraken2 classification status/taxid')
            unit = 'pairs' if paired else 'singles'
            counts['input_' + unit] += 1; counts['input_reads'] += len(pair)
            if taxid in euk:
                counts['removed_' + unit] += 1; counts['removed_reads'] += len(pair)
                continue
            counts['retained_' + unit] += 1; counts['retained_reads'] += len(pair)
            counts['retained_unclassified_reads' if taxid == 0 else 'retained_non_eukaryotic_reads'] += len(pair)
            for i, record in enumerate(pair):
                target = writers['R1' if i == 0 else 'R2'] if paired else writers['SE']
                head, seq, qual = record
                target.write(f'{head}\n{seq}\n+\n{qual}\n')


def filter_reads(runner, database, reads, out, threads, confidence=.1):
    started = time.monotonic()
    if not 0 <= confidence <= 1: raise ValueError('--kraken2-confidence must be within 0..1')
    identity = database_identity(database)
    root = Path(out) / 'kraken_filter'; root.mkdir(parents=True, exist_ok=True)
    counts = Counter({name: 0 for name in ('input_pairs', 'input_singles', 'input_reads',
                     'removed_pairs', 'removed_singles', 'removed_reads', 'retained_pairs', 'retained_singles',
                     'retained_reads', 'retained_unclassified_reads', 'retained_non_eukaryotic_reads')})
    reports = []
    with tempfile.TemporaryDirectory(prefix='.retained-', dir=root) as directory, ExitStack() as stack:
        temporary = Path(directory)
        writers = {key: stack.enter_context(gzip.open(temporary / name, 'wt', compresslevel=3))
                   for key, name in zip(('R1', 'R2', 'SE'), ('retained.R1.fq.gz', 'retained.R2.fq.gz', 'retained.single.fq.gz'))}
        for i, lane in enumerate(read_set(reads).lanes, 1):
            report, calls = root / f'lane{i}.report.tsv', root / f'lane{i}.kraken.tsv'
            command = ['--db', str(Path(database).resolve()), '--threads', threads, '--confidence', confidence,
                       '--minimum-hit-groups', 3, '--report-zero-counts', '--report', report, '--output', calls,
                       *(['--paired'] if len(lane) == 2 else []), *lane]
            runner.run('kraken2', command, f'kraken2_lane{i}')
            route_lane(lane, calls, eukaryotic_taxa(report), writers, counts)
            reports.extend([str(report), str(calls)])
        stack.close()
        if not counts['retained_reads']: raise ValueError('No reads remain after Kraken2 eukaryotic filtering; inspect kraken_filter reports')
        if database_identity(database) != identity: raise ValueError('Kraken2 database changed during classification')
        for path in temporary.iterdir(): path.replace(root / path.name)
    atomic_json(root / 'summary.json', dict(schema='metahopper-kraken-filter-1', database=str(Path(database).resolve()),
                database_files=identity, confidence=confidence, excluded_taxid=2759, counts=dict(counts), reports=reports,
                elapsed_seconds=round(time.monotonic() - started, 3),
                policy='Remove Eukaryota-classified fragments; retain non-eukaryotic and unclassified fragments. Paired mates stay together.'))
    return load_filtered_reads(out)
