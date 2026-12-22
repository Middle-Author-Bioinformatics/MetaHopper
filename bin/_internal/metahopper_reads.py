"""Disjoint paired and single read streams, shared by assembly and mapping."""
from dataclasses import dataclass
from collections.abc import Sequence
import gzip
import itertools
import json
from pathlib import Path


from bin._internal.metahopper_layout import run_path
@dataclass(frozen=True)
class ReadSet(Sequence):
    paired: tuple = ()
    singles: tuple = ()

    def __post_init__(self):
        if len(self.paired) not in (0, 2):
            raise ValueError('A read set needs zero or two paired files')

    def __iter__(self):
        return iter(self.paired + self.singles)

    def __len__(self):
        return len(self.paired) + len(self.singles)

    def __getitem__(self, item):
        return (self.paired + self.singles)[item]

    @property
    def lanes(self):
        return ([self.paired] if self.paired else []) + [(p,) for p in self.singles]


def read_set(reads):
    if isinstance(reads, ReadSet):
        return reads
    reads = tuple(reads)
    return ReadSet(paired=reads) if len(reads) == 2 else ReadSet(singles=reads)


def fastq(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            head = handle.readline()
            if not head:
                break
            seq, plus, qual = handle.readline().rstrip('\r\n'), handle.readline(), handle.readline().rstrip('\r\n')
            if not head.startswith('@') or not plus.startswith('+') or not seq or len(seq) != len(qual):
                raise ValueError('Invalid/truncated FASTQ in ' + str(path))
            yield head.rstrip('\r\n'), seq, qual


def qc_paths(out, paired):
    root = run_path(Path(out), 'qc')
    names = ['qc.R1.fq.gz', 'fastp.json', 'fastp.html', 'read_manifest.json']
    if paired:
        names += ['qc.R2.fq.gz', 'qc.single.fq.gz', 'qc.merged.fq.gz',
                  'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz']
    return [root / name for name in names]


def finish_qc(out, paired):
    """Count/validate retained streams and combine singles without duplicating pairs."""
    root = run_path(Path(out), 'qc')
    counts, bases = {}, {}
    names = ['qc.R1.fq.gz'] + (['qc.R2.fq.gz', 'qc.merged.fq.gz', 'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz'] if paired else [])
    for name in names:
        path = root / name
        # fastp can leave optional outputs absent when there are no such records.
        if not path.exists() and name not in ('qc.R1.fq.gz', 'qc.R2.fq.gz'):
            with gzip.open(path, 'wt'):
                pass
        counts[name], bases[name] = 0, 0
    def observe(name, record):
        counts[name] += 1; bases[name] += len(record[1])
    if paired:
        for pair in itertools.zip_longest(fastq(root / 'qc.R1.fq.gz'), fastq(root / 'qc.R2.fq.gz')):
            if any(record is None for record in pair): raise ValueError('fastp produced unequal paired read counts')
            labels = [record[0][1:].split()[0] for record in pair]
            labels = [value[:-2] if value.endswith(('/1', '/2')) else value for value in labels]
            if labels[0] != labels[1]: raise ValueError('fastp paired read identifiers are not synchronized')
            for name, record in zip(('qc.R1.fq.gz', 'qc.R2.fq.gz'), pair): observe(name, record)
    else:
        for record in fastq(root / 'qc.R1.fq.gz'): observe('qc.R1.fq.gz', record)
    if paired:
        with gzip.open(root / 'qc.single.fq.gz', 'wt', compresslevel=3) as target:
            for name in ('qc.merged.fq.gz', 'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz'):
                for head, seq, qual in fastq(root / name):
                    observe(name, (head, seq, qual))
                    target.write(f'{head}\n{seq}\n+\n{qual}\n')
    singles = sum(counts.get(name, 0) for name in names if name.startswith(('qc.merged', 'qc.orphan')))
    manifest = dict(schema='metahopper-reads-2', paired_input=paired, counts=counts, bases=bases,
                    unmerged_pairs=counts['qc.R1.fq.gz'] if paired else 0,
                    merged_fragments=counts.get('qc.merged.fq.gz', 0),
                    orphan_reads=counts.get('qc.orphan.R1.fq.gz', 0) + counts.get('qc.orphan.R2.fq.gz', 0),
                    single_reads=singles if paired else counts['qc.R1.fq.gz'],
                    note='Merged fragments replace both input mates; unmerged pairs and passing orphans are disjoint.')
    manifest['retained_input_reads'] = (2 * manifest['unmerged_pairs'] + 2 * manifest['merged_fragments'] + manifest['orphan_reads']
                                        if paired else manifest['single_reads'])
    if not manifest['retained_input_reads']:
        raise ValueError('No reads passed QC')
    (root / 'read_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return load_qc(out)


def load_qc(out):
    root = run_path(Path(out), 'qc')
    data = json.loads((root / 'read_manifest.json').read_text())
    if data.get('schema') != 'metahopper-reads-2':
        raise ValueError('Incompatible QC read manifest; regenerate QC')
    if data['paired_input']:
        return ReadSet(paired=(root / 'qc.R1.fq.gz', root / 'qc.R2.fq.gz') if data['unmerged_pairs'] else (),
                       singles=(root / 'qc.single.fq.gz',) if data['single_reads'] else ())
    return ReadSet(singles=(root / 'qc.R1.fq.gz',))


def load_legacy_kraken_reads(out):
    """Read existing retained FASTQs from retired Kraken2 runs; never run Kraken2."""
    root = Path(out) / 'kraken_filter'
    error = 'Kraken2 filtering has been removed; this legacy run requires its saved retained reads: '
    try:
        data = json.loads((root / 'summary.json').read_text())
        if not isinstance(data, dict) or data.get('schema') != 'metahopper-kraken-filter-1':
            raise ValueError('incompatible summary.json')
        counts = data['counts']
        reads = ReadSet(paired=(root / 'retained.R1.fq.gz', root / 'retained.R2.fq.gz') if counts['retained_pairs'] else (),
                        singles=(root / 'retained.single.fq.gz',) if counts['retained_singles'] else ())
        if not reads or any(not p.is_file() or not p.stat().st_size for p in reads):
            raise ValueError('missing or empty retained FASTQs')
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ValueError(error + str(exc)) from None
    return reads


def load_legacy_paired_qc(out, *, paired, validate=False):
    """Read old paired-only QC without inventing a manifest or modifying its files.

    Metadata establishes the expected streams. V2 imports additionally scan both
    FASTQs once to check records, synchronized mates and fastp counts/base totals.
    """
    root = run_path(Path(out), 'qc')
    error = 'QC read_manifest.json is missing; legacy paired-only QC requires '
    if not paired:
        raise ValueError(error + 'a recorded paired-end run')
    metadata = root / 'fastp.json'
    if not metadata.is_file():
        raise ValueError(error + 'fastp.json')
    data = json.loads(metadata.read_text())
    summary = data.get('summary', {})
    if not str(summary.get('sequencing', '')).lower().startswith('paired end'):
        raise ValueError(error + 'a paired-end fastp report')
    # Never silently omit potentially retained merged/orphan streams, or guess
    # their relation to the paired files when a modern manifest is absent.
    extras = ('qc.single.fq.gz', 'qc.merged.fq.gz', 'qc.orphan.R1.fq.gz', 'qc.orphan.R2.fq.gz')
    if any((root / name).exists() for name in extras) or any(
            'merged' in str(key).lower() for section in (data, summary) for key in section):
        raise ValueError(error + 'unambiguous paired-only output; merged/orphan output needs its original read manifest')
    after = summary.get('after_filtering', {})
    mates = [data.get('read1_after_filtering', {}), data.get('read2_after_filtering', {})]
    values = [row.get(key) for row in [after, *mates] for key in ('total_reads', 'total_bases')]
    if any(type(value) is not int or value <= 0 for value in values):
        raise ValueError(error + 'positive integer fastp read/base counts')
    if (mates[0]['total_reads'] != mates[1]['total_reads'] or
            any(after[key] != sum(row[key] for row in mates) for key in ('total_reads', 'total_bases'))):
        raise ValueError(error + 'matching mate counts and consistent fastp totals')
    reads = ReadSet(paired=(root / 'qc.R1.fq.gz', root / 'qc.R2.fq.gz'))
    if any(not path.is_file() or path.stat().st_size == 0 for path in reads):
        raise ValueError(error + 'both nonempty qc.R1.fq.gz and qc.R2.fq.gz files')
    if validate:
        counts, bases = [0, 0], [0, 0]
        for pair in itertools.zip_longest(*(fastq(path) for path in reads)):
            if any(record is None for record in pair):
                raise ValueError('Legacy QC FASTQs have unequal paired read counts')
            labels = [record[0][1:].split()[0] for record in pair]
            labels = [value[:-2] if value.endswith(('/1', '/2')) else value for value in labels]
            if labels[0] != labels[1]:
                raise ValueError('Legacy QC paired read identifiers are not synchronized')
            for i, record in enumerate(pair):
                counts[i] += 1; bases[i] += len(record[1])
        if any(counts[i] != mates[i]['total_reads'] or bases[i] != mates[i]['total_bases'] for i in range(2)):
            raise ValueError('Legacy QC FASTQ read/base counts do not match fastp.json')
    return reads
