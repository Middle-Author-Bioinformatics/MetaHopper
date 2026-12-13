#!/usr/bin/env python3
"""Extend a rebuildable mixed Kraken2 DNA database with reviewed eukaryotic contigs."""
from pathlib import Path as _Path
import sys as _sys
_sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))

import argparse
from contextlib import contextmanager, ExitStack
import csv
import fcntl
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

from helper_script._internal.metahopper_state import atomic_json, fingerprint

SCHEMA = 'metahopper-kraken-update-1'
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
LEDGER = '_metahopper/euk_sequences.tsv'


def fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        name, parts, seen = None, [], set()
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                fields = line[1:].split()
                if not fields or fields[0] in seen:
                    raise ValueError('Empty or duplicate FASTA identifier in ' + str(path))
                name, parts = fields[0], []
                seen.add(name)
            elif line.strip():
                if name is None:
                    raise ValueError('Sequence before FASTA header: ' + str(path))
                parts.append(line.strip())
        if name is not None:
            yield name, ''.join(parts).upper()


@contextmanager
def read_lock(root):
    path = root / 'pipeline.lock'
    if not path.exists():
        yield
        return
    with path.open('r') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError('Source run is active; finish it before collecting references: ' + str(root)) from None
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def run_source(root):
    """Use preliminary identifiers, including contigs excluded from binning."""
    marker = root / 'v2_run.json'
    if marker.is_file():
        state = json.loads(marker.read_text())
        if state.get('status') != 'completed':
            raise ValueError('Source V2 run must be completed')
        root = Path(state.get('source_run') or root / 'initial').resolve()
    record = json.loads((root / 'run.json').read_text())
    if record.get('status') != 'completed':
        raise ValueError('Source preliminary analysis must be completed')
    assembly = root / ('assembly/preliminary_contigs.fasta' if record.get('arguments', {}).get('assembly') else 'megahit/final.contigs.fa')
    classification = root / 'classification/contig_classification.tsv'
    if not assembly.is_file() or not classification.is_file():
        raise ValueError('Missing preliminary assembly/classification in ' + str(root))
    return root, assembly, classification


def eligible_contigs(path, support):
    eligible, seen = {}, set()
    with path.open() as handle:
        rows = csv.DictReader(handle, delimiter='\t')
        required = {'contig', 'length_bp', 'domain', 'domain_support', 'tiara_class'}
        if not required <= set(rows.fieldnames or []):
            raise ValueError('Run classification lacks Tiara/domain evidence')
        for row in rows:
            cid = row['contig']
            if not cid or cid in seen:
                raise ValueError('Duplicate or empty classification identifier')
            seen.add(cid)
            try:
                score = float(row['domain_support'])
            except (ValueError, TypeError):
                score = math.nan
            if row['tiara_class'] == 'eukarya' and row['domain'] == 'Eukaryota' and math.isfinite(score) and score >= support:
                eligible[cid] = int(row['length_bp'])
    return eligible


def canonical_hash(sequence):
    reverse = sequence.translate(COMPLEMENT)[::-1]
    return hashlib.sha256(min(sequence, reverse).encode('ascii')).hexdigest()


def material_identity(root):
    paths = [root / n for n in ('hash.k2d', 'opts.k2d', 'taxo.k2d', 'seqid2taxid.map')]
    for name in ('library', 'taxonomy'):
        directory = root / name
        if not directory.is_dir():
            raise ValueError('The source database needs its original library/ and taxonomy/ build folders. Compiled .k2d files alone cannot be extended.')
        for path in directory.rglob('*'):
            if path.is_symlink() and path.is_dir():
                raise ValueError('Build-directory symlinks are unsupported; use a self-contained reference library: ' + str(path))
            if path.is_file():
                paths.append(path)
    for path in [root / 'taxonomy/nodes.dmp', root / 'taxonomy/names.dmp', *paths[:4]]:
        if not path.is_file() or not path.stat().st_size:
            raise ValueError('Missing or empty database input: ' + str(path))
    if not any((root / 'library').rglob('*.fna')) or any((root / 'library').rglob('*.faa')):
        raise ValueError('Use a nucleotide Kraken2 build library containing .fna references, not a protein database')
    if (root / LEDGER).exists():
        paths.append(root / LEDGER)
    return [fingerprint(p) for p in sorted(set(paths))]


def inspect_report(path, require_euk=False):
    taxa, k, length, mask = set(), None, None, None
    with path.open() as handle:
        for line in handle:
            if line.startswith('# Database options:'):
                match = re.search(r'nucleotide db,\s*k\s*=\s*(\d+),\s*l\s*=\s*(\d+)', line)
                if not match:
                    raise ValueError('Only nucleotide Kraken2 databases are supported')
                k, length = map(int, match.groups())
            elif line.startswith('# Spaced mask ='):
                mask = line.split('=', 1)[1].strip()
            elif line.strip() and not line.startswith('#'):
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != 6:
                    raise ValueError('Expected a standard six-column Kraken2 inspection report')
                if int(fields[1]) > 0:
                    taxa.add(int(fields[4]))
    if not taxa.intersection({2, 2157}):
        raise ValueError('Database must contain bacterial/archaeal reference minimizers, not just eukaryotic sequences')
    if require_euk and 2759 not in taxa:
        raise ValueError('Rebuilt database contains no Eukaryota reference minimizers')
    if k is None or mask is None or len(mask) != length * 2:
        raise ValueError('Kraken2 inspection did not report reproducible DNA k/minimizer settings; update Kraken2 before extending this database')
    if set(mask) <= {'0'}:
        spaces = 0
    else:
        pairs = [mask[i:i+2] for i in range(0, len(mask), 2)]
        if any(p not in ('00', '11') for p in pairs):
            raise ValueError('Unsupported custom Kraken2 spaced mask')
        spaces = pairs.count('00')
        expected = ''.join('11' if c == '1' else '00' for c in '1' * (length - 2 * spaces) + '01' * spaces)
        if expected != mask:
            raise ValueError('Unsupported custom Kraken2 spaced mask')
    return dict(kmer_len=k, minimizer_len=length, minimizer_spaces=spaces)


def verify_reference_map(original, rebuilt):
    def rows(path):
        with path.open() as handle:
            for line in handle:
                fields = line.rstrip('\r\n').split('\t')
                if len(fields) != 2 or not fields[0] or not fields[1].isdigit():
                    raise ValueError('Invalid sequence/taxid map: ' + str(path))
                if int(fields[1]) > 0:
                    yield fields[0], int(fields[1])
    missing = set(rows(original))
    if not missing:
        raise ValueError('Source sequence/taxid map is empty')
    count = len(missing)
    for pair in rows(rebuilt):
        missing.discard(pair)
    if missing:
        raise ValueError(str(len(missing)) + ' original sequence/taxid mappings were lost; the retained reference library is incomplete or changed')
    return count


def prefix(config, tool):
    value = config.get('tools', {}).get(tool, [tool])
    if not isinstance(value, list) or not value or not all(isinstance(x, str) and x for x in value):
        raise ValueError('tools.' + tool + ' must be a command array')
    return value


def command(argv, log, stdout=None):
    print(shlex.join(map(str, argv)), flush=True)
    with log.open('a') as handle:
        handle.write('\n$ ' + shlex.join(map(str, argv)) + '\n'); handle.flush()
        if stdout is None:
            subprocess.run(list(map(str, argv)), check=True, stdin=subprocess.DEVNULL, stdout=handle, stderr=handle)
        else:
            # inspect's report writer reopens /dev/fd/1 and can truncate a regular
            # stdout file, erasing its option header. A pipe preserves both parts.
            with subprocess.Popen(list(map(str, argv)), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=handle, text=True) as process:
                for line in process.stdout:
                    stdout.write(line)
                code = process.wait()
                if code:
                    raise subprocess.CalledProcessError(code, argv)


def copy_material(source, target):
    def copy_file(src, dest):
        # Reflink when supported; otherwise a real copy. Never hard-link writable
        # build inputs into the database used by current classification jobs.
        subprocess.run(['cp', '--reflink=auto', '--preserve=mode,timestamps', '--', str(src), str(dest)], check=True)
        os.chmod(dest, Path(dest).stat().st_mode | 0o200)
        return str(dest)
    shutil.copytree(source, target, copy_function=copy_file)
    for directory in [target, *(p for p in target.rglob('*') if p.is_dir())]:
        os.chmod(directory, directory.stat().st_mode | 0o700)


def update(args):
    base, output = args.db.expanduser().resolve(), args.output.expanduser().resolve()
    if output == base or output.is_relative_to(base) or base.is_relative_to(output):
        raise ValueError('Use a new output directory separate from the source database')
    if output.exists():
        raise ValueError('Output already exists; choose a new database version: ' + str(output))
    if args.threads < 1 or args.min_contig_length < 1 or not 0 <= args.min_domain_support <= 1:
        raise ValueError('Invalid threads, length or domain-support setting')
    if args.from_run and (output == args.from_run.expanduser().resolve() or output.is_relative_to(args.from_run.expanduser().resolve())):
        raise ValueError('Keep the database output outside the source analysis run')
    if args.from_run:
        source_root = run_source(args.from_run.expanduser().resolve())[0]
        if output == source_root or output.is_relative_to(source_root):
            raise ValueError('Keep the database output outside the original source analysis run')
    config = json.loads(args.config.expanduser().read_text())
    before = material_identity(base)
    staging = output.with_name(output.name + '.building')
    staging.parent.mkdir(parents=True, exist_ok=True)
    staging.mkdir()  # Exclusive: a failed/concurrent build is never overwritten.
    metadata = staging / '_metahopper'; metadata.mkdir()
    manifest = dict(schema=SCHEMA, status='running', source_database=str(base), output=str(output),
                    source_identity=before, taxid=2759, minimum_length=args.min_contig_length,
                    minimum_domain_support=args.min_domain_support, commands=[])
    atomic_json(metadata / 'update.json', manifest)
    log = staging / 'build.log'
    try:
        with ExitStack() as stack:
            source = None
            if args.from_run:
                root = args.from_run.expanduser().resolve()
                stack.enter_context(read_lock(root))
                source, assembly, classification = run_source(root)
                if source != root:
                    stack.enter_context(read_lock(source))
                inputs = [assembly]
                eligible = eligible_contigs(classification, args.min_domain_support)
                manifest.update(source_run=str(root), evidence='Tiara eukarya and DIAMOND Eukaryota agreement',
                                classification=fingerprint(classification), qualifying_calls=len(eligible))
            else:
                inputs = [p.expanduser().resolve() for p in args.euk_contigs]
                eligible = None
                manifest['evidence'] = 'User-supplied reviewed eukaryotic FASTA'
            input_ids = [fingerprint(p) for p in inputs]
            known, rows = set(), []
            if (base / LEDGER).exists():
                with (base / LEDGER).open() as handle:
                    for row in csv.DictReader(handle, delimiter='\t'):
                        known.add(row['sequence_sha256']); rows.append(row)
            new_fasta = metadata / 'euk_added.fasta'
            counts = dict(scanned=0, eligible=0, too_short=0, duplicate=0, added=0, added_bp=0)
            observed = set()
            with new_fasta.open('w') as handle:
                for path in inputs:
                    for cid, seq in fasta(path):
                        counts['scanned'] += 1
                        if eligible is not None and cid not in eligible:
                            continue
                        if eligible is not None:
                            observed.add(cid)
                            if len(seq) != eligible[cid]:
                                raise ValueError('Classification/FASTA length mismatch: ' + cid)
                        if not seq or not re.fullmatch('[ACGTRYSWKMBDHVN]+', seq):
                            raise ValueError('Empty or invalid DNA sequence: ' + cid)
                        counts['eligible'] += 1
                        if len(seq) < args.min_contig_length:
                            counts['too_short'] += 1; continue
                        digest = canonical_hash(seq)
                        if digest in known:
                            counts['duplicate'] += 1; continue
                        known.add(digest)
                        handle.write('>mh_euk_' + digest + '|kraken:taxid|2759\n' + seq + '\n')
                        rows.append(dict(sequence_sha256=digest, length_bp=len(seq), source=str(path), source_contig=cid, taxid=2759))
                        counts['added'] += 1; counts['added_bp'] += len(seq)
            if eligible is not None and observed != set(eligible):
                raise ValueError('Classification references absent assembly contigs')
            if input_ids != [fingerprint(p) for p in inputs] or (source and manifest['classification'] != fingerprint(classification)):
                raise ValueError('Source FASTA/classification changed during collection')
            manifest.update(counts=counts, inputs=input_ids)
            if not counts['added']:
                raise ValueError('No new qualifying eukaryotic sequences. Inspect the counts; Tiara-only/ambiguous calls are excluded. Reviewed FASTA can be supplied with --euk-contigs.')
            print(json.dumps(counts), flush=True)
            with (metadata / 'euk_sequences.tsv').open('w', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=['sequence_sha256','length_bp','source','source_contig','taxid'], delimiter='\t', lineterminator='\n')
                writer.writeheader(); writer.writerows(rows)
            inspector = prefix(config, 'kraken2-inspect')
            with (metadata / 'source_inspect.tsv').open('w') as handle:
                command(inspector + ['--db', str(base), '--threads', str(args.threads)], log, handle)
            parameters = inspect_report(metadata / 'source_inspect.tsv')
            manifest['build_parameters'] = parameters
            for name in ('library', 'taxonomy'):
                copy_material(base / name, staging / name)
            builder = prefix(config, 'kraken2-build')
            commands = [
                builder + ['--add-to-library', str(new_fasta), '--db', str(staging), '--threads', str(args.threads)],
                builder + ['--build', '--db', str(staging), '--threads', str(args.threads),
                           '--kmer-len', str(parameters['kmer_len']), '--minimizer-len', str(parameters['minimizer_len']),
                           '--minimizer-spaces', str(parameters['minimizer_spaces'])],
            ]
            manifest['commands'] = commands
            for cmd in commands:
                command(cmd, log)
            for name in ('hash.k2d', 'taxo.k2d', 'opts.k2d'):
                if not (staging / name).is_file() or not (staging / name).stat().st_size:
                    raise ValueError('Kraken2 did not produce a complete database: ' + name)
            manifest['preserved_reference_mappings'] = verify_reference_map(base / 'seqid2taxid.map', staging / 'seqid2taxid.map')
            with (metadata / 'inspect.tsv').open('w') as handle:
                command(inspector + ['--db', str(staging), '--threads', str(args.threads)], log, handle)
            if inspect_report(metadata / 'inspect.tsv', require_euk=True) != parameters:
                raise ValueError('Rebuilt database settings differ from the source')
            if material_identity(base) != before:
                raise ValueError('Source database changed during the build')
            manifest['status'] = 'completed'
            atomic_json(metadata / 'update.json', manifest)
            if output.exists():
                raise ValueError('Output appeared during the build; refusing to replace it')
            staging.rename(output)
    except BaseException as error:
        manifest.update(status='failed', error=str(error))
        atomic_json(metadata / 'update.json', manifest)
        print('Build was not published; this helper did not modify the source database. Inspect: ' + str(staging), file=sys.stderr)
        raise
    print('Updated Kraken2 database: ' + str(output))
    print('Use this path with --kraken2-db for FUTURE runs. Existing runs and the source database were not modified.')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--from-run', type=Path, help='Completed V1/V2 run: collect contigs with agreeing Tiara/DIAMOND eukaryotic calls')
    source.add_argument('--euk-contigs', nargs='+', type=Path, help='Reviewed eukaryotic FASTA files (plain or gzip)')
    parser.add_argument('--db', required=True, type=Path, help='Built DNA database retaining library/, taxonomy/ and seqid2taxid.map')
    parser.add_argument('-o', '--output', required=True, type=Path, help='New database-version directory; source is preserved')
    parser.add_argument('-c', '--config', type=Path, default=Path.home() / '.config/metahopper/config.json')
    parser.add_argument('-t', '--threads', type=int, default=24)
    parser.add_argument('--min-contig-length', type=int, default=1000)
    parser.add_argument('--min-domain-support', type=float, default=.8, help='Minimum DIAMOND domain-vote support for --from-run (default: 0.8)')
    args = parser.parse_args(argv)
    try:
        update(args)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        parser.exit(1, 'ERROR: ' + str(error) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
