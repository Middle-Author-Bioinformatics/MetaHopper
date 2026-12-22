#!/usr/bin/env python3
"""Recover bin FASTAs or an explicitly selected graph path from a report TSV."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def opn(path):
    return gzip.open(path, 'rt') if str(path).lower().endswith('.gz') else Path(path).open()


def fingerprint(sequence):
    return hashlib.sha256(sequence.encode('ascii')).hexdigest()


def read_table(path, kind, header):
    lines = Path(path).read_text(encoding='utf-8-sig').splitlines()
    if len(lines) < 3 or lines[0] != f'# {kind}\t1' or not lines[1].startswith('# metadata\t') or lines[2] != header:
        raise ValueError('Unrecognized TSV. Export it from the updated report.')
    metadata = json.loads(lines[1][len('# metadata\t'):])
    if not isinstance(metadata, dict):
        raise ValueError('Invalid TSV metadata')
    return metadata, [line.split('\t') for line in lines[3:] if line]


def fasta_subset(path,wanted,aliases=None):
    found, seen, name, parts = {}, set(), None, []

    def finish():
        if name not in wanted:
            return
        sequence = ''.join(parts)
        if not sequence or not re.fullmatch('[ACGTRYSWKMBDHVN]+', sequence):
            raise ValueError('Invalid DNA sequence: ' + name)
        expected = wanted[name]
        if expected.get('length') is not None and len(sequence) != expected['length']:
            raise ValueError('FASTA length differs from the report: ' + name)
        if expected.get('sha256') and fingerprint(sequence) != expected['sha256']:
            raise ValueError('FASTA sequence differs from the report: ' + name)
        found[name] = sequence

    with opn(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                finish()
                name = line[1:].split()[0] if line[1:].strip() else ''
                if aliases:name=aliases.get(name,name)
                if not name or name in seen:
                    raise ValueError('Empty or duplicate FASTA identifier: ' + name)
                seen.add(name)
                parts = []
            elif name is None:
                raise ValueError('Sequence before the first FASTA header')
            elif name in wanted:
                parts.append(line.upper())
        finish()
    missing = wanted.keys() - found.keys()
    if missing:
        raise ValueError(f'{len(missing)} requested sequences missing, including {sorted(missing)[0]}. No partial export saved.')
    return found


def fasta_text(records):
    return ''.join('>' + name + '\n' + '\n'.join(seq[i:i + 80] for i in range(0, len(seq), 80)) + '\n' for name, seq in records)


def curated_bins(tsv, assembly):
    metadata, rows = read_table(tsv, 'metahopper-v2-curation', 'contig\tbin')
    if metadata.get('schema') != 'metahopper-v2-selection-1':
        raise ValueError('Invalid bin-selection schema')
    assignments = {}
    for row in rows:
        if len(row) != 2 or not all(row) or not row[1].strip() or len(row[1]) > 200 or row[0] in assignments:
            raise ValueError('Invalid or duplicate bin assignment')
        assignments[row[0]] = row[1]
    if not assignments:
        raise ValueError('No selected bins')
    identities = metadata.get('sequences', {})
    if identities and not isinstance(identities, dict):
        raise ValueError('Invalid sequence identities')
    verified = all(isinstance(identities.get(cid), dict) and re.fullmatch('[a-f0-9]{64}', identities[cid].get('sha256', '')) for cid in assignments)
    if not verified:
        if sha(assembly) != metadata.get('catalogue_sha256'):
            raise ValueError('Older TSV has no sequence fingerprints. Use the exact catalogue FASTA from the run, or refresh the report and export a new TSV.')
        identities = {}
    wanted = {cid: identities.get(cid, {}) for cid in assignments}
    sequences = fasta_subset(assembly, wanted)
    manifest = dict(metadata, assignments=assignments, bins=[])
    groups = {}
    for cid, label in assignments.items():
        groups.setdefault(label, []).append(cid)
    for i, (label, members) in enumerate(sorted(groups.items()), 1):
        safe = re.sub('[^A-Za-z0-9._-]+', '_', label).lstrip('.')[:80] or 'bin'
        manifest['bins'].append(dict(label=label, members=sorted(members), file=f'bins/{i:04d}_{safe}.fasta'))
    return manifest, sequences


def bin_directory(tsv, assembly, directory):
    manifest, sequences = curated_bins(tsv, assembly)
    for row in manifest['bins']:
        row['file'] = Path(row['file']).name
        (directory / row['file']).write_text(fasta_text((cid, sequences[cid]) for cid in row['members']))
    (directory / 'selection.json').write_text(json.dumps(manifest, indent=2) + '\n')
    shutil.copyfile(tsv, directory / 'assignments.tsv')
    return f'{len(manifest["bins"])} bin FASTAs'


def bin_archive(tsv, assembly, temporary):
    """Legacy archive export; the bin-export CLI writes a FASTA directory."""
    manifest, sequences = curated_bins(tsv, assembly)
    with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        for row in manifest['bins']:
            archive.writestr(row['file'], fasta_text((cid, sequences[cid]) for cid in row['members']))
        archive.writestr('selection.json', json.dumps(manifest, indent=2) + '\n')
        archive.writestr('assignments.tsv', Path(tsv).read_text())
    return f'{len(manifest["bins"])} bin FASTAs'


def graph_path(tsv, gfa, assembly, temporary):
    metadata, rows = read_table(tsv, 'metahopper-graph-path', 'step\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256')
    if metadata.get('schema') != 'metahopper-graph-path-1' or not rows:
        raise ValueError('Invalid or empty graph path')
    if metadata.get('source_sha256') and sha(gfa) != metadata['source_sha256']:
        raise ValueError('Source graph differs from the exported report; refresh the report and export the path again')
    steps, wanted = [], {}
    for i, row in enumerate(rows, 1):
        if len(row) != 6 or row[0] != str(i) or not row[1] or row[2] not in ('+', '-'):
            raise ValueError('Invalid ordered graph step')
        length = int(row[4]) if row[4] else None
        if length is not None and length < 1 or row[5] and not re.fullmatch('[a-f0-9]{64}', row[5]):
            raise ValueError('Invalid graph sequence identity')
        identity = dict(length=length, sha256=row[5])
        if row[1] in wanted and wanted[row[1]] != identity:
            raise ValueError('Conflicting identities for repeated graph segment')
        wanted[row[1]] = identity
        steps.append(dict(id=row[1], orientation=row[2], overlap=row[3]))
    flip = {'+': '-', '-': '+'}
    required = {(a['id'], a['orientation'], b['id'], b['orientation'], b['overlap']) for a, b in zip(steps, steps[1:])}
    links, sequences, seen = set(), {}, set()
    with opn(gfa) as handle:
        for line in handle:
            fields = line.rstrip('\r\n').split('\t')
            if fields[0] == 'S' and len(fields) >= 3 and fields[1] in wanted:
                cid = fields[1]
                if cid in seen:
                    raise ValueError('Duplicate graph segment: ' + cid)
                seen.add(cid)
                sequence = fields[2].upper()
                tags = dict((tag[:2], tag[5:]) for tag in fields[3:] if len(tag) >= 5 and tag[2] == ':')
                length = len(sequence) if sequence != '*' else int(tags['LN']) if 'LN' in tags else None
                if wanted[cid]['length'] is not None and length is not None and length != wanted[cid]['length']:
                    raise ValueError('GFA segment length differs from the TSV: ' + cid)
                if sequence != '*':
                    sequences[cid] = sequence
            elif fields[0] == 'L' and len(fields) >= 6 and fields[2] in flip and fields[4] in flip:
                edge = tuple(fields[1:6])
                opposite = (fields[3], flip[fields[4]], fields[1], flip[fields[2]], fields[5])
                links.update({edge, opposite} & required)
    if set(wanted) != seen:
        raise ValueError('Requested segments are missing from the GFA')
    if required - links:
        raise ValueError('GFA does not contain the requested oriented path links/overlaps')
    missing = {cid: identity for cid, identity in wanted.items() if cid not in sequences}
    if missing and assembly:
        aliases={};alias_file=Path(gfa).parent/'contig_graph_aliases.tsv'
        if alias_file.is_file():
            with alias_file.open() as handle:
                for row in csv.DictReader(handle,delimiter='\t'):aliases[row['contig']]=row['gfa_record']
        sequences.update(fasta_subset(assembly,missing,aliases))
    if set(wanted) - sequences.keys():
        raise ValueError('GFA has sequence-free segments and the saved run has no matching segment FASTA.')
    for cid, sequence in sequences.items():
        identity = wanted[cid]
        if not re.fullmatch('[ACGTRYSWKMBDHVN]+', sequence) or identity['length'] is not None and len(sequence) != identity['length']:
            raise ValueError('Invalid graph DNA sequence: ' + cid)
        if identity['sha256'] and fingerprint(sequence) != identity['sha256']:
            raise ValueError('GFA/FASTA sequence differs from the exported graph: ' + cid)
    complement = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
    result, previous = '', ''
    for i, step in enumerate(steps):
        sequence = sequences[step['id']]
        if step['orientation'] == '-':
            sequence = sequence.translate(complement)[::-1]
        if i:
            if not re.fullmatch(r'\d+[M=]', step['overlap']):
                raise ValueError('Unknown or complex overlap cannot be joined safely: ' + step['overlap'])
            overlap = int(step['overlap'][:-1])
            if overlap > min(len(previous), len(sequence)) or overlap and previous[-overlap:] != sequence[:overlap]:
                raise ValueError('Sequences disagree at the overlap before ' + step['id'])
            result += sequence[overlap:]
        else:
            result = sequence
        previous = sequence
    temporary.write_text(fasta_text([('selected_graph_path', result)]))
    return f'one overlap-checked path ({len(steps)} segments, {len(result)} bp)'


def saved_sources(root, metadata, *, graph=False):
    """Resolve uploaded TSVs against the exact saved sample, without client-side FASTA/GFA uploads."""
    from bin.metahopper_graph import saved_graph_sources
    root = Path(root).expanduser().resolve()
    if not root.is_dir(): raise ValueError('Saved sample directory does not exist: ' + str(root))
    candidates = [root / name for name in ('assembly.fasta','assembly.fasta.gz','raw_assembly.fasta','intermediate_files/assembly/preliminary_contigs.fasta','intermediate_files/megahit/final.contigs.fa','initial/final/assembly/consolidated_contigs.fasta',
        'final/assembly/consolidated_contigs.fasta', 'assembly/preliminary_contigs.fasta', 'megahit/final.contigs.fa')]
    expected = metadata.get('catalogue_sha256')
    assembly = next((p for p in candidates if p.is_file() and (not expected or sha(p) == expected)), None)
    if assembly is None:
        raise ValueError('The saved sample has no assembly matching this TSV; use the sample that produced the report')
    if not graph: return assembly, None
    sources = saved_graph_sources(root)
    name = metadata.get('source_graph', '')
    gfa = sources.get(name)
    if gfa is None:
        matches = [p for p in sources.values() if p.name == Path(name).name]
        if metadata.get('source_sha256'):
            matches = [p for p in matches if sha(p) == metadata['source_sha256']]
        matches = list(dict.fromkeys(matches))
        if len(matches) != 1:
            raise ValueError('Cannot identify the saved source graph uniquely; supply --gfa with its server path')
        gfa = matches[0]
    # Full MEGAHIT GFAs contain DNA. For sequence-free GFAs, prefer their original
    # segment FASTA over a later renamed/partitioned catalogue.
    segment_assembly = next((p for p in (gfa.parent / 'assembly.fasta', gfa.parent / 'final.contigs.fa',
                            gfa.parent / 'preliminary_contigs.fasta') if p.is_file()), assembly)
    if gfa.parent==root and gfa.name in ('assembly.gfa','raw_assembly.gfa') and (root/'raw_assembly.fasta').is_file():
        segment_assembly=root/'raw_assembly.fasta'
    return segment_assembly,gfa


def cli(argv=None):
    parser = argparse.ArgumentParser(description='Export sequences from a saved MetaHopper run. Choose exactly one of --bins or --path.',allow_abbrev=False)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--bins', type=Path, help='Saved-bin assignment TSV from the report; produces a directory of bin FASTAs')
    source.add_argument('--path', type=Path, help='Ordered graph-path TSV from the graph dialog; produces a path FASTA')
    parser.add_argument('-i','--input',type=Path,required=True,help='MetaHopper output directory; locate its matching saved assembly and graph automatically')
    parser.add_argument('--gfa', type=Path, help='Optional matching GFA1 override (.gz accepted); otherwise use the saved graph')
    parser.add_argument('-o', '--output', type=Path, required=True, help='New FASTA directory (bins) or FASTA file (graph path); existing outputs are preserved')
    args = parser.parse_args(argv)
    output = args.output.expanduser().absolute()
    if output.exists() or output.is_symlink():
        parser.error('Output already exists; choose a new output path')
    temporary = None
    try:
        if args.input:
            kind, header = ('metahopper-v2-curation', 'contig\tbin') if args.bins else (
                'metahopper-graph-path', 'step\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256')
            metadata, _ = read_table(args.bins or args.path, kind, header)
            saved_assembly, saved_gfa = saved_sources(args.input, metadata, graph=bool(args.path and not args.gfa))
            assembly=saved_assembly
            if not args.gfa and args.path: args.gfa = saved_gfa
        if args.bins:
            temporary = Path(tempfile.mkdtemp(prefix='.' + output.name + '.', dir=output.parent))
            result = bin_directory(args.bins, assembly, temporary)
            temporary.rename(output)
            temporary = None
        else:
            with tempfile.NamedTemporaryFile(prefix='.' + output.name + '.', dir=output.parent, delete=False) as handle:
                temporary = Path(handle.name)
            result = graph_path(args.path, args.gfa, assembly, temporary)
            os.link(temporary, output)
        print(f'Exported {result}: {output}')
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(1, f'Export failed: {error}\n')
    finally:
        if temporary is not None:
            if temporary.is_dir(): shutil.rmtree(temporary)
            else: temporary.unlink(missing_ok=True)


if __name__ == '__main__':
    cli()
