"""Display saved contigs and candidate bins with the shared curation viewer."""
from __future__ import annotations

import hashlib
import json
import math

from helper_scripts import metahopper_binning as b
from helper_scripts._internal.metahopper_state import digest
from helper_scripts._internal.metahopper_v2_report import render_report, saved_assembly_graph
from helper_scripts._internal.metahopper_profiles import survey_reports
from helper_scripts._internal.metahopper_scg import report_markers


def saved_report_data(layout):
    from helper_scripts.metahopper_report import collect_bins, fasta_stats

    # Final bins use renamed/reassembled contigs; the preliminary FASTA is not a substitute.
    catalogue = layout.consolidated if layout.stage == 'final' else layout.default_contigs()
    if catalogue is None:
        raise ValueError('Curation needs the matching ' + layout.stage +
                         ' assembly FASTA (final/assembly/consolidated_contigs.fasta for final bins)')
    features = {}
    if layout.binarena:
        for row in b.read_table(layout.binarena, ['ID']):
            if row['ID'] in features:
                raise ValueError('Duplicate feature-table contig: ' + row['ID'])
            features[row['ID']] = row
    points, identities = [], {}
    for cid, sequence in b.fasta(catalogue):
        if not sequence:
            raise ValueError('Empty assembly contig: ' + cid)
        if cid in identities:
            raise ValueError('Duplicate assembly contig: ' + cid)
        sequence = sequence.upper()
        identity = (len(sequence), hashlib.sha256(sequence.encode('ascii')).hexdigest())
        identities[cid] = identity
        point = dict(id=cid, length=len(sequence), sequence_sha256=identity[1],
                     GC=100 * (sequence.count('G') + sequence.count('C')) / len(sequence))
        for key, value in features.get(cid, {}).items():
            if key in ('ID', 'id', 'length', 'sequence_sha256', 'sha256'):
                continue
            if key.startswith('taxon_') and key != 'taxon_support':
                point[key] = value
            else:
                try:
                    number = float(value)
                    if math.isfinite(number):
                        point[key] = number
                except (TypeError, ValueError):
                    pass
        points.append(point)
    unknown = features.keys() - identities.keys()
    if unknown:
        raise ValueError('Feature table does not match the assembly: ' + sorted(unknown)[0])
    if not points:
        raise ValueError('Assembly FASTA is empty')

    summaries = {(row['rank'], row['bin']): row for row in collect_bins(layout, compute_missing=False)}
    scored = {}
    quality_folder = layout.root / 'binning/quality'
    proof = quality_folder / 'quality_manifest.json'
    if proof.is_file():
        manifest = json.loads(proof.read_text())
        if manifest.get('status') == 'completed':
            if b.sha(quality_folder / 'quality.json') != manifest['files'].get('quality.json'):
                raise ValueError('Saved candidate quality results changed')
            scored = json.loads((quality_folder / 'quality.json').read_text())
    bins, sets, occupied = [], [], set()
    folders = [('taxonomy_' + rank, rank, layout.bins_dir / rank) for rank in layout.ranks()]
    for folder in sorted((layout.root / 'binning').glob('*')):
        proof = folder / 'result.json'
        if folder.is_dir() and '.previous-' not in folder.name and proof.is_file():
            if json.loads(proof.read_text()).get('status') == 'completed':
                folders.append((folder.name, '', folder / 'bins'))
    for set_id, rank, folder in folders:
        paths = sorted(folder.glob('*.fasta'))
        if paths:
            sets.append(set_id)
        for index, path in enumerate(paths, 1):
            members = []
            for cid, sequence in b.fasta(path):
                identity = (len(sequence), hashlib.sha256(sequence.upper().encode('ascii')).hexdigest())
                if identities.get(cid) != identity:
                    raise ValueError('Bin sequence does not match the ' + layout.stage + ' assembly: ' + str(path) + ': ' + cid)
                if (set_id, cid) in occupied:
                    raise ValueError('Duplicate or overlapping bin member within ' + set_id + ': ' + cid)
                occupied.add((set_id, cid)); members.append(cid)
            if not members:
                raise ValueError('Empty bin FASTA: ' + str(path))
            quality = fasta_stats(path)
            summary = summaries.get((rank, path.stem), {})
            note = 'Assembly statistics calculated from the saved bin FASTA.'
            for key in ('completeness_percent', 'contamination_percent'):
                if summary.get(key) is not None:
                    quality[key] = summary[key]
                    note = 'Saved CheckM summary; quality assessment was not rerun.'
            identifier = f'{set_id}__{index:05d}'
            if identifier in scored:
                if scored[identifier].get('input_sha256') != b.sha(path):
                    raise ValueError('Stale candidate quality score: ' + identifier)
                quality.update(scored[identifier]);note = 'CheckM and QUAST for this exact bin FASTA.'
            elif all(isinstance(quality.get(key), (int, float)) and math.isfinite(quality[key])
                     for key in ('completeness_percent', 'contamination_percent')):
                quality['status'] = 'completed'
            bins.append(dict(id=identifier, set=set_id, rank=rank, label=path.stem,
                             members=members, input_sha256=b.sha(path), quality=quality, quality_note=note))
    catalogue_sha = b.sha(catalogue)
    signature = digest(dict(schema='metahopper-saved-bins-1', stage=layout.stage,
                            catalogue_sha256=catalogue_sha,
                            bins=[{k: row[k] for k in ('id', 'input_sha256', 'members')} for row in bins]))
    return dict(schema='metahopper-v2-report-1', phase='saved', stage=layout.stage,
                catalogue_sha256=catalogue_sha, candidate_signature=signature,
                points=points, bins=bins, sets=sets, backend_status=[],
                reports=survey_reports(layout.root), scg=report_markers(layout.root, points),
                assembly_graph=saved_assembly_graph(layout.root, identities, stage=layout.stage))


def build_saved_report(layout):
    return render_report(saved_report_data(layout), layout.root.name)
