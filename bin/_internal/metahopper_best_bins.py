"""Collect original or expanded bins using verified saved quality measurements."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile

from bin._internal.metahopper_layout import bins_directory, run_path
from bin._internal.metahopper_state import digest

METRICS = ('total_length_bp', 'num_contigs', 'N50', 'L50',
           'completeness_percent', 'contamination_percent')
SCHEMA = 'metahopper-best-bins-1'
MAX_RELATIVE_COMPLETENESS_LOSS_PERCENT = 5.0
CONTAMINATION_WEIGHT = 2.0
SIMILAR_LOSS_RATIO = 0.8


def sha(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1048576), b''):
            result.update(block)
    return result.hexdigest()


def number(value):
    if value is None or str(value).strip().lower() in ('', 'na', 'n/a', 'none', 'null'):
        return None
    result = float(value)
    if not math.isfinite(result) or result < 0:
        raise ValueError('Invalid quality measurement: ' + str(value))
    return result


def equal(a, b):
    return a == b if a is None or b is None else math.isclose(a, b, rel_tol=0, abs_tol=1e-8)


def completeness_loss(before, after):
    """Relative loss, not percentage-point loss; genuine zero remains valid."""
    old, new = (number(row.get('completeness_percent')) for row in (before, after))
    if old is None or new is None:
        return None
    return 0.0 if new >= old else 100 * (old - new) / old


def contiguity_score(before, after):
    """Positive means an improvement relative to the original's zero baseline."""
    old, new = (number(row.get('num_contigs')) for row in (before, after))
    bx, ax = (number(row.get('contamination_percent')) for row in (before, after))
    if None in (old, new, bx, ax) or old <= 0 or new <= 0:
        return None
    return 100 * (old - new) / old + CONTAMINATION_WEIGHT * (bx - ax)


def sequence_loss(before, after):
    old, new = (number(row.get('total_length_bp')) for row in (before, after))
    if old is None or new is None or old <= 0 or new <= 0:
        return None
    return max(0.0, 100 * (old - new) / old)


def contig_reduction(before, after):
    old, new = (number(row.get('num_contigs')) for row in (before, after))
    if old is None or new is None or old <= 0 or new <= 0:
        return None
    return 100 * (old - new) / old


def choose_contiguity_only(before, after):
    """Rank contiguity; screen proportional sequence/marker loss, ignoring purity."""
    closs, sloss, score = completeness_loss(before, after), sequence_loss(before, after), contig_reduction(before, after)
    if None in (closs, sloss, score):
        return 'original', 'Missing completeness, assembly length or valid contig counts; retained original'
    if closs > 0 and not equal(closs, 0):
        if equal(sloss, 0):
            return 'original', 'Completeness fell without assembly shrinkage; failed sequence-loss quality control'
        limit = SIMILAR_LOSS_RATIO * sloss
        if closs > limit or equal(closs, limit):
            return 'original', 'Relative completeness loss {:.3g}% is at least {:.3g}% of relative sequence loss {:.3g}%'.format(closs, 100 * SIMILAR_LOSS_RATIO, sloss)
    if not equal(score, 0):
        return ('expanded' if score > 0 else 'original'), 'Contig reduction {:+.6g}%; completeness loss {:.3g}%, sequence loss {:.3g}% (both relative); contamination ignored'.format(score, closs, sloss)
    old_n50, new_n50 = (number(row.get('N50')) for row in (before, after))
    if None not in (old_n50, new_n50) and new_n50 > old_n50 and not equal(new_n50, old_n50):
        return 'expanded', 'Equal contig counts; higher N50 after sequence-loss quality control; contamination ignored'
    return 'original', 'No contiguity improvement; retained original (contamination ignored)'


def choose(before, after, rule='contiguity'):
    """Missing quality never becomes zero; exact ties retain the original."""
    if rule == 'contiguity-only':
        return choose_contiguity_only(before, after)
    bc, bx = (number(before.get(k)) for k in METRICS[-2:])
    ac, ax = (number(after.get(k)) for k in METRICS[-2:])
    if None in (bc, bx, ac, ax):
        return 'original', 'Incomplete completeness/contamination measurements; retained original'
    if rule == 'contiguity':
        loss = completeness_loss(before, after)
        if loss > MAX_RELATIVE_COMPLETENESS_LOSS_PERCENT and not equal(loss, MAX_RELATIVE_COMPLETENESS_LOSS_PERCENT):
            return 'original', 'Relative completeness loss {:.3g}% exceeds the {:.3g}% limit'.format(loss, MAX_RELATIVE_COMPLETENESS_LOSS_PERCENT)
        if ax > bx and not equal(ax, bx):
            return 'original', 'Expanded contamination increased; failed quality control'
        score = contiguity_score(before, after)
        if score is None:
            return 'original', 'Missing or invalid contig count; retained original'
        if not equal(score, 0):
            return ('expanded' if score > 0 else 'original'), 'Contiguity score {:+.6g}; relative completeness loss {:.3g}%'.format(score, loss)
        old_n50, new_n50 = (number(row.get('N50')) for row in (before, after))
        if None not in (old_n50, new_n50) and not equal(old_n50, new_n50):
            return ('expanded' if new_n50 > old_n50 else 'original'), 'Equal contiguity score; higher N50 wins'
        if ac > bc and not equal(ac, bc):
            return 'expanded', 'Equal contiguity score; higher completeness wins'
        return 'original', 'No improvement after contiguity scoring and quality checks'
    elif rule == 'quality-score':
        old, new = bc - 5 * bx, ac - 5 * ax
        if not equal(old, new):
            version = 'expanded' if new > old else 'original'
            return version, 'Higher quality score wins: original={:.6g}, expanded={:.6g}'.format(old, new)
        if not (equal(bc, ac) and equal(bx, ax)):
            return 'original', 'Equal weighted scores with a quality trade-off; retained original'
    elif rule == 'conservative':
        if (ac < bc and not equal(ac, bc)) or (ax > bx and not equal(ax, bx)):
            return 'original', 'Expansion lowers completeness and/or increases contamination'
        if not equal(ac, bc) or not equal(ax, bx):
            return 'expanded', 'Improved completeness/purity without a regression in either'
    else:
        raise ValueError('Unknown selection rule: ' + rule)
    bn, an, b50, a50 = (number(value) for value in
                       (before.get('num_contigs'), after.get('num_contigs'), before.get('N50'), after.get('N50')))
    if None not in (bn, an, b50, a50) and an <= bn and a50 >= b50 and (an < bn or a50 > b50):
        return 'expanded', 'Equal marker quality; improved contiguity without a contig-count/N50 regression'
    return 'original', 'No unambiguous improvement in marker quality and contiguity'


def child(root, path):
    result = (root / path).resolve()
    if not result.is_relative_to(root):
        raise ValueError('Saved path points outside the expansion: ' + str(path))
    return result


def basename(value):
    if not isinstance(value, str) or not value or value in ('.', '..') or Path(value).name != value or '\\' in value:
        raise ValueError('Invalid saved bin filename or identifier: ' + str(value))
    return value


def plan(root, rule):
    proof = {}
    def read(path):
        path = child(root, path)
        raw = path.read_bytes()
        proof[path.relative_to(root).as_posix()] = hashlib.sha256(raw).hexdigest()
        return raw
    state = json.loads(read('expansion_run.json'))
    if state.get('schema') != 'metahopper-v2-expansion-1' or state.get('status') != 'completed':
        raise ValueError('Select a completed MetaHopper expansion output')
    context = state['context']
    if state.get('signature') != digest(context):
        raise ValueError('Expansion settings/selection record changed')
    quality_proof = json.loads(read('quality/quality_manifest.json'))
    raw_quality = read('quality/quality.json')
    if quality_proof.get('status') != 'completed' or quality_proof.get('files', {}).get('quality.json') != hashlib.sha256(raw_quality).hexdigest():
        raise ValueError('Quality results are incomplete or have changed')
    quality = json.loads(raw_quality)
    table = csv.DictReader(io.StringIO(read('bin_comparison.tsv').decode()), delimiter='\t')
    required = {'bin', 'mode', *('before_' + k for k in METRICS), *('after_' + k for k in METRICS)}
    if not table.fieldnames or len(table.fieldnames) != len(set(table.fieldnames)) or not required <= set(table.fieldnames):
        raise ValueError('Invalid bin_comparison.tsv columns')
    rows = list(table)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError('Malformed bin comparison row')
    selections = context['selection']
    labels = [row['label'] for row in selections]
    if not selections or len(set(labels)) != len(labels) or len(rows) != len(selections) or {r['bin'] for r in rows} != set(labels):
        raise ValueError('Comparison must contain exactly one row per selected bin')
    lookup = {row['bin']: row for row in rows}
    filenames, identifiers, result = set(), set(), []
    for seed in selections:
        bid, filename = basename(seed['id']), basename(seed['filename'])
        if bid in identifiers or filename.casefold() in filenames or Path(filename).suffix.lower() not in ('.fa', '.fna', '.fasta'):
            raise ValueError('Duplicate bin identifier/filename or invalid FASTA suffix')
        identifiers.add(bid); filenames.add(filename.casefold())
        row = lookup[seed['label']]; mode = basename(row['mode'])
        if mode != context['mode']:
            raise ValueError('Comparison mode differs from the completed expansion')
        paths = {'original': child(root, run_path(root, 'selection/bins') / (bid + '.fasta')),
                 'expanded': child(root, bins_directory(root, 'curated') / filename)}
        measurements = {}
        for version, prefix, version_id in (('original', 'before_', bid + '__seed'),
                                            ('expanded', 'after_', bid + '__' + mode)):
            measured = quality[version_id]
            path = paths[version]
            expected = measured.get('input_sha256')
            if measured.get('status') != 'completed' or not expected or not path.is_file() or not path.stat().st_size or quality_proof.get('inputs', {}).get(version_id) != expected or sha(path) != expected:
                raise ValueError('Missing, changed or unassessed FASTA: ' + str(path))
            proof[path.relative_to(root).as_posix()] = expected
            values = {k: number(row[prefix + k]) for k in METRICS}
            if any(not equal(values[k], number(measured.get(k))) for k in METRICS):
                raise ValueError('Comparison differs from measured quality: ' + seed['label'])
            measurements[version] = values
        version, reason = choose(measurements['original'], measurements['expanded'], rule)
        selected = measurements[version]
        score = None if rule == 'contiguity-only' else contiguity_score(measurements['original'], measurements['expanded'])
        loss = completeness_loss(measurements['original'], measurements['expanded'])
        result.append(dict(bin=seed['label'], file=filename, chosen_version=version, reason=reason,
                           contiguity_score=round(score, 6) if score is not None else None,
                           completeness_loss_relative_percent=round(loss, 6) if loss is not None else None,
                           source_path=paths[version].relative_to(root).as_posix(),
                           input_sha256=proof[paths[version].relative_to(root).as_posix()],
                           **{'before_' + k: v for k, v in measurements['original'].items()},
                           **{'after_' + k: v for k, v in measurements['expanded'].items()},
                           **{'selected_' + k: v for k, v in selected.items()}))
        if rule == 'contiguity-only':
            sloss = sequence_loss(measurements['original'], measurements['expanded'])
            gain = contig_reduction(measurements['original'], measurements['expanded'])
            result[-1].update(selection_score=round(gain, 6) if gain is not None else None,
                              sequence_loss_relative_percent=round(sloss, 6) if sloss is not None else None,
                              completeness_to_sequence_loss_ratio=round(loss / sloss, 6) if loss is not None and sloss else None)
    return result, proof


def collect(source, output=None, rule='contiguity'):
    root = Path(source).expanduser().resolve()
    out = Path(output).expanduser().resolve() if output is not None else root.parent / 'best_bins'
    if root == out or root.is_relative_to(out):
        raise ValueError('Output must not replace the expansion or a parent directory')
    rows, inputs = plan(root, rule)
    policy = (dict(formula='100 * (before_contigs - after_contigs) / before_contigs + contamination_weight * (before_contamination - after_contamination)',
                   contamination_weight=CONTAMINATION_WEIGHT,
                   maximum_relative_completeness_loss_percent=MAX_RELATIVE_COMPLETENESS_LOSS_PERCENT,
                   maximum_contamination_increase_percentage_points=0,
                   score_tiebreaks=['N50', 'completeness', 'original']) if rule == 'contiguity' else {})
    if rule == 'contiguity-only':
        policy = dict(formula='100 * (before_contigs - after_contigs) / before_contigs',
                      contamination_ignored=True, reject_completeness_to_sequence_loss_ratio_at_least=SIMILAR_LOSS_RATIO,
                      no_assembly_shrinkage='Completeness must not fall', score_tiebreaks=['N50', 'original'])
    settings = dict(schema=SCHEMA, expansion=str(root), rule=rule, policy=policy, inputs=inputs, bins=rows)
    if out.exists() and any(out.iterdir()):
        try:
            old = json.loads((out / 'best_bins.json').read_text())
            if any(old.get(k) != v for k, v in settings.items()):
                raise ValueError('Selection inputs or rule changed')
            expected = old['files']
            if {p.name for p in out.iterdir()} != {*expected, 'best_bins.json'} or any(sha(out / name) != value for name, value in expected.items()):
                raise ValueError('Saved best-bin collection changed')
            return out, rows
        except (OSError, ValueError, KeyError) as exc:
            raise ValueError('Choose a new output folder; existing files were preserved: ' + str(out)) from exc
    out.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix='.' + out.name + '-', dir=out.parent))
    try:
        for row in rows:
            destination = temporary / row['file']
            shutil.copyfile(root / row['source_path'], destination)
            if sha(destination) != row['input_sha256']:
                raise ValueError('Source FASTA changed while copying: ' + row['bin'])
        shutil.copyfile(root / 'bin_comparison.tsv', temporary / 'bin_comparison.tsv')
        with (temporary / 'selection.tsv').open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader(); writer.writerows(rows)
        (temporary / 'input_labels.json').write_text(json.dumps({Path(r['file']).stem: r['bin'] for r in rows}, indent=2) + '\n')
        settings['files'] = {p.name: sha(p) for p in temporary.iterdir()}
        (temporary / 'best_bins.json').write_text(json.dumps(settings, indent=2) + '\n')
        if any(sha(child(root, path)) != expected for path, expected in inputs.items()):
            raise ValueError('Expansion inputs/results changed during selection; retry after expansion finishes')
        temporary.replace(out)
    finally:
        if temporary.exists():
            shutil.rmtree(temporary)
    return out, rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument('-i', '--input', type=Path, required=True, help='Completed expansion output containing bin_comparison.tsv')
    parser.add_argument('-o', '--output', type=Path, help='FASTA output folder (default: best_bins beside the expansion)')
    parser.add_argument('--rule', choices=('contiguity', 'contiguity-only', 'conservative', 'quality-score'), default='contiguity',
                        help='Default: contig reduction with a 5%% relative completeness-loss limit and no contamination increase; contiguity-only: ignore contamination and compare completeness/sequence loss; conservative: no quality regression; quality-score: completeness - 5 * contamination')
    args = parser.parse_args(argv)
    try:
        out, rows = collect(args.input, args.output, args.rule)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, 'ERROR: ' + str(exc) + '\n')
    for row in rows:
        print('{}: {} — {}'.format(row['bin'], row['chosen_version'], row['reason']))
    print('Selected bin FASTAs: ' + str(out))
    print('Selection details: ' + str(out / 'selection.tsv'))
    return 0


if __name__ == '__main__':
    sys.exit(main())
