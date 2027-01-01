"""Verified before/after selection, including the supplied four-bin comparison."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin._internal import metahopper_best_bins as best
from bin._internal.metahopper_layout import bins_directory, initialize, run_path
from bin._internal.metahopper_pathway_reports import labels_from


EXAMPLE = [
    ('Beta', (133743, 9, 23112, 2, 16.55, 0), (131247, 13, 12177, 4, 16.55, 0)),
    ('sodalis', (11338583, 96, 205902, 21, 98.15, 2.47), (10117203, 83, 206091, 18, 95.06, 1.23)),
    ('sulcia', (286997, 1, 286997, 1, 55.28, 0), (285826, 4, 96663, 2, 55.28, 0)),
    ('symbio', (4730779, 56, 135787, 11, 98.23, .28), (4643364, 56, 134116, 11, 95.94, .28)),
]


class BestBinsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def fixture(self, name='expanded', rows=EXAMPLE, modern=True):
        root = self.root / name; root.mkdir()
        if modern:
            initialize(root)
        selection = [dict(id='curated_{:04d}'.format(i), label=label, filename=label.replace(' ', '_') + '.fasta')
                     for i, (label, _, _) in enumerate(rows, 1)]
        context = dict(selection=selection, mode='normal')
        (root / 'expansion_run.json').write_text(json.dumps(dict(schema='metahopper-v2-expansion-1',
            status='completed', flat_layout=modern, context=context, signature=best.digest(context))))
        quality, hashes, comparison = {}, {}, []
        for seed, (label, before, after) in zip(selection, rows):
            item = dict(bin=label, mode='normal')
            for version, prefix, values in [('seed', 'before_', before), ('normal', 'after_', after)]:
                path = (run_path(root, 'selection/bins') / (seed['id'] + '.fasta') if version == 'seed'
                        else bins_directory(root, 'curated') / seed['filename'])
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text('>{}_{}\n{}\n'.format(seed['id'], version, 'ACGT' * (10 if version == 'seed' else 12)))
                key = seed['id'] + '__' + version
                hashes[key] = best.sha(path)
                quality[key] = dict(zip(best.METRICS, values), status='completed', input_sha256=hashes[key])
                item.update({prefix + key: value for key, value in zip(best.METRICS, values)})
            comparison.append(item)
        qdir = root / 'quality'; qdir.mkdir()
        (qdir / 'quality.json').write_text(json.dumps(quality))
        (qdir / 'quality_manifest.json').write_text(json.dumps(dict(status='completed', inputs=hashes,
            files={'quality.json': best.sha(qdir / 'quality.json')})))
        with (root / 'bin_comparison.tsv').open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(comparison[0]), delimiter='\t')
            writer.writeheader(); writer.writerows(comparison)
        return root

    def test_supplied_example_preserves_all_originals_under_conservative_rule(self):
        root = self.fixture()
        before = {str(p): (best.sha(p), p.stat().st_mtime_ns) for p in root.rglob('*') if p.is_file()}
        out, rows = best.collect(root, rule='conservative')
        self.assertEqual(out, self.root / 'best_bins')
        self.assertEqual([(r['bin'], r['chosen_version']) for r in rows], [(r[0], 'original') for r in EXAMPLE])
        self.assertEqual(before, {str(p): (best.sha(p), p.stat().st_mtime_ns) for p in root.rglob('*') if p.is_file()})
        for row in rows:
            self.assertEqual(best.sha(out / row['file']), best.sha(root / row['source_path']))
        self.assertEqual(set(labels_from(out).values()), {r[0] for r in EXAMPLE})
        self.assertEqual(len(list(out.glob('*.fasta'))), 4)

    def test_weighted_rule_selects_sodalis_expansion_only(self):
        out, rows = best.collect(self.fixture(), rule='quality-score')
        self.assertEqual([r['bin'] for r in rows if r['chosen_version'] == 'expanded'], ['sodalis'])
        row = next(r for r in rows if r['bin'] == 'sodalis')
        self.assertIn('original=85.8, expanded=88.91', row['reason'])
        self.assertEqual(row['selected_completeness_percent'], 95.06)

    def test_default_contiguity_rule_selects_sodalis_and_records_the_score(self):
        out, rows = best.collect(self.fixture())
        self.assertEqual([r['bin'] for r in rows if r['chosen_version'] == 'expanded'], ['sodalis'])
        sodalis = next(r for r in rows if r['bin'] == 'sodalis')
        self.assertAlmostEqual(sodalis['contiguity_score'], 13 / 96 * 100 + 2 * (2.47 - 1.23), places=6)
        self.assertAlmostEqual(sodalis['completeness_loss_relative_percent'], 3.15, places=2)
        self.assertEqual(best.sha(out / sodalis['file']), best.sha(self.root / 'expanded' / sodalis['source_path']))
        policy = json.loads((out / 'best_bins.json').read_text())
        self.assertEqual(policy['rule'], 'contiguity')
        self.assertEqual(policy['policy']['maximum_relative_completeness_loss_percent'], 5)
        self.assertEqual(policy['policy']['contamination_weight'], 2)

    def test_contiguity_outweighs_a_modest_completeness_loss(self):
        before = dict(completeness_percent=50, contamination_percent=1, num_contigs=100, N50=1000)
        after = dict(before, completeness_percent=48, num_contigs=90)
        self.assertEqual(best.choose(before, after)[0], 'expanded')
        self.assertEqual(best.choose(before, after, 'conservative')[0], 'original')
        self.assertEqual(best.choose(before, after, 'quality-score')[0], 'original')

    def test_completeness_cutoff_is_relative_and_blocks_large_losses(self):
        for completeness in (10, 50, 98):
            before = dict(completeness_percent=completeness, contamination_percent=1, num_contigs=100, N50=1000)
            after = dict(before, completeness_percent=completeness * .95, num_contigs=1)
            with self.subTest(completeness=completeness):
                self.assertEqual(best.choose(before, after)[0], 'expanded', 'exactly 5% relative loss is allowed')
                after['completeness_percent'] = completeness * .949
                choice, reason = best.choose(before, after)
                self.assertEqual(choice, 'original')
                self.assertIn('relative', reason.lower())
        zero = dict(completeness_percent=0, contamination_percent=0, num_contigs=2, N50=100)
        self.assertEqual(best.choose(zero, dict(zero, num_contigs=1))[0], 'expanded')

    def test_contiguity_qc_rejects_contamination_increases_and_missing_counts(self):
        before = dict(completeness_percent=90, contamination_percent=1, num_contigs=100, N50=1000)
        after = dict(before, num_contigs=1, contamination_percent=1.01)
        self.assertGreater(best.contiguity_score(before, after), 0)
        choice, reason = best.choose(before, after)
        self.assertEqual(choice, 'original'); self.assertIn('contamination increased', reason)
        for value in (None, '', 0):
            with self.subTest(value=value):
                self.assertEqual(best.choose(before, dict(before, num_contigs=value))[0], 'original')

    def test_contiguity_ties_use_n50_then_completeness_not_assembly_shrinkage(self):
        before = dict(completeness_percent=90, contamination_percent=1, num_contigs=10, N50=1000, total_length_bp=10000)
        self.assertEqual(best.choose(before, dict(before, N50=1100))[0], 'expanded')
        self.assertEqual(best.choose(before, dict(before, N50=900))[0], 'original')
        self.assertEqual(best.choose(before, dict(before, completeness_percent=91))[0], 'expanded')
        self.assertEqual(best.choose(before, dict(before, total_length_bp=9000))[0], 'original')
        self.assertEqual(best.choose(before, dict(before))[0], 'original')

    def test_contiguity_only_ignores_all_contamination_changes_and_missing_values(self):
        before = dict(completeness_percent=90, contamination_percent=1, num_contigs=100, N50=1000, total_length_bp=10000)
        for bx, ax in ((1, 100), (100, 0), (None, None), (None, 100), (1, None)):
            with self.subTest(before_contamination=bx, after_contamination=ax):
                old = dict(before, contamination_percent=bx)
                new = dict(before, contamination_percent=ax, num_contigs=90)
                self.assertEqual(best.choose(old, new, 'contiguity-only')[0], 'expanded')
        self.assertEqual(best.choose(before, dict(before, contamination_percent=0), 'contiguity-only')[0], 'original')

    def test_contiguity_only_loss_similarity_cutoff_is_relative_and_inclusive(self):
        before = dict(completeness_percent=50, contamination_percent=1, num_contigs=100, N50=1000, total_length_bp=10000)
        for completion, expected in ((46.01, 'expanded'), (46, 'original'), (45.99, 'original'), (50, 'expanded')):
            with self.subTest(completeness=completion):
                after = dict(before, num_contigs=90, total_length_bp=9000, completeness_percent=completion)
                self.assertEqual(best.choose(before, after, 'contiguity-only')[0], expected)
        # Larger shrinkage can support a loss exceeding the other rule's 5% cutoff.
        after = dict(before, num_contigs=90, total_length_bp=8000, completeness_percent=43)
        self.assertEqual(best.choose(before, after, 'contiguity-only')[0], 'expanded')
        self.assertEqual(best.choose(before, after)[0], 'original')

    def test_contiguity_only_no_shrinkage_needs_no_completeness_loss(self):
        before = dict(completeness_percent=90, num_contigs=100, N50=1000, total_length_bp=10000)
        for length in (10000, 11000):
            with self.subTest(length=length):
                after = dict(before, num_contigs=90, total_length_bp=length, completeness_percent=89)
                self.assertEqual(best.choose(before, after, 'contiguity-only')[0], 'original')
                after['completeness_percent'] = 90
                self.assertEqual(best.choose(before, after, 'contiguity-only')[0], 'expanded')
        self.assertEqual(best.choose(before, dict(before, completeness_percent=95), 'contiguity-only')[0], 'original')

    def test_contiguity_only_prioritizes_counts_and_uses_n50_for_ties(self):
        before = dict(completeness_percent=90, num_contigs=10, N50=1000, total_length_bp=10000)
        for changes, expected in (({'num_contigs': 9, 'N50': 500}, 'expanded'),
                                  ({'num_contigs': 11, 'N50': 2000}, 'original'),
                                  ({'N50': 1100}, 'expanded'), ({'N50': 900}, 'original'), ({}, 'original')):
            with self.subTest(changes=changes):
                self.assertEqual(best.choose(before, dict(before, **changes), 'contiguity-only')[0], expected)

    def test_contiguity_only_missing_inputs_and_true_zero_are_distinct(self):
        before = dict(completeness_percent=90, num_contigs=10, N50=1000, total_length_bp=10000)
        after = dict(before, num_contigs=9)
        for key in ('completeness_percent', 'num_contigs', 'total_length_bp'):
            for value in (None, ''):
                with self.subTest(key=key, value=value):
                    self.assertEqual(best.choose(before, dict(after, **{key: value}), 'contiguity-only')[0], 'original')
        zero = dict(before, completeness_percent=0)
        self.assertEqual(best.choose(zero, dict(zero, num_contigs=9, total_length_bp=9000), 'contiguity-only')[0], 'expanded')

    def test_contiguity_only_collection_records_unweighted_scores_and_loss_ratio(self):
        cases = [(label, (*before[:-1], None), (*after[:-1], None)) for label, before, after in EXAMPLE]
        out, rows = best.collect(self.fixture(rows=cases), rule='contiguity-only')
        self.assertEqual([r['bin'] for r in rows if r['chosen_version'] == 'expanded'], ['sodalis'])
        sodalis = next(r for r in rows if r['bin'] == 'sodalis')
        self.assertIsNone(sodalis['contiguity_score'])
        self.assertAlmostEqual(sodalis['selection_score'], 13 / 96 * 100, places=6)
        self.assertAlmostEqual(sodalis['sequence_loss_relative_percent'], 10.77, places=2)
        self.assertLess(sodalis['completeness_to_sequence_loss_ratio'], .8)
        self.assertIsNone(sodalis['after_contamination_percent'])
        record = json.loads((out / 'best_bins.json').read_text())
        self.assertTrue(record['policy']['contamination_ignored'])
        self.assertEqual(record['policy']['reject_completeness_to_sequence_loss_ratio_at_least'], .8)
        before = {p.name: (best.sha(p), p.stat().st_mtime_ns) for p in out.iterdir()}
        best.collect(self.root / 'expanded', rule='contiguity-only')
        self.assertEqual(before, {p.name: (best.sha(p), p.stat().st_mtime_ns) for p in out.iterdir()})

    def test_contiguity_only_cli_selects_the_rule_and_records_its_policy(self):
        root = self.fixture()
        script = Path(__file__).resolve().parents[1] / 'helper_scripts/metahopper_best_bins.py'
        out = self.root / 'best_bins_only'
        result = subprocess.run([sys.executable, str(script), '-i', str(root), '-o', str(out), '--rule', 'contiguity-only'],
                                cwd=self.root, capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stderr)
        record = json.loads((out / 'best_bins.json').read_text())
        self.assertEqual(record['rule'], 'contiguity-only')
        sodalis = next(row for row in record['bins'] if row['bin'] == 'sodalis')
        self.assertEqual(sodalis['chosen_version'], 'expanded')
        self.assertIsNone(sodalis['contiguity_score'])

    def test_real_improvements_and_ties(self):
        before = dict(completeness_percent=50, contamination_percent=1, num_contigs=5, N50=1000)
        cases = [({'completeness_percent': 60}, 'expanded'), ({'contamination_percent': 0}, 'expanded'),
                 ({'num_contigs': 4}, 'expanded'), ({'N50': 2000}, 'expanded'), ({}, 'original'),
                 ({'completeness_percent': 49, 'contamination_percent': 0}, 'original'),
                 ({'completeness_percent': 60, 'contamination_percent': 2}, 'original'),
                 ({'num_contigs': 4, 'N50': 999}, 'original'),
                 ({'num_contigs': 6, 'N50': 2000}, 'original')]
        for changes, expected in cases:
            with self.subTest(changes=changes):
                self.assertEqual(best.choose(before, dict(before, **changes), 'conservative')[0], expected)
        # Measured zero is valid; missing quality is not equivalent to zero.
        for value in (None, '', 'NA'):
            self.assertEqual(best.choose(dict(before, completeness_percent=value), before)[0], 'original')
        zero = dict(before, completeness_percent=0, contamination_percent=0)
        self.assertEqual(best.choose(zero, dict(zero, N50=2000))[0], 'expanded')

    def test_old_layout_moved_run_and_explicit_output(self):
        root = self.fixture(modern=False)
        moved = self.root / 'moved'; root.rename(moved)
        out, rows = best.collect(moved, moved / 'best_bins')
        self.assertTrue(all((out / r['file']).is_file() for r in rows))
        self.assertTrue(all(r['source_path'].startswith('selection/bins/') for r in rows if r['chosen_version'] == 'original'))
        self.assertEqual(next(r['source_path'] for r in rows if r['bin'] == 'sodalis'), 'final/bins/curated/sodalis.fasta')

    def test_reuse_is_verified_and_does_not_rewrite_files(self):
        root = self.fixture()
        out, _ = best.collect(root)
        before = {p.name: (best.sha(p), p.stat().st_mtime_ns) for p in out.iterdir()}
        best.collect(root)
        self.assertEqual(before, {p.name: (best.sha(p), p.stat().st_mtime_ns) for p in out.iterdir()})
        with self.assertRaisesRegex(ValueError, 'new output'):
            best.collect(root, rule='quality-score')
        self.assertEqual(before, {p.name: (best.sha(p), p.stat().st_mtime_ns) for p in out.iterdir()})
        (out / 'Beta.fasta').write_text('changed')
        with self.assertRaisesRegex(ValueError, 'new output'):
            best.collect(root)

    def test_changed_sources_comparison_and_quality_proof_are_rejected(self):
        for change in ('fasta', 'comparison', 'quality', 'manifest', 'state'):
            with self.subTest(change=change):
                root = self.fixture(name=change)
                if change == 'fasta':
                    (run_path(root, 'selection/bins') / 'curated_0001.fasta').write_text('changed')
                elif change == 'comparison':
                    path = root / 'bin_comparison.tsv'; path.write_text(path.read_text().replace('16.55', '17.55', 1))
                elif change == 'quality':
                    path = root / 'quality/quality.json'; path.write_text(path.read_text() + ' ')
                else:
                    path = root / ('quality/quality_manifest.json' if change == 'manifest' else 'expansion_run.json')
                    data = json.loads(path.read_text()); data['status'] = 'failed'; path.write_text(json.dumps(data))
                with self.assertRaises(ValueError):
                    best.collect(root)
                self.assertFalse((self.root / 'best_bins').exists())

    def test_duplicate_comparison_labels_are_rejected(self):
        root = self.fixture()
        path = root / 'bin_comparison.tsv'; text = path.read_text().splitlines()
        path.write_text('\n'.join(text[:-1] + [text[1]]) + '\n')
        with self.assertRaisesRegex(ValueError, 'exactly one row'):
            best.collect(root)

    def test_path_escape_and_missing_fasta_are_rejected(self):
        for escape in (False, True):
            root = self.fixture(name='escape' if escape else 'missing')
            path = run_path(root, 'selection/bins') / 'curated_0001.fasta'
            path.unlink()
            if escape:
                external = self.root / 'external.fasta'; external.write_text('>outside\nACGT\n')
                path.symlink_to(external)
            with self.assertRaises((ValueError, OSError)):
                best.collect(root)

    def test_copy_failure_and_input_change_leave_no_partial_collection(self):
        root = self.fixture()
        original = shutil.copyfile
        def changed(source, target):
            value = original(source, target)
            if Path(source).suffix == '.fasta':
                Path(source).write_text('changed while copying')
            return value
        with patch.object(best.shutil, 'copyfile', side_effect=changed), self.assertRaisesRegex(ValueError, 'changed during selection'):
            best.collect(root)
        self.assertFalse((self.root / 'best_bins').exists())
        self.assertFalse(list(self.root.glob('.best_bins-*')))

    def test_existing_unrelated_output_is_preserved(self):
        root = self.fixture(); out = self.root / 'best_bins'; out.mkdir()
        (out / 'keep').write_text('keep')
        with self.assertRaisesRegex(ValueError, 'new output'):
            best.collect(root)
        self.assertEqual((out / 'keep').read_text(), 'keep')

    def test_cli_from_an_unrelated_directory_without_external_tools(self):
        root = self.fixture()
        script = Path(__file__).resolve().parents[1] / 'helper_scripts/metahopper_best_bins.py'
        result = subprocess.run([sys.executable, str(script), '-i', str(root)], cwd=self.root,
                                capture_output=True, text=True, timeout=15)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('Beta: original', result.stdout)
        self.assertIn('sodalis: expanded', result.stdout)
        self.assertTrue((self.root / 'best_bins/selection.tsv').is_file())


if __name__ == '__main__':
    unittest.main()
