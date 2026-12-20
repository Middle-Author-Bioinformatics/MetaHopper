import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

from helper_scripts import metahopper_report as report
from helper_scripts._internal.metahopper_saved_report import saved_report_data
from helper_scripts._internal.metahopper_v2_report import render_report, save_html


class ReportRefreshTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name) / 'Sample'
        self.root.mkdir()
        self.write('final/assembly/consolidated_contigs.fasta', '>final_a\nACGTACGT\n>final_b\nGGCC\n>unbinned\nAAAA\n')
        self.write('final/bins/genus/Alpha.fasta', '>final_a\nACGTACGT\n')
        self.write('final/bins/genus/Beta.fasta', '>final_b\nGGCC\n')
        self.write('final/bins/genus/summary.tsv', 'bin\tnum_contigs\ttotal_length_bp\tcompleteness_percent\tcontamination_percent\nAlpha\t1\t8\t90\t2\n')
        self.write('final/binarena/binarena_input.tsv', 'ID\tlength\tGC\tcoverage\t4PC1\t4PC2\nfinal_a\t8\t50\t10\t1\t2\nfinal_b\t4\t100\t20\t3\t4\nunbinned\t4\t0\tNA\tNA\tNA\n')
        self.write('metahopper_report.html', 'previous report')

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def snapshot(self):
        return {p.relative_to(self.root).as_posix(): (p.read_bytes(), p.stat().st_mtime_ns)
                for p in self.root.rglob('*') if p.is_file()}

    def test_saved_data_preserves_every_contig_and_saved_quality_without_source_writes(self):
        before = self.snapshot()
        data = saved_report_data(report.RunLayout(self.root, 'final'))
        self.assertEqual(self.snapshot(), before)
        self.assertEqual(data['phase'], 'saved')
        self.assertEqual(data['sets'], ['taxonomy_genus'])
        self.assertEqual([p['id'] for p in data['points']], ['final_a', 'final_b', 'unbinned'])
        self.assertNotIn('coverage', data['points'][2])
        self.assertEqual(data['points'][0]['sequence_sha256'], hashlib.sha256(b'ACGTACGT').hexdigest())
        self.assertEqual(data['bins'][0]['quality']['completeness_percent'], 90)
        self.assertEqual(data['bins'][0]['quality']['N50'], 8)
        self.assertIn('not rerun', data['bins'][0]['quality_note'])
        self.assertNotIn('completeness_percent', data['bins'][1]['quality'])
        html = render_report(data, self.root.name)
        self.assertIn('id="selectionSize"', html)
        self.assertIn('id="fullscreen"', html)
        self.assertIn('id="exportFasta"', html)
        self.assertIn('Targeted expansion requires a supervised run', html)
        self.assertNotIn('pane-annotation', html)
        self.assertEqual(json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>', html, re.S)[1]), data)

    def test_refresh_custom_path_never_runs_analysis_or_packaging(self):
        before = self.snapshot()
        target = self.root.parent / 'reports/Sample.html'
        with patch.object(sys, 'argv', ['report', '-i', str(self.root), '--view', 'curation', '--bin-set', 'final', '-o', str(target)]), \
             patch('subprocess.run', side_effect=AssertionError('No external analysis')), \
             patch('helper_scripts.metahopper_package.create_package', side_effect=AssertionError('No package')):
            self.assertEqual(report.main(), 0)
        self.assertEqual(self.snapshot(), before)
        self.assertIn('MetaHopper · PhyloFlash, Bin Summary and BinaRena', target.read_text())

    def test_final_bins_never_fall_back_to_preliminary_sequences(self):
        (self.root / 'final/assembly/consolidated_contigs.fasta').unlink()
        self.write('megahit/final.contigs.fa', '>old_a\nACGTACGT\n')
        with self.assertRaisesRegex(ValueError, 'matching final assembly'):
            saved_report_data(report.RunLayout(self.root, 'final'))

    def test_changed_bin_or_feature_table_is_rejected_before_overwriting_html(self):
        for name, text, error in [
            ('final/bins/genus/Alpha.fasta', '>final_a\nACGTACGA\n', 'does not match'),
            ('final/binarena/binarena_input.tsv', 'ID\tlength\nstale\t8\n', 'does not match'),
        ]:
            with self.subTest(name=name):
                path = self.root / name; original = path.read_text()
                path.write_text(text)
                with patch.object(sys, 'argv', ['report', '-i', str(self.root), '--view', 'curation']), \
                     self.assertRaisesRegex(ValueError, error):
                    report.main()
                self.assertEqual((self.root / 'metahopper_report.html').read_text(), 'previous report')
                path.write_text(original)

    def test_duplicate_members_are_rejected_within_each_taxonomic_rank(self):
        self.write('final/bins/genus/Other.fasta', '>final_a\nACGTACGT\n')
        with self.assertRaisesRegex(ValueError, 'overlapping bin member'):
            saved_report_data(report.RunLayout(self.root, 'final'))

    def test_preliminary_view_uses_only_preliminary_sequences(self):
        self.write('megahit/final.contigs.fa', '>original\nAAAACCCC\n')
        self.write('bins/genus/Original.fasta', '>original\nAAAACCCC\n')
        data = saved_report_data(report.RunLayout(self.root, 'preliminary'))
        self.assertEqual([p['id'] for p in data['points']], ['original'])
        self.assertEqual(data['stage'], 'preliminary')

    def test_saved_unsupervised_report_embeds_default_megahit_graph(self):
        self.write('megahit/final.contigs.fa', '>k3_1\nACGTACGT\n>k3_2\nGGCC\n>k3_3\nAAAA\n')
        self.write('final/assembly/contig_provenance.tsv',
                   'final_contig\tsource_record\tsource_type\n'
                   'final_a\tk3_1\toriginal\nfinal_b\tk3_2\toriginal\nunbinned\tk3_3\toriginal\n')
        paths = [self.root / name for name in ('megahit/final.contigs.fa', 'final/assembly/consolidated_contigs.fasta')]
        before = {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in paths}
        with patch('subprocess.run', side_effect=AssertionError('No assembly or mapping during refresh')):
            data = saved_report_data(report.RunLayout(self.root, 'final'))
        self.assertTrue((self.root / 'megahit/assembly.gfa').is_file())
        self.assertIn('P\tfinal_a\tk3_1+\t*', data['assembly_graph']['gfa'])
        self.assertNotIn('ACGTACGT', data['assembly_graph']['gfa'])
        for path, identity in before.items():
            self.assertEqual((path.read_bytes(), path.stat().st_mtime_ns), identity)

    def test_unbinned_run_refresh_keeps_the_contig_plot_without_inventing_bins(self):
        shutil.rmtree(self.root / 'final/bins')
        self.write('final/classification/contig_classification.tsv', 'contig\nfinal_a\nfinal_b\nunbinned\n')
        data = saved_report_data(report.RunLayout(self.root))
        self.assertEqual(data['stage'], 'final')
        self.assertEqual(data['bins'], [])
        self.assertEqual(data['sets'], [])
        self.assertEqual(len(data['points']), 3)
        with patch.object(sys, 'argv', ['report', '-i', str(self.root), '--view', 'curation']), \
             patch('subprocess.run', side_effect=AssertionError('No analysis during refresh')):
            self.assertEqual(report.main(), 0)
        self.assertIn('id="canvas"', (self.root / (self.root.name + '.html')).read_text())
        self.assertFalse((self.root / 'final/bins').exists())

    def test_external_only_bins_are_visible_without_taxonomic_partitions(self):
        shutil.rmtree(self.root / 'final/bins')
        self.write('binning/metabat2/bins/Bin1.fasta', '>final_a\nACGTACGT\n')
        self.write('binning/metabat2/result.json', json.dumps(dict(status='completed')))
        data = saved_report_data(report.RunLayout(self.root))
        self.assertEqual(data['sets'], ['metabat2'])
        self.assertEqual(data['bins'][0]['members'], ['final_a'])

    def test_external_quality_matches_the_exact_bin_fasta(self):
        shutil.rmtree(self.root / 'final/bins')
        path = self.write('binning/metabat2/bins/Bin1.fasta', '>final_a\nACGTACGT\n')
        self.write('binning/metabat2/result.json', json.dumps(dict(status='completed')))
        sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
        values = {'metabat2__00001': dict(input_sha256=sha(path), status='completed',
                                         completeness_percent=96, contamination_percent=1)}
        scores = self.write('binning/quality/quality.json', json.dumps(values))
        self.write('binning/quality/quality_manifest.json', json.dumps(dict(status='completed', files={'quality.json': sha(scores)})))
        data = saved_report_data(report.RunLayout(self.root))
        self.assertEqual(data['bins'][0]['quality']['completeness_percent'], 96)
        self.assertEqual(data['bins'][0]['quality']['status'], 'completed')
        path.write_text('>final_b\nGGCC\n')
        with self.assertRaisesRegex(ValueError, 'Stale candidate quality'):
            saved_report_data(report.RunLayout(self.root))

    def test_generic_helper_routes_supervised_runs_before_legacy_discovery(self):
        self.write('v2_run.json', '{}')
        target = self.root.parent / 'supervised.html'
        with patch.object(sys, 'argv', ['report', '-i', str(self.root), '-o', str(target)]), \
             patch.object(report, 'RunLayout', side_effect=AssertionError('No legacy discovery')), \
             patch('helper_scripts._internal.metahopper_v2_report.refresh_report') as refresh:
            self.assertEqual(report.main(), 0)
            refresh.assert_called_once_with(self.root, output=target)

    def test_failed_atomic_write_preserves_the_previous_html(self):
        target = self.root / 'metahopper_report.html'
        with patch('pathlib.Path.replace', side_effect=OSError('disk full')):
            with self.assertRaisesRegex(OSError, 'disk full'):
                save_html(target, 'replacement')
        self.assertEqual(target.read_text(), 'previous report')
        self.assertFalse(list(self.root.glob('.metahopper_report.html-*')))

    def test_default_report_uses_sample_name_and_keeps_old_report_as_a_backup(self):
        from helper_scripts._internal.metahopper_state import report_path
        target = report_path(self.root)
        self.assertEqual(target.name, self.root.name + '.html')
        save_html(target, 'updated report')
        self.assertEqual(target.read_text(), 'updated report')
        self.assertFalse((self.root / 'metahopper_report.html').exists())
        backups = list((self.root / 'logs').glob('metahopper_report.*.html.bak'))
        self.assertEqual(len(backups), 1)
        self.assertEqual(backups[0].read_text(), 'previous report')

    def test_failed_default_report_write_keeps_legacy_report_in_place(self):
        from helper_scripts._internal.metahopper_state import report_path
        with patch('pathlib.Path.replace', side_effect=OSError('disk full')):
            with self.assertRaisesRegex(OSError, 'disk full'):
                save_html(report_path(self.root), 'replacement')
        self.assertFalse(report_path(self.root).exists())
        self.assertEqual((self.root / 'metahopper_report.html').read_text(), 'previous report')

    def test_supervised_refresh_without_optional_quality_keeps_catalogue_and_custom_output(self):
        from tests.test_v2_pipeline import V2Tests
        from helper_scripts._internal import metahopper_pipeline as legacy
        from helper_scripts._internal import metahopper_v2_quality as quality
        fixture = V2Tests()
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        fixture.prepare_v2(['none'])
        self.assertFalse((fixture.output / 'quality').exists())
        paths = [fixture.output / 'v2_run.json', fixture.output / 'candidate_bins.json',
                 fixture.output / 'initial/final/assembly/consolidated_contigs.fasta']
        before = {str(p): (p.read_bytes(), p.stat().st_mtime_ns) for p in paths}
        target = fixture.root / 'reports/custom.html'
        with patch.object(sys, 'argv', ['report', '-i', str(fixture.output), '-o', str(target)]), \
             patch.object(legacy, 'main', side_effect=AssertionError('No pipeline on refresh')), \
             patch.object(quality, 'preflight', side_effect=AssertionError('No quality on refresh')):
            self.assertEqual(report.main(), 0)
        self.assertIn('id="binsTab"', target.read_text())
        self.assertEqual(before, {str(p): (p.read_bytes(), p.stat().st_mtime_ns) for p in paths})
        self.assertFalse((fixture.output / 'quality').exists())


if __name__ == '__main__':
    unittest.main()
