"""Browser/backend export parity and rejection of changed or incomplete source files."""
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
import zipfile

from helper_scripts import metahopper_export as export


class SequenceExportTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.assembly = self.root / 'assembly.fasta'
        self.assembly.write_text('>a\nACGTT\n>b\nTTAAA\n')
        self.sequences = {'a': 'ACGTT', 'b': 'TTAAA'}
        self.identities = {cid: dict(length=len(seq), sha256=export.fingerprint(seq)) for cid, seq in self.sequences.items()}
        self.metadata = dict(schema='metahopper-v2-selection-1', catalogue_sha256=export.sha(self.assembly), candidate_signature='signature', baseline='taxonomy_genus', sequences=self.identities)
        self.tsv = self.root / 'bins.tsv'
        self.write_bins()
        self.graph = self.root / 'assembly.gfa'
        self.graph.write_text('S\ta\tACGTT\nS\tb\tTTAAA\nL\ta\t+\tb\t+\t2M\n')
        self.path = self.root / 'path.tsv'
        self.write_path()

    def write_bins(self, rows='a\tHost A\nb\tHost B\n'):
        self.tsv.write_text('# metahopper-v2-curation\t1\n# metadata\t' + json.dumps(self.metadata) + '\ncontig\tbin\n' + rows)

    def write_path(self, overlap='2M', reverse=False):
        rows = [('a', '+', ''), ('b', '+', overlap)] if not reverse else [('b', '-', ''), ('a', '-', overlap)]
        self.path.write_text('# metahopper-graph-path\t1\n# metadata\t{"schema":"metahopper-graph-path-1","source_graph":"assembly.gfa"}\nstep\tsegment\torientation\toverlap_from_previous\tlength_bp\tsequence_sha256\n' + ''.join(f'{i}\t{cid}\t{orient}\t{cigar}\t5\t{self.identities[cid]["sha256"]}\n' for i, (cid, orient, cigar) in enumerate(rows, 1)))

    def test_bins_use_hashes_not_fasta_wrapping_and_preserve_source(self):
        with gzip.open(self.root / 'same.fa.gz', 'wt') as handle:
            handle.write('>b description\nTTA\nAA\n>a description\nAC\nGTT\n')
        gzip_export=self.root/'gzip_export';gzip_export.mkdir()
        export.bin_directory(self.tsv,self.root/'same.fa.gz',gzip_export)
        out = self.root / 'bin_fastas'
        export.cli(['--bins', str(self.tsv), '-i', str(self.root), '-o', str(out)])
        self.assertTrue(out.is_dir())
        manifest = json.loads((out / 'selection.json').read_text())
        self.assertEqual(manifest['assignments'], {'a': 'Host A', 'b': 'Host B'})
        self.assertEqual((out / manifest['bins'][0]['file']).read_text(), '>a\nACGTT\n')
        self.assertEqual((out / 'assignments.tsv').read_text(), self.tsv.read_text())
        self.assertEqual(len(list(out.glob('*.fasta'))), 2)
        self.assertFalse(list(out.glob('*.zip')))
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        with self.assertRaises(SystemExit):
            export.cli(['--bins', str(self.tsv), '-i', str(self.root), '-o', str(out)])
        self.assertEqual({p.name: p.read_bytes() for p in out.iterdir()}, before)
        self.assertEqual(self.assembly.read_text(), '>a\nACGTT\n>b\nTTAAA\n')

    def test_exported_directory_expands_with_original_labels_and_curated_viral_or_unknown_contigs(self):
        from bin._internal.metahopper_v2_expand import import_selection
        out = self.root / 'curated_fastas'
        export.cli(['--bins', str(self.tsv), '-i', str(self.root), '-o', str(out)])
        registry = dict(catalogue=str(self.assembly), catalogue_sha256=export.sha(self.assembly),
                        signature='signature', bins=[])
        calls = {'a': dict(domain='Viruses', tiara_class='unknown'),
                 'b': dict(domain='Unclassified', tiara_class='unknown')}
        selected = import_selection(out, registry, calls)
        self.assertEqual({row['label']: dict(row['records']) for row in selected},
                         {'Host A': {'a': 'ACGTT'}, 'Host B': {'b': 'TTAAA'}})
        self.assertTrue(all(row['baseline'] == 'taxonomy_genus' for row in selected))
        self.assertFalse((out / 'bins').exists())

    def test_exported_directory_checks_identity_sequence_and_manifest_membership(self):
        from bin._internal.metahopper_v2_expand import import_selection
        out = self.root / 'curated_fastas'
        export.cli(['--bins', str(self.tsv), '-i', str(self.root), '-o', str(out)])
        registry = dict(catalogue=str(self.assembly), catalogue_sha256=export.sha(self.assembly),
                        signature='signature', bins=[])
        manifest_path = out / 'selection.json'; original = manifest_path.read_text()
        manifest = json.loads(original); manifest['candidate_signature'] = 'another-run'
        manifest_path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, 'different V2 catalogue'):
            import_selection(out, registry, {})
        manifest_path.write_text(original)
        path = out / json.loads(original)['bins'][0]['file']; text = path.read_text()
        path.write_text(text.replace('ACGTT', 'ACGTA'))
        with self.assertRaisesRegex(ValueError, 'differs from original'):
            import_selection(out, registry, {})
        path.write_text(text)
        extra = out / 'extra.fasta'; extra.write_text(text)
        with self.assertRaisesRegex(ValueError, 'different bin files'):
            import_selection(out, registry, {})
        extra.unlink()
        manifest = json.loads(original); manifest['bins'][0]['members'] = ['b']
        manifest_path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, 'membership differ'):
            import_selection(out, registry, {})
        manifest['bins'][0]['file'] = '../assembly.fa'
        manifest_path.write_text(json.dumps(manifest))
        with self.assertRaisesRegex(ValueError, 'outside its result directory'):
            import_selection(out, registry, {})

    def test_missing_changed_and_duplicate_fasta_cannot_publish(self):
        for i, text in enumerate(('>a\nACGTT\n', '>a\nACGTA\n>b\nTTAAA\n', '>a\nACGTT\n>a\nACGTT\n>b\nTTAAA\n')):
            self.assembly.write_text(text)
            output = self.root / f'bad{i}.zip'
            with self.assertRaises(SystemExit):
                export.cli(['--bins', str(self.tsv), '-i', str(self.root), '-o', str(output)])
            self.assertFalse(output.exists())
        self.assertFalse(list(self.root.glob('.bad*')))

    def test_old_tsv_requires_exact_catalogue(self):
        self.metadata.pop('sequences')
        self.write_bins()
        export.bin_archive(self.tsv, self.assembly, self.root / 'ok.zip')
        self.assembly.write_text('>a desc\nACGTT\n>b\nTTAAA\n')
        with self.assertRaisesRegex(ValueError, 'Older TSV'):
            export.bin_archive(self.tsv, self.assembly, self.root / 'bad.zip')

    def test_graph_path_checks_orientations_overlaps_and_gzip(self):
        output = self.root / 'path.fa'
        export.graph_path(self.path, self.graph, None, output)
        self.assertEqual(output.read_text(), '>selected_graph_path\nACGTTAAA\n')
        self.write_path(reverse=True)
        with gzip.open(self.root / 'graph.gz', 'wt') as handle:
            handle.write(self.graph.read_text())
        export.graph_path(self.path, self.root / 'graph.gz', None, output)
        self.assertEqual(output.read_text(), '>selected_graph_path\nTTTAACGT\n')
        self.graph.write_text('S\ta\tACGTT\nS\tb\tTTAAA\nL\ta\t-\tb\t+\t2M\n')
        with self.assertRaisesRegex(ValueError, 'oriented path'):
            export.graph_path(self.path, self.graph, None, output)

    def test_sequence_free_gfa_requires_segment_fasta(self):
        self.graph.write_text('S\ta\t*\tLN:i:5\nS\tb\t*\tLN:i:5\nL\ta\t+\tb\t+\t2M\n')
        output = self.root / 'out.fa'
        with self.assertRaisesRegex(ValueError, 'sequence-free'):
            export.graph_path(self.path, self.graph, None, output)
        export.graph_path(self.path, self.graph, self.assembly, output)
        self.assertIn('ACGTTAAA', output.read_text())
        self.assembly.write_text('>a\nACGTA\n>b\nTTAAA\n')
        with self.assertRaisesRegex(ValueError, 'sequence differs'):
            export.graph_path(self.path, self.graph, self.assembly, output)

    def test_bad_graph_identity_and_unsupported_overlap_rejected(self):
        self.graph.write_text(self.graph.read_text().replace('ACGTT', 'ACGTA'))
        with self.assertRaisesRegex(ValueError, 'sequence differs'):
            export.graph_path(self.path, self.graph, None, self.root / 'bad.fa')
        self.graph.write_text('S\ta\tACGTT\nS\tb\tTTAAA\nL\ta\t+\tb\t+\t*\n')
        self.write_path('*')
        with self.assertRaisesRegex(ValueError, 'cannot be joined'):
            export.graph_path(self.path, self.graph, None, self.root / 'bad.fa')
        self.graph.write_text(self.graph.read_text().replace('\t*\n', '\t3M\n'))
        self.write_path('3M')
        with self.assertRaisesRegex(ValueError, 'disagree'):
            export.graph_path(self.path, self.graph, None, self.root / 'bad.fa')

    @unittest.skipUnless(shutil.which('node'), 'Node needed for the browser-to-backend handoff')
    def test_real_browser_zip_is_readable_and_accepted_for_expansion(self):
        from bin._internal.metahopper_v2_expand import import_selection
        output = self.root / 'browser.zip'
        subprocess.run(['node', str(Path(__file__).with_name('test_v2_sequences.cjs')), str(output)], check=True, capture_output=True)
        with zipfile.ZipFile(output) as archive:
            self.assertIsNone(archive.testzip())
            manifest = json.loads(archive.read('selection.json'))
            self.assertTrue(all(not name.startswith('/') and '..' not in Path(name).parts for name in archive.namelist()))
            self.assertEqual(manifest['assignments'], {'a': '../Host α', 'b': 'Host / β'})
        selected = import_selection(output, dict(catalogue=str(self.assembly), catalogue_sha256=export.sha(self.assembly), signature='signature', bins=[]), {cid: dict(domain='Bacteria') for cid in self.sequences})
        self.assertEqual({row['label']: dict(row['records']) for row in selected}, {'../Host α': {'a': 'ACGTT'}, 'Host / β': {'b': 'TTAAA'}})


if __name__ == '__main__':
    unittest.main()
