"""Keep old retained reads usable without executing the retired Kraken2 tools."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock

from helper_scripts import metahopper_binning as binning
from helper_scripts._internal import metahopper_pipeline as pipeline
from helper_scripts._internal.metahopper_host import host_outputs
from helper_scripts._internal.metahopper_reads import load_legacy_kraken_reads, qc_paths
from helper_scripts._internal.metahopper_state import Checkpoints
from tests.test_read_retention import fq


class LegacyFilteredReadsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.out = self.root / 'run'
        self.filtered = self.out / 'kraken_filter'
        for name, head in [('R1', 'pair/1'), ('R2', 'pair/2'), ('single', 'orphan')]:
            fq(self.filtered / f'retained.{name}.fq.gz', [(head, 'ACGT')])
        self.summary = dict(schema='metahopper-kraken-filter-1',
                            counts=dict(retained_pairs=1, retained_singles=1))
        self.write_summary()
        self.raw = self.root / 'raw.fq.gz'
        fq(self.raw, [('raw', 'ACGT')])
        self.args = pipeline.parse_args(['-1', str(self.raw), '-o', str(self.out), '-c', 'config'])
        # This setting comes only from a saved run; it is no longer a CLI flag.
        self.args.kraken2_db = '/removed/old/database'

    def write_summary(self):
        (self.filtered / 'summary.json').write_text(json.dumps(self.summary))

    def checkpoint_qc(self):
        qc = self.out / 'qc'
        fq(qc / 'qc.R1.fq.gz', [('qc', 'ACGT')])
        (qc / 'fastp.json').write_text('{}')
        (qc / 'fastp.html').write_text('<html></html>')
        (qc / 'read_manifest.json').write_text(json.dumps(dict(
            schema='metahopper-reads-2', paired_input=False, single_reads=1)))
        ck = Checkpoints(self.out, contexts=pipeline.checkpoint_context(self.args, {}), log=lambda _: None)
        ck.get('qc', inputs=[self.args.read1, self.args.read2])
        ck.done('qc', qc_paths(self.out, False))
        return ck

    def test_completed_libraries_use_saved_pairs_and_singles_without_a_database(self):
        (self.out / 'run.json').write_text(json.dumps(dict(status='completed', arguments=vars(self.args))))
        before = {p: p.read_bytes() for p in self.filtered.iterdir()}
        library = binning.read_libraries([self.out])[0]
        self.assertEqual(len(library['reads'].paired), 2)
        self.assertEqual(len(library['reads'].singles), 1)
        self.assertTrue(library['kraken_filtered'])
        self.assertEqual({p: p.read_bytes() for p in before}, before)

    def test_empty_streams_are_not_invented(self):
        for pairs, singles in [(1, 0), (0, 1)]:
            with self.subTest(pairs=pairs, singles=singles):
                self.summary['counts'] = dict(retained_pairs=pairs, retained_singles=singles)
                self.write_summary()
                reads = load_legacy_kraken_reads(self.out)
                self.assertEqual(len(reads.paired), 2 * pairs)
                self.assertEqual(len(reads.singles), singles)

    def test_missing_or_invalid_saved_outputs_fail_without_falling_back_to_raw_reads(self):
        for fault in ('missing', 'schema', 'counts', 'empty', 'reads'):
            with self.subTest(fault=fault):
                self.summary = dict(schema='metahopper-kraken-filter-1',
                                    counts=dict(retained_pairs=1, retained_singles=1))
                if fault == 'schema': self.summary['schema'] = 'wrong'
                if fault == 'counts': del self.summary['counts']
                if fault == 'empty': self.summary['counts'] = dict(retained_pairs=0, retained_singles=0)
                self.write_summary()
                if fault == 'missing': (self.filtered / 'summary.json').unlink()
                if fault == 'reads': (self.filtered / 'retained.R2.fq.gz').unlink()
                with self.assertRaisesRegex(ValueError, 'Kraken2 filtering has been removed'):
                    load_legacy_kraken_reads(self.out)

    def test_resume_reuses_retained_reads_without_running_any_tool(self):
        ck = self.checkpoint_qc()
        runner = Mock()
        self.assertEqual(pipeline.stage_retained_reads(runner, self.args, self.out, ck),
                         load_legacy_kraken_reads(self.out))
        runner.run.assert_not_called()

    def test_legacy_host_filtered_runs_require_unchanged_host_processing(self):
        host = self.root / 'host.fasta'
        host.write_text('>host\nACGT\n')
        self.args.host = str(host)
        ck = self.checkpoint_qc()
        for path in host_outputs(self.out):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('fixture')
        ck.get('host_filter', inputs=[*pipeline.load_qc(self.out), self.args.host])
        ck.done('host_filter', host_outputs(self.out))
        runner = Mock()
        self.assertEqual(pipeline.stage_retained_reads(runner, self.args, self.out, ck),
                         load_legacy_kraken_reads(self.out))
        host.write_text('>changed_host\nACGTACGT\n')
        changed = Checkpoints(self.out, contexts=pipeline.checkpoint_context(self.args, {}), log=lambda _: None)
        with self.assertRaisesRegex(ValueError, 'needs read processing again'):
            pipeline.stage_retained_reads(runner, self.args, self.out, changed)
        runner.run.assert_not_called()

    def test_changed_upstream_inputs_stop_before_reprocessing_or_switching_reads(self):
        ck = self.checkpoint_qc()
        fq(self.raw, [('changed', 'ACGTACGT')])
        runner = Mock()
        before = {p: p.read_bytes() for p in self.filtered.iterdir()}
        with self.assertRaisesRegex(ValueError, 'needs read processing again'):
            pipeline.stage_retained_reads(runner, self.args, self.out, ck)
        runner.run.assert_not_called()
        self.assertEqual({p: p.read_bytes() for p in before}, before)


if __name__ == '__main__':
    unittest.main()
