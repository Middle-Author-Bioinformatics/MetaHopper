"""Native survey reports, disjoint Kraken inputs, taxonomy counts and reuse."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import unittest

from helper_scripts._internal import metahopper_pipeline as pipeline
from helper_scripts._internal import metahopper_profiles as profiles
from helper_scripts._internal.metahopper_reads import ReadSet
from helper_scripts._internal.metahopper_state import Checkpoints


def native_report(single=False):
    # Each table is a tree: nested clade counts must not be added to its total.
    counts = (1, 4, 4, 4, 4, 3) if single else (2, 8, 8, 8, 7, 5)
    direct = (1, 0, 0, 0, 1, 3) if single else (2, 0, 0, 1, 2, 5)
    names = [('U', '0', 'unclassified'), ('R', '1', 'root'),
             ('D', '2', '  Bacteria'), ('P', '1224', '    Pseudomonadota'),
             ('G', '543', '      Test genus'), ('S', '999', '        Test species')]
    return ''.join(f'0.0\t{count}\t{assigned}\t{rank}\t{taxid}\t{name}\n'
                   for count, assigned, (rank, taxid, name) in zip(counts, direct, names))


class KrakenRunner:
    config = {'tools': {'kraken2': [sys.executable]}}

    def __init__(self):
        self.calls = []
        self.fail = False

    def command(self, tool, args):
        return self.config['tools'][tool] + args

    def run(self, tool, args, label):
        self.calls.append((tool, args, label))
        if self.fail:
            raise RuntimeError('interrupted classifier')
        Path(args[args.index('--report') + 1]).write_text(native_report(label.endswith('single')))


class ProfileTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.db = self.root / 'db'; self.db.mkdir()
        for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d'):
            (self.db / name).write_text('synthetic database file')
        files = []
        for name, count in [('R1.fq', 10), ('R2.fq', 10), ('single.fq', 5)]:
            target = self.root / name
            target.write_text(''.join(f'@r{i}\nACGT\n+\nIIII\n' for i in range(count)))
            files.append(target)
        self.reads = ReadSet(tuple(files[:2]), tuple(files[2:]))
        self.assembly = self.root / 'assembly.fa'; self.assembly.write_text('>c\nACGT\n')
        self.runner = KrakenRunner()

    def run_profile(self, reads=None):
        return profiles.run_kraken(self.runner, self.db, self.reads if reads is None else reads,
                                   self.assembly, self.root, 2, log=lambda _: None)

    def test_database_requires_absolute_existing_preformatted_files(self):
        with self.assertRaisesRegex(ValueError, 'full absolute path'):
            profiles.kraken_database('relative/db')
        self.assertEqual(profiles.preflight_kraken(self.runner.config, self.db), self.db)
        (self.db / 'hash.k2d').write_text('')
        with self.assertRaisesRegex(ValueError, 'missing or empty'):
            profiles.preflight_kraken(self.runner.config, self.db)

    def test_read_fragments_are_counted_once_and_reports_are_self_contained(self):
        record = self.run_profile()
        self.assertEqual(record['total'], 15)
        self.assertEqual(record['units'], 'read fragments')
        self.assertEqual(len(self.runner.calls), 2)
        paired, single = [args for _, args, _ in self.runner.calls]
        self.assertIn('--paired', paired); self.assertNotIn('--paired', single)
        self.assertEqual(paired[-2:], list(self.reads.paired))
        self.assertEqual(single[-1:], list(self.reads.singles))
        for args in (paired, single):
            self.assertEqual(args[args.index('--output') + 1], '/dev/null')
            self.assertNotIn('--classified-out', args)
        folder = self.root / 'kraken2'
        rows = {r['taxid']: r for r in profiles.kraken_rows(folder / 'kraken2.report.tsv')}
        self.assertEqual((rows['0']['clade'], rows['1']['clade'], rows['999']['clade']), (3, 12, 8))
        html = (folder / 'kraken2.krona.html').read_text()
        self.assertIn('taxonomic sunburst', html)
        self.assertNotIn('<script src=', html)
        self.assertEqual(set(record['files']), {'paired.report.tsv', 'single.report.tsv',
                                              'kraken2.report.tsv', 'kraken2.krona.html'})

    def test_cache_reuses_only_matching_inputs_database_and_intact_outputs(self):
        self.run_profile(); self.run_profile()
        self.assertEqual(len(self.runner.calls), 2)
        (self.root / 'kraken2/kraken2.krona.html').write_text('truncated')
        self.run_profile(); self.assertEqual(len(self.runner.calls), 4)
        (self.db / 'taxo.k2d').write_text('updated synthetic taxonomy')
        self.run_profile(); self.assertEqual(len(self.runner.calls), 6)
        self.reads.singles[0].write_text('@other\nACGT\n+\nIIII\n')
        self.run_profile(); self.assertEqual(len(self.runner.calls), 8)
        proof = self.root / 'kraken2/profile.json'
        record = json.loads(proof.read_text()); record['files'] = {}
        proof.write_text(json.dumps(record))
        self.run_profile(); self.assertEqual(len(self.runner.calls), 10)

    def test_failed_retry_keeps_previous_results_and_proof(self):
        self.run_profile()
        before = {p.name: p.read_bytes() for p in (self.root / 'kraken2').iterdir()}
        self.reads.singles[0].write_text('@new\nACGT\n+\nIIII\n')
        self.runner.fail = True
        with self.assertRaisesRegex(RuntimeError, 'interrupted'):
            self.run_profile()
        self.assertEqual(before, {p.name: p.read_bytes() for p in (self.root / 'kraken2').iterdir()})

    def test_assembly_only_profiles_contigs_without_paired_mode(self):
        record = self.run_profile(ReadSet())
        self.assertEqual(record['units'], 'initial assembly contigs')
        self.assertEqual(len(self.runner.calls), 1)
        args = self.runner.calls[0][1]
        self.assertNotIn('--paired', args)
        self.assertEqual(args[-1], self.assembly)

    def test_reports_reject_inconsistent_taxonomy_and_impossible_counts(self):
        one = self.root / 'one.tsv'; two = self.root / 'two.tsv'
        one.write_text(native_report()); two.write_text(native_report(True).replace('Test genus', 'Other genus'))
        with self.assertRaisesRegex(ValueError, 'disagree'):
            profiles.merge_kraken_reports([one, two])
        one.write_text(native_report().replace('0.0\t7\t2', '0.0\t20\t2'))
        with self.assertRaisesRegex(ValueError, 'exceed'):
            profiles.merge_kraken_reports([one])
        one.write_text('bad report\n')
        with self.assertRaisesRegex(ValueError, 'Invalid Kraken2'):
            profiles.merge_kraken_reports([one])

    def test_portable_native_html_inlines_csv_and_preserves_inline_svg(self):
        folder = self.root / 'initial/phyloflash'; folder.mkdir(parents=True)
        (folder / 'counts.csv').write_text('Bacteria,10\n')
        native = '<svg><text>Native survey</text></svg><a href="counts.csv">CSV</a><a href="../private.csv">Outside</a>'
        (folder / 'sample.phyloFlash.html').write_text(native)
        reports = profiles.survey_reports(self.root)
        self.assertIn('<svg><text>Native survey</text></svg>', reports['phyloflash'])
        self.assertIn('data:text/csv;base64,', reports['phyloflash'])
        self.assertIn('href="../private.csv"', reports['phyloflash'])
        self.assertNotIn('kraken2', reports)
        # An imported run can show the retained native HTML without touching its source.
        derived = self.root / 'derived'; derived.mkdir()
        (derived / 'v2_run.json').write_text(json.dumps({'source_run': str(self.root / 'initial')}))
        self.assertEqual(profiles.survey_reports(derived), reports)

    def test_taxon_text_cannot_break_out_of_embedded_json(self):
        tree = dict(id='all', name='</script><img src=x>', count=0, direct=0, rank='', children=[])
        html = profiles.krona_report(tree, database=self.db, units='contigs')
        self.assertNotIn('</script><img', html)
        self.assertIn('\\u003c/script>', html)


class PhyloFlashRetentionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.reads = self.root / 'reads.fq'; self.reads.write_text('@r\nACGT\n+\nIIII\n')
        self.args = argparse.Namespace(skip_phyloflash=False, read1=str(self.reads), read2=None, threads=2)
        self.calls = 0
        self.commands = []
        self.native = '<!doctype html><svg><text>phyloFlash native</text></svg><a href="sample.mapratio.csv">CSV</a>'

    def runner(self, include_html=True):
        test = self
        class Runner:
            def run(self, tool, args, label, cwd):
                test.calls += 1
                test.commands.append(args)
                (cwd / 'sample.phyloFlash.NTUfull_abundance.csv').write_text('Bacteria;Test,4\n')
                (cwd / 'sample.mapratio.csv').write_text('mapped,4\n')
                (cwd / 'sample.all.final.fasta').write_text('>SSU\nACGT\n')
                (cwd / 'sample.SSU.collection.fasta.tree').write_text('(SSU,reference);\n')
                (cwd / 'sample.poscov.svg').write_text('<svg/>')
                if include_html: (cwd / 'sample.phyloFlash.html').write_text(test.native)
        return Runner()

    def stage(self, runner):
        pipeline.stage_phyloflash(runner, self.args, {'phyloflash_db': '/synthetic/db'}, self.root,
                                  Checkpoints(self.root, log=lambda _: None))

    def test_full_survey_outputs_are_saved_before_work_is_removed_and_reused(self):
        self.stage(self.runner())
        command = self.commands[0]
        for flag in ('-emirge', '-poscov', '-treemap', '-html', '-log'):
            self.assertIn(flag, command)
        for flag in ('-skip_spades', '-noemirge', '-zip', '-everything'):
            self.assertNotIn(flag, command)
        self.assertEqual(command[command.index('-taxlevel') + 1], '8')
        self.assertEqual((self.root / 'phyloflash/sample.phyloFlash.html').read_text(), self.native)
        self.assertEqual((self.root / 'phyloflash/sample.mapratio.csv').read_text(), 'mapped,4\n')
        self.assertEqual((self.root / 'phyloflash/sample.all.final.fasta').read_text(), '>SSU\nACGT\n')
        self.assertEqual((self.root / 'phyloflash/sample.SSU.collection.fasta.tree').read_text(), '(SSU,reference);\n')
        self.assertEqual((self.root / 'phyloflash/sample.poscov.svg').read_text(), '<svg/>')
        self.assertFalse((self.root / 'work/phyloflash').exists())
        self.stage(self.runner()); self.assertEqual(self.calls, 1)
        (self.root / 'phyloflash/sample.phyloFlash.html').unlink()
        self.stage(self.runner()); self.assertEqual(self.calls, 2)

    def test_old_mapping_only_checkpoint_does_not_skip_full_survey(self):
        self.stage(self.runner())
        # A previous release recorded this step without the new analysis options.
        ck = Checkpoints(self.root, log=lambda _: None)
        ck.get('phyloflash', inputs=[self.args.read1, self.args.read2])
        ck.done('phyloflash', [self.root / 'phyloflash/phyloflash_all.tsv',
                              self.root / 'phyloflash/sample.phyloFlash.html'])
        self.stage(self.runner()); self.assertEqual(self.calls, 2)

    def test_missing_sequences_trigger_regeneration_and_stale_outputs_are_removed(self):
        self.stage(self.runner())
        (self.root / 'phyloflash/sample.all.final.fasta').unlink()
        stale = self.root / 'phyloflash/old.final.fasta'; stale.write_text('>old\nAAAA\n')
        self.stage(self.runner()); self.assertEqual(self.calls, 2)
        self.assertFalse(stale.exists())

    def test_missing_native_html_is_an_error_and_keeps_diagnostic_work(self):
        with self.assertRaisesRegex(RuntimeError, 'no HTML report'):
            self.stage(self.runner(False))
        self.assertTrue((self.root / 'work/phyloflash/sample.mapratio.csv').is_file())


if __name__ == '__main__':
    unittest.main()
