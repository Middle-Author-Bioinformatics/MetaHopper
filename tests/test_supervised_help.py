"""Full supervised help must expose shared options without starting an analysis."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

import MetaHopper as legacy
from helper_script._internal import metahopper_v2 as v2


class SupervisedHelpTests(unittest.TestCase):
    removed = {
        '--no-host': [], '--host-cache-dir': ['/tmp/cache'], '--host-keep-orphans': [],
        '--no-kraken2': [], '--kraken2-confidence': ['0.2'], '--binning-device': ['cuda'],
        '--rescue-coding-density': ['0.5'], '--no-rescue-eukarya': [], '--prefilter-audit': ['1'],
    }

    def help_output(self, flag):
        output = StringIO()
        with patch.object(v2, 'run', side_effect=AssertionError('Help must not start a run')):
            with redirect_stdout(output), self.assertRaises(SystemExit) as stopped:
                v2.cli([flag])
        self.assertEqual(stopped.exception.code, 0)
        return output.getvalue()

    def test_full_help_lists_every_shared_and_supervised_option(self):
        output = self.help_output('--help_all')
        for parser in (legacy.argument_parser(supervised=True), v2.parser()):
            for flag in parser._option_string_actions:
                with self.subTest(flag=flag):
                    self.assertIn(flag, output)
        self.assertIn('read QC and retention:', output)
        self.assertIn('DIAMOND and taxonomy vote', output)
        self.assertIn('BinaRena and report:', output)

    def test_alias_and_short_help(self):
        self.assertEqual(self.help_output('--help_all'), self.help_output('--help-all'))
        short = self.help_output('--help')
        self.assertIn('--help_all', short)
        self.assertNotIn('--qc-min-length', short)
        # Rendering full help must not change subsequent runtime defaults/forwarding.
        args, extra = v2.parser().parse_known_args(['--qc-min-length', '75'])
        self.assertIsNone(args.binning)
        self.assertIsNone(args.threads)
        self.assertEqual(extra, ['--qc-min-length', '75'])

    def test_full_help_explains_enforced_inactive_and_unavailable_options(self):
        output = ' '.join(self.help_output('--help_all').split())
        self.assertIn('Rescue sampled contigs removed by Tiara/coding-density filtering', output)
        self.assertIn('when taxonomy supports Bacteria or Archaea', output)
        self.assertIn('none enables taxonomy-only binning', output)
        self.assertNotIn('taxonomy-only curation', output)
        self.assertIn('[unavailable] Taxonomy ranks are fixed', output)
        self.assertIn('[unavailable] Bakta annotation', output)
        self.assertIn('[inactive] Does not skip the supervised curation report', output)
        self.assertIn('--resume and --from-run reuse saved initial-analysis settings', output)
        self.assertIn('Default: metabat2 comebin taxvamb', output)
        self.assertNotIn('(default: None)', output)

    def test_removed_flags_are_absent_and_rejected_before_starting_analysis(self):
        output = self.help_output('--help_all')
        for flag, values in self.removed.items():
            with self.subTest(flag=flag):
                self.assertNotIn(flag, output)
                error = StringIO()
                with redirect_stderr(error), self.assertRaises(SystemExit) as stopped:
                    v2.cli(['-1', 'reads.fq.gz', '-o', '/missing/new-run', '-c', '/missing/config.json', flag, *values])
                self.assertEqual(stopped.exception.code, 2)
                self.assertIn('unrecognized arguments', error.getvalue())
                self.assertIn(flag, error.getvalue())
        # Abbreviations cannot re-enable a removed control through the shared parser.
        with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
            legacy.parse_args(['-1', 'reads.fq.gz', '-o', 'out', '-c', 'config.json',
                               '--rescue-coding', '0.5'], supervised=True)
        self.assertEqual(stopped.exception.code, 2)

    def test_single_rescue_flag_keeps_existing_sampling_and_processing_defaults(self):
        argv = ['-1', 'reads.fq.gz', '-o', 'out', '-c', 'config.json']
        for flags in ([], ['--rescue-eukarya']):
            args = legacy.parse_args(argv + flags, supervised=True)
            self.assertTrue(args.rescue_eukarya)
            self.assertEqual(args.rescue_coding_density, .4)
            self.assertEqual(args.prefilter_audit, .02)
            self.assertIsNone(args.host_cache_dir)
            self.assertFalse(args.host_keep_orphans)
            self.assertEqual(args.kraken2_confidence, .1)
            self.assertEqual(args.binning_device, 'cpu')
        # The one-shot command retains its existing advanced controls.
        options = legacy.argument_parser()._option_string_actions
        for flag in self.removed:
            self.assertIn(flag, options)

    def test_entry_points_exit_without_reading_config_or_creating_outputs(self):
        root = Path(__file__).resolve().parents[1]
        for script in ('MetaHopper-supervised.py', 'MetaHopperV2.py'):
            result = subprocess.run([sys.executable, str(root / script), '--help_all',
                                     '-c', '/missing/config.json', '--resume', '/missing/run'],
                                    capture_output=True, text=True, timeout=30)
            with self.subTest(script=script):
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('--qc-min-length', result.stdout)
                self.assertIn('--assembly-graph', result.stdout)
                self.assertEqual(result.stderr, '')


if __name__ == '__main__':
    unittest.main()
