"""Full supervised help must expose shared options without starting an analysis."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

import MetaHopper as legacy
from helper_script._internal import metahopper_v2 as v2


class SupervisedHelpTests(unittest.TestCase):
    def help_output(self, flag):
        output = StringIO()
        with patch.object(v2, 'run', side_effect=AssertionError('Help must not start a run')):
            with redirect_stdout(output), self.assertRaises(SystemExit) as stopped:
                v2.cli([flag])
        self.assertEqual(stopped.exception.code, 0)
        return output.getvalue()

    def test_full_help_lists_every_shared_and_supervised_option(self):
        output = self.help_output('--help_all')
        for parser in (legacy.argument_parser(), v2.parser()):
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
        self.assertIn('[fixed] Eukaryotic coding-density rescue is enabled', output)
        self.assertIn('--no-rescue-eukarya is overridden', output)
        self.assertIn('[unavailable] Taxonomy ranks are fixed', output)
        self.assertIn('[unavailable] Bakta annotation', output)
        self.assertIn('[inactive] Does not skip the supervised curation report', output)
        self.assertIn('--resume and --from-run reuse saved initial-analysis settings', output)
        self.assertIn('Default: metabat2 comebin taxvamb', output)
        self.assertNotIn('(default: None)', output)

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
