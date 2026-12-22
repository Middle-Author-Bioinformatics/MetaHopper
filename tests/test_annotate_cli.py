"""Public annotation arguments, bundled runtime and automatic continuation."""
import contextlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin import metahopper_pathways as backend
from bin._internal.metahopper_layout import bins_directory


class AnnotateCliTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.bins = self.root / 'genomes'
        self.bins.mkdir()
        (self.bins / 'Sodalis.fna').write_text('>contig1\nATGAAATAA\n')
        self.output = self.root / 'annotation'
        self.config = self.root / 'config.json'
        self.config.write_text(json.dumps({'bakta_db': 'database'}))
        self.args = ['-i', str(self.bins), '-o', str(self.output), '-c', str(self.config)]

    def error(self, args):
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as result:
            backend.main(args)
        self.assertNotEqual(result.exception.code, 0)
        return stderr.getvalue()

    def test_public_help_has_only_five_options_and_standard_help(self):
        script = backend.HERE / 'helper_scripts/metahopper_annotate.py'
        result = subprocess.run([sys.executable, str(script), '--help'], cwd=self.root,
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        options = set(re.findall(r'^  (-\w+)\b', result.stdout, re.M))
        self.assertEqual(options, {'-h', '-i', '-o', '-c', '-t', '-j'})
        self.assertIn('bundled PathwayGenie', result.stdout)
        self.assertIn('active Python environment', result.stdout)
        self.assertNotIn('--rank', result.stdout)

    def test_removed_flags_and_actions_are_rejected_before_output_is_created(self):
        removed = [('--rank', 'genus'), ('--bin-set', 'final'), ('--results-dir', 'results'),
                   ('--pathwaygenie-dir', 'installation'), ('--hmm-dir', 'hmms'),
                   ('--pathway-config', 'rules.json'), ('--conda-env', 'other'),
                   ('--bins-dir', 'bins'), ('--panel-only',), ('--force-overwrite',),
                   ('--input', 'bins'), ('--threads', '8'), ('--hmm', 'hmms'),
                   ('run',), ('import',), ('check',)]
        for extra in removed:
            with self.subTest(extra=extra):
                self.assertIn('unrecognized arguments', self.error(self.args + list(extra)))
                self.assertFalse(self.output.exists())

    def test_input_output_and_config_are_required(self):
        for index in (0, 2, 4):
            with self.subTest(option=self.args[index]):
                self.assertIn('required', self.error(self.args[:index] + self.args[index + 2:]))
        self.assertFalse(self.output.exists())

    def test_invalid_thread_and_job_counts_do_not_create_output(self):
        for extra in (['-t', '0'], ['-t', '-1'], ['-j', '0'], ['-t', '2', '-j', '3']):
            with self.subTest(extra=extra):
                self.assertIn('must be', self.error(self.args + extra))
                self.assertFalse(self.output.exists())

    def test_shared_config_cannot_redirect_bundled_resources_or_python(self):
        config = dict(bakta_db='database', annotation_metadata='codes.tsv',
                      bakta_args=['--skip-plot'], pathwaygenie_script='/missing/external.py',
                      pathwaygenie_hmm_dir='/missing/hmms', pathwaygenie_config='/missing/rules.json',
                      pathwaygenie_env='other', pathwaygenie_args=['--out', 'wrong'],
                      tools={'bakta': ['conda', 'run', '-n', 'bakta_env', 'bakta'],
                             'pathwaygenie': ['external-launcher']})
        self.config.write_text(json.dumps(config))
        with patch.object(backend, 'run_pathways', return_value={'status': 'completed'}) as run:
            self.assertEqual(backend.main(self.args + ['-t', '8', '-j', '2']), 0)
        root, found, rank, stage, threads, jobs = run.call_args.args
        prefix, hmm, rules, extra = backend.runtime_config(found, threads, jobs)
        bundled = backend.HERE / 'pathwaygenie'
        self.assertEqual(prefix, [sys.executable, str(bundled / 'PathwayGenie.py')])
        self.assertEqual(hmm, bundled / 'Pathway_Gene_HMMs')
        self.assertEqual(rules, bundled / 'pathwaygenie_config.json')
        self.assertEqual(extra, [])
        self.assertEqual(found['tools'], {'bakta': config['tools']['bakta']})
        self.assertEqual(found['bakta_db'], str(self.root / 'database'))
        self.assertEqual(found['annotation_metadata'], str(self.root / 'codes.tsv'))
        self.assertEqual(found['bakta_args'], ['--skip-plot'])
        self.assertEqual((root, rank, stage, threads, jobs), (self.output, 'curated', 'final', 8, 2))
        self.assertEqual(run.call_args.kwargs, {'report_directory': self.output})

    def test_repeated_command_reuses_input_snapshot_and_preserves_labels(self):
        (self.root / 'input_labels.json').write_text(json.dumps({'Sodalis': 'parent label'}))
        (self.bins / 'input_labels.json').write_text(json.dumps({'Sodalis': 'chosen label'}))
        with patch.object(backend, 'run_pathways', return_value={'status': 'completed'}) as run:
            self.assertEqual(backend.main(self.args), 0)
            snapshot = bins_directory(self.output, 'curated') / 'Sodalis.fasta'
            timestamp = snapshot.stat().st_mtime_ns
            self.assertEqual(backend.main(self.args), 0)
        self.assertEqual(snapshot.read_bytes(), (self.bins / 'Sodalis.fna').read_bytes())
        self.assertEqual(snapshot.stat().st_mtime_ns, timestamp)
        self.assertEqual(json.loads((self.output / 'input_labels.json').read_text()),
                         {'Sodalis': 'chosen label'})
        self.assertEqual(run.call_count, 2)
        (self.bins / 'Sodalis.fna').write_text('>changed\nATGTAA\n')
        self.assertIn('Genome inputs changed', self.error(self.args))
        self.assertEqual(snapshot.stat().st_mtime_ns, timestamp)

    def test_default_jobs_fit_small_thread_budgets_and_partial_runs_fail(self):
        with patch.object(backend, 'run_pathways', return_value={'status': 'partial'}) as run:
            for threads, jobs in ((1, 1), (2, 2), (16, 3)):
                with self.subTest(threads=threads):
                    self.assertEqual(backend.main(self.args + ['-t', str(threads)]), 1)
                    self.assertEqual(run.call_args.args[-2:], (threads, jobs))

    def test_invalid_config_and_non_genome_inputs_fail_clearly(self):
        for value in ('invalid JSON', '[]', '{"tools": []}'):
            with self.subTest(value=value):
                self.config.write_text(value)
                self.assertIn('ERROR:', self.error(self.args))
                self.assertFalse(self.output.exists())
        self.config.write_text('{}')
        (self.bins / 'Sodalis.fna').unlink()
        self.assertIn('Supply nonempty FASTA files', self.error(self.args))
        self.assertFalse(self.output.exists())


if __name__ == '__main__':
    unittest.main()
