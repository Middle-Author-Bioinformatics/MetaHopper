import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin import metahopper_diagnostics as diagnostics
class DiagnosticTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.handle = io.StringIO()
        self.report = diagnostics.Report(self.handle, self.root, 5)

    def test_name_is_safe_and_repeated_reports_keep_previous_log(self):
        first, handle = diagnostics.new_log(self.root, '../../Jane Doe')
        with handle:
            handle.write('keep this report')
        second, handle = diagnostics.new_log(self.root, '../../Jane Doe')
        handle.close()
        self.assertEqual(first.parent, self.root)
        self.assertEqual(first.name, 'Jane_Doe_metahopper.log')
        self.assertTrue(second.name.endswith('_metahopper.log'))
        self.assertNotEqual(first, second)
        self.assertEqual(first.read_text(), 'keep this report')

    def test_failed_check_keeps_both_output_streams_and_allows_next_check(self):
        self.assertFalse(self.report.command('broken', [sys.executable, '-c',
            'import sys; print("stdout details"); print("stderr details", file=sys.stderr); sys.exit(3)']))
        self.assertTrue(self.report.command('next', [sys.executable, '-c', 'print("continued")']))
        self.assertEqual(self.report.results, [('broken', 'FAIL'), ('next', 'PASS')])
        for text in ('stdout details', 'stderr details', 'Exit code: 3', 'continued'):
            self.assertIn(text, self.handle.getvalue())

    def test_timeout_is_reported_and_next_check_still_runs(self):
        self.report.timeout = 0.1
        self.assertFalse(self.report.command('hung', [sys.executable, '-c', 'import time; time.sleep(60)']))
        self.report.timeout = 5
        self.assertTrue(self.report.command('next', [sys.executable, '-c', 'print("alive")']))
        self.assertIn('timed out', self.handle.getvalue())

    def test_wrong_checkm_interface_is_failure_even_with_zero_exit_code(self):
        self.assertFalse(self.report.command('interface', [sys.executable, '-c', 'print("predict")'],
                                             required=('--reduced_tree', '--tab_table')))
        self.assertIn('Required interface options missing', self.handle.getvalue())

    def test_missing_malformed_and_wrong_shape_configs_have_clear_errors(self):
        path = self.root / 'config.json'
        self.assertEqual(diagnostics.read_config(path, self.report), {})
        for text in ('invalid json', '[]', '{"tools": []}', '{"tools":{"checkm":"checkm"}}'):
            path.write_text(text)
            self.assertEqual(diagnostics.read_config(path, self.report), {})
        self.assertEqual(len(self.report.results), 5)
        self.assertTrue(all(status == 'FAIL' for _, status in self.report.results))

    def test_database_paths_resolve_relative_to_config_and_empty_files_fail(self):
        for relative in ('nr.dmnd', 'taxonomy/nodes.dmp', 'taxonomy/names.dmp', 'phylo/file', 'bakta/file'):
            path = self.root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('fixture')
        config = {'diamond_db': 'nr.dmnd', 'taxdump': 'taxonomy', 'phyloflash_db': 'phylo', 'bakta_db': 'bakta'}
        paths = diagnostics.check_paths(config, self.root / 'config.json', self.report)
        self.assertEqual(paths['diamond_db'], self.root / 'nr.dmnd')
        self.assertTrue(all(status == 'PASS' for _, status in self.report.results))
        (self.root / 'nr.dmnd').write_text('')
        diagnostics.check_paths(config, self.root / 'config.json', self.report)
        self.assertIn(('diamond_db', 'FAIL'), self.report.results)

    def test_checkm_probe_uses_registered_or_environment_path_without_modifying_registration(self):
        package = self.root / 'checkm'
        package.mkdir()
        (package / '__init__.py').write_text('')
        database = self.root / 'database'
        (database / 'hmms').mkdir(parents=True)
        (database / 'hmms/checkm.hmm').write_text('marker fixture')
        registration = package / 'DATA_CONFIG'
        original = json.dumps({'dataRoot': str(database)})
        registration.write_text(original)
        env = dict(os.environ, PYTHONPATH=str(self.root))
        env.pop('CHECKM_DATA_PATH', None)
        command = [sys.executable, '-c', diagnostics.CHECKM_PROBE]
        result = subprocess.run(command, env=env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(registration.read_text(), original)
        env['CHECKM_DATA_PATH'] = str(self.root / 'missing')
        result = subprocess.run(command, env=env, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('directory is missing', result.stderr)
        self.assertEqual(registration.read_text(), original)

    def test_phyloflash_database_option_precedes_immediate_environment_check(self):
        from types import SimpleNamespace
        args = SimpleNamespace(name='Test', config=self.root / 'config.json', main_env='metahopper-lean')
        with patch.object(diagnostics, 'read_config', return_value={}), \
             patch.object(diagnostics, 'check_paths', return_value={'phyloflash_db': self.root}), \
             patch.object(self.report, 'command') as command:
            diagnostics.collect(args, self.report)
        calls = [c.args[1] for c in command.call_args_list if c.args[0] == 'phyloFlash dependencies']
        self.assertEqual(len(calls), 1)
        self.assertLess(calls[0].index('-dbhome'), calls[0].index('-check_env'))

    def test_pathway_probe_uses_bundled_runtime_without_annotation_cli_actions(self):
        from types import SimpleNamespace
        from bin import metahopper_pathways, metahopper_annotate
        args = SimpleNamespace(name='Test', config=self.root / 'config.json', main_env='metahopper-lean')
        args.config.write_text(json.dumps({'bakta_db': 'database', 'pathwaygenie_env': 'old',
                                          'tools': {'pathwaygenie': ['old'], 'bakta': ['bakta']}}))
        with patch.object(diagnostics, 'read_config', return_value={}), \
             patch.object(diagnostics, 'check_paths', return_value={}), \
             patch.object(self.report, 'command') as command:
            diagnostics.collect(args, self.report)
        calls = [c.args[1] for c in command.call_args_list if c.args[0] == 'PathwayGenie panel and dependencies']
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0][-4:], ['-c', diagnostics.PATHWAY_PROBE, str(diagnostics.HERE), str(args.config)])
        with patch.object(sys, 'argv', ['-c', str(diagnostics.HERE), str(args.config)]), \
             patch.object(metahopper_pathways, 'preflight_runtime', return_value=(['python', 'bundled.py'], 'hmms', 'rules', [])) as preflight, \
             patch.object(metahopper_annotate, 'validate_config') as bakta:
            exec(diagnostics.PATHWAY_PROBE, {})
        config = preflight.call_args.args[0]
        self.assertNotIn('pathwaygenie_env', config)
        self.assertEqual(config['tools'], {'bakta': ['bakta']})
        bakta.assert_called_once_with(config)

    def test_v2_adds_interface_and_cpu_probes_without_running_analysis(self):
        from types import SimpleNamespace
        args = SimpleNamespace(name='Test', config=self.root/'config.json', main_env='metahopper-lean', v2=True)
        config = {'tools': {tool: ['conda','run','-n',env,exe] for tool,env,exe in
                           [('comebin','mh-comebin','run_comebin.sh'),('vamb','mh-taxvamb','vamb')]}}
        with patch.object(diagnostics,'read_config',return_value=config), \
             patch.object(diagnostics,'check_paths',return_value={}), \
             patch.object(self.report,'command') as command:
            diagnostics.collect(args,self.report)
        probes = {c.args[0]:c.args[1] for c in command.call_args_list}
        self.assertIn('Curation workflow interfaces',probes)
        self.assertIn('comebin CPU dependencies',probes)
        self.assertIn('vamb CPU dependencies',probes)
        self.assertIn('mh-comebin',probes['comebin CPU dependencies'])
        self.assertNotIn('MetaHopperV2.py',str(probes))

    def test_runner_writes_summary_and_log_even_when_collection_fails(self):
        with patch.object(diagnostics, 'collect', side_effect=ValueError('broken setup')):
            result = diagnostics.main(['--name', 'Jane Doe', '--output-dir', str(self.root)])
        self.assertEqual(result, 1)
        text = (self.root / 'Jane_Doe_metahopper.log').read_text()
        self.assertIn('broken setup', text)
        self.assertIn('SUMMARY', text)
        self.assertIn('1 FAIL', text)


if __name__ == '__main__':
    unittest.main()
