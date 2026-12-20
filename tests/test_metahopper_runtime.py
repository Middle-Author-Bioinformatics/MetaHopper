"""Conda startup preserves arguments and runs before analysis dependencies load."""
from contextlib import redirect_stderr
from io import StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from helper_scripts._internal import metahopper_runtime as runtime

REPO = Path(__file__).resolve().parents[1]


class RuntimeTests(unittest.TestCase):
    def test_correct_environment_uses_current_python_without_relaunching(self):
        environment = dict(CONDA_PREFIX=sys.prefix, CONDA_DEFAULT_ENV='metahopper-lean',
                           **{runtime.ATTEMPTED: '1'})
        with patch.dict(os.environ, environment, clear=True), \
             patch.object(sys, 'argv', ['MetaHopper-supervised.py', '-1', 'reads.fq']), \
             patch.object(runtime.os, 'execvpe') as execute:
            runtime.ensure_environment()
        execute.assert_not_called()

    def test_base_relaunches_with_all_arguments_and_a_loop_guard(self):
        argv = ['MetaHopper-supervised.py', '-1', 'reads with spaces.fq', '-o', 'output', '--add-spades']
        with patch.dict(os.environ, {'CONDA_PREFIX': '/base', 'CONDA_DEFAULT_ENV': 'base'}, clear=True), \
             patch.object(sys, 'argv', argv), \
             patch.object(runtime.shutil, 'which', return_value='/conda/bin/conda'), \
             patch.object(runtime.os, 'execvpe') as execute, redirect_stderr(StringIO()):
            runtime.ensure_environment()
        executable, command, environment = execute.call_args.args
        self.assertEqual(executable, '/conda/bin/conda')
        self.assertEqual(command, [executable, 'run', '--no-capture-output', '-n', 'metahopper-lean',
                                   'python', str(Path(argv[0]).resolve()), *argv[1:]])
        self.assertEqual(environment[runtime.ATTEMPTED], '1')

    def test_failed_activation_stops_instead_of_relaunching_forever(self):
        with patch.dict(os.environ, {runtime.ATTEMPTED: '1'}, clear=True), \
             patch.object(sys, 'argv', ['MetaHopper-supervised.py', '-1', 'reads.fq']), \
             patch.object(runtime.os, 'execvpe') as execute, \
             self.assertRaisesRegex(SystemExit, 'did not start Python in metahopper-lean'):
            runtime.ensure_environment()
        execute.assert_not_called()

    def test_missing_conda_has_a_clear_error(self):
        with patch.dict(os.environ, {}, clear=True), \
             patch.object(sys, 'argv', ['MetaHopper-unsupervised.py', '-1', 'reads.fq']), \
             patch.object(runtime.shutil, 'which', return_value=None), \
             self.assertRaisesRegex(SystemExit, 'Conda not found'):
            runtime.ensure_environment()

    def test_help_and_version_do_not_need_conda(self):
        for flag in ('-h', '--help', '--help_all', '--help-all', '--version'):
            with self.subTest(flag=flag), patch.dict(os.environ, {}, clear=True), \
                 patch.object(sys, 'argv', ['MetaHopper-supervised.py', flag]), \
                 patch.object(runtime.shutil, 'which', side_effect=AssertionError('No Conda lookup')):
                runtime.ensure_environment()

    def test_both_entry_points_relaunch_before_imports_and_propagate_exit_status(self):
        with tempfile.TemporaryDirectory() as folder:
            conda = Path(folder) / 'fake conda'
            conda.write_text('#!/usr/bin/env python3\nimport json,os,sys\n'
                             'print(json.dumps(dict(arguments=sys.argv[1:],attempted=os.environ.get("_METAHOPPER_CONDA_ATTEMPTED"))))\n'
                             'raise SystemExit(23)\n')
            conda.chmod(0o755)
            environment = dict(os.environ, CONDA_EXE=str(conda))
            for name in ('CONDA_PREFIX', 'CONDA_DEFAULT_ENV', runtime.ATTEMPTED): environment.pop(name, None)
            for script in ('MetaHopper-supervised.py', 'MetaHopper-unsupervised.py'):
                with self.subTest(script=script):
                    # -S removes site packages: the bootstrap must precede numpy imports.
                    result = subprocess.run([sys.executable, '-S', str(REPO / script), '-1', 'input reads.fq', '-o', 'run'],
                                            env=environment, cwd=folder, capture_output=True, text=True, timeout=30)
                    self.assertEqual(result.returncode, 23, result.stderr)
                    record = json.loads(result.stdout)
                    self.assertEqual(record['arguments'], ['run', '--no-capture-output', '-n', 'metahopper-lean',
                                                            'python', str(REPO / script), '-1', 'input reads.fq', '-o', 'run'])
                    self.assertEqual(record['attempted'], '1')


if __name__ == '__main__': unittest.main()
