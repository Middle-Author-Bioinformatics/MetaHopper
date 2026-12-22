"""Exercise the public GToTree helper with a native-CLI stand-in."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from bin import metahopper_phylogeny as phylogeny

HELPER = Path(__file__).resolve().parents[1] / 'helper_scripts/metahopper_phylogeny.py'
FAKE = r'''
import glob
import json
import os
from pathlib import Path
import sys
args = sys.argv[1:]
if args == ['--version']:
    print(os.environ.get('GTT_VERSION', 'GToTree v2.0.0'))
    raise SystemExit(0)
out = Path(args[args.index('-o') + 1])
out.mkdir(parents=True, exist_ok=True)
patterns = args[args.index('-f') + 1:args.index('-H')]
files = sorted(p for pattern in patterns for p in glob.glob(pattern))
(out / 'observed.json').write_text(json.dumps({'args': args, 'files': files}))
code = int(os.environ.get('GTT_EXIT', '0'))
if not code and not os.environ.get('GTT_NO_TREE'):
    (out / (out.name + '.tre')).write_text('(bin:0.1,reference:0.2);\n')
raise SystemExit(code)
'''


class PhylogenyTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.genomes = self.root / 'genomes [bins and references]'
        self.genomes.mkdir()
        (self.genomes / 'bin.fasta').write_text('>contig\nACGT\n')
        with gzip.open(self.genomes / 'reference.fna.gz', 'wt') as handle:
            handle.write('>reference\nACGT\n')
        (self.genomes / 'protein.faa').write_text('>protein\nMKT\n')
        launcher = self.root / 'gtotree'
        launcher.write_text('#!' + sys.executable + '\n' + FAKE)
        launcher.chmod(0o755)
        self.env = dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ['PATH'])
        self.out = self.root / 'phylogeny'

    def run_helper(self, *extra, env=None):
        return subprocess.run([str(HELPER), '-i', str(self.genomes), '-o', str(self.out), *extra],
                              cwd=self.root, env=dict(self.env, **(env or {})),
                              capture_output=True, text=True, timeout=30)

    def test_public_executable_preserves_supplied_genomes_and_cpu_budget(self):
        result = self.run_helper('-t', '7')
        self.assertEqual(result.returncode, 0, result.stderr)
        observed = json.loads((self.out / 'observed.json').read_text())
        self.assertEqual([Path(p).name for p in observed['files']], ['bin.fasta', 'reference.fna.gz'])
        args = observed['args']
        self.assertEqual(args[args.index('-H') + 1], 'Bacteria')
        self.assertEqual(args[args.index('-j') + 1], '7')
        self.assertEqual(args[args.index('-M') + 1], '1')
        self.assertFalse(set(args) & {'-w', '-a', '-D', '-F'})
        self.assertIn(str(self.out / 'phylogeny.tre'), result.stdout)

    def test_custom_marker_and_config_prefix(self):
        hmm = self.root / 'custom markers.hmm'
        hmm.write_text('test HMM path forwarding')
        config = self.root / 'config.json'
        config.write_text(json.dumps({'tools': {'gtotree': [sys.executable, str(self.root / 'gtotree')]}}))
        result = self.run_helper('-H', str(hmm), '-c', str(config))
        self.assertEqual(result.returncode, 0, result.stderr)
        args = json.loads((self.out / 'observed.json').read_text())['args']
        self.assertEqual(args[args.index('-H') + 1], str(hmm.resolve()))

    def test_resume_is_explicit_and_preserves_partial_files(self):
        self.out.mkdir()
        sentinel = self.out / 'partial-output'
        sentinel.write_text('keep')
        result = self.run_helper()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('--resume', result.stderr)
        result = self.run_helper('--resume')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(sentinel.read_text(), 'keep')
        self.assertIn('-R', json.loads((self.out / 'observed.json').read_text())['args'])

    def test_input_validation_and_output_safety(self):
        (self.genomes / 'bin.fa').write_text('>duplicate\nACGT\n')
        with self.assertRaisesRegex(ValueError, 'distinct'):
            phylogeny.genome_inputs(self.genomes)
        (self.genomes / 'bin.fa').unlink()
        (self.genomes / 'reference.fna.gz').unlink()
        with self.assertRaisesRegex(ValueError, 'at least two'):
            phylogeny.genome_inputs(self.genomes)
        (self.genomes / 'reference.fa').touch()
        with self.assertRaisesRegex(ValueError, 'Empty'):
            phylogeny.genome_inputs(self.genomes)
        (self.genomes / 'reference.fa').write_text('>reference\nACGT\n')
        self.out = self.root
        result = self.run_helper()
        self.assertIn('does not contain', result.stderr)
        self.assertTrue((self.genomes / 'bin.fasta').exists())

    def test_bad_config_and_old_gtotree_are_clear_errors(self):
        config = self.root / 'config.json'
        for value in ([], {'tools': []}, {'tools': {'gtotree': 'gtotree'}},
                      {'tools': {'gtotree': ['/definitely/missing/gtotree']}}):
            config.write_text(json.dumps(value))
            result = self.run_helper('-c', str(config))
            self.assertNotEqual(result.returncode, 0)
            self.assertNotIn('Traceback', result.stderr)
        result = self.run_helper(env={'GTT_VERSION': 'GToTree v1.8.16'})
        self.assertIn('requires GToTree 2', result.stderr)
        self.assertFalse(self.out.exists())

    def test_external_failure_preserves_outputs_and_missing_tree_is_not_success(self):
        result = self.run_helper(env={'GTT_EXIT': '7'})
        self.assertEqual(result.returncode, 7)
        self.assertTrue((self.out / 'observed.json').exists())
        self.assertIn('gtotree-runlog.txt', result.stderr)
        result = self.run_helper('--resume', env={'GTT_NO_TREE': '1'})
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('without a tree', result.stderr)


if __name__ == '__main__':
    unittest.main()
