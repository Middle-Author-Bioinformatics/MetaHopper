"""Both active commands expose the same shared options and reject unsupported flags."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from helper_scripts._internal import metahopper_pipeline as pipeline
from helper_scripts._internal import metahopper_v2 as supervised

REPO = Path(__file__).resolve().parents[1]
REMOVED = {
    '--from-run': ['/missing/source'],
    '--assembly-graph': ['assembly.gfa'],
    '--no-host': [], '--host-cache-dir': ['/tmp/cache'], '--host-keep-orphans': [],
    '--no-kraken2': [], '--kraken2-confidence': ['0.2'], '--binning-device': ['cuda'],
    '--rescue-coding-density': ['0.5'], '--no-rescue-eukarya': [], '--prefilter-audit': ['1'],
    '--mode': ['bold'],
}


class PipelineCLITests(unittest.TestCase):
    def help_output(self, parser, flag):
        output = StringIO()
        with redirect_stdout(output), self.assertRaises(SystemExit) as stopped:
            parser.parse_args([flag])
        self.assertEqual(stopped.exception.code, 0)
        return output.getvalue()

    def test_normal_help_and_help_all_are_the_same_complete_reference(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            output = self.help_output(parser, '--help')
            self.assertEqual(output, self.help_output(parser, '--help_all'))
            self.assertEqual(output, self.help_output(parser, '--help-all'))
            for flag in parser._option_string_actions:
                self.assertIn(flag, output)
            self.assertIn('--assembly', output)
            self.assertIn('--qc-min-length', output)
            self.assertIn('--skip-phyloflash', output)
            self.assertIn('none skips all binning', ' '.join(output.split()))
            self.assertIn('spraynpray makes genus-level', ' '.join(output.split()))
            self.assertNotIn('[inactive]', output)
            self.assertNotIn('[unavailable]', output)

    def test_shared_flags_have_identical_definitions(self):
        def shared_options(parser):
            return {flag: action for group in parser._action_groups
                    if 'workflow only' not in group.title
                    for action in group._group_actions for flag in action.option_strings}
        first = shared_options(pipeline.argument_parser())
        second = shared_options(supervised.parser())
        self.assertEqual(first.keys(), second.keys())
        for flag in first:
            with self.subTest(flag=flag):
                for name in ('dest', 'type', 'choices', 'nargs', 'const', 'help'):
                    if name == 'type' and flag in ('--binarena-kmers', '--binarena-methods'):
                        self.assertEqual(first[flag].type('4,5'), second[flag].type('4,5'))
                    else:
                        self.assertEqual(getattr(first[flag], name), getattr(second[flag], name))
                if flag not in ('--binning', '--checkm'):
                    self.assertEqual(first[flag].default, second[flag].default)
        self.assertEqual(first['--binning'].default, list(pipeline.DEFAULT_BINNING))
        self.assertEqual(second['--binning'].default, list(pipeline.DEFAULT_BINNING))
        self.assertIn('comebin and taxvamb are opt-in', second['--binning'].help)
        self.assertTrue(first['--checkm'].default)
        self.assertTrue(second['--checkm'].default)

    def test_explicit_binning_choices_lists_and_metabat_alias_in_both_workflows(self):
        cases = [(['none'], []), (['all'], list(pipeline.BINNING_METHODS)),
                 (['spraynpray'], ['spraynpray']), (['metabat'], ['metabat2']),
                 (['metabat,spraynpray'], ['metabat2', 'spraynpray']),
                 (['metabat2', 'spraynpray'], ['metabat2', 'spraynpray']),
                 (['metabat,metabat2', 'taxvamb'], ['metabat2', 'taxvamb'])]
        for parser in (pipeline.argument_parser(), supervised.parser()):
            for values, expected in cases:
                with self.subTest(workflow=parser.description, values=values):
                    self.assertEqual(parser.parse_args(['--binning', *values]).binning, expected)
            for value in ('none,metabat', 'none,all', 'metabat,missing', 'metabat,'):
                with self.subTest(value=value), redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
                    parser.parse_args(['--binning', value])
                self.assertEqual(stopped.exception.code, 2)

    def test_initial_megahit_kmers_and_optional_kraken_are_shared(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            args = parser.parse_args(['--megahit-kmers', '21,41,61,81,99,119,141',
                                      '--kraken2-db', '/full/preformatted/db'])
            self.assertEqual(args.megahit_kmers, [21, 41, 61, 81, 99, 119, 141])
            self.assertEqual(args.kraken2_profile_db, '/full/preformatted/db')
            self.assertIsNone(parser.parse_args([]).kraken2_profile_db)
            for value in ('14', '16', '257', '21,21', '41,21', '21,51', '21,no', '21,', ''):
                with self.subTest(value=value), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    parser.parse_args(['--megahit-kmers', value])

    def test_spades_is_opt_in_and_scg_settings_are_shared(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            args=parser.parse_args([])
            self.assertFalse(args.add_spades)
            self.assertEqual(args.reassemble_categories,'all')
            self.assertEqual(args.max_bin_mbp,0)
            self.assertTrue(parser.parse_args(['--add-spades']).add_spades)
            args=parser.parse_args(['--skip-reassembly','--scg-hmm','/reference/SCG.hmm'])
            self.assertFalse(args.add_spades);self.assertEqual(args.scg_hmm,'/reference/SCG.hmm')
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                parser.parse_args(['--add-spades','--skip-reassembly'])

    def test_omitting_custom_kmers_preserves_old_assembly_checkpoint_context(self):
        args = pipeline.argument_parser().parse_args([])
        config = {'tools': {'megahit': [sys.executable]}}
        original = pipeline.checkpoint_context(args, config)['assembly']
        self.assertEqual(set(original), {'min_contig_len', 'tool'})
        args.megahit_kmers = [21, 41, 61]
        self.assertEqual(pipeline.checkpoint_context(args, config)['assembly']['megahit_kmers'], [21, 41, 61])
        args.assembly = '/supplied/assembly.fa'
        self.assertNotIn('megahit_kmers', pipeline.checkpoint_context(args, config)['assembly'])

    def test_custom_megahit_kmers_reach_only_initial_assembly_command(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            args = pipeline.argument_parser().parse_args(['--megahit-kmers', '21,41,61', '--min-contig-len', '15'])
            calls = []
            class Runner:
                def run(self, tool, values, label):
                    calls.append((tool, values, label))
                    out = Path(values[values.index('-o') + 1]); out.mkdir(parents=True)
                    (out / 'final.contigs.fa').write_text('>k61_1\n' + 'ACGT' * 10 + '\n')
            from helper_scripts._internal.metahopper_state import Checkpoints
            from helper_scripts._internal.metahopper_reads import ReadSet
            with patch.object(pipeline, 'stage_megahit_graph', return_value=False):
                pipeline.stage_assembly(Runner(), args, root, ReadSet(singles=('single.fq',)), Checkpoints(root, log=lambda _: None))
            self.assertEqual(calls[0][0], 'megahit')
            values = calls[0][1]
            self.assertEqual(values[values.index('--k-list') + 1], '21,41,61')
            self.assertEqual(values[values.index('-r') + 1], 'single.fq')

    def test_assembly_is_a_valid_input_without_reads_and_read2_requires_read1(self):
        args = pipeline.parse_args(['--assembly', 'contigs.fasta', '-o', 'output', '-c', 'config'])
        self.assertIsNone(args.read1)
        self.assertEqual(args.assembly, 'contigs.fasta')
        with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
            pipeline.parse_args(['--assembly', 'contigs.fasta', '-2', 'R2.fq', '-o', 'output', '-c', 'config'])
        self.assertNotEqual(stopped.exception.code, 0)

    def test_removed_controls_and_abbreviations_are_rejected_in_both_workflows(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            output = self.help_output(parser, '--help')
            for flag, values in REMOVED.items():
                with self.subTest(flag=flag, workflow=parser.description):
                    self.assertNotIn(flag, output)
                    with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
                        parser.parse_args([flag, *values])
                    self.assertEqual(stopped.exception.code, 2)
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
                parser.parse_args(['--qc-min', '75'])
            self.assertEqual(stopped.exception.code, 2)

    def test_retired_per_bin_refinement_and_expansion_flags_are_rejected(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            for flag in ('--target-coverage','--min-retained','--max-length-inflation','--bounded-kmer-walk'):
                with self.subTest(flag=flag), redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                    parser.parse_args([flag,'1'])

    def test_unsupervised_stage_flags_cannot_be_silently_accepted_by_supervised(self):
        flags = {'--ranks': ['genus'], '--annotate': ['bakta'], '--pathways': ['pathwaygenie'],
                 '--skip-report': [], '--force-overwrite': [],
                 '--inspect': ['all'], '--report-max-points': ['50']}
        with patch.object(supervised, 'run', side_effect=AssertionError('Must reject before running')):
            for flag, values in flags.items():
                with self.subTest(flag=flag), redirect_stderr(StringIO()), self.assertRaises(SystemExit) as stopped:
                    supervised.cli([flag, *values])
                self.assertEqual(stopped.exception.code, 2)
        output = self.help_output(pipeline.argument_parser(), '--help')
        self.assertIn('unsupervised workflow only', output)
        for flag in flags:
            self.assertIn(flag, output)

    def test_resume_and_import_reject_initial_setting_overrides_explicitly(self):
        with self.assertRaisesRegex(SystemExit, 'reuses saved initial-analysis settings'):
            supervised.cli(['--resume', '/missing/run', '--qc-min-length', '75'])
        with self.assertRaisesRegex(SystemExit, 'inherits saved QC/taxonomy settings'):
            supervised.cli(['--resume', '/missing/source', '-o', '/missing/output',
                            '-c', '/missing/config', '--no-merge-reads'])
        with self.assertRaisesRegex(SystemExit, 'accepts only'):
            supervised.cli(['--refresh-report', '/missing/run', '--memory', '50'])

    def test_unsupervised_resume_ignores_all_read_flag_forms_and_keeps_saved_inputs(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            saved = dict(read1='/saved/R1.fq.gz', read2='/saved/R2.fq.gz',
                         config='/saved/config.json', threads=2, memory=8)
            manifest = root / 'run.json'
            manifest.write_text(json.dumps({'arguments': saved}))
            original = manifest.read_bytes()
            for flags in (['-1', '/missing/R1'], ['-2', '/missing/R2'],
                          ['-1', '/missing/R1', '-2', '/missing/R2'],
                          ['--read1=/missing/R1', '--read2=/missing/R2'],
                          ['-1/missing/R1', '-2/missing/R2']):
                with self.subTest(flags=flags), redirect_stdout(StringIO()) as output:
                    args = pipeline.parse_args(['--resume', folder, '-t', '4', *flags])
                self.assertEqual((args.read1, args.read2), (saved['read1'], saved['read2']))
                self.assertEqual(args.config, saved['config'])
                self.assertEqual((args.threads, args.memory), (4, 8))
                self.assertIn('ignoring supplied read flags; reusing saved reads', output.getvalue())
                self.assertEqual(manifest.read_bytes(), original)
            saved.update(read1=None, read2=None, assembly='/saved/assembly.fasta')
            manifest.write_text(json.dumps({'arguments': saved}))
            with redirect_stdout(StringIO()):
                args = pipeline.parse_args(['--resume', folder, '-2', '/missing/R2'])
            self.assertIsNone(args.read1)
            self.assertIsNone(args.read2)
            self.assertEqual(args.assembly, saved['assembly'])

    def test_shared_processing_defaults_preserve_existing_sampling(self):
        for parser in (pipeline.argument_parser(), supervised.parser()):
            for flags in ([], ['--rescue-eukarya']):
                args = parser.parse_args(flags)
                self.assertTrue(args.rescue_eukarya)
                self.assertEqual(args.rescue_coding_density, .4)
                self.assertEqual(args.prefilter_audit, .02)
                self.assertFalse(hasattr(args, 'kraken2_db'))
                self.assertFalse(hasattr(args, 'kraken2_confidence'))
                self.assertFalse(hasattr(args, 'assembly_graph'))
                self.assertFalse(args.host_keep_orphans)
                self.assertIsNone(args.host_cache_dir)
                self.assertEqual(args.binning_device, 'cpu')

    def test_only_two_active_root_commands_and_deprecated_launchers_still_work(self):
        self.assertEqual({p.name for p in REPO.glob('MetaHopper*.py')},
                         {'MetaHopper-supervised.py', 'MetaHopper-unsupervised.py'})
        with tempfile.TemporaryDirectory() as folder:
            for old, replacement in (('MetaHopper.py', 'MetaHopper-unsupervised.py'),
                                     ('MetaHopperV2.py', 'MetaHopper-supervised.py')):
                result = subprocess.run([sys.executable, str(REPO / 'deprecated' / old), '--help'],
                                        cwd=folder, capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(replacement, result.stderr)
                self.assertIn('--qc-min-length', result.stdout)
            for script in ('MetaHopper-supervised.py', 'MetaHopper-unsupervised.py'):
                # Direct invocation also verifies the active commands retain executable permissions.
                result = subprocess.run([str(REPO / script), '--help_all'], cwd=folder,
                                        capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stderr, '')
                self.assertIn('--assembly', result.stdout)
                self.assertNotIn('--assembly-graph', result.stdout)


if __name__ == '__main__':
    unittest.main()
