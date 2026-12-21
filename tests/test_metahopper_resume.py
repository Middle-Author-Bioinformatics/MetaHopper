"""Completion/retry regressions using tiny files and simulated external tools."""
import argparse
from collections import Counter
import contextlib
import csv
import io
import json
import re
import sys
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from bin._internal import metahopper_pipeline as pipeline
from bin._internal.metahopper_state import Checkpoints, output_lock, fingerprint


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


class StateTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.root = Path(self.temp.name)
        self.source = write(self.root / 'input', 'input')
        self.output = write(self.root / 'output', 'output')

    def tearDown(self): self.temp.cleanup()

    def state(self, **kwargs): return Checkpoints(self.root, log=lambda _: None, **kwargs)

    def complete(self, state):
        self.assertIsNone(state.get('test', inputs=[self.source], required=[self.output]))
        state.done('test', [self.output])

    def test_only_matching_success_with_intact_outputs_is_reused(self):
        state = self.state(); self.complete(state)
        self.assertIsNotNone(self.state().get('test', inputs=[self.source], required=[self.output]))
        write(self.output, 'truncated')
        self.assertIsNone(self.state().get('test', inputs=[self.source], required=[self.output]))

    def test_changed_inputs_options_and_force_invalidate_completion(self):
        self.complete(self.state())
        self.assertIsNone(self.state().peek('test', inputs=[self.source], options={'new': True}))
        self.assertIsNone(self.state(force=True).peek('test', inputs=[self.source]))
        write(self.source, 'different input')
        self.assertIsNone(self.state().peek('test', inputs=[self.source]))

    def test_running_and_failed_steps_are_retryable_and_visible_at_root(self):
        state = self.state(); state.get('test', inputs=[self.source])
        self.assertEqual(json.loads((self.root / 'pipeline_status.json').read_text())['current_step'], 'test')
        state = self.state()
        self.assertEqual(state.status['steps']['test']['status'], 'interrupted')
        self.assertIsNone(state.get('test', inputs=[self.source]))
        state.fail(error='simulated failure')
        self.assertEqual(state.status['steps']['test']['status'], 'failed')
        self.assertIsNone(self.state().peek('test', inputs=[self.source]))
        self.assertIn('simulated failure', (self.root / 'pipeline.log').read_text())

    def test_corrupt_marker_and_directory_alone_never_prove_completion(self):
        self.assertIsNone(self.state().peek('test', inputs=[self.source], required=[self.output]))
        write(self.root / 'work/checkpoints/test.json', 'broken json')
        self.assertIsNone(self.state().peek('test', inputs=[self.source], required=[self.output]))

    def test_an_active_output_directory_cannot_be_written_by_a_second_run(self):
        with output_lock(self.root):
            with self.assertRaises(RuntimeError), output_lock(self.root): pass
        with output_lock(self.root): pass

    def test_old_success_marker_requires_saved_compatible_context(self):
        marker = write(self.root / 'work/checkpoints/test.json', json.dumps({'files': [str(self.output)]}))
        self.assertIsNone(self.state().peek('test', inputs=[self.source]))
        state = self.state(contexts={'test': {'mode': 1}}, previous_contexts={'test': {'mode': 1}})
        self.assertIsNotNone(state.get('test', inputs=[self.source]))
        self.assertIn('signature', json.loads(marker.read_text()))

    def test_inspection_reuses_success_and_force_bypasses_the_tree_cache(self):
        write(self.root / 'final/assembly/consolidated_contigs.fasta', '>c1\n' + 'A'*1000 + '\n')
        write(self.root / 'final/classification/contig_classification.tsv', 'contig\nc1\n')
        calls = []
        def inspect(root, **kwargs):
            calls.append(kwargs['force'])
            result = dict(errors=[], trees=[])
            write(root / 'inspection/inspection.json', json.dumps(result))
            return result
        module = argparse.Namespace(inspect_run=inspect)
        spec = argparse.Namespace(loader=argparse.Namespace(exec_module=lambda _: None))
        args = argparse.Namespace(inspect='all', references=None, threads=1, force_overwrite=False)
        with patch('importlib.util.spec_from_file_location', return_value=spec), \
                patch('importlib.util.module_from_spec', return_value=module), contextlib.redirect_stdout(io.StringIO()):
            state = self.state()
            pipeline.stage_inspect(args, self.root, 'genus', [self.source], state)
            pipeline.stage_inspect(args, self.root, 'genus', [self.source], state)
            args.force_overwrite = True
            pipeline.stage_inspect(args, self.root, 'genus', [self.source], self.state(force=True))
        self.assertEqual(calls, [False, True])


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(); self.root = Path(self.temp.name)
        self.out = self.root / 'run'
        self.raw = write(self.root / 'reads.fastq', '@read\nACGT\n+\nIIII\n')
        self.assembly = write(self.root / 'assembly.fasta', '>c1\n' + 'A' * 1000 + '\n>c2\n' + 'G' * 1000 + '\n')
        database = write(self.root / 'nr.dmnd', 'fake database')
        taxdump = self.root / 'taxdump'
        write(taxdump / 'nodes.dmp', 'fixture'); write(taxdump / 'names.dmp', 'fixture')
        self.hmm = write(self.root / 'SCG.hmm', 'HMMER3/f\nNAME marker1\nACC SCG1\nGA 20 20\n//\n')
        self.config = write(self.root / 'config.json', json.dumps({'diamond_db': str(database), 'taxdump': str(taxdump)}))
        self.tokens = ['-1', str(self.raw), '--assembly', str(self.assembly), '-o', str(self.out), '-c', str(self.config),
                       '--prefilter', 'none', '--skip-phyloflash', '--inspect', 'off', '--ranks', 'phylum,genus',
                       '--min-bin-length', '1000', '--checkm', '--binning', 'spraynpray', '--scg-hmm', str(self.hmm), '--add-unicycler']
        self.counts = Counter(); self.fail_tool = None; self.fail_label = None
        self.real_validate = pipeline.validate
        self.patches = [patch.object(pipeline, 'validate'), patch.object(pipeline, 'Taxonomy', return_value=object()),
                        patch.object(pipeline.Runner, 'run', self.run_tool),
                        patch.object(pipeline, 'stream_mapping', side_effect=self.mapping),
                        patch.object(pipeline.tb, 'classify_hits', side_effect=self.votes),
                        patch.object(pipeline.tb, 'ordinate', side_effect=self.ordinate)]
        for item in self.patches: item.start()

    def tearDown(self):
        for item in reversed(self.patches): item.stop()
        self.temp.cleanup()

    def execute(self, extra=(), resume=False):
        tokens = ['--resume', str(self.out)] if resume else self.tokens
        with contextlib.redirect_stdout(io.StringIO()): pipeline.cli(tokens + list(extra))

    def use_assembly_only(self):
        self.tokens = self.tokens[2:]  # Remove this fixture's -1 and FASTQ path.
        self.tokens.remove('--skip-phyloflash')

    def run_tool(self, tool, arguments, label, **kwargs):
        self.counts[tool] += 1
        if tool == 'diamond' and arguments[0] == 'blastp':
            db = str(arguments[arguments.index('--db') + 1])
            self.counts['diamond_reduced' if 'matched_nr' in db else 'diamond_nr'] += 1
        if tool == self.fail_tool or label == self.fail_label:
            self.fail_tool = None; self.fail_label = None
            raise RuntimeError('Simulated ' + tool + ' failure')
        args = list(map(str, arguments))
        def value(flag): return Path(args[args.index(flag) + 1])
        if tool == 'fastp':
            import gzip
            path = value('-o'); path.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(path, 'wt') as handle: handle.write('@read\n' + 'ACGT' * 20 + '\n+\n' + 'I' * 80 + '\n')
            write(value('--json'), '{}\n'); write(value('--html'), 'fixture\n')
        elif tool == 'diamond' and args[0] == 'blastp':
            proteins = [name.split()[0] for name, _ in pipeline.fasta(value('--query'))]
            fields = args[args.index('--outfmt') + 2:]
            extra = (['2'] if 'staxids' in fields else []) + (['MMMM'] if 'full_sseq' in fields else [])
            write(value('--out'), ''.join('\t'.join([protein, 'ref1', '98', '4', '1e-20', '100', *extra])+'\n' for protein in proteins))
        elif tool == 'diamond' and args[0] == 'makedb':
            write(value('--db'), 'synthetic subset database')
        elif tool == 'hmmsearch':
            write(value('--domtblout'), '# No synthetic marker hits\n')
        elif tool == 'prodigal':
            seqs = pipeline.load_sequences(value('-i'))
            write(value('-a'), ''.join(f'>{cid}_1 # 1 # 900 # 1 # ID=x\nMMMM\n' for cid in seqs))
            write(value('-o'), '##gff-version 3\n')
        elif tool == 'unicycler':
            sequence = 'A' * 1000 + 'G' * 1000
            write(value('-o') / 'assembly.fasta', '>1\n' + sequence + '\n')
            write(value('-o') / 'assembly.gfa', 'S\t1\t' + sequence + '\n')
        elif tool == 'minimap2':
            source = pipeline.load_sequences(Path(args[-1]))
            write(kwargs['stdout'], ''.join(f'{cid}\t{len(seq)}\t0\t{len(seq)}\t+\ttarget\t2000\t0\t{len(seq)}\t{len(seq)}\t{len(seq)}\t60\n'
                                            for cid, seq in source.items()))
        elif tool == 'checkm':
            ids = sorted(path.stem for path in Path(args[-2]).glob('*.fasta'))
            write(value('-f'), 'Bin Id\tCompleteness\tContamination\tStrain heterogeneity\n' +
                  ''.join(f'{cid}\t95\t1\t0\n' for cid in ids))
        elif tool == 'quast':
            records = pipeline.load_sequences(Path(args[0]))
            lengths = sorted((len(seq) for seq in records.values()), reverse=True)
            total = sum(lengths); running = 0
            for l50, n50 in enumerate(lengths, 1):
                running += n50
                if running >= total / 2: break
            metrics = {'# contigs': len(lengths), 'Total length': total, 'Largest contig': max(lengths),
                       'N50': n50, 'L50': l50, 'GC (%)': 100 * sum(s.count('G') + s.count('C') for s in records.values()) / total}
            write(value('-o') / 'report.tsv', 'Assembly\tfixture\n' + ''.join(f'{key}\t{val}\n' for key,val in metrics.items()))

    def mapping(self, runner, assembly, reads, threads, label, **kwargs):
        self.counts[label] += 1
        seqs = pipeline.load_sequences(assembly)
        pools = kwargs.get('pools')
        if pools:
            for name in set(kwargs['contig_bins'].values()):
                pools.counts[name] = 4; pools.bases[name] = 4000
                write(pools.directory / (name + '.SE.fq.gz'), 'fixture reads')
        result=({cid:2.0 for cid in seqs},{})
        return result+({cid:1.0 for cid in seqs},) if kwargs.get('breadth') else result

    def votes(self, *args):
        self.counts['votes'] += 1
        names = dict(domain='Bacteria', kingdom='Unclassified', phylum='Pseudomonadota',
                     **{'class': 'Gammaproteobacteria'}, order='Enterobacterales', family='Enterobacteriaceae',
                     genus='Sodalis', species='Sodalis_test')
        return ({cid: {'calls': {rank: (names[rank], 1.0) for rank in pipeline.tb.ORDER}, 'orfs_with_hits': 1}
                 for cid in {pipeline.tb.contig_of(line.split('\t')[0]) for line in Path(args[0]).read_text().splitlines() if '\t' in line}}, {'hits': 2})

    def ordinate(self, seqs, *args, **kwargs):
        self.counts['ordination'] += 1
        return {'4PC1': {cid: float(i) for i, cid in enumerate(seqs)},
                '4PC2': {cid: float(i) for i, cid in enumerate(seqs)}}

    def test_existing_output_auto_reuses_heavy_steps_including_final_and_checkm(self):
        self.execute(); first = self.counts.copy()
        self.assertEqual(first['unicycler'], 1); self.assertEqual(first['final_mapping'], 1)
        self.assertFalse(list((self.out / 'work/read_pools').glob('*.fq.gz')))
        self.execute()
        self.assertEqual(self.counts, first)
        state = json.loads((self.out / 'pipeline_status.json').read_text())
        self.assertEqual(state['status'], 'completed')
        self.assertEqual(state['steps']['final']['status'], 'reused')
        self.assertEqual(state['steps']['checkm']['status'], 'reused')
        self.assertIn('95.00', (self.out / (self.out.name + '.html')).read_text())

    def test_default_skips_second_assembly_and_read_pools_but_keeps_bins_and_quality(self):
        self.tokens.remove('--add-unicycler')
        self.execute()
        self.assertEqual(self.counts['unicycler'], 0)
        self.assertEqual(self.counts['diamond_reduced'], 0)
        self.assertFalse(list((self.out / 'work/read_pools').glob('*.fq.gz')))
        self.assertFalse((self.out / 'reassembly').exists())
        self.assertTrue((self.out / 'final/bins/genus/Sodalis.fasta').is_file())
        self.assertTrue((self.out / 'final/checkm.tsv').is_file())
        self.assertTrue((self.out / (self.out.name + '.html')).is_file())
        saved = json.loads((self.out / 'run.json').read_text())
        self.assertFalse(saved['arguments']['add_unicycler'])
        records = pipeline.load_sequences(self.out / 'final/assembly/consolidated_contigs.fasta')
        self.assertCountEqual(records.values(), pipeline.load_sequences(self.assembly).values())
        first = self.counts.copy()
        self.execute(resume=True)
        self.assertEqual(self.counts, first)

    def test_old_spades_setting_does_not_silently_enable_unicycler(self):
        # A saved SPAdes request is not authorization to change assemblers.
        for saved in ({'add_spades': True}, {'skip_reassembly': False}):
            self.assertFalse(pipeline.unicycler_requested(argparse.Namespace(**saved)))
        self.assertTrue(pipeline.unicycler_requested(argparse.Namespace(add_unicycler=True)))

    def test_resume_preserves_old_skipped_spades_setting(self):
        self.tokens.remove('--add-unicycler')
        self.execute(); first = self.counts.copy()
        path = self.out / 'run.json'
        saved = json.loads(path.read_text())
        saved['arguments'].pop('add_unicycler')
        saved['arguments']['skip_reassembly'] = True
        path.write_text(json.dumps(saved))
        self.execute(resume=True)
        self.assertEqual(self.counts, first)
        self.assertFalse(json.loads(path.read_text())['arguments']['add_unicycler'])

    def test_default_preflight_does_not_require_spades(self):
        self.tokens.remove('--add-unicycler')
        args = pipeline.parse_args(self.tokens)
        config = json.loads(self.config.read_text())
        config['tools'] = {name: ['available-core-tool'] for name in ('fastp', 'bwa', 'prodigal', 'diamond', 'checkm', 'quast', 'hmmsearch')}
        with patch.object(pipeline.shutil, 'which', side_effect=lambda name: '/available' if name == 'available-core-tool' else None), \
             patch('bin.metahopper_binning.probe', return_value=['synthetic tool']) as probe:
            self.real_validate(args, config)
            self.assertNotIn('unicycler', [call.args[1] for call in probe.call_args_list])
            args.add_unicycler = True
            with self.assertRaisesRegex(ValueError, 'Missing executable for unicycler'):
                self.real_validate(args, config)

    def test_unicycler_preflight_accepts_advanced_option_hidden_from_basic_help(self):
        from bin import metahopper_binning as b
        args = pipeline.parse_args(self.tokens)
        config = json.loads(self.config.read_text())
        config['tools'] = {name: [sys.executable] for name in ('fastp', 'bwa', 'prodigal', 'diamond', 'checkm', 'quast', 'hmmsearch')}
        executable = write(self.root / 'unicycler.py',
                           "import sys\nprint('--mode --help_all')\n"
                           "if '--help_all' in sys.argv: print('--spades_options')\n")
        config['tools']['unicycler'] = [sys.executable, str(executable)]
        actual_probe = b.probe
        # This reproduces the installed tool: basic help succeeds but hides the option.
        with self.assertRaisesRegex(ValueError, 'Incompatible/unavailable unicycler'):
            actual_probe(config['tools'], 'unicycler', ['--help'], ['--mode', '--spades_options'])
        def probe(tools, name, flags, required=()):
            return actual_probe(tools, name, flags, required) if name == 'unicycler' else {}
        with patch.object(b, 'probe', side_effect=probe):
            self.real_validate(args, config)
            # Keep rejecting a genuinely unsupported installation.
            executable.write_text("print('--mode --help_all')\n")
            with self.assertRaisesRegex(ValueError, 'Incompatible/unavailable unicycler'):
                self.real_validate(args, config)

    def test_spades_seed_mapping_is_more_sensitive_than_coverage_mapping(self):
        calls=[]
        def mapping(*args,**kwargs):
            calls.append((args[4],kwargs));return self.mapping(*args,**kwargs)
        with patch.object(pipeline,'stream_mapping',side_effect=mapping):self.execute()
        coverage=next(k for label,k in calls if label=='mapping')
        seeds=next(k for label,k in calls if label=='qc_seed_mapping')
        self.assertTrue(coverage['strict']);self.assertIsNone(coverage.get('pools'))
        self.assertFalse(seeds['strict']);self.assertTrue(seeds['mapped_orphans']);self.assertIsNotNone(seeds['pools'])
        self.assertEqual(self.counts['unicycler'],1)

    def test_domain_only_bacterial_and_viral_bins_recruit_but_fully_unknown_does_not(self):
        self.assembly.write_text(''.join(f'>{cid}\n'+base*1000+'\n' for cid,base in [('c1','A'),('c2','C'),('c3','G'),('c4','T')]))
        original_votes=self.votes
        def votes(path,*args):
            if Path(path).parent.parent.name=='final':return original_votes(path,*args)
            calls={cid:dict(calls=pipeline.tb.empty_calls(),orfs_with_hits=1) for cid in ('c1','c2','c3','c4')}
            calls['c1']['calls']=original_votes(path,*args)[0]['c1']['calls']
            calls['c2']['calls']['domain']=('Bacteria',1)
            calls['c3']['calls']['domain']=('Viruses',1)
            return calls,dict(hits=3)
        captured=[]
        def mapping(*args,**kwargs):
            if kwargs.get('contig_bins'):captured.append(dict(kwargs['contig_bins']))
            return self.mapping(*args,**kwargs)
        with patch.object(pipeline.tb,'classify_hits',side_effect=votes),patch.object(pipeline,'stream_mapping',side_effect=mapping):
            self.execute()
        seeds=captured[0]
        self.assertEqual(seeds['c2'],pipeline.POOLED_SEEDS)
        self.assertEqual(seeds['c3'],pipeline.POOLED_SEEDS)
        self.assertNotIn('c4',seeds)
        self.assertEqual(self.counts['unicycler'],1)

    def test_unmatched_spades_proteins_do_not_inherit_the_seed_taxonomy_or_drop_contigs(self):
        original_run=self.run_tool
        def run(tool,arguments,label,**kwargs):
            if label=='final_diamond':
                self.counts['diamond_reduced']+=1
                Path(arguments[arguments.index('--out')+1]).write_text('')
                return
            return original_run(tool,arguments,label,**kwargs)
        with patch.object(pipeline.Runner,'run',side_effect=run):self.execute()
        sequences=pipeline.load_sequences(self.out/'final/assembly/consolidated_contigs.fasta')
        self.assertEqual(len(sequences),1)
        self.assertEqual(next(iter(sequences.values())),'A'*1000+'G'*1000)
        with (self.out/'final/classification/contig_classification.tsv').open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(rows[0]['genus'],'Unclassified')
        self.assertTrue((self.out/'final/bins/genus/Unclassified.fasta').is_file())

    def test_scg_reprofiling_does_not_repeat_assembly_mapping_or_nr_alignment(self):
        self.execute();before=self.counts.copy()
        self.hmm.write_text(self.hmm.read_text().replace('20 20','21 21'))
        self.execute(resume=True)
        self.assertEqual(self.counts['hmmsearch'],before['hmmsearch']+2)
        for key in ('unicycler','diamond','mapping','final_mapping','prodigal'):
            self.assertEqual(self.counts[key],before[key],key)

    def test_final_quality_is_automatic_and_packaged_without_the_checkm_flag(self):
        self.tokens.remove('--checkm')
        self.execute()
        saved = json.loads((self.out / 'run.json').read_text())
        self.assertTrue(saved['arguments']['checkm'])
        self.assertTrue((self.out / 'final/checkm.tsv').is_file())
        self.assertTrue((self.out / 'final/quast.tsv').is_file())
        with (self.out / 'final/quast.tsv').open() as handle:
            results = list(csv.DictReader(handle, delimiter='\t'))
        self.assertEqual({row['rank'] for row in results}, {'phylum', 'genus'})
        self.assertTrue(all(float(row['N50']) == 2000 for row in results))
        import zipfile
        with zipfile.ZipFile(self.out / 'metahopper_portable.zip') as archive:
            self.assertIn('final/quast.tsv', archive.namelist())
            self.assertIn('final/quast/genus__Sodalis/report.tsv', archive.namelist())

    def test_missing_final_bin_quast_report_is_repaired_without_reassembly(self):
        self.execute(); first = self.counts.copy()
        report = self.out / 'final/quast/genus__Sodalis/report.tsv'
        report.unlink()
        self.execute(resume=True)
        self.assertEqual(self.counts['unicycler'], first['unicycler'])
        self.assertEqual(self.counts['mapping'], first['mapping'])
        self.assertEqual(self.counts['quast'], first['quast'] + 2)
        self.assertTrue(report.is_file())

    def test_second_assembly_is_used_even_when_it_is_shorter_and_less_contiguous(self):
        original = self.run_tool
        def run(tool, arguments, label, **kwargs):
            original(tool, arguments, label, **kwargs)
            if tool == 'unicycler':
                destination = Path(arguments[arguments.index('-o') + 1])
                write(destination / 'assembly.fasta', '>short\n' + 'A' * 1000 + '\n')
                (destination / 'assembly.gfa').unlink()
        with patch.object(pipeline.Runner, 'run', side_effect=run): self.execute()
        records = pipeline.load_sequences(self.out / 'final/assembly/consolidated_contigs.fasta')
        self.assertEqual(list(records.values()), ['A' * 1000])
        self.assertTrue((self.out / 'bins/genus/Sodalis.fasta').is_file())
        row = json.loads((self.out / 'reassembly/genus/pooled/result.json').read_text())
        self.assertEqual(row['outcome'], 'used_second_assembly')
        self.assertFalse(row['downsampled'])
        self.assertEqual(row['expansion_rounds'], 0)

    def test_binning_addition_reuses_core_and_failed_method_can_resume(self):
        self.execute(); first = self.counts.copy()
        def candidate(root, config, methods, threads, device, force=False):
            self.assertEqual(json.loads((root / 'run.json').read_text())['status'], 'completed')
            self.assertEqual(methods, ['metabat2'])
            return write(root / 'binning/binning_manifest.json', '{"status":"completed","methods":[]}')
        with patch('bin.metahopper_binning.run_pipeline_methods', side_effect=candidate) as backend:
            self.execute(['--binning', 'metabat2,spraynpray'], resume=True)
            self.assertEqual(backend.call_count, 1)
        self.assertEqual(self.counts, first)
        self.assertEqual(json.loads((self.out / 'pipeline_status.json').read_text())['steps']['binning']['status'], 'completed')
        with patch('bin.metahopper_binning.run_pipeline_methods', side_effect=ValueError('candidate failure')):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit): self.execute(resume=True)
        self.assertEqual(json.loads((self.out / 'run.json').read_text())['status'], 'failed')
        self.assertEqual(json.loads((self.out / 'pipeline_status.json').read_text())['steps']['binning']['status'], 'failed')
        with patch('bin.metahopper_binning.run_pipeline_methods', side_effect=candidate): self.execute(resume=True)
        self.assertEqual(self.counts, first)
        self.execute(['--binning', 'none'], resume=True)
        self.assertNotIn('binning', json.loads((self.out / 'pipeline_status.json').read_text())['steps'])

    def test_none_creates_no_bins_or_reassembly_and_keeps_a_working_plot(self):
        with patch.object(pipeline.tb, 'partition', side_effect=AssertionError('No taxonomic partitioning')), \
             patch.object(pipeline, 'stage_binning', side_effect=AssertionError('No secondary binning')):
            self.execute(['--binning', 'none'])
            first = self.counts.copy()
            self.execute(resume=True)
            self.assertEqual(self.counts, first)
        self.assertFalse((self.out / 'bins').exists())
        self.assertFalse((self.out / 'final/bins').exists())
        self.assertFalse((self.out / 'binning').exists())
        self.assertEqual(set(dict(pipeline.fasta(self.out / 'final/assembly/consolidated_contigs.fasta'))), {'c1', 'c2'})
        with (self.out / 'final/binarena/binarena_input.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertTrue(rows)
        self.assertTrue(all(not row['bin'] for row in rows))
        self.assertEqual(self.counts['unicycler'], 0)
        self.assertEqual(self.counts['checkm'], 0)
        steps = json.loads((self.out / 'pipeline_status.json').read_text())['steps']
        for stage in ('preliminary_bins', 'reassembly', 'checkm'):
            self.assertEqual(steps[stage]['status'], 'skipped')
        html = (self.out / (self.out.name + '.html')).read_text()
        payload = json.loads(re.search(r'var DATA = (.*?);\s*/\*', html, re.S)[1])
        self.assertEqual(len(payload['scatter']['ids']), 2)
        self.assertTrue((self.out / 'metahopper_portable.zip').is_file())

    def test_assembly_only_all_warns_skips_read_tools_and_preserves_unknown_coverage(self):
        self.use_assembly_only()
        messages = []
        with patch.object(pipeline, 'note', side_effect=messages.append), \
             patch.object(pipeline, 'stream_mapping', side_effect=AssertionError('No read mapping')), \
             patch.object(pipeline, 'stage_binning', side_effect=AssertionError('No coverage binners')):
            self.execute(['--binning', 'all'])
            first = self.counts.copy()
            self.execute(resume=True)
            self.assertEqual(self.counts, first)
        saved = json.loads((self.out / 'run.json').read_text())
        self.assertEqual(saved['arguments']['binning'], ['spraynpray'])
        self.assertEqual(saved['arguments']['requested_binning'], list(pipeline.BINNING_METHODS))
        self.assertEqual({r['method'] for r in saved['arguments']['skipped_binning']}, {'metabat2','comebin','taxvamb'})
        self.assertTrue(any('WARNING:' in m and 'metabat2, comebin, taxvamb' in m for m in messages))
        for tool in ('fastp', 'phyloFlash.pl', 'mapping', 'final_mapping', 'unicycler'):
            self.assertEqual(self.counts[tool], 0, tool)
        with (self.out / 'final/binarena/binarena_input.tsv').open() as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        self.assertTrue(rows)
        self.assertTrue(all(row['coverage'] == '' for row in rows))
        steps = json.loads((self.out / 'pipeline_status.json').read_text())['steps']
        for stage in ('phyloflash','qc','mapping','reassembly'):
            self.assertEqual(steps[stage]['status'], 'skipped')
        self.assertTrue((self.out / 'metahopper_portable.zip').is_file())
        args = pipeline.parse_args(['--resume', str(self.out)])
        audit = pipeline.audit_reuse(args, json.loads(self.config.read_text()), self.out)
        self.assertNotIn('qc', {row['stage'] for row in audit})
        self.assertEqual(next(row['status'] for row in audit if row['stage'] == 'assembly'), 'REUSE')

    def test_assembly_only_metabat_selection_does_not_fall_back_to_taxonomic_binning(self):
        self.use_assembly_only()
        with patch.object(pipeline.tb, 'partition', side_effect=AssertionError('No fallback bins')):
            self.execute(['--binning', 'metabat'])
        self.assertFalse((self.out / 'final/bins').exists())
        self.assertFalse((self.out / 'binning').exists())
        self.assertEqual(set(dict(pipeline.fasta(self.out / 'final/assembly/consolidated_contigs.fasta'))), {'c1', 'c2'})

    def test_assembly_only_validation_does_not_require_read_executables_or_phyloflash_database(self):
        self.use_assembly_only()
        args = pipeline.parse_args([t for t in self.tokens if t != '--checkm'])
        config = json.loads(self.config.read_text())
        config['tools'] = {name: ['available-core-tool'] for name in ('prodigal', 'diamond', 'checkm', 'quast', 'hmmsearch')}
        with patch.object(pipeline.shutil, 'which', side_effect=lambda name: '/available' if name == 'available-core-tool' else None), \
             patch('bin.metahopper_binning.probe', return_value=['synthetic QUAST']):
            self.real_validate(args, config)

    def test_spraynpray_defaults_to_genus_and_none_archives_previous_bins(self):
        self.execute(['--binning', 'spraynpray', '--ranks', 'genus'])
        self.assertEqual({p.name for p in (self.out / 'bins').iterdir()}, {'genus'})
        self.execute(['--binning', 'none'], resume=True)
        self.assertFalse((self.out / 'bins').exists())
        self.assertFalse((self.out / 'final/bins').exists())
        self.assertTrue(list(self.out.glob('bins.previous-*/genus/*.fasta')))
        self.assertTrue(list((self.out / 'final').glob('bins.previous-*/genus/*.fasta')))

    def test_legacy_saved_none_keeps_its_original_taxonomic_binning_on_resume(self):
        self.execute()
        first = self.counts.copy()
        path = self.out / 'run.json'
        saved = json.loads(path.read_text())
        saved['arguments'].pop('binning_schema')
        saved['arguments']['binning'] = []
        path.write_text(json.dumps(saved))
        self.execute(resume=True)
        self.assertEqual(self.counts, first)
        self.assertEqual(json.loads(path.read_text())['arguments']['binning'], ['spraynpray'])

    def test_resume_discards_retired_ai_settings_and_rejects_removed_option(self):
        self.execute(); first = self.counts.copy()
        path = self.out / 'run.json'; saved = json.loads(path.read_text())
        saved['arguments'].update(ai_summary=True, ai_summary_config='/missing/config', ai_summary_rank='genus')
        path.write_text(json.dumps(saved))
        self.execute(resume=True)
        self.assertEqual(self.counts, first)
        self.assertFalse(any(k.startswith('ai_summary') for k in json.loads(path.read_text())['arguments']))
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            pipeline.parse_args(self.tokens + ['--ai-summary'])

    def test_force_overwrite_reruns_and_is_not_sticky_on_resume(self):
        self.execute(); first = self.counts.copy()
        self.execute(['--force-overwrite'], resume=True)
        for key in ('fastp', 'diamond', 'prodigal', 'unicycler', 'mapping', 'final_mapping', 'ordination', 'checkm', 'votes'):
            self.assertEqual(self.counts[key], first[key] * 2, key)
        forced = self.counts.copy(); self.execute(resume=True)
        self.assertEqual(self.counts, forced)

    def test_missing_final_output_repeats_final_work_without_repeating_diamond_or_reassembly(self):
        self.execute(); first = self.counts.copy()
        (self.out / 'final/binarena/binarena_input.tsv').unlink()
        self.execute()
        self.assertEqual(self.counts['diamond_nr'], first['diamond_nr'])
        self.assertEqual(self.counts['unicycler'], first['unicycler'])
        self.assertEqual(self.counts['final_mapping'], first['final_mapping'] + 1)

    def test_failed_checkm_is_retried_without_other_heavy_steps(self):
        self.fail_tool = 'checkm'; self.execute(); first = self.counts.copy()
        self.assertFalse((self.out / 'work/checkpoints/checkm.json').exists())
        self.execute()
        self.assertEqual(self.counts['checkm'], first['checkm'] + 1)
        self.assertEqual(self.counts['diamond'], first['diamond'])
        self.assertEqual(self.counts['final_mapping'], first['final_mapping'])

    def test_failed_diamond_records_failure_then_resumes_from_that_step(self):
        self.fail_label = 'preliminary_diamond'
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit): self.execute()
        state = json.loads((self.out / 'pipeline_status.json').read_text())
        self.assertEqual(state['status'], 'failed')
        self.assertEqual(state['steps']['preliminary_diamond']['status'], 'failed')
        first = self.counts.copy(); self.execute()
        self.assertEqual(self.counts['fastp'], first['fastp'])
        self.assertEqual(self.counts['prodigal'], first['prodigal'] + 1)  # final assembly ORFs only
        self.assertEqual(self.counts['diamond_nr'], first['diamond_nr'] + 1)

    def test_failed_candidate_keeps_pools_and_retries_instead_of_becoming_permanent_fallback(self):
        self.fail_tool = 'unicycler'
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit): self.execute()
        first = self.counts.copy()
        self.assertTrue(list((self.out / 'work/read_pools').glob('*.fq.gz')))
        self.execute()
        self.assertEqual(self.counts['mapping'], first['mapping'])
        self.assertEqual(self.counts['unicycler'], first['unicycler'] + 1)
        result = json.loads((self.out / 'reassembly/genus/pooled/result.json').read_text())
        self.assertEqual(result['outcome'], 'used_second_assembly')

    def test_unfinished_bin_with_missing_pool_regenerates_mapping(self):
        self.fail_tool = 'unicycler'
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit): self.execute()
        first = self.counts.copy()
        for path in (self.out / 'work/read_pools').glob('*.fq.gz'): path.unlink()
        self.execute()
        self.assertEqual(self.counts['mapping'], first['mapping'] + 1)
        self.assertEqual(self.counts['unicycler'], first['unicycler'] + 1)

    def test_force_is_passed_to_per_bin_annotation(self):
        def annotate(root, config, rank, *args, **kwargs):
            calls.append(kwargs['force'])
            summary = write(root / 'final/annotation' / rank / 'summary.tsv', 'bin\tstatus\nSodalis\tcompleted\n')
            return dict(bins=[dict(status='completed')], summary=str(summary), warnings=[])
        calls = []
        with patch('bin.metahopper_annotate.annotate_run', side_effect=annotate):
            self.execute(['--annotate', 'bakta'])
            self.execute(['--force-overwrite'], resume=True)
        self.assertEqual(calls, [False, True])

    def test_changed_input_invalidates_downstream_results(self):
        self.execute(); first = self.counts.copy()
        self.assembly.write_text(self.assembly.read_text().replace('A' * 1000, 'T' * 1000))
        self.execute()
        self.assertEqual(self.counts['fastp'], first['fastp'])
        self.assertEqual(self.counts['diamond_nr'], first['diamond_nr'] + 1)
        self.assertEqual(self.counts['mapping'], first['mapping'] + 1)

    def test_old_complete_run_and_markers_can_be_adopted_without_repeating_alignments(self):
        self.execute(); first = self.counts.copy()
        for path in (self.out / 'work/checkpoints').glob('*.json'):
            if path.stem in ('dbinfo', 'qc', 'assembly', 'preliminary_prodigal', 'preliminary_diamond', 'mapping'):
                old = json.loads(path.read_text())
                path.write_text(json.dumps({'files': old['files'], 'time': old['time']}))
            else: path.unlink()
        (self.out / 'pipeline_status.json').unlink()
        (self.out / 'classification/votes.json.gz').unlink()
        self.execute()
        for key in ('fastp', 'diamond', 'prodigal', 'unicycler', 'mapping', 'final_mapping', 'ordination', 'checkm'):
            self.assertEqual(self.counts[key], first[key], key)

    def test_resume_accepts_explicit_new_options_and_new_defaults(self):
        self.execute()
        manifest = json.loads((self.out / 'run.json').read_text())
        manifest['arguments'].pop('force_overwrite', None)
        manifest['arguments'].pop('annotation_mode', None)
        manifest['arguments']['portable_max_mb'] = 1000
        (self.out / 'run.json').write_text(json.dumps(manifest))
        with patch.object(pipeline, 'main') as main:
            pipeline.cli(['--resume', str(self.out), '-t32', '--annotate', 'bakta'])
            args = main.call_args.args[0]
        self.assertEqual(args.threads, 32)
        self.assertEqual(args.annotate, 'bakta')
        self.assertEqual(args.annotation_mode, 'meta')
        self.assertFalse(args.force_overwrite)
        self.assertFalse(hasattr(args, 'portable_max_mb'))

    def test_resume_with_redundant_reads_reuses_cached_work_and_preserves_saved_reads(self):
        self.execute()
        before = self.counts.copy()
        saved = json.loads((self.out / 'run.json').read_text())['arguments']
        self.execute(['-1', '/missing/different.R1.fq', '-2', '/missing/different.R2.fq'], resume=True)
        self.assertEqual(self.counts, before)
        resumed = json.loads((self.out / 'run.json').read_text())['arguments']
        for key in ('read1', 'read2', 'assembly'):
            self.assertEqual(resumed[key], saved[key])


if __name__ == '__main__': unittest.main()

