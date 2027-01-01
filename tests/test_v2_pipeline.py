"""V2 orchestration contracts with synthetic external tools, not biological accuracy tests."""
import argparse
import copy
from contextlib import redirect_stdout
import gzip
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import sys
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from bin._internal import metahopper_pipeline as legacy
from bin import metahopper_binning as b
from bin._internal import metahopper_v2 as v2
from bin._internal import metahopper_v2_expand as expansion
from bin._internal import metahopper_v2_quality as quality
from bin._internal.metahopper_v2_report import report_data, write_report
from tests.test_secondary_binning import TOOL
from tests.test_comebin_marker_outcome import marker_rows

QUALITY_TOOL = r'''
import sys,json
from pathlib import Path
name,*a=sys.argv[1:]
def val(k):return a[a.index(k)+1]
def fasta(p):
 records=[]
 for line in Path(p).read_text().splitlines():
  if line.startswith('>'):records.append([line[1:].split()[0],''])
  else:records[-1][1]+=line.strip()
 return records
if '--version' in a or '--help' in a or '-h' in a:
 print('synthetic 1.0 --min-contig --threads --tab_table --reduced_tree');sys.exit(0)
if name=='checkm':
 bins=sorted(Path(a[-2]).glob('*.fasta'))
 Path(val('-f')).write_text('Bin Id\tCompleteness\tContamination\n'+''.join(p.stem+'\t96\t1\n' for p in bins))
elif name=='quast':
 records=fasta(a[0]);lengths=sorted([len(s) for c,s in records],reverse=True);total=sum(lengths);acc=0
 for i,n in enumerate(lengths,1):
  acc+=n
  if acc>=total/2:n50,l50=n,i;break
 d=Path(val('-o'));d.mkdir(parents=True,exist_ok=True)
 gc=100*sum(s.count('G')+s.count('C') for c,s in records)/total
 values={'# contigs':len(records),'Total length':total,'Largest contig':max(lengths),'N50':n50,'L50':l50,'GC (%)':gc}
 (d/'report.tsv').write_text('Assembly\tsynthetic\n'+''.join(k+'\t'+str(v)+'\n' for k,v in values.items()))
elif name=='unicycler':
 d=Path(val('-o'));d.mkdir(parents=True);(d/'assembly.fasta').write_text('>native\n'+'ACGT'*15000+'\n')
elif name=='minimap2':
 for cid,seq in fasta(a[-1]):print('\t'.join([cid,str(len(seq)),'0',str(len(seq)),'+','native','60000','0',str(len(seq)),str(len(seq)),str(len(seq)),'60']))
elif name=='hmmsearch':
 Path(val('--domtblout')).write_text('# no synthetic marker hits\n')
elif name=='prodigal':
 Path(val('-a')).write_text(''.join('>'+cid+'_1 # 1 # 300 # 1 #\n'+'M'*100+'\n' for cid,seq in fasta(val('-i'))));Path(val('-o')).write_text('##gff-version 3\n')
else:raise SystemExit('unknown synthetic quality tool')
'''


def import_saved(source,tokens):
    """Exercise the private legacy importer; continuation uses only -o."""
    parser=v2.parser();args=parser.parse_args(tokens);args.resume=str(source)
    try:return v2.run(args,legacy.supplied_options(parser,tokens)|{'resume'})
    except (ValueError,OSError,RuntimeError,KeyError) as exc:raise SystemExit('ERROR: '+str(exc)) from None


class V2Tests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        self.fixture=self.root/'source';self.fixture.mkdir();self.output=self.root/'V2'
        for relative in ('final/assembly','final/classification','final/binarena','qc','megahit'):(self.fixture/relative).mkdir(parents=True,exist_ok=True)
        self.records={'MH_original_Alpha_0000001':'ACGT'*7500,'MH_original_Alpha_0000002':'ACGT'*7500}
        self.catalogue=self.fixture/'final/assembly/consolidated_contigs.fasta';legacy.write_fasta(self.catalogue,self.records.items())
        legacy.write_fasta(self.fixture/'megahit/final.contigs.fa',[('native_'+c,s) for c,s in self.records.items()])
        self.calls=[dict(contig=c,length_bp=len(s),domain='Bacteria',kingdom='Unclassified',phylum='Pseudomonadota',
                         **{'class':'Gammaproteobacteria'},order='Enterobacterales',family='Testaceae',genus='Alpha',species='Alpha sp.',tiara_class='prokarya') for c,s in self.records.items()]
        b.table(self.fixture/'final/classification/contig_classification.tsv',self.calls,list(self.calls[0]))
        b.table(self.fixture/'final/assembly/contig_provenance.tsv',[dict(final_contig=c,source_record='native_'+c,source_type='original',source_bin='Alpha') for c in self.records],['final_contig','source_record','source_type','source_bin'])
        for rank in v2.RANKS:
            folder=self.fixture/'final/bins'/rank;folder.mkdir(parents=True);shutil.copyfile(self.catalogue,folder/'Alpha.fasta')
        b.table(self.fixture/'final/binarena/binarena_input.tsv',[dict(ID=c,length=len(s),GC=50,coverage=10,coding_density=.8,taxon_genus='Alpha') for c,s in self.records.items()],['ID','length','GC','coverage','coding_density','taxon_genus'])
        for name in ('qc.R1.fq.gz','qc.R2.fq.gz','qc.single.fq.gz'):
            with gzip.open(self.fixture/'qc'/name,'wt') as handle:handle.write('@r\nACGT\n+\nIIII\n')
        b.atomic_json(self.fixture/'qc/read_manifest.json',dict(schema='metahopper-reads-2',paired_input=True,unmerged_pairs=1,single_reads=1))
        b.atomic_json(self.fixture/'run.json',dict(status='completed',arguments=dict(assembly=None,read2='read2')))
        tool=self.root/'binners.py';tool.write_text(TOOL)
        qtool=self.root/'quality.py';qtool.write_text(QUALITY_TOOL)
        self.tools={name:[sys.executable,str(tool),native] for name,native in [('minimap2','minimap2'),('samtools','samtools'),('metabat2','metabat2'),('jgi_summarize_bam_contig_depths','depth'),('vamb','vamb'),('comebin','comebin')]}
        self.tools.update({name:[sys.executable,str(qtool),name] for name in ('checkm','quast','unicycler','prodigal','hmmsearch')})
        self.qtool=qtool;self.config=self.root/'config.json';b.atomic_json(self.config,dict(tools=self.tools))
        self.identities={'checkm_root':str(self.root),'synthetic':True}
        self.quality_preflight = quality.preflight
        probe = patch.object(quality, 'preflight', return_value=(self.tools, self.identities))
        probe.start();self.addCleanup(probe.stop)

    def fake_initial(self,args):
        self.assertFalse(args.checkm);self.assertIsNone(args.annotate);self.assertIsNone(args.pathways)
        self.assertEqual(args.ranks,list(v2.RANKS));self.assertTrue(args.skip_report)
        self.assertIn(args.binning, ([], ['spraynpray']))
        if not Path(args.out).exists():shutil.copytree(self.fixture,args.out)
        if not args.binning: shutil.rmtree(Path(args.out) / 'final/bins', ignore_errors=True)
        b.atomic_json(Path(args.out) / 'run.json', dict(status='completed', arguments=vars(args)))
        return 0

    def prepare_v2(self,methods=None,checkm=False):
        if methods is None: methods = ['all']  # These fixtures explicitly exercise every optional backend.
        argv=['-1',str(self.fixture/'qc/qc.R1.fq.gz'),'-2',str(self.fixture/'qc/qc.R2.fq.gz'),'-o',str(self.output),'-c',str(self.config),'-t','2']
        if methods is not None:argv+=['--binning',*methods]
        if checkm:argv+=['--checkm']
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(argv)
        return json.loads((self.output/'candidate_bins.json').read_text())

    def test_none_skips_every_binner_and_quality_even_when_checkm_is_requested(self):
        argv = ['-1', 'reads.fq', '-o', str(self.output), '-c', str(self.config),
                '--binning', 'none', '--checkm']
        with patch.object(legacy, 'main', side_effect=self.fake_initial), \
             patch.object(b, 'check_method', side_effect=AssertionError('No binning preflight')), \
             patch.object(b, 'prepare', side_effect=AssertionError('No binning workspace')), \
             patch.object(quality, 'preflight', side_effect=AssertionError('No quality preflight')), \
             patch.object(quality, 'assess', side_effect=AssertionError('No bins to assess')):
            v2.cli(argv)
            v2.cli(['-o', str(self.output), '--checkm'])
            v2.cli(['--refresh-report', str(self.output)])
        registry = json.loads((self.output / 'candidate_bins.json').read_text())
        self.assertEqual(registry['bins'], [])
        self.assertEqual(registry['sets'], [])
        self.assertFalse((self.output / 'binning').exists())
        self.assertFalse((self.output / 'initial/final/bins').exists())
        self.assertFalse((self.output / 'quality').exists())
        self.assertEqual(len(report_data(self.output, registry, {})['points']), 2)
        self.assertIn('id="canvas"', (self.output / (self.output.name + '.html')).read_text())

    def test_optional_spades_setting_reaches_initial_analysis_and_survives_resume(self):
        for enabled in (False, True):
            self.output = self.root / ('with_spades' if enabled else 'without_spades')
            argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-o', str(self.output),
                    '-c', str(self.config), '--binning', 'spraynpray']
            if enabled: argv.append('--add-unicycler')
            with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
                v2.cli(argv)
            self.assertEqual(initial.call_args.args[0].add_unicycler, enabled)
            self.assertEqual(json.loads((self.output / 'initial/run.json').read_text())['arguments']['add_unicycler'], enabled)
            with patch.object(legacy, 'main', side_effect=AssertionError('Reuse initial analysis')):
                v2.cli(['-o', str(self.output)])
            self.assertEqual(json.loads((self.output / 'initial/run.json').read_text())['arguments']['add_unicycler'], enabled)

    def test_comma_list_runs_only_metabat_and_genus_taxonomic_partitions(self):
        registry = self.prepare_v2(['metabat,spraynpray'])
        self.assertEqual(set(registry['sets']), {'taxonomy_genus', 'metabat2_sensitive',
                                               'metabat2_standard', 'metabat2_specific'})
        self.assertEqual({row['rank'] for row in registry['bins'] if row['rank']}, {'genus'})
        self.assertFalse((self.output / 'binning/comebin').exists())
        self.assertFalse((self.output / 'binning/taxvamb').exists())

    def test_default_runs_metabat_and_spraynpray_without_optional_binner_preflight(self):
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-2', str(self.fixture / 'qc/qc.R2.fq.gz'),
                '-o', str(self.output), '-c', str(self.config), '-t', '2']
        real = b.check_method
        def check(tools, method):
            self.assertEqual(method, 'metabat2')
            return real(tools, method)
        with patch.object(legacy, 'main', side_effect=self.fake_initial), \
             patch.object(b, 'check_method', side_effect=check), \
             patch.object(quality, 'preflight', return_value=(self.tools,self.identities)):
            v2.cli(argv)
        state = json.loads((self.output / 'v2_run.json').read_text())
        self.assertEqual(state['binning'], ['metabat2', 'spraynpray'])
        registry = json.loads((self.output / 'candidate_bins.json').read_text())
        self.assertEqual(set(registry['sets']), {'taxonomy_genus', 'metabat2_sensitive',
                                               'metabat2_standard', 'metabat2_specific'})
        self.assertFalse((self.output / 'binning/comebin').exists())
        self.assertFalse((self.output / 'binning/taxvamb').exists())

    def test_optional_kraken_profile_reaches_retained_streams_and_is_reused_on_resume(self):
        from tests.test_profiles import native_report
        db = self.root / 'kraken-db'; db.mkdir()
        for name in ('hash.k2d', 'opts.k2d', 'taxo.k2d'): (db / name).write_text('synthetic')
        counter = self.root / 'kraken-invocations'
        tool = self.root / 'kraken.py'
        tool.write_text('import sys\nfrom pathlib import Path\nargs=sys.argv[1:]\n'
                       f'counter=Path({str(counter)!r})\n'
                       "with counter.open('a') as f:f.write(' '.join(args)+'\\n')\n"
                       f"Path(args[args.index('--report')+1]).write_text({native_report()!r})\n")
        self.tools['kraken2'] = [sys.executable, str(tool)]
        b.atomic_json(self.config, dict(tools=self.tools))
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-2', str(self.fixture / 'qc/qc.R2.fq.gz'),
                '-o', str(self.output), '-c', str(self.config), '--binning', 'none',
                '--kraken2-db', str(db), '--megahit-kmers', '21,41,61']
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
            v2.cli(argv)
        self.assertEqual(initial.call_args.args[0].megahit_kmers, [21, 41, 61])
        self.assertEqual(initial.call_args.args[0].kraken2_profile_db, str(db))
        commands = counter.read_text().splitlines(); self.assertEqual(len(commands), 2)
        self.assertIn('--paired', commands[0]); self.assertNotIn('--paired', commands[1])
        self.assertIn('initial/qc/qc.R1.fq.gz', commands[0])
        self.assertIn('initial/qc/qc.single.fq.gz', commands[1])
        registry = json.loads((self.output / 'candidate_bins.json').read_text())
        self.assertIn('Kraken2 taxonomic profile', report_data(self.output, registry, {})['reports']['kraken2'])
        with patch.object(legacy, 'main', side_effect=AssertionError('Reuse initial analysis')):
            v2.cli(['-o', str(self.output)])
        self.assertEqual(counter.read_text().splitlines(), commands)

    def test_resume_can_drop_stalled_optional_binners_without_repeating_completed_work(self):
        real = b.execute_method
        def fail(output, method, *args, **kwargs):
            if method == 'comebin': raise RuntimeError('interrupted optional COMEbin')
            return real(output, method, *args, **kwargs)
        with patch.object(b, 'execute_method', side_effect=fail), self.assertRaisesRegex(SystemExit, 'COMEbin'):
            self.prepare_v2(['all'])
        paths = [p for p in (self.output / 'initial').rglob('*') if p.is_file()]
        paths += [p for p in (self.output / 'binning').rglob('*') if p.is_file()
                  and (p.suffix in ('.bam', '.bai') or 'metabat2_' in str(p) or p.name == 'mapping.json')]
        before = {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in paths}
        with patch.object(legacy, 'main', side_effect=AssertionError('Reuse initial analysis')), \
             patch.object(quality, 'preflight', return_value=(self.tools,self.identities)), \
             patch.object(b, 'run_command', side_effect=AssertionError('Reuse completed mapping and MetaBAT')):
            v2.cli(['-o', str(self.output), '--binning', 'metabat,spraynpray'])
        self.assertEqual(before, {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in paths})
        self.assertEqual(set(json.loads((self.output / 'candidate_bins.json').read_text())['sets']),
                         {'taxonomy_genus', 'metabat2_sensitive', 'metabat2_standard', 'metabat2_specific'})

    def test_metabat_final_sets_keep_the_internal_spraynpray_seed_pass(self):
        registry = self.prepare_v2(['metabat'])
        self.assertEqual(set(registry['sets']), {'metabat2_sensitive', 'metabat2_standard', 'metabat2_specific'})
        self.assertTrue((self.output / 'initial/final/bins').exists(), 'The internal SprayNPray pass supplies seeds')

    def test_spraynpray_alone_needs_no_external_binning_workspace(self):
        registry = self.prepare_v2(['spraynpray'])
        self.assertEqual(registry['sets'], ['taxonomy_genus'])
        self.assertFalse((self.output / 'binning').exists())

    def test_megahit_graph_is_backfilled_and_embedded_without_rerunning_assembly(self):
        source = {'k15_' + str(i): seq for i, seq in enumerate(self.records.values(), 1)}
        legacy.write_fasta(self.fixture / 'megahit/final.contigs.fa', source.items())
        b.table(self.fixture / 'final/assembly/contig_provenance.tsv',
                [dict(final_contig=cid, source_record=sid, source_type='original')
                 for cid, sid in zip(self.records, source)], ['final_contig', 'source_record', 'source_type'])
        registry = self.prepare_v2(['spraynpray'])
        graph = self.output / 'initial/megahit/assembly.gfa'
        self.assertTrue(graph.is_file())
        source_fasta = self.output / 'initial/megahit/final.contigs.fa'
        before = b.sha(source_fasta), source_fasta.stat().st_mtime_ns
        data = report_data(self.output, registry, {})
        embedded = data['assembly_graph']
        self.assertEqual(embedded['name'], 'megahit/assembly.gfa')
        self.assertIn('S\tk15_1\t*\tLN:i:30000', embedded['gfa'])
        self.assertIn('P\t' + next(iter(self.records)) + '\tk15_1+\t*', embedded['gfa'])
        self.assertNotIn(next(iter(source.values())), embedded['gfa'])
        for path in (graph, graph.with_name('assembly_graph.json')):
            path.unlink()
        with patch.object(legacy, 'main', side_effect=AssertionError('Do not reassemble')), \
             patch.object(b, 'execute_method', side_effect=AssertionError('Do not rebin')):
            v2.cli(['--refresh-report', str(self.output)])
        self.assertTrue(graph.is_file())
        self.assertEqual((b.sha(source_fasta), source_fasta.stat().st_mtime_ns), before)
        text = (self.output / (self.output.name + '.html')).read_text()
        self.assertIn('"assembly_graph":{"name":"megahit/assembly.gfa"', text)

    def test_embedded_graph_keeps_long_connections_and_ignores_gap_records(self):
        source = self.fixture / 'megahit/assembly.gfa'
        count = 200010
        with source.open('w') as handle:
            for i, (cid, seq) in enumerate(self.records.items()):
                handle.write(f'S\tnative_{cid}\t{seq}\n')
            for i in range(count):
                handle.write(f'S\tbridge_{i}\t*\tLN:i:4\n')
                if i:
                    handle.write(f'L\tbridge_{i-1}\t+\tbridge_{i}\t+\t0M\n')
            ids = ['native_' + cid for cid in self.records]
            handle.write(f'L\t{ids[0]}\t+\tbridge_0\t+\t0M\n')
            handle.write(f'L\tbridge_{count-1}\t+\t{ids[1]}\t+\t0M\n')
            handle.write(f'J\t{ids[0]}\t+\t{ids[1]}\t+\t100\n')
        registry = self.prepare_v2(['spraynpray'])
        gfa = report_data(self.output, registry, {})['assembly_graph']['gfa']
        self.assertEqual(sum(line.startswith('S\t') for line in gfa.splitlines()), count + 2)
        self.assertEqual(sum(line.startswith('L\t') for line in gfa.splitlines()), count + 1)
        self.assertNotIn('\nJ\t', gfa)

    def test_imported_report_embeds_existing_source_graph_without_changing_source(self):
        original = self.legacy_source()
        graph = self.fixture / 'megahit/assembly.gfa'
        graph.write_text(''.join(f'S\t{cid}\t{seq}\n' for cid, seq in original.items()))
        before = {p: (b.sha(p), p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()}
        registry = self.imported_v2(['spraynpray'])
        self.assertIsNotNone(report_data(self.output, registry, {})['assembly_graph'])
        self.assertEqual({p: (b.sha(p), p.stat().st_mtime_ns) for p in before}, before)

    def test_assembly_only_overrides_requested_read_binners_before_preflight(self):
        for requested, expected in [('all', ['taxonomy_genus']), ('metabat,comebin,taxvamb', [])]:
            with self.subTest(requested=requested):
                self.output = self.root / requested.replace(',', '_')
                argv = ['--assembly', str(self.catalogue), '-o', str(self.output), '-c', str(self.config),
                        '--binning', requested]
                with patch.object(legacy, 'main', side_effect=self.fake_initial), \
                     patch.object(b, 'check_method', side_effect=AssertionError('No read-binner preflight')), \
                     patch.object(quality, 'preflight', return_value=(self.tools,self.identities)):
                    v2.cli(argv)
                    v2.cli(['-o', str(self.output), '-1', '/missing/R1', '-2', '/missing/R2'])
                registry = json.loads((self.output / 'candidate_bins.json').read_text())
                self.assertEqual(registry['sets'], expected)
                self.assertEqual({r['method'] for r in registry['backend_status']}, {'metabat2','comebin','taxvamb'})
                self.assertFalse((self.output / 'binning').exists())

    def test_resume_with_new_output_reuses_a_supervised_source_and_inherits_config(self):
        self.legacy_source()
        original = self.imported_v2(['spraynpray'])
        source = self.output
        before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in source.rglob('*') if p.is_file()}
        clone = self.root / 'NewCuration'
        with patch.object(legacy, 'main', side_effect=AssertionError('No initial analysis on reuse')), \
             redirect_stdout(StringIO()) as output:
            import_saved(source, ['-o', str(clone), '--binning', 'spraynpray',
                    '-1', '/missing/R1', '-2', '/missing/R2'])
        self.assertIn('ignoring supplied read flags; reusing saved reads', output.getvalue())
        record = json.loads((clone / 'v2_run.json').read_text())
        self.assertEqual(record['config'], str(self.config))
        self.assertEqual(record['source_run'], str(self.fixture))
        self.assertEqual(json.loads((clone / 'candidate_bins.json').read_text())['catalogue_sha256'], original['catalogue_sha256'])
        self.assertEqual({p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before}, before)

    def test_new_curation_does_not_guess_an_old_relative_config_path(self):
        self.legacy_source()
        record = b.completed_run(self.fixture)
        record['arguments']['config'] = 'config.json'
        b.atomic_json(self.fixture / 'run.json', record)
        with self.assertRaisesRegex(SystemExit, 'Provide -c CONFIG'):
            import_saved(self.fixture, ['-o', str(self.output), '--binning', 'none'])
        self.assertFalse(self.output.exists())

    def test_assembly_only_import_and_expansion_require_no_hidden_read_paths(self):
        self.legacy_source()
        source_assembly = self.fixture / 'assembly/preliminary_contigs.fasta'
        source_assembly.parent.mkdir()
        shutil.copyfile(self.fixture / 'megahit/final.contigs.fa', source_assembly)
        record = b.completed_run(self.fixture)
        record['arguments'].update(assembly=str(source_assembly), read1=None, read2=None)
        b.atomic_json(self.fixture / 'run.json', record)
        shutil.rmtree(self.fixture / 'qc')
        with patch.object(b, 'check_method', side_effect=AssertionError('No read-binner preflight')), \
             patch.object(quality, 'preflight', return_value=(self.tools,self.identities)):
            registry = self.imported_v2(['all'])
            self.assertEqual(registry['sets'], ['taxonomy_genus'])
            self.assertFalse((self.output / 'binning').exists())
            selection = self.selection_text(registry, self.root / 'selected.tsv',
                                            {cid: 'Alpha' for cid, _ in b.fasta(registry['catalogue'])})
            out = self.root / 'expanded'
            with self.assertRaisesRegex(SystemExit, 'expansion requires retained reads'):
                expansion.cli(['-i', str(self.output), '--bins', str(selection), '-o', str(out), '-c', str(self.config)])
            self.assertFalse(out.exists())

    def test_import_of_unbinned_source_uses_retained_flags_without_creating_unrequested_bins(self):
        original = self.legacy_source()
        shutil.rmtree(self.fixture / 'bins')
        path = self.fixture / 'binarena/binarena_input.tsv'
        rows = b.read_table(path, ['ID'])
        for row in rows: row['retained'] = 'true' if row['ID'] in original else 'false'
        b.table(path, rows, list(rows[0]))
        before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()}
        for method in ('none', 'spraynpray'):
            with self.subTest(method=method):
                self.output = self.root / method
                registry = self.imported_v2([method])
                self.assertEqual(dict(b.fasta(registry['catalogue'])), original)
                self.assertEqual(registry['sets'], [] if method == 'none' else ['taxonomy_genus'])
                self.assertEqual((self.output / 'initial/final/bins').exists(), method == 'spraynpray')
        self.assertEqual({p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before}, before)

    def test_legacy_saved_none_keeps_taxonomic_candidates_on_resume(self):
        registry = self.prepare_v2(['spraynpray'])
        path = self.output / 'v2_run.json'
        saved = json.loads(path.read_text())
        saved.pop('binning_schema')
        saved.pop('taxonomy_ranks')
        saved['binning'] = []
        b.atomic_json(path, saved)
        with patch.object(legacy, 'main', side_effect=self.fake_initial), \
             patch.object(b, 'check_method', side_effect=AssertionError('No external binning')):
            v2.cli(['-o', str(self.output)])
        self.assertEqual(json.loads((self.output / 'candidate_bins.json').read_text())['signature'], registry['signature'])

    def test_shared_initial_flags_are_honored_and_resume_preserves_resources(self):
        captured = []
        def initial(args):
            captured.append(copy.deepcopy(args))
            return self.fake_initial(args)
        argv = ['-1', str(self.fixture/'qc/qc.R1.fq.gz'), '-o', str(self.output),
                '-c', str(self.config), '-t2', '--memory', '50', '--binning', 'none',
                '--qc-min-length', '75', '--no-merge-reads', '--skip-phyloflash',
                '--max-orfs-per-contig', '3', '--binarena-kmers', '4']
        with patch.object(legacy, 'main', side_effect=initial):
            v2.cli(argv)
            v2.cli(['-o', str(self.output)])
        self.assertEqual(len(captured), 1)
        for args in captured:
            self.assertEqual(args.threads, 2)
            self.assertEqual(args.memory, 50)
        self.assertEqual(captured[0].qc_min_length, 75)
        self.assertTrue(captured[0].no_merge_reads)
        self.assertTrue(captured[0].skip_phyloflash)
        self.assertEqual(captured[0].max_orfs_per_contig, 3)
        self.assertEqual(captured[0].binarena_kmers, [4])
        saved = json.loads((self.output / 'v2_run.json').read_text())
        self.assertEqual((saved['threads'], saved['memory']), (2, 50))

    def conda_taxvamb(self):
        native = self.tools['vamb'][1]
        launcher = self.root / 'conda_launcher.py'
        launcher.write_text('import os, sys\n'
                            'arguments = sys.argv[1:]\n'
                            "assert arguments[:3] == ['run', '--no-capture-output', '-p']\n"
                            "assert arguments[4] == 'vamb'\n"
                            'os.execv(sys.executable, [sys.executable, ' + repr(native) + ", 'vamb', *arguments[5:]])\n")
        environment = self.root / 'mh-taxvamb'; environment.mkdir()
        self.tools['vamb'] = [sys.executable, str(launcher), 'run', '--no-capture-output',
                              '-p', str(environment), 'vamb']
        b.atomic_json(self.config, dict(tools=self.tools))
        return str(environment)

    def test_public_resume_reuses_taxvamb_with_conda_prefix_and_native_thread_flags(self):
        from bin._internal import metahopper_curation
        environment = self.conda_taxvamb()
        self.prepare_v2(['taxvamb'])
        result = self.output / 'binning/taxvamb/result.json'
        before = result.read_bytes()
        command = json.loads(before)['context']['commands'][0]
        self.assertEqual([command[i+1] for i, token in enumerate(command) if token == '-p'],
                         [environment, '2'])
        history = self.output / 'binning/commands.jsonl'; original_history = history.read_bytes()
        for flags in ([], ['-t', '4']):
            with patch.object(legacy, 'main', side_effect=AssertionError('Reuse the completed initial analysis')):
                metahopper_curation.cli(['-o', str(self.output), *flags])
            self.assertEqual(result.read_bytes(), before)
            self.assertEqual(history.read_bytes(), original_history)
        self.assertEqual(json.loads((self.output/'v2_run.json').read_text())['threads'], 4)

    def test_failed_taxvamb_with_conda_prefix_retries_with_requested_threads(self):
        environment = self.conda_taxvamb()
        self.prepare_v2(['taxvamb'])
        result = self.output / 'binning/taxvamb/result.json'
        record = json.loads(result.read_text()); record['status'] = 'failed'; b.atomic_json(result, record)
        with patch.object(legacy, 'main', side_effect=AssertionError('Reuse the completed initial analysis')):
            v2.cli(['-o', str(self.output), '-t', '4'])
        updated = json.loads(result.read_text())
        self.assertEqual(updated['status'], 'completed')
        command = updated['context']['commands'][0]
        self.assertEqual([command[i+1] for i, token in enumerate(command) if token == '-p'],
                         [environment, '4'])
        self.assertEqual(len(list((self.output/'binning').glob('taxvamb.previous-*'))), 1)

    def test_resume_ignores_redundant_reads_and_reuses_completed_initial_analysis(self):
        self.prepare_v2(['spraynpray'])
        manifest = self.output / 'initial/run.json'
        original = manifest.read_bytes()
        for flags in (['-1', '/missing/R1'], ['-2', '/missing/R2'],
                      ['-1', '/missing/R1', '-2', '/missing/R2'],
                      ['--read1=/missing/R1', '--read2=/missing/R2'],
                      ['-1/missing/R1', '-2/missing/R2']):
            with self.subTest(flags=flags), \
                 patch.object(legacy, 'main', side_effect=AssertionError('Reuse saved initial analysis')), \
                 redirect_stdout(StringIO()) as output:
                v2.cli(['-o', str(self.output), '-o', str(self.output), *flags])
            self.assertIn('ignoring supplied read flags; reusing saved reads', output.getvalue())
            self.assertEqual(manifest.read_bytes(), original)
            self.assertEqual(json.loads((self.output / 'v2_run.json').read_text())['status'], 'completed')

    def test_resume_uses_saved_reads_when_initial_analysis_needs_finishing(self):
        self.prepare_v2(['spraynpray'])
        manifest = self.output / 'initial/run.json'
        record = json.loads(manifest.read_text())
        saved_reads = record['arguments']['read1'], record['arguments']['read2']
        record['status'] = 'failed'
        b.atomic_json(manifest, record)
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial, \
             redirect_stdout(StringIO()):
            v2.cli(['-o', str(self.output), '-2', '/missing/different.R2'])
        initial.assert_called_once()
        args = initial.call_args.args[0]
        self.assertEqual((args.read1, args.read2), saved_reads)

    def test_resume_failed_binner_after_original_inputs_are_renamed(self):
        hits = self.fixture / 'diamond/hits.tsv'
        hits.parent.mkdir(); hits.write_text('original supplied hits\n')
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-2', str(self.fixture / 'qc/qc.R2.fq.gz'),
                '--assembly', str(self.catalogue), '--diamond-hits', str(hits),
                '-o', str(self.output), '-c', str(self.config), '-t', '2', '--binning', 'all']
        real = b.execute_method
        def fail(output, method, *args, **kwargs):
            if method == 'comebin': raise RuntimeError('interrupted COMEbin training')
            return real(output, method, *args, **kwargs)
        with patch.object(legacy, 'main', side_effect=self.fake_initial), \
             patch.object(quality, 'preflight', return_value=(self.tools, self.identities)), \
             patch.object(b, 'execute_method', side_effect=fail), \
             self.assertRaisesRegex(SystemExit, 'interrupted COMEbin'):
            v2.cli(argv)
        initial = self.output / 'initial'
        paths = [p for p in initial.rglob('*') if p.is_file()]
        paths += [p for p in (self.output / 'binning').rglob('*') if p.is_file()
                  and (p.suffix in ('.bam', '.bai') or 'metabat2_' in str(p) or p.name == 'mapping.json')]
        before = {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in paths}
        self.fixture.rename(self.fixture.with_name('renamed_original_inputs'))
        self.assertFalse(hits.exists())
        with patch.object(legacy, 'main', side_effect=AssertionError('Completed initial analysis must be reused')), \
             patch.object(quality, 'preflight', return_value=(self.tools, self.identities)):
            v2.cli(['-o', str(self.output)])
        self.assertEqual(before, {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in paths})
        self.assertEqual(json.loads((self.output / 'v2_run.json').read_text())['status'], 'completed')
        self.assertTrue((self.output / (self.output.name + '.html')).is_file())
        self.assertTrue((self.output / 'binning/taxvamb/result.json').is_file())

    def test_incomplete_initial_analysis_still_resumes_the_initial_pipeline(self):
        self.prepare_v2(['spraynpray'])
        record_path = self.output / 'initial/run.json'
        record = json.loads(record_path.read_text()); record['status'] = 'failed'
        b.atomic_json(record_path, record)
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
            v2.cli(['-o', str(self.output)])
        initial.assert_called_once()

    def test_original_command_retries_failed_startup_without_removing_directory(self):
        for old_record in (False, True):
            self.output = self.root / ('old_startup' if old_record else 'new_startup')
            argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-o', str(self.output),
                    '-c', str(self.config), '--binning', 'none']
            with patch.object(legacy, 'main', side_effect=RuntimeError('phyloFlash startup failed')), \
                 self.assertRaisesRegex(SystemExit, 'phyloFlash startup failed'):
                v2.cli(argv)
            if old_record:
                path = self.output / 'v2_run.json'
                record = json.loads(path.read_text()); record.pop('initial_arguments')
                b.atomic_json(path, record)
            saved_file = self.output / 'keep_this.txt'; saved_file.write_text('existing data')
            before = saved_file.stat().st_mtime_ns
            with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial, redirect_stdout(StringIO()) as messages:
                v2.cli(argv)
            initial.assert_called_once()
            self.assertIn('coding-density rescue enabled', messages.getvalue())
            self.assertEqual(saved_file.read_text(), 'existing data')
            self.assertEqual(saved_file.stat().st_mtime_ns, before)
            self.assertTrue((self.output / (self.output.name + '.html')).is_file())

    def test_resume_before_initial_manifest_recovers_saved_startup_arguments(self):
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-o', str(self.output),
                '-c', str(self.config), '--binning', 'none', '--qc-min-length', '75', '--add-unicycler']
        with patch.object(legacy, 'main', side_effect=RuntimeError('Missing executable')), \
             self.assertRaisesRegex(SystemExit, 'Missing executable'):
            v2.cli(argv)
        self.assertFalse((self.output / 'initial/run.json').exists())
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
            v2.cli(['-o', str(self.output)])
        args = initial.call_args.args[0]
        self.assertEqual(args.read1, str(self.fixture / 'qc/qc.R1.fq.gz'))
        self.assertEqual(args.qc_min_length, 75)
        self.assertTrue(args.add_unicycler)

    def test_original_command_retries_partial_initial_and_keeps_checkpoints(self):
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-o', str(self.output),
                '-c', str(self.config), '--binning', 'none']
        marker = self.output / 'initial/work/checkpoints/qc.json'
        def partial(args):
            shutil.copytree(self.fixture, args.out)
            marker.parent.mkdir(parents=True); marker.write_text('completed QC proof')
            b.atomic_json(Path(args.out) / 'run.json', dict(status='failed', arguments=vars(args)))
            raise RuntimeError('Initial DIAMOND failed')
        with patch.object(legacy, 'main', side_effect=partial), self.assertRaisesRegex(SystemExit, 'Initial DIAMOND failed'):
            v2.cli(argv)
        before = marker.read_bytes(), marker.stat().st_mtime_ns
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
            v2.cli(argv)
        self.assertEqual(Path(initial.call_args.args[0].out), self.output / 'initial')
        self.assertEqual((marker.read_bytes(), marker.stat().st_mtime_ns), before)

    def test_startup_resume_works_from_a_different_working_directory(self):
        previous = Path.cwd(); self.addCleanup(os.chdir, previous)
        os.chdir(self.root)
        argv = ['-1', 'source/qc/qc.R1.fq.gz', '-o', 'V2', '-c', 'config.json', '--binning', 'none']
        with patch.object(legacy, 'main', side_effect=RuntimeError('startup failed')), self.assertRaises(SystemExit):
            v2.cli(argv)
        elsewhere = self.root / 'elsewhere'; elsewhere.mkdir(); os.chdir(elsewhere)
        with patch.object(legacy, 'main', side_effect=self.fake_initial) as initial:
            v2.cli(['-o', str(self.output)])
        args = initial.call_args.args[0]
        self.assertEqual(args.read1, str(self.fixture / 'qc/qc.R1.fq.gz'))
        self.assertEqual(args.out, str(self.output / 'initial'))

    def test_original_command_leaves_completed_or_unrecognized_outputs_untouched(self):
        cases = ('unknown', 'corrupt', 'completed', 'initial_completed', 'downstream')
        for case in cases:
            output = self.root / case; output.mkdir()
            (output / 'keep.txt').write_text('existing results')
            record = dict(schema='metahopper-v2-1', status='failed')
            if case == 'completed': record['status'] = 'completed'
            if case != 'unknown': b.atomic_json(output / 'v2_run.json', record)
            if case == 'corrupt': (output / 'v2_run.json').write_text('{incomplete')
            if case == 'initial_completed':
                (output / 'initial').mkdir(); b.atomic_json(output / 'initial/run.json', dict(status='completed'))
            if case == 'downstream': (output / 'binning').mkdir()
            before = {p: p.read_bytes() for p in output.rglob('*') if p.is_file()}
            with self.subTest(case=case), patch.object(legacy, 'main', side_effect=AssertionError('No overwrite')), \
                 self.assertRaises(SystemExit):
                v2.cli(['-1', 'reads.fq', '-o', str(output), '-c', str(self.config), '--binning', 'none'])
            self.assertEqual({p: p.read_bytes() for p in output.rglob('*') if p.is_file()}, before)

    def test_automatic_retry_still_respects_active_output_lock(self):
        argv = ['-1', str(self.fixture / 'qc/qc.R1.fq.gz'), '-o', str(self.output),
                '-c', str(self.config), '--binning', 'none']
        with patch.object(legacy, 'main', side_effect=RuntimeError('startup failed')), self.assertRaises(SystemExit):
            v2.cli(argv)
        before = (self.output / 'v2_run.json').read_bytes()
        with v2.output_lock(self.output), patch.object(legacy, 'main', side_effect=AssertionError('Already running')), \
             self.assertRaisesRegex(SystemExit, 'Another MetaHopper process'):
            v2.cli(argv)
        self.assertEqual((self.output / 'v2_run.json').read_bytes(), before)

    def test_missing_completed_output_or_retained_reads_are_repaired(self):
        self.prepare_v2(['spraynpray'])
        for relative in ('final/binarena/binarena_input.tsv', 'qc/qc.R1.fq.gz'):
            with self.subTest(relative=relative):
                target = self.output / 'initial' / relative
                target.unlink()
                def repair(args):
                    shutil.copyfile(self.fixture / relative, target)
                    return self.fake_initial(args)
                with patch.object(legacy, 'main', side_effect=repair) as initial:
                    v2.cli(['-o', str(self.output)])
                initial.assert_called_once()

    def test_changed_prepared_catalogue_is_rejected_before_backend_resume(self):
        self.prepare_v2()
        path = self.output / 'initial/final/assembly/consolidated_contigs.fasta'
        path.write_text(path.read_text().replace('ACGT', 'ACGA', 1))
        with patch.object(legacy, 'main', side_effect=AssertionError('Do not overwrite changed initial results')), \
             patch.object(quality, 'preflight', return_value=(self.tools, self.identities)), \
             patch.object(b, 'execute_method', side_effect=AssertionError('Invalid inputs must stop before binning')), \
             self.assertRaisesRegex(SystemExit, 'Main run changed'):
            v2.cli(['-o', str(self.output)])

    def legacy_source(self):
        # Source final/ contains a replacement; import must use the original preliminary data.
        (self.fixture/'classification').mkdir();(self.fixture/'binarena').mkdir();(self.fixture/'bins/genus').mkdir(parents=True)
        original={'native_'+cid:seq for cid,seq in self.records.items()}
        legacy.write_fasta(self.fixture/'megahit/final.contigs.fa',list(original.items())+[('host','TGCA'*800)])
        rows=[dict(row,contig='native_'+row['contig']) for row in self.calls]
        rows.append(dict(rows[0],contig='host',length_bp=3200,domain='Eukaryota',kingdom='Metazoa',genus='Host'))
        b.table(self.fixture/'classification/contig_classification.tsv',rows,list(rows[0]))
        b.table(self.fixture/'bins/genus/bin_membership.tsv',[dict(contig=c,bin='Alpha') for c in original],['contig','bin'])
        b.table(self.fixture/'binarena/binarena_input.tsv',[dict(ID=c,length=len(seq),GC=50,coverage=10,coding_density=.8,pca_4_1=i,taxon_genus='Alpha') for i,(c,seq) in enumerate([*original.items(),('host','TGCA'*800)])],['ID','length','GC','coverage','coding_density','pca_4_1','taxon_genus'])
        legacy.write_fasta(self.catalogue,[('MH_reassembled_Alpha_0000001','ACGT'*15000)])
        (self.fixture/'pipeline.lock').write_text('old completed run lock\n')
        return original

    def imported_v2(self,methods=None):
        if methods is None: methods = ['all']
        args=['-o',str(self.output),'-c',str(self.config),'-t','2']
        if methods is not None:args+=['--binning',*methods]
        with patch.object(legacy,'main',side_effect=AssertionError('Import must not rerun the V1 pipeline')),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            import_saved(self.fixture,args)
        return json.loads((self.output/'candidate_bins.json').read_text())

    def test_import_reuses_original_catalogue_all_backends_and_source_is_unchanged(self):
        original=self.legacy_source()
        before={p.relative_to(self.fixture).as_posix():(b.sha(p),p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()}
        registry=self.imported_v2()
        self.assertEqual(dict(b.fasta(registry['catalogue'])),original)
        self.assertNotIn('host',{c for row in registry['bins'] for c in row['members']})
        self.assertNotIn('MH_reassembled_Alpha_0000001',{c for row in registry['bins'] for c in row['members']})
        self.assertEqual(len(registry['sets']),6)
        self.assertFalse((self.output/'initial/qc').exists())
        features=b.read_table(self.output/'initial/final/binarena/binarena_input.tsv',['ID','pca_4_1'])
        self.assertEqual([r['pca_4_1'] for r in features],['0','1'])
        self.assertEqual(json.loads((self.output/'v2_run.json').read_text())['source_run'],str(self.fixture))
        from bin._internal.metahopper_v2_import import verify_import
        marker=self.output/'initial/import_manifest.json';saved_marker=marker.read_text();marker.unlink()
        with self.assertRaisesRegex(ValueError,'Missing import manifest'):verify_import(self.output)
        marker.write_text(saved_marker)
        mapping=(self.output/'binning/mapping.json').read_bytes()
        with patch.object(legacy,'main',side_effect=AssertionError('No legacy pipeline on imported resume')),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output)])
        self.assertEqual((self.output/'binning/mapping.json').read_bytes(),mapping)
        after={p.relative_to(self.fixture).as_posix():(b.sha(p),p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()}
        self.assertEqual(before,after)

    def test_import_legacy_paired_qc_all_backends_resume_and_metadata_provenance(self):
        from bin._internal import metahopper_v2_import as importer
        original=self.legacy_source();qc=self.fixture/'qc'
        (qc/'read_manifest.json').unlink();(qc/'qc.single.fq.gz').unlink()
        report=dict(summary=dict(sequencing='paired end (4 cycles + 4 cycles)',
                                 after_filtering=dict(total_reads=2,total_bases=8)),
                    read1_after_filtering=dict(total_reads=1,total_bases=4),
                    read2_after_filtering=dict(total_reads=1,total_bases=4))
        b.atomic_json(qc/'fastp.json',report)
        record=json.loads((self.fixture/'run.json').read_text())
        record['version']='2.2.3';record['arguments'].update(read1='/old/server/R1.fq.gz',read2='/old/server/R2.fq.gz')
        b.atomic_json(self.fixture/'run.json',record)
        before={p.relative_to(self.fixture).as_posix():(b.sha(p),p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()}
        registry=self.imported_v2()
        self.assertEqual(dict(b.fasta(registry['catalogue'])),original);self.assertEqual(len(registry['sets']),6)
        context=json.loads((self.output/'initial/import_manifest.json').read_text())['context']
        self.assertEqual(context['inputs']['legacy_qc_metadata']['sha256'],b.sha(qc/'fastp.json'))
        with patch.object(importer,'load_legacy_paired_qc',side_effect=AssertionError('Validated imported reads must not be rescanned')),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output)])
        self.assertEqual(before,{p.relative_to(self.fixture).as_posix():(b.sha(p),p.stat().st_mtime_ns) for p in self.fixture.rglob('*') if p.is_file()})
        report['summary']['fastp_version']='changed';b.atomic_json(qc/'fastp.json',report)
        with self.assertRaisesRegex(ValueError,'Imported source changed'):importer.verify_import(self.output)

    def test_import_legacy_qc_fails_before_binning_when_fastq_does_not_match_report(self):
        self.legacy_source();qc=self.fixture/'qc'
        (qc/'read_manifest.json').unlink();(qc/'qc.single.fq.gz').unlink()
        b.atomic_json(qc/'fastp.json',dict(summary=dict(sequencing='paired end',after_filtering=dict(total_reads=4,total_bases=16)),
                                        read1_after_filtering=dict(total_reads=2,total_bases=8),read2_after_filtering=dict(total_reads=2,total_bases=8)))
        with self.assertRaisesRegex(SystemExit,'do not match fastp.json'):self.imported_v2()
        self.assertFalse((self.output/'binning').exists())
        self.assertEqual(json.loads((self.output/'initial/import_manifest.json').read_text())['status'],'failed')

    def test_existing_invalid_modern_qc_manifest_does_not_use_legacy_fallback(self):
        self.legacy_source()
        b.atomic_json(self.fixture/'qc/read_manifest.json',dict(schema='unsupported'))
        with self.assertRaisesRegex(ValueError,'Incompatible QC read manifest'):b.read_libraries([self.fixture])

    def test_import_rejects_changed_source_missing_reads_and_active_source_writer(self):
        import fcntl
        self.legacy_source()
        with (self.fixture/'pipeline.lock').open('r') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            with self.assertRaisesRegex(SystemExit,'Source pipeline is running'):self.imported_v2(['none'])
        registry=self.imported_v2(['none'])
        before=b.sha(registry['catalogue'])
        path=self.fixture/'classification/contig_classification.tsv';path.write_text(path.read_text().replace('Alpha sp.','Changed sp.'))
        with patch.object(quality,'preflight',return_value=(self.tools,self.identities)),self.assertRaisesRegex(SystemExit,'source/settings changed'):
            v2.cli(['-o',str(self.output)])
        self.assertEqual(b.sha(registry['catalogue']),before)
        other=self.root/'OtherV2';self.output=other
        (self.fixture/'qc/read_manifest.json').unlink()
        with self.assertRaisesRegex(SystemExit,'read_manifest'):self.imported_v2(['none'])

    def test_imported_curated_selection_expands_competitively_from_original_reads(self):
        original=self.legacy_source();registry=self.imported_v2(['none'])
        data=dict(schema='metahopper-v2-selection-1',catalogue_sha256=registry['catalogue_sha256'],candidate_signature=registry['signature'],baseline='taxonomy_genus',assignments={c:'Alpha' for c in original})
        selected=self.root/'imported_selection.json';selected.write_text(json.dumps(data));out=self.root/'expanded_import'
        config=json.loads(self.config.read_text());config['tools']['minimap2']=[sys.executable,str(self.qtool),'minimap2'];b.atomic_json(self.config,config)
        def mapping(runner,reference,reads,threads,label,strict=False,contig_bins=None,pools=None,**kwargs):
            self.assertTrue(all(Path(p).is_relative_to(self.fixture) for p in reads))
            if pools:
                self.assertEqual(set(contig_bins),set(original));self.assertNotIn('host',dict(b.fasta(reference)))
                self.assertEqual(set(dict(b.fasta(reference))),set(contig_bins))
                self.assertTrue(kwargs['recruit_mates']);self.assertEqual(kwargs['minimum_mapq'],10)
                for bid in set(contig_bins.values()):
                    for suffix in ('R1','R2'):
                        with gzip.open(pools.directory/(bid+'.'+suffix+'.fq.gz'),'wt') as handle:handle.write('@r\nACGT\n+\nIIII\n')
                        pools.suffix_counts[bid][suffix]=1
                    pools.counts[bid]=2;pools.bases[bid]=8
            return {cid:10 for cid,_ in b.fasta(reference)},{}
        with patch.object(quality,'preflight',return_value=(config['tools'],self.identities)),patch.object(expansion,'stream_mapping',side_effect=mapping):
            expansion.cli(['-i',str(self.output),'--bins',str(selected),'-o',str(out),'-c',str(self.config),'--mode','normal'])
        self.assertEqual(json.loads((out/'chosen_bins.json').read_text())[0]['mode'],'normal')
        self.assertTrue((out/'metahopper_final_bins.zip').exists())

    def test_explicit_all_backends_with_default_quality_and_standalone_report(self):
        before=b.sha(Path(legacy.__file__))
        registry=self.prepare_v2(checkm=True)
        sets={r['set'] for r in registry['bins']}
        self.assertEqual(sets,{'taxonomy_'+r for r in v2.RANKS}|{'metabat2_sensitive','metabat2_standard','metabat2_specific','comebin','taxvamb'})
        metrics=json.loads((self.output/'quality/quality.json').read_text())
        assessed={r['set'] for r in registry['bins'] if r['id'] in metrics}
        self.assertEqual(assessed,sets-{'taxonomy_'+r for r in v2.RANKS if r!='genus'})
        html=(self.output / (self.output.name + '.html')).read_text();self.assertIn('id="binsTab"',html);self.assertIn('id="plotTab"',html)
        self.assertNotIn('Annotations</button>',html)
        self.assertFalse((self.output/'companion').exists());self.assertFalse((self.output/'metahopper_portable.zip').exists())
        self.assertNotIn('companion/',html);self.assertNotIn('id="fasta"',html)
        self.assertNotIn('<script src=',html);self.assertNotIn('fetch(',html)
        self.assertNotIn('ACGT'*100,html)
        detached=self.root/'shared';detached.mkdir();shutil.copyfile(self.output / (self.output.name + '.html'),detached/'report.html')
        self.assertEqual(len(list(detached.iterdir())),1)
        self.assertEqual(b.sha(Path(legacy.__file__)),before)
        quality_time=(self.output/'quality/quality.tsv').stat().st_mtime_ns
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output),'-t','3'])
        self.assertEqual((self.output/'quality/quality.tsv').stat().st_mtime_ns,quality_time)
        commands=[json.loads(s)['command'] for s in (self.output/'binning/commands.jsonl').read_text().splitlines() if 'command' in json.loads(s)]
        maxps=[c[c.index('--maxP')+1] for c in commands if '--maxP' in c];self.assertEqual(maxps,['99','95','90'])

    def test_report_only_refresh_preserves_analysis_and_curation_identity(self):
        self.prepare_v2(['spraynpray'],checkm=True)
        paths=[self.output/'v2_run.json',self.output/'candidate_bins.json',self.output/'quality/quality.json',
               self.output/'initial/final/assembly/consolidated_contigs.fasta']
        before={str(p):(p.read_bytes(),p.stat().st_mtime_ns) for p in paths}
        html=self.output / (self.output.name + '.html');html.write_text('old presentation')
        with patch.object(legacy,'main',side_effect=AssertionError('No pipeline on refresh')),patch.object(quality,'preflight',side_effect=AssertionError('No external tool preflight on refresh')):
            v2.cli(['--refresh-report',str(self.output)])
        self.assertIn('Exclude names',html.read_text());self.assertIn('Zoom mode: scroll to zoom',html.read_text())
        self.assertEqual(before,{str(p):(p.read_bytes(),p.stat().st_mtime_ns) for p in paths})
        saved=json.loads((self.output/'quality/quality.json').read_text());next(iter(saved.values()))['completeness_percent']=100
        b.atomic_json(self.output/'quality/quality.json',saved)
        with self.assertRaisesRegex(SystemExit,'quality results changed'):v2.cli(['--refresh-report',str(self.output)])

    def test_requested_backend_failure_stops_before_report_and_can_resume(self):
        real=b.execute_method
        def fail(output,method,*args,**kwargs):
            if method=='comebin':raise RuntimeError('synthetic requested backend failure')
            return real(output,method,*args,**kwargs)
        with patch.object(b,'execute_method',side_effect=fail),self.assertRaisesRegex(SystemExit,'requested backend failure'):
            self.prepare_v2()
        self.assertEqual(json.loads((self.output/'v2_run.json').read_text())['status'],'failed')
        self.assertFalse((self.output / (self.output.name + '.html')).exists())
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output)])
        self.assertEqual(json.loads((self.output/'v2_run.json').read_text())['status'],'completed')

    def test_taxvamb_multiple_parents_recovery_preserves_other_completed_methods(self):
        for n, row in enumerate(self.calls):
            row.update(genus='Sodalis', species='Sodalis_sp', family='Family' + str(n))
        b.table(self.fixture / 'final/classification/contig_classification.tsv', self.calls, list(self.calls[0]))
        with patch.object(b, 'taxvamb_taxonomy', side_effect=lambda output: output / 'taxonomy.tsv'), \
             self.assertRaisesRegex(SystemExit, 'non-zero exit status 1'):
            self.prepare_v2()
        work = self.output / 'binning'
        self.assertIn('"Sodalis" has multiple parents', (work / 'taxvamb/run.log').read_text())
        self.assertEqual(json.loads((work / 'comebin/result.json').read_text())['status'], 'completed')
        # V2 refreshes this bookkeeping file on resume; check its contents separately.
        context = (work / 'comebin/v2_context.json').read_bytes()
        files = [work / name for name in ('input_manifest.json', 'mapping.json', 'taxonomy.tsv')]
        files += [p for p in (self.output / 'initial').rglob('*') if p.is_file()]
        files += [p for p in work.rglob('*') if p.is_file() and p.name != 'v2_context.json' and
                  (p.suffix in ('.bam', '.bai') or any(part in ('comebin', 'metabat2_sensitive',
                   'metabat2_standard', 'metabat2_specific') for part in p.relative_to(work).parts))]
        before = {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in files}
        with patch.object(legacy, 'main', side_effect=AssertionError('Reuse the completed initial stage')), \
             patch.object(quality, 'preflight', return_value=(self.tools, self.identities)):
            v2.cli(['-o', str(self.output)])
        after = {str(p): (b.sha(p), p.stat().st_mtime_ns) for p in files}
        self.assertEqual(before, after, [name for name in before if before[name] != after[name]])
        self.assertEqual((work / 'comebin/v2_context.json').read_bytes(), context)
        result = json.loads((work / 'taxvamb/result.json').read_text())
        self.assertEqual(result['status'], 'completed')
        self.assertIn('taxvamb/taxonomy.tsv', result['files'])
        self.assertIn('taxvamb/taxonomy_adjustments.tsv', result['files'])
        self.assertTrue((self.output / (self.output.name + '.html')).is_file())
        b.package(work)
        with zipfile.ZipFile(work / 'alternative_binning.zip') as archive:
            self.assertIn('taxvamb/taxonomy_adjustments.tsv', archive.namelist())

    def failing_marker_backend(self, repeated=False, unmatched=False, status=3):
        # Training is a fixture; preserve its artifact to prove recovery does not rerun it.
        template = r'''
elif name=='comebin':
 from tests.test_comebin_marker_outcome import marker_rows
 reference=Path(val('-a'));root=Path(val('-o'));root.mkdir(parents=True)
 (root/'trained_embeddings.fixture').write_text('preserved completed training')
 ids=[c for c,s in fasta(reference)]
 Path(str(reference)+'.bacar_marker.hmmout').write_text(marker_rows(ids,repeated=REPEATED,unmapped=UNMATCHED))
 Path(str(reference)+'.bacar_marker.2quarter_lencutoff_1001.seed.err').write_text('Marker hits mapped to input contigs, but no usable marker seed set could be generated.')
 print('RuntimeError: Marker seed generation failed with status STATUS; stderr=fixture')
 raise SystemExit(1)
'''.replace('REPEATED',repr(repeated)).replace('UNMATCHED',repr(unmatched)).replace('STATUS',str(status))
        # The subprocess also needs this checkout for the shared synthetic rows.
        tool=self.root/'limited_comebin.py'
        tool.write_text('import sys\nsys.path.insert(0,'+repr(str(Path(__file__).resolve().parents[1]))+')\n'+
                        TOOL.replace("elif name in ('vamb','comebin'):",template+"elif name in ('vamb','comebin'):"))
        self.tools['comebin']=[sys.executable,str(tool),'comebin']
        b.atomic_json(self.config,dict(tools=self.tools))

    def test_insufficient_comebin_seeds_continue_to_taxvamb_quality_and_explicit_report_status(self):
        self.failing_marker_backend();registry=self.prepare_v2(checkm=True)
        self.assertNotIn('comebin',registry['sets']);self.assertIn('taxvamb',registry['sets'])
        skipped=registry['backend_status'][0];self.assertEqual(skipped['status'],'skipped')
        self.assertEqual(skipped['marker_evidence']['contigs_per_marker'],{'1':38,'2':2})
        self.assertEqual(json.loads((self.output/'binning/comebin/result.json').read_text())['status'],'failed')
        self.assertEqual(json.loads((self.output/'binning/comebin/v2_skip.json').read_text())['status'],'skipped')
        state=json.loads((self.output/'v2_run.json').read_text());self.assertEqual(state['status'],'completed')
        self.assertNotIn('error',state);self.assertEqual(state['backend_status'][0]['reason_code'],'insufficient_marker_seeds')
        metrics=json.loads((self.output/'quality/quality.json').read_text())
        self.assertTrue(any(row['set']=='taxvamb' and row['id'] in metrics for row in registry['bins']))
        html=(self.output / (self.output.name + '.html')).read_text()
        self.assertIn('COMEbin skipped: insufficient marker seeds',html);self.assertIn('id="backendStatus"',html)

    def test_resume_old_marker_failure_preserves_training_mapping_and_metabat_outputs(self):
        self.failing_marker_backend()
        with patch.object(v2,'recover_no_seeds',return_value=None),self.assertRaises(SystemExit):self.prepare_v2()
        work=self.output/'binning'
        paths=[work/'mapping.json',work/'comebin/result.json',work/'comebin/run.log',work/'comebin/raw/trained_embeddings.fixture']
        paths += sorted(work.glob('metabat2_*/result.json'))
        before={str(p):(p.read_bytes(),p.stat().st_mtime_ns) for p in paths}
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output),'-t','3'])
        self.assertEqual(before,{str(p):(p.read_bytes(),p.stat().st_mtime_ns) for p in paths})
        self.assertFalse(list(work.glob('comebin.previous-*')))
        self.assertEqual(json.loads((work/'taxvamb/result.json').read_text())['status'],'completed')
        record=json.loads((self.output/'v2_run.json').read_text());self.assertEqual(record['status'],'completed');self.assertNotIn('error',record)
        signature=record['candidate_signature']
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)):
            v2.cli(['-o',str(self.output)])
        self.assertEqual(json.loads((self.output/'v2_run.json').read_text())['candidate_signature'],signature)
        proof=work/'contigs.fasta.bacar_marker.hmmout';proof.write_text(proof.read_text()+'# changed\n')
        with patch.object(legacy,'main',side_effect=self.fake_initial),patch.object(quality,'preflight',return_value=(self.tools,self.identities)),self.assertRaisesRegex(SystemExit,'skip evidence changed'):
            v2.cli(['-o',str(self.output)])

    def test_marker_parser_failure_or_sufficient_seeds_do_not_hide_backend_errors(self):
        for i, options in enumerate((dict(repeated=True),dict(unmatched=True),dict(status=2))):
            with self.subTest(options=options):
                self.output=self.root/f'FailedV2_{i}';self.failing_marker_backend(**options)
                with self.assertRaisesRegex(SystemExit,'non-zero exit status'):self.prepare_v2()
                self.assertFalse((self.output/'binning/comebin/v2_skip.json').exists())
                self.assertFalse((self.output / (self.output.name + '.html')).exists())

    def test_quality_corrupt_cache_and_incomplete_external_output_are_not_success(self):
        path=self.root/'bin.fasta';legacy.write_fasta(path,[('a','ACGT'*30)])
        bins=[dict(id='seed',fasta=str(path))];config=dict(tools=self.tools);output=self.root/'quality'
        scores=quality.assess(bins,output,config,identities=self.identities);self.assertEqual(scores['seed']['num_contigs'],1)
        (output/'quality.tsv').unlink();quality.assess(bins,output,config,identities=self.identities)
        self.assertTrue((output/'quality.tsv').exists())
        (output/'checkm.tsv').write_text('stale')
        original=legacy.Runner.run
        def broken(runner,tool,args,label,**kwargs):
            if tool=='checkm':Path(args[args.index('-f')+1]).write_text('Bin Id\tCompleteness\tContamination\n')
            else:return original(runner,tool,args,label,**kwargs)
        with patch.object(legacy.Runner,'run',broken),self.assertRaisesRegex(ValueError,'every submitted'):
            quality.assess(bins,output,config,identities=self.identities)
        self.assertEqual(json.loads((output/'quality_manifest.json').read_text())['status'],'failed')

    def selection_zip(self,registry,path,alter=None):
        members=list(self.records);label='Curated Alpha'
        manifest=dict(schema='metahopper-v2-selection-1',catalogue_sha256=registry['catalogue_sha256'],candidate_signature=registry['signature'],
                      baseline='taxonomy_genus',bins=[dict(id='bin_0001',label=label,file='bins/bin_0001.fasta',members=members)],assignments={cid:label for cid in members})
        if alter:alter(manifest)
        with zipfile.ZipFile(path,'w') as archive:
            archive.writestr('selection.json',json.dumps(manifest));archive.writestr('bins/bin_0001.fasta',self.catalogue.read_text())
        return path

    def selection_text(self,registry,path,assignments=None):
        # Run the report's real JS exporter and feed its bytes to the actual backend importer.
        script=legacy.HERE/'bin/_internal/metahopper_v2.js'
        ids = [cid for cid, _ in b.fasta(registry['catalogue'])]
        data=dict(catalogue_sha256=registry['catalogue_sha256'],candidate_signature=registry['signature'],points=[dict(id=c) for c in ids])
        payload=dict(data=data,assignments=assignments if assignments is not None else {c:'Curated Alpha' for c in ids})
        code="const fs=require('node:fs'),v=require(process.argv[1]),p=JSON.parse(fs.readFileSync(0,'utf8'));process.stdout.write(v.exportText(p.data,p.assignments,'taxonomy_genus'));"
        output=subprocess.run(['node','-e',code,str(script)],input=json.dumps(payload),text=True,capture_output=True,check=True).stdout
        path.write_text(output);return path

    def test_js_text_export_backend_import_and_saved_json_resolve_server_sequences(self):
        registry=self.prepare_v2(['none']);calls={r['contig']:r for r in self.calls}
        labels={cid:('Curated α' if i==0 else 'Curated β') for i,cid in enumerate(self.records)}
        source=self.selection_text(registry,self.root/'selection.tsv',labels)
        selected=expansion.import_selection(source,registry,calls)
        self.assertEqual([r['label'] for r in selected],['Curated α','Curated β'])
        self.assertEqual(dict(record for r in selected for record in r['records']),self.records)
        manifest=expansion.read_curation_text(source)
        saved=self.root/'curation.json';saved.write_text(json.dumps(manifest))
        self.assertEqual(expansion.import_selection(saved,registry,calls),selected)
        source.write_bytes(('\ufeff'+source.read_text().replace('\n','\r\n')).encode('utf-8'))
        self.assertEqual(expansion.import_selection(source,registry,calls),selected)

    def test_manual_directory_seeds_expand_without_a_per_contig_taxonomy_veto(self):
        from helper_scripts import metahopper_export as export
        self.calls[0].update(domain='Viruses', genus='Metaviridae_virus', tiara_class='unknown')
        self.calls[1].update(domain='Unclassified', genus='Unclassified', tiara_class='unknown')
        b.table(self.fixture / 'final/classification/contig_classification.tsv', self.calls, list(self.calls[0]))
        registry = self.prepare_v2(['none'])
        source = self.selection_text(registry, self.root / 'curated.tsv', {cid:'Ricket' for cid in self.records})
        folder = self.root / 'curated_fastas'
        export.cli(['--bins', str(source), '-i', str(self.output), '-o', str(folder)])
        out = self.root / 'expanded'
        def versions(root, destination, selected, config, args, context):
            self.assertEqual(selected[0]['label'], 'Ricket')
            self.assertEqual(set(selected[0]['members']), set(self.records))
            raise RuntimeError('Reached expansion with the exact curated FASTA membership')
        with patch.object(quality, 'preflight', return_value=(self.tools, self.identities)), \
             patch.object(expansion, 'expand_versions', side_effect=versions), \
             self.assertRaisesRegex(SystemExit, 'Reached expansion with the exact curated FASTA membership'):
            expansion.cli(['-i', str(self.output), '--bins', str(folder), '-o', str(out)])
        selected = json.loads((out / 'intermediate_files/selection/selection.json').read_text())
        self.assertEqual(set(selected['bins'][0]['members']), set(self.records))

    def test_text_import_rejects_duplicate_unknown_wrong_run_and_empty_assignments(self):
        registry=self.prepare_v2(['none']);calls={r['contig']:r for r in self.calls}
        source=self.selection_text(registry,self.root/'selection.tsv');text=source.read_text();cid=next(iter(self.records))
        for changed,reason in [
            (text+cid+'\tCurated Alpha\n','Duplicate'),
            (text.replace(cid,'unknown'),'Unknown curated contig'),
            (text.replace(registry['signature'],'other-run'),'different V2'),
            ('\n'.join(text.splitlines()[:3])+'\n','No curated assignments'),
            (text.replace('contig\tbin','contig\twrong'),'Unrecognized'),
        ]:
            source.write_text(changed)
            with self.assertRaisesRegex(ValueError,reason):expansion.import_selection(source,registry,calls)
        source.write_text(text);Path(registry['catalogue']).write_text('>changed\nACGT\n')
        with self.assertRaisesRegex(ValueError,'catalogue changed'):expansion.import_selection(source,registry,calls)

    def test_saved_subset_js_export_resolves_only_explicitly_chosen_contigs(self):
        registry=self.prepare_v2(['none']);calls={r['contig']:r for r in self.calls}
        cid=next(iter(self.records))
        source=self.selection_text(registry,self.root/'metahopper_saved_bins.tsv',{cid:'Chosen bin'})
        selected=expansion.import_selection(source,registry,calls)
        self.assertEqual(len(selected),1)
        self.assertEqual(selected[0]['label'],'Chosen bin')
        self.assertEqual(dict(selected[0]['records']),{cid:self.records[cid]})

    def test_selection_rejects_wrong_run_overlap_modified_sequences_and_zip_paths(self):
        registry=self.prepare_v2(['none']);calls={r['contig']:r for r in self.calls}
        source=self.selection_zip(registry,self.root/'selection.zip')
        selected=expansion.import_selection(source,registry,calls);self.assertEqual(len(selected[0]['members']),2)
        wrong=self.selection_zip(registry,self.root/'wrong.zip',lambda m:m.update(candidate_signature='wrong'))
        with self.assertRaisesRegex(ValueError,'different V2'):expansion.import_selection(wrong,registry,calls)
        with zipfile.ZipFile(source,'a') as archive:archive.writestr('../outside','x')
        with self.assertRaisesRegex(ValueError,'Unsafe'):expansion.import_selection(source,registry,calls)
        directory=self.root/'bins';directory.mkdir();shutil.copyfile(self.catalogue,directory/'Alpha.fasta');shutil.copyfile(self.catalogue,directory/'Duplicate.fasta')
        with self.assertRaisesRegex(ValueError,'multiple curated owners'):expansion.import_selection(directory,registry,calls)
        (directory/'Duplicate.fasta').unlink();(directory/'Alpha.fasta').write_text(self.catalogue.read_text().replace('ACGT','TGCA'))
        with self.assertRaisesRegex(ValueError,'differs'):expansion.import_selection(directory,registry,calls)

    def expansion_mapping(self,runner,reference,reads,threads,label,strict=False,contig_bins=None,pools=None,**kwargs):
        if pools:
            import pysam
            from bin._internal.core import route_group
            sequences=dict(b.fasta(reference))
            self.assertEqual(sequences,self.records)
            self.assertTrue(set(contig_bins).issubset(sequences))
            self.assertFalse(strict);self.assertTrue(kwargs['recruit_mates']);self.assertEqual(kwargs['minimum_mapq'],10)
            header=pysam.AlignmentHeader.from_references(list(sequences),list(map(len,sequences.values())))
            for owner in dict.fromkeys(contig_bins.values()):
                cid=next(cid for cid,bid in contig_bins.items() if bid==owner)
                name='exclusive_'+owner
                left=pysam.AlignedSegment.fromstring(f'{name}\t73\t{cid}\t1\t60\t4M\t*\t0\t0\tACGT\tIIII',header)
                right=pysam.AlignedSegment.fromstring(f'{name}\t133\t{cid}\t1\t0\t*\t=\t1\t0\tTGCA\tIIII',header)
                self.assertEqual(route_group([left,right],True,contig_bins,pools,recruit_mates=kwargs['recruit_mates'],minimum_mapq=kwargs['minimum_mapq']),'accepted_template')
        return {cid:10 for cid,_ in b.fasta(reference)},{}

    def test_expansion_defaults_to_one_normal_assembly_and_never_runs_functional_analysis(self):
        registry=self.prepare_v2(['none']);source=self.selection_text(registry,self.root/'selection.tsv');out=self.root/'expanded'
        config=json.loads(self.config.read_text())
        with patch.object(quality,'preflight',return_value=(config['tools'],self.identities)),\
             patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping) as mapping,\
             patch('bin.metahopper_annotate.annotate_run',side_effect=AssertionError('Expansion must not run Bakta')),\
             patch('bin.metahopper_pathways.run_pathways',side_effect=AssertionError('Expansion must not run PathwayGenie')):
            argv=['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config),'-t','2']
            expansion.cli(argv)
            def assembly_commands():
                return [json.loads(r)['command'] for r in (out/'intermediate_files/logs/commands.jsonl').read_text().splitlines() if 'unicycler' in json.loads(r)['command'] and 'label' not in json.loads(r)]
            self.assertEqual(len(assembly_commands()),1);self.assertIn('normal',assembly_commands()[0])
            self.assertEqual(assembly_commands()[0][assembly_commands()[0].index('--verbosity')+1], '2')
            self.assertEqual(sum(call.kwargs.get('pools') is not None for call in mapping.call_args_list),1)
            expansion.cli(argv)
            self.assertEqual(len(assembly_commands()),1)
            self.assertEqual(sum(call.kwargs.get('pools') is not None for call in mapping.call_args_list),1)
        versions=json.loads((out/'versions.json').read_text());self.assertEqual({r['mode'] for r in versions},{'seed','normal'})
        self.assertEqual(len(json.loads((out/'quality/quality.json').read_text())),2)
        chosen=json.loads((out/'chosen_bins.json').read_text());self.assertEqual(chosen[0]['mode'],'normal');self.assertEqual(chosen[0]['seed_rank'],'genus')
        self.assertTrue((out/'bins/curated/Curated_Alpha.fasta').is_file())
        final=list(b.fasta(out/'assembly.fasta'));self.assertEqual(len(final),1);self.assertIn('Curated_Alpha__normal_',final[0][0])
        calls=b.read_table(out/'classification/contig_classification.tsv',['genus']);self.assertEqual(calls[0]['genus'],'Alpha')
        import re
        payload=json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>',(out/(out.name+'.html')).read_text(),re.S)[1])
        self.assertEqual([row['label'] for row in payload['bins']],['Curated Alpha'])
        self.assertEqual(payload['bins'][0]['assembly_mode'],'normal')
        self.assertEqual({p['id'] for p in payload['points']},{c for c,_ in final})
        with zipfile.ZipFile(out/'metahopper_final_bins.zip') as archive:
            self.assertIn('bin_comparison.tsv',archive.namelist());self.assertNotIn('final/annotation/curated/summary.tsv',archive.namelist())
        self.assertFalse((out/'final/annotation').exists());self.assertFalse((out/'final/pathways').exists())
        self.assertEqual(json.loads((out/'expansion_run.json').read_text())['status'],'completed')
        self.assertFalse(list((out/'intermediate_files/versions').glob('*/normal/native')))

    def test_expansion_preserves_failed_spades_logs_and_archives_them_on_retry(self):
        registry = self.prepare_v2(['none'])
        source = self.selection_text(registry, self.root/'selection.tsv')
        out = self.root/'expanded_failure'
        argv = ['-i', str(self.output), '--bins', str(source), '-o', str(out), '-c', str(self.config)]
        original = self.qtool.read_text()
        successful = " d=Path(val('-o'));d.mkdir(parents=True);(d/'assembly.fasta').write_text('>native\\n'+'ACGT'*15000+'\\n')"
        failed = """ d=Path(val('-o'));(d/'spades_assembly').mkdir(parents=True)
 (d/'unicycler.log').write_text('Unicycler detailed log\\n')
 (d/'spades_assembly/spades.log').write_text('== Error == synthetic SPAdes failure\\n')
 print('Error: SPAdes encountered an error:')
 raise SystemExit(1)"""
        self.assertIn(successful, original)
        self.qtool.write_text(original.replace(successful, failed))
        with patch.object(expansion, 'stream_mapping', side_effect=self.expansion_mapping) as mapping:
            output = StringIO()
            with redirect_stdout(output), self.assertRaisesRegex(SystemExit, 'unicycler exited 1'):
                expansion.cli(argv)
            stages = list((out/'intermediate_files/versions').glob('*/normal/result.json'))
            self.assertEqual(len(stages), 1)
            stage = stages[0].parent
            state = json.loads(stages[0].read_text())
            native = out/state['failed_work_directory']
            self.assertEqual(state['status'], 'failed')
            self.assertEqual(native, stage/'native')
            spades_log = native/'spades_assembly/spades.log'
            self.assertIn('synthetic SPAdes failure', spades_log.read_text())
            self.assertTrue((native/'unicycler.log').is_file())
            self.assertIn('working files retained at: '+str(native), output.getvalue())
            self.assertTrue(list((out/'intermediate_files/work/read_pools').glob('*.fq.gz')))
            self.assertEqual(json.loads((out/'expansion_run.json').read_text())['status'], 'failed')
            self.assertFalse((out/(out.name+'.html')).exists())
            self.qtool.write_text(original)
            expansion.cli(argv)
            self.assertEqual(sum(call.kwargs.get('pools') is not None for call in mapping.call_args_list),1)
        archived = list(stage.parent.glob('normal.previous-*'))
        self.assertEqual(len(archived), 1)
        self.assertIn('synthetic SPAdes failure', (archived[0]/'native/spades_assembly/spades.log').read_text())
        completed = json.loads((stage/'result.json').read_text())
        self.assertEqual(completed['status'], 'completed')
        self.assertNotIn('failed_work_directory', completed)
        self.assertFalse((stage/'native').exists())
        self.assertEqual(json.loads((out/'expansion_run.json').read_text())['status'], 'completed')

    def test_expansion_preserves_native_assembly_if_result_processing_fails(self):
        registry = self.prepare_v2(['none'])
        source = self.selection_text(registry, self.root/'selection.tsv')
        out = self.root/'expanded_no_eligible_contigs'
        with patch.object(expansion, 'stream_mapping', side_effect=self.expansion_mapping), \
             self.assertRaisesRegex(SystemExit, 'Unicycler emitted no contigs above minimum length'):
            expansion.cli(['-i', str(self.output), '--bins', str(source), '-o', str(out),
                           '-c', str(self.config), '--min-contig-len', '70000'])
        stages = list((out/'intermediate_files/versions').glob('*/normal/result.json'))
        self.assertEqual(len(stages), 1)
        state = json.loads(stages[0].read_text())
        self.assertEqual(state['status'], 'failed')
        self.assertTrue((out/state['failed_work_directory']/'assembly.fasta').is_file())

    def test_expansion_mode_choices_map_once_and_assemble_exclusive_pools_separately(self):
        registry=self.prepare_v2(['none'])
        source=self.selection_text(registry,self.root/'selection.tsv',dict(zip(self.records,['Bin/one','Bin?one'])))
        for mode in ('conservative','bold'):
            with self.subTest(mode=mode):
                out=self.root/('expanded_'+mode);received=[];original_run=legacy.Runner.run
                def run(runner,tool,args,label,**kwargs):
                    if tool=='unicycler':
                        self.assertEqual(args[args.index('--mode')+1],mode)
                        received.append([gzip.open(args[args.index(flag)+1],'rt').read() for flag in ('-1','-2')])
                    return original_run(runner,tool,args,label,**kwargs)
                with patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping) as mapping,patch.object(legacy.Runner,'run',run):
                    expansion.cli(['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config),'--mode',mode])
                self.assertEqual(sum(call.kwargs.get('pools') is not None for call in mapping.call_args_list),1)
                self.assertEqual(len(received),2)
                self.assertEqual(len({left.splitlines()[0] for left,_ in received}),2)
                for left,right in received:
                    self.assertEqual(left.splitlines()[0],right.splitlines()[0])
                    self.assertIn('\nACGT\n',left);self.assertIn('\nTGCA\n',right)
                registry_out=json.loads((out/'candidate_bins.json').read_text())
                self.assertEqual({row['label'] for row in registry_out['bins']},{'Bin/one','Bin?one'})
                self.assertEqual({Path(row['fasta']).name for row in registry_out['bins']},{'Bin_one.fasta','Bin_one_1.fasta'})
                self.assertEqual(len({cid for row in registry_out['bins'] for cid in row['members']}),2)
                recruitment=json.loads((out/'recruitment.json').read_text())
                self.assertEqual(recruitment['reference_basis'],'full_candidate_catalogue')
                self.assertTrue(recruitment['exclusive_templates']);self.assertEqual(recruitment['minimum_mapq'],10)
                self.assertEqual([row['read_records'] for row in recruitment['bins'].values()],[2,2])

    def test_competitive_reference_keeps_unselected_contigs_as_competitors(self):
        registry=self.prepare_v2(['none']);cid=next(iter(self.records))
        source=self.selection_text(registry,self.root/'selection.tsv',{cid:'Chosen'})
        out=self.root/'expanded_subset'
        before=b.sha(registry['catalogue'])
        with patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping) as mapping:
            expansion.cli(['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config)])
        calls=[call for call in mapping.call_args_list if call.kwargs.get('pools') is not None]
        self.assertEqual(len(calls),1);self.assertEqual(set(calls[0].kwargs['contig_bins']),{cid})
        self.assertEqual(before,b.sha(registry['catalogue']))
        self.assertFalse(Path(registry['catalogue']+'.bwt').exists())

    def test_independent_expansion_outputs_cannot_be_reused_as_competitive_results(self):
        registry=self.prepare_v2(['none']);source=self.selection_text(registry,self.root/'selection.tsv')
        out=self.root/'expanded_policy'
        argv=['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config)]
        with patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping):expansion.cli(argv)
        before=b.sha(out/'assembly.fasta')
        state=json.loads((out/'expansion_run.json').read_text())
        state['context']['recruitment']='independent_bins_retain_mates'
        state['context'].pop('recruitment_reference')
        state['signature']=expansion.digest(state['context'])
        b.atomic_json(out/'expansion_run.json',state)
        with self.assertRaisesRegex(SystemExit,'inputs/settings changed'):expansion.cli(argv)
        self.assertEqual(before,b.sha(out/'assembly.fasta'))

    def test_damaged_cached_pool_is_recruited_again_before_assembly_retry(self):
        registry=self.prepare_v2(['none']);source=self.selection_text(registry,self.root/'selection.tsv')
        out=self.root/'expanded_damaged_pool'
        argv=['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config)]
        original=legacy.Runner.run;fail=[True]
        def run(runner,tool,args,label,**kwargs):
            if tool=='unicycler' and fail[0]:
                fail[0]=False;raise RuntimeError('synthetic failed assembly')
            return original(runner,tool,args,label,**kwargs)
        with patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping) as mapping, \
             patch.object(legacy.Runner,'run',run):
            with self.assertRaisesRegex(SystemExit,'synthetic failed assembly'):expansion.cli(argv)
            pool=next((out/'intermediate_files/work/read_pools').glob('*.R1.fq.gz'))
            pool.write_bytes(b'incomplete replacement')
            expansion.cli(argv)
            self.assertEqual(sum(call.kwargs.get('pools') is not None for call in mapping.call_args_list),2)
        self.assertEqual(json.loads((out/'expansion_run.json').read_text())['status'],'completed')

    def test_expansion_reports_only_new_assemblies_even_when_size_and_quality_are_worse(self):
        registry=self.prepare_v2(['none']);source=self.selection_text(registry,self.root/'selection.tsv');out=self.root/'expanded_worse'
        text=self.qtool.read_text()
        text=text.replace("'ACGT'*15000", "'ACGT'*3000")
        old="p.stem+'\\t96\\t1\\n'"
        new="p.stem+('\\t20\\t15\\n' if '__normal_' in p.read_text() else '\\t96\\t1\\n')"
        self.assertIn(old,text);self.qtool.write_text(text.replace(old,new))
        with patch.object(expansion,'stream_mapping',side_effect=self.expansion_mapping):
            expansion.cli(['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config)])
        final=list(b.fasta(out/'assembly.fasta'))
        self.assertEqual(sum(len(s) for _,s in final),12000)
        chosen=json.loads((out/'chosen_bins.json').read_text())[0]
        self.assertEqual(chosen['mode'],'normal');self.assertEqual(chosen['completeness_percent'],20);self.assertEqual(chosen['contamination_percent'],15)
        comparison=b.read_table(out/'bin_comparison.tsv',['bin'])[0]
        self.assertEqual(comparison['bin'],'Curated Alpha')
        self.assertEqual(float(comparison['before_total_length_bp']),60000);self.assertEqual(float(comparison['after_total_length_bp']),12000)
        self.assertEqual(float(comparison['before_completeness_percent']),96);self.assertEqual(float(comparison['after_completeness_percent']),20)
        self.assertEqual(float(comparison['after_contamination_percent']),15)
        report_bins=json.loads((out/'candidate_bins.json').read_text())['bins']
        self.assertEqual(len(report_bins),1);self.assertEqual(report_bins[0]['original_quality']['completeness_percent'],96)
        self.assertEqual(report_bins[0]['members'],[cid for cid,_ in final])
        from bin._internal.metahopper_best_bins import collect
        source_hashes={p: b.sha(p) for p in out.rglob('*') if p.is_file()}
        best,decisions=collect(out)
        self.assertEqual(decisions[0]['chosen_version'],'original')
        self.assertEqual(decisions[0]['selected_completeness_percent'],96)
        self.assertEqual(sum(len(s) for _,s in b.fasta(best/decisions[0]['file'])),60000)
        self.assertEqual(source_hashes,{p: b.sha(p) for p in source_hashes})

    def test_expansion_without_recruited_reads_reports_the_bin_and_never_substitutes_the_original(self):
        registry=self.prepare_v2(['none']);source=self.selection_text(registry,self.root/'selection.tsv');out=self.root/'expanded_empty'
        with patch.object(expansion,'stream_mapping',return_value=({},{})),self.assertRaisesRegex(SystemExit,'No QC reads mapped to bin Curated Alpha'):
            expansion.cli(['-i',str(self.output),'--bins',str(source),'-o',str(out),'-c',str(self.config)])
        self.assertFalse((out/(out.name+'.html')).exists())
        self.assertEqual(json.loads((out/'expansion_run.json').read_text())['status'],'failed')

    def test_supervised_quality_runs_by_default_without_a_checkm_flag(self):
        registry = self.prepare_v2(['spraynpray'])
        state = json.loads((self.output / 'v2_run.json').read_text())
        self.assertTrue(state['candidate_quality'])
        metrics = json.loads((self.output / 'quality/quality.json').read_text())
        self.assertEqual(set(metrics), {row['id'] for row in registry['bins'] if row['evaluate']})
        self.assertTrue(all(row['status'] == 'completed' for row in metrics.values()))

    def test_unsupervised_external_sets_use_the_same_quality_assessment(self):
        registry = self.prepare_v2(['metabat'])
        metrics = quality.assess_external_candidates(self.output, ['metabat2'], dict(tools=self.tools),
                                                     threads=2, identities=self.identities)
        self.assertEqual(set(metrics), {row['id'] for row in registry['bins']})
        self.assertTrue(all(row['status'] == 'completed' for row in metrics.values()))
        first = {p: p.stat().st_mtime_ns for p in (self.output / 'binning/quality').rglob('report.tsv')}
        quality.assess_external_candidates(self.output, ['metabat2'], dict(tools=self.tools),
                                          threads=2, identities=self.identities)
        self.assertEqual(first, {p: p.stat().st_mtime_ns for p in first})

    def test_quality_preflight_reads_effective_checkm_registration(self):
        package=self.root/'checkm';package.mkdir();(package/'__init__.py').write_text('')
        database=self.root/'registered_db';(database/'hmms').mkdir(parents=True);(database/'hmms/checkm.hmm').write_text('marker data')
        (package/'DATA_CONFIG').write_text(json.dumps(dict(dataRoot=str(database))))
        launcher=self.root/'launcher.py'
        launcher.write_text("import sys;sys.path.insert(0,"+repr(str(self.root))+");"+
                            "exec(sys.argv[3]) if sys.argv[1]=='python' else print('--tab_table --reduced_tree')")
        tools=dict(self.tools,checkm=[sys.executable,str(launcher),'checkm'])
        with patch.dict(os.environ,{},clear=False):
            os.environ.pop('CHECKM_DATA_PATH',None)
            _,identities=self.quality_preflight(dict(tools=tools))
        self.assertEqual(identities['checkm_root'],str(database))
        (database/'hmms/checkm.hmm').unlink()
        with patch.dict(os.environ,{},clear=False):
            os.environ.pop('CHECKM_DATA_PATH',None)
            with self.assertRaisesRegex(ValueError,'marker database'):self.quality_preflight(dict(tools=tools))

    def test_taxonomic_catch_all_is_not_scored_as_a_genus(self):
        registry=self.prepare_v2(['spraynpray']);folder=self.output/'initial/final/bins/genus'
        records=list(self.records.items());legacy.write_fasta(folder/'Alpha.fasta',records[:1]);legacy.write_fasta(folder/'unclassified_Bacteria.fasta',records[1:])
        registry=v2.candidate_registry(self.output)
        catch=next(r for r in registry['bins'] if r['label']=='unclassified_Bacteria')
        self.assertFalse(catch['evaluate']);self.assertIn('catch-all',catch['quality_note'])

    def test_standalone_report_embeds_graph_reader_and_sequence_fingerprints(self):
        import hashlib
        registry=self.prepare_v2(['none'])
        data=report_data(self.output,registry,{})
        self.assertEqual({p['id']:p['sequence_sha256'] for p in data['points']},
                         {cid:hashlib.sha256(seq.upper().encode('ascii')).hexdigest() for cid,seq in self.records.items()})
        write_report(self.output,registry,{})
        html=(self.output / (self.output.name + '.html')).read_text()
        self.assertIn('id="showGraph"',html)
        self.assertNotIn('id="graphFile"',html)
        self.assertIn('id="assemblyFile"',html)
        self.assertNotIn('id="graphPathFasta"',html)
        self.assertIn('id="graphPathTsv"',html)
        self.assertIn('metahopper_export.py -i RUN --path path.tsv -o path.fasta',html)
        self.assertIn('const V2Sequences',html)
        self.assertIn('new Worker(url)',html)
        self.assertNotIn('__GRAPH_SCRIPT__',html)
        self.assertNotIn('__SEQUENCE_SCRIPT__',html)
        self.assertNotIn('<script src=',html)

    def test_report_rejects_stale_scores_and_escapes_bin_labels(self):
        registry=self.prepare_v2(['spraynpray']);row=registry['bins'][0]
        row['label']='</script><img src=x onerror=alert(1)>'
        write_report(self.output,registry,{})
        self.assertNotIn('</script><img', (self.output / (self.output.name + '.html')).read_text())
        with self.assertRaisesRegex(ValueError,'Stale quality'):
            report_data(self.output,registry,{row['id']:dict(input_sha256='wrong')})

if __name__=='__main__':unittest.main()
