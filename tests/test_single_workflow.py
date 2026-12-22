"""One public workflow, flat output, graceful surveys and raw trusted recruitment."""
import argparse
import contextlib
import gzip
import io
import json
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from bin._internal import metahopper_curation as curation
from bin._internal import metahopper_pipeline as pipeline
from bin._internal import metahopper_trusted as trusted
from bin._internal.core import route_group
from bin._internal.metahopper_v2_report import report_data
from tests import test_metahopper_resume as fixtures
from tests import test_v2_pipeline as native_fixtures
from bin._internal import metahopper_scg as scg
from bin._internal import metahopper_v2_expand as expansion
from bin import metahopper_binning as b


class SingleWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.f=fixtures.PipelineTests();self.f.setUp();self.addCleanup(self.f.tearDown)
        self.quality=patch.object(curation.quality,'preflight',return_value=({},dict(synthetic=True)))
        self.quality.start();self.addCleanup(self.quality.stop)
        f=self.f
        self.tokens=['-1',str(f.raw),'--assembly',str(f.assembly),'-o',str(f.out),'-c',str(f.config),
                     '--prefilter','none','--skip-phyloflash','--min-bin-length','1000','--binning','spraynpray','--scg-hmm',str(f.hmm)]

    def run_workflow(self,extra=(),resume=False):
        with contextlib.redirect_stdout(io.StringIO()):
            curation.cli((['-o',str(self.f.out)] if resume else self.tokens)+list(extra))
        return json.loads((self.f.out/'run.json').read_text())

    def test_one_workflow_writes_public_bins_quality_report_and_resumes_without_raw_inputs(self):
        state=self.run_workflow();root=self.f.out
        self.assertEqual((state['workflow'],state['phase']),('curation','awaiting_curation'))
        self.assertFalse((root/'initial').exists());self.assertFalse((root/'binning').exists())
        self.assertTrue((root/'bins/spraynpray/genus/Sodalis.fasta').is_file())
        self.assertTrue((root/'quality/quality.tsv').is_file());self.assertTrue((root/(root.name+'.html')).is_file())
        first=self.f.counts.copy();self.f.raw.rename(self.f.raw.with_suffix('.moved'));self.f.assembly.rename(self.f.assembly.with_suffix('.moved'))
        self.run_workflow(resume=True);self.assertEqual(first,self.f.counts)
        self.run_workflow();self.assertEqual(first,self.f.counts)
        curation.cli(['--refresh-report',str(root)])

    def test_pooled_unicycler_and_circularity_survive_final_contig_renaming(self):
        original=self.f.run_tool
        def run(tool,args,label,**kwargs):
            value=original(tool,args,label,**kwargs)
            if tool=='unicycler':
                path=Path(args[args.index('-o')+1])/'assembly.fasta'
                path.write_text(path.read_text().replace('>1\n','>1 circular=true depth=17.5x\n'))
            return value
        with patch.object(pipeline.Runner,'run',side_effect=run):self.run_workflow(['--add-unicycler'])
        root=self.f.out;registry=json.loads((root/'candidate_bins.json').read_text())
        data=report_data(root,registry,json.loads((root/'quality/quality.json').read_text()))
        self.assertEqual(len(data['points']),1);self.assertIs(data['points'][0]['circular'],True)
        self.assertEqual(data['points'][0]['assembler_depth'],17.5)
        self.assertEqual(self.f.counts['unicycler'],1)

    def test_phyloflash_failure_keeps_diagnostics_and_does_not_stop_main_analysis(self):
        self.tokens.remove('--skip-phyloflash')
        data=json.loads(self.f.config.read_text());data['phyloflash_db']=str(self.f.root);self.f.config.write_text(json.dumps(data))
        with patch.object(pipeline,'_run_phyloflash',side_effect=RuntimeError('synthetic EMIRGE failure')):state=self.run_workflow()
        self.assertEqual(state['status'],'completed');self.assertEqual(self.f.counts['fastp'],1)
        self.assertIn('synthetic EMIRGE failure',(self.f.out/'intermediate_files/logs/phyloflash.log').read_text())
        html=(self.f.out/(self.f.out.name+'.html')).read_text();self.assertIn('phyloflash_failure',html)
        self.assertIn('logs/phyloflash.log',html)

    def test_trusted_subset_goes_to_fastp_but_phyloflash_receives_original_reads(self):
        self.tokens.remove('--skip-phyloflash');data=json.loads(self.f.config.read_text());data['phyloflash_db']=str(self.f.root)
        self.f.config.write_text(json.dumps(data));observed=[];original=self.f.run_tool
        def mapping(runner,reference,reads,threads,label,**kwargs):
            self.assertEqual(str(reads[0]),str(self.f.raw));self.assertTrue(kwargs['recruit_mates'])
            pool=kwargs['pools'];path=pool.directory/'trusted.SE.fq.gz'
            with gzip.open(path,'wt') as handle:handle.write('@selected\nACGT\n+\nIIII\n')
            pool.counts['trusted']=1
            return {},{'accepted':1}
        def survey(runner,args,*others):observed.append(('phyloflash',args.read1))
        def run(tool,args,label,**kwargs):
            if tool=='fastp':observed.append(('fastp',str(args[args.index('-i')+1])))
            return original(tool,args,label,**kwargs)
        with patch.object(trusted,'stream_mapping',side_effect=mapping),patch.object(pipeline,'_run_phyloflash',side_effect=survey),patch.object(pipeline.Runner,'run',side_effect=run):
            self.run_workflow(['--trusted-contigs',str(self.f.assembly)])
        self.assertEqual(observed[0],('phyloflash',str(self.f.raw)))
        self.assertTrue(observed[1][1].endswith('recruited_reads/trusted.SE.fq.gz'))
        saved=json.loads((self.f.out/'run.json').read_text());self.assertEqual(saved['arguments']['read1'],str(self.f.raw))


class TrustedPairTests(unittest.TestCase):
    def test_one_mapped_mate_keeps_the_whole_original_template(self):
        records=[SimpleNamespace(is_secondary=False,is_supplementary=False,is_unmapped=False,mapping_quality=0,
                                 reference_name='trusted',is_read1=True,is_read2=False),
                 SimpleNamespace(is_secondary=False,is_supplementary=False,is_unmapped=True,mapping_quality=0,
                                 reference_name=None,is_read1=False,is_read2=True)]
        writes=[];pool=SimpleNamespace(write=lambda bid,suffix,record:writes.append(suffix))
        result=route_group(records,True,{'trusted':'pool'},pool,recruit_mates=True,minimum_mapq=0)
        self.assertEqual(result,'accepted_template');self.assertEqual(writes,['R1','R2'])
        writes.clear();route_group(records,True,{'trusted':'pool'},pool)
        self.assertEqual(writes,[])


class UnifiedNativeTests(unittest.TestCase):
    def setUp(self):
        self.f=native_fixtures.V2Tests();self.f.setUp();self.addCleanup(self.f.doCleanups)
        self.root=self.f.fixture
        (self.root/'bins/spraynpray').mkdir(parents=True)
        shutil.move(self.root/'final/bins/genus',self.root/'bins/spraynpray/genus')
        shutil.rmtree(self.root/'final/bins')
        proteins=self.root/'proteins.faa'
        proteins.write_text(''.join('>'+cid+'_1\n'+'M'*100+'\n' for cid in self.f.records))
        config=json.loads(self.f.config.read_text())
        scg.profile(pipeline.Runner(config,self.root,24),scg.DEFAULT_HMM,self.f.catalogue,proteins,self.root/'final/scg',2,log=lambda s:None)
        self.args=pipeline.argument_parser(supervised=True).parse_args(['-o',str(self.root),'-c',str(self.f.config),'-t','2'])
        self.args.memory=24;self.args.ranks=['genus']
        self.manifest=dict(status='completed',workflow='curation',arguments=vars(self.args))
        b.atomic_json(self.root/'run.json',self.manifest)

    def finish(self):
        with contextlib.redirect_stdout(io.StringIO()):
            curation.finish(self.root,self.args,json.loads(self.f.config.read_text()),self.manifest)
        return json.loads((self.root/'candidate_bins.json').read_text())

    def test_default_native_binners_publish_together_and_reuse_mapping(self):
        registry=self.finish()
        self.assertEqual(set(registry['sets']),{'taxonomy_genus','metabat2_sensitive','metabat2_standard','metabat2_specific'})
        self.assertTrue(all(Path(r['fasta']).is_relative_to(self.root/'bins') for r in registry['bins']))
        self.assertFalse((self.root/'binning').exists());self.assertFalse((self.root/'initial').exists())
        from bin.metahopper_report import RunLayout
        self.assertEqual(RunLayout(self.root).bins_dir,self.root/'bins/spraynpray')
        before=(self.root/'work/binning/commands.jsonl').read_bytes()
        self.finish();self.assertEqual((self.root/'work/binning/commands.jsonl').read_bytes(),before)

    def test_expansion_of_second_assembly_uses_matching_reference_and_writes_fresh_report(self):
        self.args.binning=['spraynpray'];self.manifest['arguments']=vars(self.args)
        provenance=self.root/'final/assembly/contig_provenance.tsv'
        provenance.write_text(provenance.read_text().replace('\toriginal\t','\treassembled\t'))
        registry=self.finish()
        selected=self.f.selection_text(registry,self.f.root/'selection.tsv')
        config=json.loads(self.f.config.read_text())
        config['tools']['minimap2']=[sys.executable,str(self.f.qtool),'minimap2']
        self.f.qtool.write_text(self.f.qtool.read_text().replace('>native\\n','>native circular=true depth=20.0x\\n'))
        b.atomic_json(self.f.config,config);out=self.f.root/'expanded_flat'
        def mapping(runner,reference,reads,threads,label,**kwargs):
            pools=kwargs.get('pools')
            if pools:
                self.assertEqual(dict(b.fasta(reference)),self.f.records)
                self.assertEqual(set(kwargs['contig_bins']),set(self.f.records))
                for bid in set(kwargs['contig_bins'].values()):
                    for suffix in ('R1','R2'):
                        with gzip.open(pools.directory/(bid+'.'+suffix+'.fq.gz'),'wt') as handle:handle.write('@r\nACGT\n+\nIIII\n')
                        pools.suffix_counts[bid][suffix]=1
                    pools.counts[bid]=2;pools.bases[bid]=8
            return {cid:10 for cid,_ in b.fasta(reference)},{}
        with patch.object(expansion.quality,'preflight',return_value=(config['tools'],self.f.identities)),patch.object(expansion,'stream_mapping',side_effect=mapping),contextlib.redirect_stdout(io.StringIO()):
            expansion.cli(['-i',str(self.root),'--bins',str(selected),'-o',str(out),'-c',str(self.f.config),'--mode','normal'])
        self.assertTrue(list((out/'bins/curated').glob('*.fasta')))
        self.assertFalse((out/'initial').exists());self.assertFalse((out/'final/bins').exists())
        self.assertTrue((out/'binarena/binarena_input.tsv').is_file())
        marker=json.loads((out/'scg/contig_scgs.json').read_text())
        self.assertEqual(marker['total_markers'],104)
        html=(out/(out.name+'.html')).read_text();self.assertIn('"phase":"expanded"',html)
        self.assertIn('"coverage":10',html);self.assertIn('"scg":{}',html);self.assertIn('"circular":true',html)

if __name__=='__main__':unittest.main()
