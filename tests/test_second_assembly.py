"""One read pool, second-assembly selection and native diagnostic preservation."""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest

from helper_scripts._internal import metahopper_pipeline as pipeline
from helper_scripts._internal.core import route_group
from helper_scripts._internal.metahopper_state import Checkpoints


class PooledRoutingTests(unittest.TestCase):
    def record(self, reference, mate, unmapped=False):
        return SimpleNamespace(reference_name=reference, is_read1=mate == 1, is_read2=mate == 2,
                               is_secondary=False, is_supplementary=False, is_unmapped=unmapped,
                               mapping_quality=60, query_name='one_template')

    def route(self, left, right, mapped_orphans=True):
        writes=[]
        pools=SimpleNamespace(write=lambda pool, suffix, read: writes.append((pool, suffix, read.reference_name)))
        result=route_group([left,right],True,{'bacterium':'pooled','virus':'pooled'},pools,mapped_orphans)
        return result,writes

    def test_pair_crossing_two_classified_taxa_is_retained_once(self):
        result,writes=self.route(self.record('bacterium',1),self.record('virus',2))
        self.assertEqual(result,'accepted')
        self.assertEqual(writes,[('pooled','R1','bacterium'),('pooled','R2','virus')])

    def test_only_the_mapped_selected_mate_is_kept_as_single(self):
        for reference,unmapped in [('unknown',False),(None,True)]:
            with self.subTest(reference=reference):
                result,writes=self.route(self.record('bacterium',1),self.record(reference,2,unmapped))
                self.assertEqual(result,'accepted_mapped_orphan')
                self.assertEqual(writes,[('pooled','SE','bacterium')])

    def test_unselected_reads_never_enter_the_pool(self):
        _,writes=self.route(self.record('unknown',1),self.record('unknown',2))
        self.assertEqual(writes,[])

    def test_manual_expansion_retains_its_original_pair_policy(self):
        result,writes=self.route(self.record('bacterium',1),self.record(None,2,True),mapped_orphans=False)
        self.assertEqual(result,'unmapped_or_ambiguous')
        self.assertEqual(writes,[])


class SecondAssemblyTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        (self.root/'work/read_pools').mkdir(parents=True)
        self.source=self.root/'initial.fa';self.source.write_text('>bacterium\n'+'A'*1000+'\n>virus\n'+'G'*1000+'\n')
        self.seqs=pipeline.load_sequences(self.source)
        for name in ('coverage.tsv','pool_counts.json'):(self.root/'work'/name).write_text('fixture')
        self.pool=SimpleNamespace(directory=self.root/'work/read_pools',counts={'pooled':5},
                                  suffix_counts={'pooled':{'R1':2,'R2':2,'SE':1}})
        for suffix in ('R1','R2','SE'):(self.pool.directory/f'pooled.{suffix}.fq.gz').write_text('fixture reads')
        self.entry={'pooled':dict(members=list(self.seqs),bp=2000,seed_bins=['Bacterium','unclassified_Viruses'],skip=None)}
        self.args=argparse.Namespace(read2='paired.fq',threads=2,memory=8,min_contig_len=1000,reassembly_timeout_h=0)
        self.calls=[];self.fail=False;test=self
        class Runner:
            def run(self,tool,args,label,**kwargs):
                test.calls.append((tool,args,label))
                folder=Path(args[args.index('-o')+1]);folder.mkdir(parents=True)
                (folder/'spades.log').write_text('native diagnostic log')
                if test.fail:raise RuntimeError('SPAdes failed')
                (folder/'contigs.fasta').write_text('>NODE_1\n'+'A'*1000+'\n')
        self.runner=Runner()

    def execute(self):
        return pipeline.stage_reassembly(self.runner,self.args,self.root,'genus',self.entry,{},self.seqs,
                                         self.pool,{},[],Checkpoints(self.root,log=lambda _:None),self.source)

    def test_one_meta_assembly_uses_the_entire_pool_and_reuses_its_result(self):
        result=self.execute()
        self.assertEqual(set(result),{'pooled'})
        command=self.calls[0][1]
        self.assertIn('--meta',command);self.assertIn('-s',command)
        self.assertEqual(len(self.calls),1)
        row=json.loads((self.root/'reassembly/genus/pooled/result.json').read_text())
        self.assertEqual(row['seed_templates'],3)
        self.assertFalse(row['downsampled']);self.assertEqual(row['expansion_rounds'],0)
        self.assertEqual(row['outcome'],'used_second_assembly')
        self.assertEqual(row['total_length_bp'],1000)
        self.assertEqual((self.root/'reassembly/genus/pooled/spades.log').read_text(),'native diagnostic log')
        self.assertFalse((self.root/'work/spades_pooled').exists())
        self.execute();self.assertEqual(len(self.calls),1)

    def test_failure_stops_and_keeps_native_diagnostics_and_reads(self):
        self.fail=True
        with self.assertRaisesRegex(RuntimeError,'SPAdes failed'):self.execute()
        self.assertTrue((self.root/'work/spades_pooled/spades.log').is_file())
        self.assertTrue((self.pool.directory/'pooled.R1.fq.gz').is_file())
        row=json.loads((self.root/'reassembly/genus/pooled/result.json').read_text())
        self.assertEqual(row['outcome'],'failed')
        self.fail=False;self.execute();self.assertEqual(len(self.calls),2)


if __name__=='__main__':unittest.main()
