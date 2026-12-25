import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin._internal import metahopper_pipeline as pipeline
from bin._internal.core import Pools, stream_mapping, downsample_pool, route_group
from bin._internal.metahopper_reads import ReadSet, fastq, finish_qc, load_qc, load_legacy_paired_qc
from bin._internal.metahopper_recruit import bounded_walk


def fq(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, 'wt') as handle:
        for name, sequence in records:
            handle.write(f'@{name}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')


class Proof:
    def get(self, *args, **kwargs): return None
    def done(self, *args, **kwargs): pass


class ReadRetentionTests(unittest.TestCase):
    def legacy_qc(self, root):
        qc = root / 'qc'
        fq(qc / 'qc.R1.fq.gz', [('pair/1', 'ACGT')])
        fq(qc / 'qc.R2.fq.gz', [('pair/2', 'ACG')])
        report = dict(summary=dict(sequencing='paired end (4 cycles + 3 cycles)',
                                   after_filtering=dict(total_reads=2,total_bases=7)),
                      read1_after_filtering=dict(total_reads=1,total_bases=4),
                      read2_after_filtering=dict(total_reads=1,total_bases=3))
        (qc / 'fastp.json').write_text(json.dumps(report))
        return qc, report

    def test_legacy_paired_qc_validates_both_streams_without_creating_files(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);qc,_=self.legacy_qc(root)
            before={p.name:(p.read_bytes(),p.stat().st_mtime_ns) for p in qc.iterdir()}
            reads=load_legacy_paired_qc(root,paired=True,validate=True)
            self.assertEqual(reads.paired,(qc/'qc.R1.fq.gz',qc/'qc.R2.fq.gz'));self.assertFalse(reads.singles)
            self.assertEqual(before,{p.name:(p.read_bytes(),p.stat().st_mtime_ns) for p in qc.iterdir()})

    def test_legacy_paired_qc_rejects_ambiguous_or_inconsistent_reports(self):
        for fault, message in [('counts','matching mate counts'),('extra','merged/orphan'),
                               ('merged','merged/orphan'),('missing','both nonempty'),('single','recorded paired-end')]:
            with self.subTest(fault=fault),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);qc,report=self.legacy_qc(root)
                if fault=='counts':report['read2_after_filtering']['total_reads']=2
                if fault=='merged':report['merged_and_filtered']={'total_reads':1}
                if fault=='extra':fq(qc/'qc.single.fq.gz',[('orphan','ACGT')])
                if fault=='missing':(qc/'qc.R2.fq.gz').unlink()
                (qc/'fastp.json').write_text(json.dumps(report))
                with self.assertRaisesRegex(ValueError,message):load_legacy_paired_qc(root,paired=fault!='single',validate=True)

    def test_legacy_paired_qc_scans_for_truncation_desynchronization_and_wrong_counts(self):
        for records,message in [([], 'unequal'),([('other/2','ACG')],'not synchronized'),
                                 ([('pair/2','ACGT')],'do not match')]:
            with self.subTest(message=message),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);qc,_=self.legacy_qc(root)
                fq(qc/'qc.R2.fq.gz',records)
                with self.assertRaisesRegex(ValueError,message):load_legacy_paired_qc(root,paired=True,validate=True)
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);qc,_=self.legacy_qc(root)
            with gzip.open(qc/'qc.R2.fq.gz','wt') as handle:handle.write('@pair/2\nACG\n+\n')
            with self.assertRaisesRegex(ValueError,'truncated'):load_legacy_paired_qc(root,paired=True,validate=True)

    def test_downsampling_keeps_walk_recruited_slash_mates_synchronized(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            for suffix,mate in [('R1',1),('R2',2)]: fq(root/f'Test.{suffix}.fq.gz',[(f'pair{i}/{mate}','ACGT'*20) for i in range(100)])
            kept=downsample_pool(root,'Test',['R1','R2'],.5)
            ids=[{h.rsplit('/',1)[0] for h,_,_ in fastq(root/f'Test.{suffix}.fq.gz')} for suffix in ('R1','R2')]
            self.assertEqual(ids[0],ids[1]);self.assertEqual(kept,len(ids[0]));self.assertTrue(0<kept<100)

    def test_qc_streams_are_disjoint_and_passing_orphans_survive(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory); calls = []
            class Runner:
                def run(self, tool, cmd, label):
                    calls.append(list(map(str, cmd)))
                    paths = {flag:Path(cmd[cmd.index(flag)+1]) for flag in ('-o', '-O', '--merged_out', '--unpaired1', '--unpaired2', '--json', '--html')}
                    for flag, name in [('-o','pair/1'),('-O','pair/2'),('--merged_out','merged'),('--unpaired1','orphan1'),('--unpaired2','orphan2')]: fq(paths[flag], [(name, 'ACGT'*20)])
                    paths['--json'].write_text('{}'); paths['--html'].write_text('<html></html>')
            args = argparse.Namespace(read1='raw1', read2='raw2', threads=2, qc_min_length=50, no_merge_reads=False)
            reads = pipeline.stage_qc(Runner(), args, root, Proof())
            self.assertEqual(len(reads.paired), 2)
            self.assertEqual([head for head, _, _ in fastq(reads.singles[0])], ['@merged','@orphan1','@orphan2'])
            data = json.loads((root/'qc/read_manifest.json').read_text())
            self.assertEqual(data['retained_input_reads'], 6)
            self.assertEqual(data['unmerged_pairs'], 1); self.assertEqual(data['merged_fragments'], 1); self.assertEqual(data['orphan_reads'], 2)
            self.assertIn('--merge', calls[0]); self.assertNotIn('--include_unmerged', calls[0])
            self.assertEqual(calls[0][calls[0].index('--length_required')+1], '50')
            self.assertEqual(list(load_qc(root)), list(reads))

    def test_all_merged_or_all_orphan_data_can_run_without_a_paired_stream(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); qc=root/'qc'
            fq(qc/'qc.R1.fq.gz', []); fq(qc/'qc.R2.fq.gz', [])
            fq(qc/'qc.merged.fq.gz', [('merged','ACGT'*25)])
            reads=finish_qc(root, True)
            self.assertFalse(reads.paired); self.assertEqual(len(reads.singles),1)
            self.assertEqual(len(list(fastq(reads.singles[0]))),1)
            fq(qc/'qc.R2.fq.gz',[('bad','ACGT')])
            with self.assertRaisesRegex(ValueError,'unequal'): finish_qc(root,True)

    def test_mapping_combines_depth_and_breadth_across_pairs_and_singles(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); ref=root/'reference.fa'; ref.write_text('>contig\n'+'ACGT'*50+'\n')
            r1,r2,se=[root/name for name in ('one.fq.gz','two.fq.gz','single.fq.gz')]
            fq(r1,[('pair','A'*80)]); fq(r2,[('pair','A'*80)]); fq(se,[('merged','A'*80),('orphan','A'*80)])
            script=root/'bwa_stub.py'; script.write_text("import gzip,sys\nprint('@HD\\tVN:1.6\\tSO:unsorted')\nprint('@SQ\\tSN:contig\\tLN:200')\npaths=sys.argv[2:]\nfor i,p in enumerate(paths):\n with gzip.open(p,'rt') as f:\n  for h in f:\n   s=f.readline().strip();f.readline();q=f.readline().strip()\n   flag=(65 if i==0 else 129) if len(paths)==2 else 0\n   pos=(1 if i==0 else 51) if len(paths)==2 else 101\n   print('\\t'.join(map(str,[h[1:].strip(),flag,'contig',pos,60,str(len(s))+'M','*',0,0,s,q])))\n")
            class Runner:
                env={}; logdir=root
                def command(self,tool,args): return [sys.executable,str(script)]+args[args.index(str(ref)):]
                def record(self,args): pass
                def run(self,*args,**kwargs): pass
            pool=Pools(root/'pools')
            depth, routing, breadth=stream_mapping(Runner(),ref,ReadSet((r1,r2),(se,)),1,'mapping',contig_bins={'contig':'Test'},pools=pool,breadth=True)
            self.assertAlmostEqual(depth['contig'],1.6); self.assertAlmostEqual(breadth['contig'],.9)
            self.assertEqual(routing,{'accepted':3}); self.assertEqual(dict(pool.suffix_counts['Test']),{'R1':1,'R2':1,'SE':2})
            self.assertEqual([h for h,_,_ in fastq(pool.directory/'Test.SE.fq.gz')],['@merged','@orphan'])

    def test_megahit_receives_both_pairs_and_single_fragments(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); (root/'work').mkdir(); commands=[]
            class Runner:
                def run(self,tool,cmd,label):
                    commands.append(cmd); folder=Path(cmd[cmd.index('-o')+1]); folder.mkdir(parents=True)
                    (folder/'final.contigs.fa').write_text('>test\n'+'A'*1000+'\n')
            args=argparse.Namespace(assembly=None,assembly_graph=None,threads=1,memory=4,min_contig_len=1000,force_overwrite=False)
            reads=ReadSet((root/'R1',root/'R2'),(root/'SE',))
            with patch.object(pipeline,'stage_megahit_graph',return_value=True): pipeline.stage_assembly(Runner(),args,root,reads,Proof())
            self.assertEqual(commands[0][:6],['-1',root/'R1','-2',root/'R2','-r',str(root/'SE')])


class CompetitiveRecruitmentTests(unittest.TestCase):
    def setUp(self):
        import pysam
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.pool=Pools(Path(tmp.name));self.addCleanup(self.pool.close)
        self.header=pysam.AlignmentHeader.from_references(['a','a2','b','decoy'],[100]*4)
        self.owners={'a':'A','a2':'A','b':'B'}

    def record(self,mate,reference,mapq=60):
        import pysam
        flag=(65 if mate==1 else 129) if mate else 0
        if reference is None:flag|=4;mapq=0
        return pysam.AlignedSegment.fromstring('\t'.join(map(str,['read',flag,reference or '*',
               1 if reference else 0,mapq,'4M' if reference else '*','*',0,0,'ACGT','IIII'])),self.header)

    def route(self,left,right):
        return route_group([left,right],True,self.owners,self.pool,recruit_mates=True,minimum_mapq=10)

    def test_same_bin_mates_and_an_unmapped_partner_are_retained_together(self):
        self.assertEqual(self.route(self.record(1,'a'),self.record(2,'a2')),'accepted_template')
        self.assertEqual(self.route(self.record(1,'b'),self.record(2,None)),'accepted_template')
        self.pool.close()
        self.assertEqual(dict(self.pool.counts),{'A':2,'B':2})
        for owner in ('A','B'):
            for suffix in ('R1','R2'):
                self.assertEqual(len(list(fastq(self.pool.directory/f'{owner}.{suffix}.fq.gz'))),1)

    def test_split_bins_unselected_competitors_and_ambiguous_mates_are_excluded(self):
        for first,second,expected in [('a','b','cross_bin'),('a','decoy','unassigned'),
                                      ('decoy',None,'unassigned'),(None,None,'unmapped_or_unselected')]:
            with self.subTest(first=first,second=second):
                self.assertEqual(self.route(self.record(1,first),self.record(2,second)),expected)
        self.assertEqual(self.route(self.record(1,'a'),self.record(2,'b',mapq=0)),'unmapped_or_ambiguous')
        self.assertEqual(self.route(self.record(1,'a',mapq=0),self.record(2,None)),'unmapped_or_ambiguous')
        self.assertFalse(self.pool.counts)

    def test_single_reads_require_a_confident_selected_alignment(self):
        for reference,mapq,expected in [('a',60,'accepted'),('a',0,'unmapped_or_ambiguous'),
                                        ('decoy',60,'unassigned'),(None,0,'unmapped_or_ambiguous')]:
            with self.subTest(reference=reference,mapq=mapq):
                self.assertEqual(route_group([self.record(None,reference,mapq)],False,self.owners,
                                             self.pool,recruit_mates=True,minimum_mapq=10),expected)
        self.assertEqual(dict(self.pool.counts),{'A':1})


class BoundedRecruitmentTests(unittest.TestCase):
    def fixture(self,root,foreign=False):
        random.seed(23)
        dna=lambda n: ''.join(random.choice('ACGT') for _ in range(n))
        seed=dna(600); first=seed[-45:]+dna(95); second=first[-45:]+dna(95)
        pool=Pools(root/'pools')
        fq(pool.directory/'Test.SE.fq.gz',[(f'seed{i}',seed) for i in range(4)])
        pool.counts['Test']=4;pool.bases['Test']=2400;pool.suffix_counts['Test']['SE']=4
        reads=root/'qc.fq.gz';fq(reads,[('second',second),('first',first),('seed0',seed)])
        seqs={'seed':seed,'foreign':first if foreign else dna(600)}
        eligible={'Test':dict(members=['seed'],bp=600,skip=None)}
        return ReadSet(singles=(reads,)),pool,eligible,seqs

    def test_one_hop_and_two_hop_limits_deduplicate_against_original_pool(self):
        for rounds,expected in [(1,1),(2,2)]:
            with self.subTest(rounds=rounds),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);args=self.fixture(root)
                result=bounded_walk(*args,['Test'],root/'audit.json',rounds=rounds)
                row=result['bins']['Test']; self.assertEqual(row['added_templates'],expected); self.assertEqual(row['rounds'],rounds)
                self.assertEqual(args[1].counts['Test'],4+expected)
                self.assertEqual(sum(h=='@seed0' for h,_,_ in fastq(args[1].directory/'Test.SE.fq.gz')),1)

    def test_competing_contig_and_growth_budget_block_recruitment(self):
        for foreign,fraction in [(True,.25),(False,.01)]:
            with self.subTest(foreign=foreign),tempfile.TemporaryDirectory() as directory:
                root=Path(directory);args=self.fixture(root,foreign)
                result=bounded_walk(*args,['Test'],root/'audit.json',max_extra_fraction=fraction)
                self.assertEqual(result['bins']['Test']['added_templates'],0)

    def test_large_mixed_bins_and_unbounded_rounds_are_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.fixture(root)
            for request in (['unclassified_Bacteria'],['Test']):
                if request==['Test']: args[2]['Test']['bp']=5_000_001
                with self.assertRaises(ValueError): bounded_walk(*args,request,root/'audit.json')
            with self.assertRaises(ValueError): bounded_walk(*args,['Test'],root/'audit.json',rounds=3)

    def test_timeout_is_a_recorded_bounded_stop_and_growth_cap_is_not_reset_per_round(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.fixture(root)
            result=bounded_walk(*args,['Test'],root/'timeout.json',timeout=1e-9)
            self.assertEqual(result['status'],'timeout');self.assertEqual(args[1].counts['Test'],4)
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);args=self.fixture(root)
            result=bounded_walk(*args,['Test'],root/'cap.json',rounds=2,max_extra_fraction=.1)
            self.assertEqual(result['bins']['Test']['added_templates'],1)
            self.assertEqual(result['bins']['Test']['stop_reason'],'original_pool_growth_cap')


if __name__=='__main__': unittest.main()
