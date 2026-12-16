"""Only positive eukaryotic assignments are removed; all read streams survive."""
import argparse
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from helper_script._internal import metahopper_pipeline as pipeline
from helper_script import metahopper_binning as b
from helper_script._internal.metahopper_reads import ReadSet, fastq
from helper_script._internal.metahopper_kraken import database_identity, eukaryotic_taxa, filter_reads, load_filtered_reads, route_lane
from helper_script._internal.metahopper_state import Checkpoints

REPORT = '0\t0\t0\tU\t0\tunclassified\n100\t4\t0\tR\t1\troot\n50\t2\t0\tD\t2\t  Bacteria\n50\t2\t2\tS\t10\t    bacterium\n50\t2\t0\tD\t2759\t  Eukaryota\n50\t2\t0\tK\t33208\t    Metazoa\n50\t2\t2\tS\t20\t      insect\n'


def write_reads(path, names):
    with gzip.open(path, 'wt') as handle:
        for name in names: handle.write('@'+name+'\nACGT\n+\nIIII\n')


class FakeKraken:
    def __init__(self): self.calls=[]
    def run(self, name, args, label):
        self.calls.append((name,args,label))
        def value(flag): return args[args.index(flag)+1]
        paired='--paired' in args
        source=args[-2] if paired else args[-1]
        lines=[]
        for head,seq,qual in fastq(source):
            cid=head[1:].split()[0];taxid=20 if cid.startswith('host') else 0 if cid.startswith('unknown') else 10
            lines.append(('U' if not taxid else 'C')+'\t'+cid+'\t'+str(taxid)+'\t4\t0:1\n')
        Path(value('--output')).write_text(''.join(lines));Path(value('--report')).write_text(REPORT)


class KrakenFilterTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)
        self.db=self.root/'db';self.db.mkdir()
        for name in ('hash.k2d','opts.k2d','taxo.k2d'):(self.db/name).write_text('synthetic index')
        self.r1,self.r2,self.se=[self.root/name for name in ('R1.fq.gz','R2.fq.gz','single.fq.gz')]
        write_reads(self.r1,['bacteria/1','host/1','unknown/1']);write_reads(self.r2,['bacteria/2','host/2','unknown/2'])
        write_reads(self.se,['bacterial_merged','host_orphan','unknown_orphan'])
        self.reads=ReadSet((self.r1,self.r2),(self.se,))

    def test_pairs_merged_and_orphans_keep_unclassified_and_remove_only_eukaryotic_fragments(self):
        before=[p.read_bytes() for p in self.reads];runner=FakeKraken()
        reads=filter_reads(runner,self.db,self.reads,self.root,2,.2)
        self.assertEqual([p.read_bytes() for p in self.reads],before)
        self.assertEqual([h for h,_,_ in fastq(reads.paired[0])],['@bacteria/1','@unknown/1'])
        self.assertEqual([h for h,_,_ in fastq(reads.paired[1])],['@bacteria/2','@unknown/2'])
        self.assertEqual([h for h,_,_ in fastq(reads.singles[0])],['@bacterial_merged','@unknown_orphan'])
        data=json.loads((self.root/'kraken_filter/summary.json').read_text());counts=data['counts']
        self.assertEqual((counts['input_reads'],counts['removed_reads'],counts['retained_reads']),(9,3,6))
        self.assertEqual(counts['retained_unclassified_reads'],3)
        self.assertTrue(all('--report-zero-counts' in args for _,args,_ in runner.calls))
        self.assertIn('--paired',runner.calls[0][1]);self.assertNotIn('--paired',runner.calls[1][1])
        b.atomic_json(self.root/'run.json',dict(status='completed',arguments=dict(kraken2_db=str(self.db),host=None)))
        library=b.read_libraries([self.root])[0]
        self.assertTrue(library['kraken_filtered']);self.assertEqual(library['reads'],reads)

    def test_wrong_database_and_classification_record_alignment_fail(self):
        report=self.root/'report';report.write_text(REPORT)
        self.assertEqual(eukaryotic_taxa(report),{2759,33208,20})
        report.write_text(REPORT.replace('2759','9999'))
        with self.assertRaisesRegex(ValueError,'must contain Eukaryota'):eukaryotic_taxa(report)
        calls=self.root/'calls';calls.write_text('C\twrong\t20\t4\t0:1\n')
        with self.assertRaisesRegex(ValueError,'identifiers'):route_lane((self.r1,self.r2),calls,{20},{},{})
        (self.db/'opts.k2d').unlink()
        with self.assertRaisesRegex(ValueError,'nonempty'):database_identity(self.db)

    def test_all_removed_never_publishes_a_successful_manifest(self):
        write_reads(self.se,['host1','host2'])
        with self.assertRaisesRegex(ValueError,'No reads remain'):filter_reads(FakeKraken(),self.db,ReadSet(singles=(self.se,)),self.root,2)
        self.assertFalse((self.root/'kraken_filter/summary.json').exists())

    def test_kraken_stage_cache_reuses_and_invalidates_changed_database_or_confidence(self):
        runner=FakeKraken();args=pipeline.parse_args(['-1',str(self.r1),'-2',str(self.r2),'-o',str(self.root),'-c','config.json','--kraken2-db',str(self.db)])
        config={};contexts=pipeline.checkpoint_context(args,config)
        ck=Checkpoints(self.root,contexts=contexts)
        reads=pipeline.stage_kraken_filter(runner,args,self.root,self.reads,ck);calls=len(runner.calls)
        pipeline.stage_kraken_filter(runner,args,self.root,self.reads,Checkpoints(self.root,contexts=contexts))
        self.assertEqual(len(runner.calls),calls)
        args.kraken2_confidence=.3
        pipeline.stage_kraken_filter(runner,args,self.root,self.reads,Checkpoints(self.root,contexts=pipeline.checkpoint_context(args,config)))
        self.assertEqual(len(runner.calls),calls+2)
        (self.db/'hash.k2d').write_text('changed database')
        pipeline.stage_kraken_filter(runner,args,self.root,self.reads,Checkpoints(self.root,contexts=pipeline.checkpoint_context(args,config)))
        self.assertEqual(len(runner.calls),calls+4)
        args.kraken2_db=None
        self.assertEqual(pipeline.stage_kraken_filter(runner,args,self.root,self.reads,ck),self.reads)
