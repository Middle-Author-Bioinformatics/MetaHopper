"""Full NR subject export, exact taxonomy preservation and reduced-reference search."""
import argparse
import json
import random
import shutil
import subprocess
from pathlib import Path
import tempfile
import unittest

from helper_scripts._internal import metahopper_nr_subset as nr
from helper_scripts._internal import metahopper_pipeline as pipeline


class NRSubsetTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);(self.root/'diamond').mkdir()
        self.raw=self.root/'raw.tsv';self.hits=self.root/'diamond/hits.tsv'
        self.raw.write_text('a_1\tref.1\t98\t4\t1e-20\t100\t2;3\tMABCDE\n'
                            'b_1\tref.1\t98\t4\t1e-20\t100\t3\tMABCDE\n'
                            'b_2\tother\t90\t4\t1e-10\t90\t5\tMFGHI\n')

    def test_full_subjects_are_unique_and_hits_keep_seven_columns(self):
        nr.split_primary(self.raw,self.hits,self.root)
        faa,meta,_=nr.reference_paths(self.root)
        self.assertEqual(faa.read_text(),'>ref.1\nMABCDE\n>other\nMFGHI\n')
        self.assertTrue(all(len(line.split('\t'))==7 for line in self.hits.read_text().splitlines()))
        self.assertEqual(json.loads(meta.read_text())['subjects'],{'ref.1':'2;3','other':'5'})

    def test_recovered_old_hits_keep_original_subjects_and_taxids(self):
        self.hits.write_text('a_1\tref.1\t98\t4\t1e-20\t100\t88;99\n')
        nr.split_primary(self.raw,self.hits,self.root,wanted={'ref.1'})
        faa,meta,_=nr.reference_paths(self.root)
        self.assertEqual(faa.read_text(),'>ref.1\nMABCDE\n')
        self.assertEqual(json.loads(meta.read_text())['subjects'],{'ref.1':'88;99'})
        with self.assertRaisesRegex(ValueError,'Cannot recover'):
            nr.split_primary(self.raw,self.hits,self.root,wanted={'absent'})

    def test_second_search_uses_local_database_and_restores_all_taxids(self):
        nr.split_primary(self.raw,self.hits,self.root)
        faa,meta,db=nr.reference_paths(self.root);db.write_text('fake dmnd')
        calls=[]
        class Runner:
            def run(self,tool,args,label):
                calls.append((tool,args,label))
                Path(args[args.index('--out')+1]).write_text('new_1\tref.1\t98\t6\t1e-20\t100\n')
        query=self.root/'new.faa';query.write_text('>new_1\nMABCDE\n>new_2\nNEWPROTEIN\n')
        hits=self.root/'final/diamond/hits.tsv';hits.parent.mkdir(parents=True)
        pipeline.run_diamond(Runner(),argparse.Namespace(threads=2),{'diamond_db':'/never/search/full/nr'},
                             query,hits,self.root/'tmp','final_diamond',reduced=True)
        args=calls[0][1]
        self.assertEqual(args[args.index('--db')+1],db)
        self.assertNotIn('staxids',args)
        self.assertEqual(hits.read_text(),'new_1\tref.1\t98\t6\t1e-20\t100\t2;3\n')
        self.assertNotIn('new_2',hits.read_text())
        query_before=query.read_text();self.assertIn('NEWPROTEIN',query_before)

    def test_unexpected_subject_or_conflicting_protein_identity_is_rejected(self):
        nr.split_primary(self.raw,self.hits,self.root)
        _,meta,_=nr.reference_paths(self.root)
        self.raw.write_text('new_1\tforeign\t98\t6\t1e-20\t100\n')
        out=self.root/'bad.tsv'
        with self.assertRaisesRegex(ValueError,'Invalid reduced-NR subject'):nr.restore_taxonomy(self.raw,out,meta)
        self.assertFalse(out.exists())
        self.raw.write_text('a_1\tref\t98\t4\t1e-20\t100\t2\tMAAA\n'+'b_1\tref\t98\t4\t1e-20\t100\t2\tMBBB\n')
        with self.assertRaisesRegex(ValueError,'different sequences'):nr.split_primary(self.raw,self.hits,self.root)

    @unittest.skipUnless(shutil.which('diamond'),'Native DIAMOND integration requires the executable')
    def test_native_diamond_full_subject_export_and_reduced_database_search(self):
        rng=random.Random(42)
        proteins={name:''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(250)) for name in ('REF_A.1','REF_B.1','REF_C.1')}
        source=self.root/'nr.faa';pipeline.write_fasta(source,proteins.items())
        nodes=self.root/'nodes.dmp'
        nodes.write_text(''.join('\t|\t'.join([str(tid),str(parent),rank,'','0','0','1','0','0','0','0','0',''])+'\t|\n'
                                for tid,parent,rank in [(1,1,'no rank'),(2,1,'superkingdom')]))
        mapping=self.root/'map.tsv'
        mapping.write_text('accession\taccession.version\ttaxid\tgi\n'+''.join(f'{name.split(".")[0]}\t{name}\t2\t0\n' for name in proteins))
        database=self.root/'nr.dmnd';binary=shutil.which('diamond')
        made=subprocess.run([binary,'makedb','--in',str(source),'--db',str(database),'--taxonmap',str(mapping),'--taxonnodes',str(nodes)],capture_output=True,text=True)
        self.assertEqual(made.returncode,0,made.stderr)
        query=self.root/'query.faa';pipeline.write_fasta(query,[('seed_a_1',proteins['REF_A.1']),('seed_b_1',proteins['REF_B.1'])])
        args=argparse.Namespace(threads=2);config=dict(diamond_db=str(database),tools={'diamond':[binary]})
        runner=pipeline.Runner(config,self.root,4)
        pipeline.run_diamond(runner,args,config,query,self.hits,self.root/'temp1','first')
        nr.prepare_reference(runner,args,config,self.root,self.hits,query,pipeline.DEFAULT_DIAMOND_ARGS,lambda _:None)
        faa,_,_=nr.reference_paths(self.root)
        self.assertEqual(dict(pipeline.fasta(faa)),{name:proteins[name] for name in ('REF_A.1','REF_B.1')})
        second=self.root/'second.faa';novel=''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(250))
        pipeline.write_fasta(second,[('resolved_1',proteins['REF_A.1']),('novel_1',novel)])
        hits=self.root/'final/diamond/hits.tsv';hits.parent.mkdir(parents=True)
        pipeline.run_diamond(runner,args,config,second,hits,self.root/'temp2','second',reduced=True)
        rows=hits.read_text().splitlines();self.assertTrue(rows)
        self.assertTrue(all(line.startswith('resolved_1\tREF_A.1\t') and line.endswith('\t2') for line in rows))
        self.assertIn('novel_1',second.read_text())


if __name__=='__main__':unittest.main()
