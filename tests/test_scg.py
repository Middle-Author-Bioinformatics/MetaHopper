"""Marker copies, cache identity and propagation into the actual curation report."""
import hashlib
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from helper_scripts._internal import metahopper_scg as scg
from helper_scripts._internal.metahopper_state import atomic_json


def domain(protein, marker, number=1):
    return f'{protein} - 100 {marker} - 100 1e-50 150 0 {number} 2 1e-50 1e-50 150 0 1 100 1 100 1 100 .99 description\n'


class SCGTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.hmm = self.root / 'SCG.hmm'
        self.hmm.write_text(''.join(f'HMMER3/f\nNAME {name}\nACC {name}\nGA 20 20\n//\n' for name in ('M1','M2','M3')))
        self.assembly = self.root / 'assembly.fa'; self.assembly.write_text('>a\nACGT\n>b\nGGTT\n>empty\nCCCC\n')
        self.proteins = self.root / 'orfs.faa'; self.proteins.write_text('>a_1\nMMMM\n>a_2\nMMMM\n>b_1\nMMMM\n')
        self.folder = self.root / 'final/scg'
        self.calls = []
        test = self
        class Runner:
            def command(self, tool, args): return [tool] + args
            def run(self, tool, args, label):
                test.calls.append((tool,args))
                Path(args[args.index('--domtblout')+1]).write_text(domain('a_1','M1')+domain('a_1','M1',2)+domain('a_2','M1')+domain('b_1','M2'))
        self.runner = Runner()

    def profile(self, **kwargs):
        return scg.profile(self.runner,self.hmm,self.assembly,self.proteins,self.folder,2,log=lambda _:None,**kwargs)

    def test_domains_are_not_duplicate_genes_and_true_copies_are_retained(self):
        record = self.profile()
        self.assertEqual(record['total_markers'],3)
        self.assertEqual(record['contigs'], {'a':{'M1':2},'b':{'M2':1},'empty':{}})
        self.assertIn('--cut_ga',self.calls[0][1])
        self.assertIn('a\t1\t2\t', (self.folder/'contig_scgs.tsv').read_text())
        self.profile();self.assertEqual(len(self.calls),1)
        self.hmm.write_text(self.hmm.read_text().replace('20 20','21 21'))
        self.profile();self.assertEqual(len(self.calls),2)
        (self.folder/'hits.domtblout').write_text('# damaged\n')
        self.profile();self.assertEqual(len(self.calls),3)

    def test_report_attaches_counts_only_to_exact_matching_contig_sequences(self):
        self.profile()
        points=[dict(id=cid,sequence_sha256=hashlib.sha256(seq.encode()).hexdigest()) for cid,seq in [('a','ACGT'),('b','CHANGED'),('empty','CCCC')]]
        metadata=scg.report_markers(self.root,points)
        self.assertEqual(metadata['total_markers'],3)
        self.assertEqual(points[0]['scg'],{'M1':2})
        self.assertNotIn('scg',points[1])
        self.assertEqual(points[2]['scg'],{})

    def test_unknown_markers_and_proteins_fail_before_publishing_results(self):
        path=self.root/'hits.domtblout'
        for text in (domain('unknown_1','M1'),domain('a_1','unknown'),'bad row\n'):
            path.write_text(text)
            with self.assertRaises(ValueError):scg.parse_hits(path,scg.marker_catalogue(self.hmm),{'a_1'})

    def test_tool_environment_defaults_keep_explicit_overrides(self):
        config=dict(tools={'unicycler':['conda','run','-p','/shared/env','unicycler'],
                           'checkm':['conda','run','-p','/shared/checkm','env','CHECKM_DATA_PATH=/db','checkm']})
        scg.configure_tools(config)
        self.assertEqual(config['tools']['spades.py'],['conda','run','-p','/shared/env','spades.py'])
        self.assertEqual(config['tools']['hmmsearch'][-3:],['env','CHECKM_DATA_PATH=/db','hmmsearch'])
        config['tools']['hmmsearch']=['custom_hmmsearch'];scg.configure_tools(config)
        self.assertEqual(config['tools']['hmmsearch'],['custom_hmmsearch'])
        config=dict(tools={'unicycler':['/shared/env/bin/unicycler']})
        scg.configure_tools(config)
        self.assertEqual(config['tools']['spades.py'],['/shared/env/bin/spades.py'])

    def test_bundled_database_has_104_distinct_bacterial_models_with_cutoffs(self):
        markers=scg.marker_catalogue(scg.DEFAULT_HMM)
        self.assertEqual(len(markers),104)
        self.assertEqual(len({r['accession'] for r in markers.values()}),104)
        self.assertTrue(all(r['gathering_cutoff'] for r in markers.values()))
        # Preserve the supplied Bacteria(1).hmm byte-for-byte when unpacked.
        self.assertEqual(hashlib.sha256(gzip.decompress(scg.DEFAULT_HMM.read_bytes())).hexdigest(),
                         '0f42b40fa57b0a2a72d1b9cc833702ddaf7eb5b67ea8f92fac7edf9422f6f956')

    def test_compressed_reference_becomes_standard_scg_hmm_and_reuses_unchanged_results(self):
        plain=self.hmm.read_bytes();packed=self.hmm.with_suffix('.hmm.gz')
        packed.write_bytes(gzip.compress(plain,mtime=0))
        scg.profile(self.runner,packed,self.assembly,self.proteins,self.folder,2,log=lambda _:None)
        unpacked=self.folder/'SCG.hmm';self.assertEqual(unpacked.read_bytes(),plain)
        before=unpacked.stat().st_mtime_ns
        scg.profile(self.runner,packed,self.assembly,self.proteins,self.folder,2,log=lambda _:None)
        self.assertEqual(len(self.calls),1);self.assertEqual(unpacked.stat().st_mtime_ns,before)

    def test_missing_marker_table_is_repaired_without_repeating_hmmer(self):
        self.profile();table=self.folder/'contig_scgs.tsv';original=table.read_text();table.unlink()
        self.profile()
        self.assertEqual(table.read_text(),original);self.assertEqual(len(self.calls),1)


if __name__=='__main__':unittest.main()
