"""Database updates preserve the live base and rebuild all references in a new version."""
import csv
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from helper_script import metahopper_kraken_db as db


FAKE = r'''
import hashlib,json,os,re,shutil,sys
from pathlib import Path
role=sys.argv[1];args=sys.argv[2:];root=Path(args[args.index('--db')+1])
if role=='inspect':
    print('# Database options: nucleotide db, k = 35, l = 31')
    print('# Spaced mask = '+'11'*17+'0011'*7)
    print('100.00\t100\t0\tR\t1\troot')
    print('50.00\t50\t50\tD\t2\t  Bacteria')
    if any('kraken:taxid|2759' in p.read_text() for p in (root/'library').rglob('*.fna')):
        print('50.00\t50\t50\tD\t2759\t  Eukaryota')
elif '--add-to-library' in args:
    source=Path(args[args.index('--add-to-library')+1]);body=source.read_text()
    target=root/'library/added';target.mkdir(exist_ok=True)
    token=hashlib.sha256(body.encode()).hexdigest()[:16]
    (target/(token+'.fna')).write_text(body)
    (target/('prelim_map_'+token+'.txt')).write_text('TAXID\tnew\t2759\n')
else:
    assert not (root/'hash.k2d').exists(), 'stale hash would skip rebuild'
    assert not (root/'seqid2taxid.map').exists(), 'stale ID map would skip new sequences'
    if (root/'library/fail-build').exists():sys.exit(3)
    (root/'library/prelim_map.txt').write_text('new private map')
    for name in ('hash.k2d','taxo.k2d','opts.k2d'):(root/name).write_text('rebuilt')
    mapping=[]
    for path in (root/'library').rglob('*.fna'):
        for line in path.read_text().splitlines():
            if line.startswith('>'):
                cid=line[1:].split()[0];mapping.append(cid+'\t'+re.search(r'kraken:taxid\|(\d+)',cid)[1])
    (root/'seqid2taxid.map').write_text('\n'.join(mapping)+'\n')
'''


class KrakenDatabaseTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.base = self.root/'base'
        (self.base/'library').mkdir(parents=True)
        (self.base/'taxonomy').mkdir()
        for name in ('hash.k2d','taxo.k2d','opts.k2d','seqid2taxid.map'):
            (self.base/name).write_text('old database')
        for name in ('nodes.dmp','names.dmp'):
            (self.base/'taxonomy'/name).write_text('taxonomy fixture')
        (self.base/'library/prok.fna').write_text('>prok|kraken:taxid|2\nACGT\n')
        (self.base/'library/prelim_map.txt').write_text('old reference map')
        (self.base/'seqid2taxid.map').write_text('prok|kraken:taxid|2\t2\n')
        self.fake = self.root/'kraken.py';self.fake.write_text(FAKE)
        self.config = self.root/'config.json'
        self.config.write_text(json.dumps({'tools': {
            'kraken2-build':[sys.executable,str(self.fake),'build'],
            'kraken2-inspect':[sys.executable,str(self.fake),'inspect']}}))
        self.input = self.root/'reviewed.fasta'
        self.input.write_text('>first\n'+'A'*1100+'C'*100+'\n>reverse\n'+'G'*100+'T'*1100+'\n>short\nACGT\n')

    def execute(self, output, source=None, base=None):
        source = source or ['--euk-contigs',str(self.input)]
        return subprocess.run([sys.executable,str(Path(db.__file__)),*source,
                               '--db',str(base or self.base),'-o',str(output),'-c',str(self.config),'-t','2'],
                              text=True,capture_output=True)

    def test_new_version_preserves_base_material_and_publishes_complete_index(self):
        before = {p.relative_to(self.base):p.read_bytes() for p in self.base.rglob('*') if p.is_file()}
        output = self.root/'new'
        result = self.execute(output)
        self.assertEqual(result.returncode,0,result.stderr)
        manifest = json.loads((output/'_metahopper/update.json').read_text())
        self.assertEqual(manifest['status'],'completed')
        self.assertEqual(manifest['counts']['added'],1)
        self.assertEqual(manifest['counts']['duplicate'],1)
        self.assertEqual(manifest['counts']['too_short'],1)
        self.assertEqual(manifest['build_parameters'],{'kmer_len':35,'minimizer_len':31,'minimizer_spaces':7})
        self.assertEqual({p.relative_to(self.base):p.read_bytes() for p in self.base.rglob('*') if p.is_file()},before)
        self.assertNotEqual((output/'library/prok.fna').stat().st_ino,(self.base/'library/prok.fna').stat().st_ino)
        self.assertEqual((output/'hash.k2d').read_text(),'rebuilt')
        self.assertFalse((self.root/'new.building').exists())
        self.assertIn('|kraken:taxid|2759',(output/'_metahopper/euk_added.fasta').read_text())

    def test_later_version_deduplicates_previous_additions_and_retains_them(self):
        first=self.root/'v1';self.assertEqual(self.execute(first).returncode,0)
        self.input.write_text('>old\n'+'A'*1100+'C'*100+'\n>new\n'+'ACGT'*300+'\n')
        second=self.root/'v2';result=self.execute(second,base=first)
        self.assertEqual(result.returncode,0,result.stderr)
        record=json.loads((second/'_metahopper/update.json').read_text())
        self.assertEqual(record['counts']['added'],1);self.assertEqual(record['counts']['duplicate'],1)
        with (second/db.LEDGER).open() as handle:rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual(len(rows),2)
        self.assertEqual(len(list((second/'library/added').glob('*.fna'))),2)

    def test_failed_build_is_not_published_and_logs_are_preserved(self):
        (self.base/'library/fail-build').write_text('fail')
        output=self.root/'failed';result=self.execute(output)
        self.assertNotEqual(result.returncode,0)
        self.assertFalse(output.exists())
        partial=self.root/'failed.building'
        record=json.loads((partial/'_metahopper/update.json').read_text())
        self.assertEqual(record['status'],'failed')
        self.assertTrue((partial/'build.log').is_file())
        self.assertEqual((self.base/'hash.k2d').read_text(),'old database')
        self.assertNotEqual(self.execute(output).returncode,0,'failed staging must not be overwritten')

    def test_cleaned_database_and_existing_output_are_rejected(self):
        (self.base/'library/prok.fna').unlink()
        result=self.execute(self.root/'no_library')
        self.assertNotEqual(result.returncode,0);self.assertFalse((self.root/'no_library').exists())
        existing=self.root/'existing';existing.mkdir();(existing/'keep').write_text('keep')
        self.assertNotEqual(self.execute(existing).returncode,0)
        self.assertEqual((existing/'keep').read_text(),'keep')

    def test_from_run_requires_agreeing_calls_and_preserves_source(self):
        run=self.root/'run';(run/'megahit').mkdir(parents=True);(run/'classification').mkdir()
        (run/'run.json').write_text(json.dumps({'status':'completed','arguments':{}}))
        names=['agree','bacterial_rescue','organelle','unresolved','weak']
        (run/'megahit/final.contigs.fa').write_text(''.join('>'+cid+'\n'+'ACGT'*300+'\n' for cid in names))
        with (run/'classification/contig_classification.tsv').open('w') as handle:
            handle.write('contig\tlength_bp\tdomain\tdomain_support\ttiara_class\n')
            for cid,domain,score,tiara in [('agree','Eukaryota',.9,'eukarya'),('bacterial_rescue','Bacteria',.99,'eukarya'),
                                          ('organelle','Eukaryota',1,'organelle'),('unresolved','Unclassified',0,'eukarya'),
                                          ('weak','Eukaryota',.7,'eukarya')]:
                handle.write(f'{cid}\t1200\t{domain}\t{score}\t{tiara}\n')
        before={p.relative_to(run):p.read_bytes() for p in run.rglob('*') if p.is_file()}
        v2=self.root/'v2';v2.mkdir();(v2/'v2_run.json').write_text(json.dumps({'status':'completed','source_run':str(run)}))
        output=self.root/'with_run';result=self.execute(output,['--from-run',str(v2)])
        self.assertEqual(result.returncode,0,result.stderr)
        with (output/db.LEDGER).open() as handle:rows=list(csv.DictReader(handle,delimiter='\t'))
        self.assertEqual([row['source_contig'] for row in rows],['agree'])
        self.assertEqual({p.relative_to(run):p.read_bytes() for p in run.rglob('*') if p.is_file()},before)
        with (run/'pipeline.lock').open('w') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            result=self.execute(self.root/'active',['--from-run',str(run)])
        self.assertNotEqual(result.returncode,0);self.assertIn('Source run is active',result.stderr)

    def test_incomplete_retained_library_cannot_drop_old_references(self):
        (self.base/'seqid2taxid.map').write_text('prok|kraken:taxid|2\t2\nmissing_reference\t2\n')
        output=self.root/'incomplete';result=self.execute(output)
        self.assertNotEqual(result.returncode,0)
        self.assertIn('reference library is incomplete',result.stderr)
        self.assertFalse(output.exists())

    def test_fingerprints_are_strand_invariant_and_custom_masks_are_rejected(self):
        self.assertEqual(db.canonical_hash('ACGTRN'),db.canonical_hash('NYACGT'))
        report=self.root/'inspect.tsv'
        report.write_text('# Database options: nucleotide db, k = 35, l = 31\n# Spaced mask = '+'01'*31+'\n50\t10\t10\tD\t2\tBacteria\n')
        with self.assertRaisesRegex(ValueError,'custom Kraken2 spaced mask'):db.inspect_report(report)


if __name__ == '__main__':
    unittest.main()
