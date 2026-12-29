"""Coordinate-based Bakta evidence and portable sample/cohort reports."""
import csv
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation, CompoundLocation
from Bio.SeqRecord import SeqRecord
from openpyxl import load_workbook
from tests.pathway_test_fixture import fixture
from bin._internal.metahopper_pathway_view import read_results
from bin._internal import metahopper_pathway_reports as reports

SCRIPT=Path(__file__).resolve().parents[1]/'pathwaygenie/PathwayGenie.py'
spec=importlib.util.spec_from_file_location('bakta_pathway_native_test',SCRIPT)
pgenie=importlib.util.module_from_spec(spec);sys.modules[spec.name]=pgenie;spec.loader.exec_module(pgenie)


def bakta_fixture(directory):
    directory.mkdir(parents=True,exist_ok=True)
    source=directory/'bin.fasta';source.write_text('>native_contig\n'+'ATG'*400+'\n')
    record=SeqRecord(Seq('ATG'*400),id='native_contig',name='native_contig',description='Synthetic test only')
    record.annotations['molecule_type']='DNA'
    for locus,start,end,extra in [('LAST_999',300,600,{'pseudo':['']}),('FIRST_Z',0,150,{}),
                                   ('LOST_A',700,1000,{'pseudogene':['unitary'],'note':['frameshift']})]:
        record.features.append(SeqFeature(FeatureLocation(start,end,strand=-1 if locus=='LOST_A' else 1),type='CDS',
            qualifiers={'locus_tag':[locus],'product':['test protein'],**extra}))
    gb=directory/'annotation.gbff';SeqIO.write([record],gb,'genbank')
    faa=directory/'annotation.faa';faa.write_text('>LOST_A\n'+'M'*100+'\n>FIRST_Z\n'+'M'*50+'\n>LAST_999\n'+'M'*100+'\n')
    annotation=directory/'annotation.json';annotation.write_text(json.dumps({'features':[{'locus':'LOST_A','pseudogene':{'description':'frameshift'}}]}))
    return source,gb,faa,annotation


def csv_read(path):
    return list(csv.DictReader(io.StringIO(path.read_text())))


class BaktaCoordinatesTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name)
        self.source,self.gb,self.faa,self.annotation=bakta_fixture(self.root)
        self.contigs={'c0000001':{'original':'native_contig','length':1200}}

    def parse(self):
        return pgenie.parse_bakta(self.gb,self.faa,self.contigs,self.source,self.root/'proteins.faa',self.annotation)

    def test_exact_coordinates_strands_flags_and_coordinate_order(self):
        genes=self.parse()
        self.assertEqual([(g.protein,g.start,g.end,g.rank) for g in sorted(genes.values(),key=lambda g:g.rank)],
                         [('FIRST_Z',1,150,0),('LAST_999',301,600,1),('LOST_A',701,1000,2)])
        self.assertTrue(genes['LOST_A'].pseudogene);self.assertEqual(genes['LOST_A'].strand,-1)
        self.assertFalse(genes['LAST_999'].pseudogene);self.assertTrue(genes['LAST_999'].annotation_partial)
        self.assertEqual(pgenie.neighborhood_windows([genes['FIRST_Z'],genes['LOST_A']],0,5000),[])

    def test_changed_dna_and_duplicate_loci_are_rejected(self):
        self.source.write_text(self.source.read_text().replace('ATG','ACG'))
        with self.assertRaisesRegex(ValueError,'DNA differs'):self.parse()
        self.source,self.gb,self.faa,self.annotation=bakta_fixture(self.root)
        record=SeqIO.read(self.gb,'genbank');record.features.append(record.features[0]);SeqIO.write(record,self.gb,'genbank')
        with self.assertRaisesRegex(ValueError,'duplicate Bakta CDS'):self.parse()

    def test_origin_locations_preserved_without_fake_linear_neighborhood(self):
        record=SeqIO.read(self.gb,'genbank')
        record.features[1].location=CompoundLocation([FeatureLocation(1100,1200,strand=1),FeatureLocation(0,50,strand=1)])
        SeqIO.write(record,self.gb,'genbank');genes=self.parse();gene=genes['FIRST_Z']
        self.assertEqual(gene.location_parts,[[1101,1200,1],[1,50,1]])
        self.assertFalse(any(gene in w for w in pgenie.neighborhood_windows(list(genes.values()),10,5000)))

    def test_pseudogene_and_partial_hits_do_not_inflate_intact_completion(self):
        genes=self.parse()
        def hit(protein,component):
            return pgenie.Hit(protein,'test','g','main','specific',100,100,1e-20,1e-20,1,[(1,10)],[(1,10)],1,[component])
        config={'components':{c:{'assay_scope':'targeted'} for c in ('intact','lost','partial')}}
        hits=[hit('FIRST_Z','intact'),hit('LOST_A','lost'),hit('LAST_999','partial')]
        e=pgenie.component_evidence(hits,config,genes)
        self.assertEqual([e[c]['value'] for c in config['components']],[1,0,0])
        self.assertEqual(e['lost']['state'],'pseudogene');self.assertEqual(e['partial']['state'],'partial')
        self.assertEqual(pgenie.target_evidence([hits[1]],['g'],genes)['g'],'pseudogene')
        e=pgenie.component_evidence([hit('FIRST_Z','lost'),hits[1]],config,genes)
        self.assertEqual(e['lost']['count'],1);self.assertEqual(e['lost']['pseudogene_proteins'],{'LOST_A'})

    def test_native_bakta_cli_uses_real_panel_contract_and_reuses_searches(self):
        entry=dict(status='completed',input_sha256=pgenie.sha256(self.source),genbank=str(self.gb),faa=str(self.faa),json=str(self.annotation),
                   pseudogene_assessment='Bakta_reported_flags',sha256={k:pgenie.sha256(v) for k,v in [('genbank',self.gb),('faa',self.faa),('json',self.annotation)]})
        manifest=self.root/'annotations.json';manifest.write_text(json.dumps(dict(schema='metahopper-bakta-pathways-1',bins={'bin':entry})))
        search=self.root/'hmmsearch'
        search.write_text('#!'+sys.executable+'\n'+r'''
import sys
from pathlib import Path
args=sys.argv[1:]
if '-h' in args:print('synthetic HMMER test');raise SystemExit(0)
first=Path(args[-2]).read_text().split('//',1)[0].splitlines()
accession=next(l.split()[1] for l in first if l.startswith('ACC '))
length=next(l.split()[1] for l in first if l.startswith('LENG '))
line='LOST_A - 100 model '+accession+' '+length+' 1e-40 1000 0 1 1 1e-40 1e-40 1000 0 1 '+length+' 1 100 1 100 0.99 synthetic\n'
Path(args[args.index('--domtblout')+1]).write_text(line)
Path(args[args.index('--tblout')+1]).write_text('# synthetic\n')
Path(args[args.index('-o')+1]).write_text('Synthetic HMMER test output\n')
''');search.chmod(0o755)
        out=self.root/'native'
        cmd=[sys.executable,str(SCRIPT),'--bin-dir',str(self.root),'--bin-ext','fasta','--out',str(out),
             '--bakta-annotations',str(manifest),'--hmmsearch',str(search),'-t','1']
        config=json.loads((SCRIPT.parent/'pathwaygenie_config.json').read_text())
        searches=3+len(config['extra_libraries'])
        for i in range(2):
            result=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            status=csv_read(out/'bin_qc.csv')[0];self.assertEqual(status['annotation_source'],'Bakta');self.assertEqual(status['searches_reused'],str(i*searches))
            inventory=json.loads((out/'run_manifest.json').read_text())['model_catalog']
            self.assertEqual({r['accession'] for r in inventory},set(config['model_rules']))
            self.assertEqual(len(inventory),545)
        pseudo=[r for r in csv_read(out/'component_evidence.long.csv') if r['state']=='pseudogene']
        self.assertTrue(pseudo);self.assertTrue(all(r['value']=='0' and r['pseudogene_proteins']=='LOST_A' for r in pseudo))
        row=csv_read(out/'all_model_hits.csv')[0]
        self.assertEqual((row['pseudogene'],row['start'],row['strand']),('True','701','-1'))
        self.assertFalse(list(out.rglob('prodigal.log')))


class PathwayReportTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name)

    def profile(self,name):
        root=self.root/name;output=fixture(root);data=read_results(output,root)
        self.assertTrue(reports.sample_report(data,output,root,root).is_file());return root

    def test_portable_sample_and_master_keep_failed_bins_unassessed(self):
        one,two=self.profile('Sample01'),self.profile('Sample02');data=reports.collect_profiles([one,two])
        failed=[r for r in data['components'] if r['bin_id']=='Failed']
        self.assertTrue(failed);self.assertTrue(all(r['state']=='unknown' and r['value'] is None for r in failed))
        report=reports.cohort_report([one,two],self.root/'master');self.assertIn('Export SVG',report.read_text())
        wb=load_workbook(self.root/'master/pathway_master.xlsx');self.assertEqual(wb['Pathway completeness'].max_row,9)
        self.assertIn('Completeness matrix',wb.sheetnames)
        moved=self.root/'moved';one.rename(moved);self.assertEqual(reports.load_profile(moved)['samples'],['Sample01'])

    def test_gene_exports_are_binary_and_exclude_untested_or_invalid_results(self):
        one,two=self.profile('Sample01'),self.profile('Sample02')
        rows=csv_read(one/'gene_states.csv')
        self.assertEqual(list(rows[0]),reports.GENE_FIELDS)
        self.assertEqual({(r['bin_id'],r['component'],r['state']) for r in rows},
                         {('A','c1','present'),('A','c2','present'),
                          ('Zero','c1','absent'),('Zero','c2','absent')})
        reports.cohort_report([one,two],self.root/'master')
        combined=csv_read(self.root/'master/gene_states.csv')
        self.assertEqual(len(combined),8)
        self.assertEqual({r['state'] for r in combined},{'present','absent'})
        workbook=load_workbook(self.root/'master/pathway_master.xlsx')
        values=list(workbook['Gene states'].values)
        self.assertEqual(values[0],tuple(reports.GENE_FIELDS))
        self.assertEqual(values[1:], [tuple(r[k] for k in reports.GENE_FIELDS) for r in combined])
        self.assertNotIn('copies',values[0]);self.assertNotIn('value',values[0])
        # The binary table does not replace the detailed source evidence.
        profile=reports.load_profile(one)
        self.assertEqual(len(profile['gene_definitions']),2)
        self.assertEqual({r['component'] for r in profile['gene_definitions']},{'g1','g2'})
        self.assertEqual(next(r for r in profile['components'] if r['bin_id']=='Failed')['state'],'unknown')
        self.assertTrue(any(r['state']=='not_assayed' for r in profile['components']))

    def test_flagged_sequence_matches_are_present_without_changing_intact_scores(self):
        one=self.profile('Sample01');data=reports.load_profile(one)
        for row in data['components']:
            if row['bin_id']=='A' and row['component'] in ('c1','c2'):
                row.update(state='pseudogene' if row['component']=='c1' else 'partial',value=0,copies=0)
            if row['bin_id']=='Zero' and row['component']=='c1':row['state']='candidate_only'
        original=json.dumps(data,sort_keys=True)
        rows=reports.gene_presence_rows(data)
        self.assertEqual([r['state'] for r in rows],['present','present','absent','absent'])
        self.assertEqual(json.dumps(data,sort_keys=True),original)
        self.assertEqual(data['summary'][0]['panel_percent'],100)
        # An unknown cell cannot become an absent call for either comparison bin.
        next(r for r in data['core_gene_presence'] if r['bin_id']=='Zero' and r['component']=='c2')['state']='unknown'
        self.assertEqual({r['component'] for r in reports.gene_presence_rows(data)},{'c1'})
        data['core_gene_presence']=[r for r in data['core_gene_presence'] if not (r['bin_id']=='Zero' and r['component']=='c1')]
        self.assertEqual(reports.gene_presence_rows(data),[])

    def test_changed_results_incompatible_panels_and_duplicate_names_fail(self):
        one,two=self.profile('Sample01'),self.profile('Sample02')
        with self.assertRaisesRegex(ValueError,'Duplicate sample'):reports.collect_profiles([one,one])
        data=reports.load_profile(two);data['panel_signature']='different';path=two/'pathway_profile.json';path.write_text(json.dumps(data))
        manifest=two/'pathway_profile_manifest.json';m=json.loads(manifest.read_text());m['files'][path.name]=reports.sha256(path);manifest.write_text(json.dumps(m))
        with self.assertRaisesRegex(ValueError,'panels, thresholds'):reports.collect_profiles([one,two])
        (one/'final/pathways/genus/all_model_hits.csv').write_text('changed')
        with self.assertRaisesRegex(ValueError,'changed or is missing'):reports.load_profile(one)

    def test_labels_and_spreadsheet_strings_are_safe(self):
        one=self.profile('Sample01');data=reports.load_profile(one);data['summary'][0]['symbiont']='=2+2'
        reports.write_workbook(data,self.root/'safe.xlsx');wb=load_workbook(self.root/'safe.xlsx',data_only=False)
        self.assertEqual((wb['Pathway completeness']['B2'].value,wb['Pathway completeness']['B2'].data_type),('=2+2','s'))
        data['samples']=['</script><img src=x onerror=alert(1)>'];path=reports.write_html(data,self.root/'escaped.html')
        self.assertNotIn('</script><img',path.read_text())

if __name__=='__main__':unittest.main()
