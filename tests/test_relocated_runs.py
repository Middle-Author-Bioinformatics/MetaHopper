"""Moving/copying run folders must not strand their recorded internal paths."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

from bin._internal.metahopper_saved_paths import CandidatePaths
from bin._internal import metahopper_v2_expand as expansion
from bin._internal.metahopper_v2_report import refresh_report
from bin import metahopper_binning as b
from helper_scripts import metahopper_export as export
from tests import test_v2_pipeline as fixtures
from tests import test_single_workflow as active_fixtures


class CandidatePathTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.parent=Path(tmp.name);self.old=self.parent/'original'
        self.root=self.parent/'xian_lycorma/164p/renamed_run';self.root.mkdir(parents=True)

    def test_native_legacy_and_flat_layouts_resolve_without_rewriting_metadata(self):
        for tail in ('initial/final/assembly/consolidated_contigs.fasta',
                     'final/assembly/consolidated_contigs.fasta','assembly.fasta'):
            with self.subTest(tail=tail):
                registry=dict(catalogue=str(self.old/tail),classification=str(self.old/'classification/calls.tsv'))
                before=json.dumps(registry)
                paths=CandidatePaths(self.root,registry)
                self.assertEqual(paths.catalogue,self.root/tail)
                self.assertEqual(paths.classification,self.root/'classification/calls.tsv')
                self.assertEqual(paths.resolve(self.old/'binning/metabat2/bins/A.fasta'),self.root/'binning/metabat2/bins/A.fasta')
                self.assertEqual(json.dumps(registry),before)

    def test_this_copy_is_used_even_when_the_original_still_exists(self):
        self.old.mkdir();(self.old/'assembly.fasta').write_text('original copy')
        (self.root/'assembly.fasta').write_text('different copied file')
        paths=CandidatePaths(self.root,dict(catalogue=str(self.old/'assembly.fasta')))
        self.assertEqual(paths.catalogue.read_text(),'different copied file')

    def test_relative_and_current_absolute_paths_are_supported(self):
        for path in ('assembly.fasta',str(self.root/'assembly.fasta')):
            self.assertEqual(CandidatePaths(self.root,dict(catalogue=path)).catalogue,self.root/'assembly.fasta')

    def test_external_paths_traversal_and_symlink_escape_are_rejected(self):
        paths=CandidatePaths(self.root,dict(catalogue=str(self.old/'assembly.fasta')))
        for value in (str(self.parent/'unrelated/private.fasta'),'../private.fasta',str(self.old/'../outside.fasta')):
            with self.subTest(value=value),self.assertRaisesRegex(ValueError,'outside its result directory'):
                paths.resolve(value)
        outside=self.parent/'outside.fasta';outside.write_text('outside')
        (self.root/'assembly.fasta').symlink_to(outside)
        with self.assertRaisesRegex(ValueError,'outside its result directory'):paths.catalogue


class RelocatedRunTests(unittest.TestCase):
    def setUp(self):
        self.f=fixtures.V2Tests();self.f.setUp();self.addCleanup(self.f.doCleanups)
        with redirect_stdout(StringIO()):self.registry=self.f.prepare_v2(['spraynpray'])
        self.tsv=self.f.selection_text(self.registry,self.f.root/'selection.tsv')
        self.root=self.f.root/'xian_lycorma/164p/metahopper_164p.micro_metahopper'
        self.root.parent.mkdir(parents=True)

    def move(self):
        self.f.output.rename(self.root)
        self.before={name:(self.root/name).read_bytes() for name in ('candidate_bins.json','v2_run.json','initial/run.json')}

    def unchanged(self):
        self.assertEqual(self.before,{name:(self.root/name).read_bytes() for name in self.before})

    def test_moved_run_exports_existing_selection_and_expands_using_local_catalogue_and_qc(self):
        self.move();bins=self.root.parent/'curated_bins'
        with redirect_stdout(StringIO()):
            export.cli(['-i',str(self.root),'--bins',str(self.tsv),'-o',str(bins)])
        self.assertEqual(json.loads((bins/'selection.json').read_text())['candidate_signature'],self.registry['signature'])
        out=self.root/'curated_bins_expanded_competitive'
        def mapping(runner,reference,reads,*args,**kwargs):
            self.assertTrue(all(Path(p).is_relative_to(self.root/'initial') for p in reads))
            return self.f.expansion_mapping(runner,reference,reads,*args,**kwargs)
        with patch.object(expansion,'stream_mapping',side_effect=mapping),redirect_stdout(StringIO()):
            expansion.cli(['-i',str(self.root),'--bins',str(bins),'-o',str(out),'-c',str(self.f.config)])
        state=json.loads((out/'expansion_run.json').read_text())
        self.assertEqual(state['status'],'completed')
        self.assertEqual(state['context']['candidate_signature'],self.registry['signature'])
        self.assertEqual(state['context']['recruitment_reference']['path'],str(self.root/'initial/final/assembly/consolidated_contigs.fasta'))
        self.assertTrue((out/'assembly.fasta').is_file())
        self.unchanged()

    def test_report_refresh_resolves_bin_and_taxonomy_paths_without_changing_identity(self):
        self.move()
        with redirect_stdout(StringIO()):refresh_report(self.root)
        html=(self.root/(self.root.name+'.html')).read_text()
        self.assertIn(self.registry['signature'],html)
        self.assertIn('"label":"Alpha"',html)
        self.unchanged()

    def test_changed_copy_cannot_fall_back_to_a_valid_original(self):
        shutil.copytree(self.f.output,self.root)
        local=self.root/'initial/final/assembly/consolidated_contigs.fasta'
        local.write_text(local.read_text().replace('ACGT','ACGA',1))
        out=self.root/'expanded'
        with self.assertRaisesRegex(SystemExit,'Candidate catalogue changed'):
            expansion.cli(['-i',str(self.root),'--bins',str(self.tsv),'-o',str(out),'-c',str(self.f.config)])
        self.assertFalse(out.exists())
        self.assertEqual(b.sha(self.registry['catalogue']),self.registry['catalogue_sha256'])


class FlatRelocatedRunTests(unittest.TestCase):
    def test_current_layout_export_and_refresh_keep_the_original_selection_identity(self):
        fixture=active_fixtures.SingleWorkflowTests();fixture.setUp();self.addCleanup(fixture.doCleanups)
        fixture.run_workflow()
        root=fixture.f.root/'new_location/renamed_sample';root.parent.mkdir()
        fixture.f.out.rename(root)
        before={name:(root/name).read_bytes() for name in ('candidate_bins.json','run.json')}
        registry=json.loads(before['candidate_bins.json'])
        metadata=dict(schema='metahopper-v2-selection-1',catalogue_sha256=registry['catalogue_sha256'],
                      candidate_signature=registry['signature'],baseline='taxonomy_genus')
        tsv=root.parent/'selection.tsv'
        tsv.write_text('# metahopper-v2-curation\t1\n# metadata\t'+json.dumps(metadata)+
                       '\ncontig\tbin\n'+''.join(cid+'\tChosen\n' for cid,_ in b.fasta(root/'assembly.fasta')))
        with redirect_stdout(StringIO()):
            refresh_report(root)
            export.cli(['-i',str(root),'--bins',str(tsv),'-o',str(root/'curated_bins')])
        self.assertIn(registry['signature'],(root/(root.name+'.html')).read_text())
        self.assertEqual(json.loads((root/'curated_bins/selection.json').read_text())['candidate_signature'],registry['signature'])
        self.assertEqual(before,{name:(root/name).read_bytes() for name in before})


if __name__=='__main__':unittest.main()
