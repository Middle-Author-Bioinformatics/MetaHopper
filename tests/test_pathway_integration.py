import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

from bin._internal import metahopper_pathway_view as view
from bin import metahopper_pathways as backend
from bin import metahopper_report as report
from tests.pathway_test_fixture import fixture


class PathwayTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)/'Sample'
        self.output=fixture(self.root)

    def tearDown(self):self.tmp.cleanup()

    def data(self):return view.read_results(self.output,self.root)

    def test_full_evidence_retains_zero_failed_and_stale_bins(self):
        data=self.data();self.assertEqual(len(data['summary']),4)
        summaries={r['bin_id']:r for r in data['summary']}
        self.assertEqual(summaries['A']['panel_percent'],100)
        self.assertEqual(summaries['A']['route_status'],'unresolved_unmeasured_steps')
        self.assertEqual(summaries['Zero']['panel_percent'],0)
        self.assertIsNone(summaries['Failed']['panel_percent'])
        self.assertEqual(summaries['Stale']['panel_status'],'stale_input')
        self.assertIsNone(summaries['Stale']['panel_percent'])
        self.assertFalse(any(h['bin_id']=='Stale' for h in data['hits']))

    def test_sequences_ids_shared_review_and_unmeasured_calls_are_preserved(self):
        data=self.data();self.assertEqual(len(data['hits']),3)
        self.assertEqual(sum(h['status']=='accepted' for h in data['hits']),2)
        self.assertEqual(sum(h['status']!='accepted' or h['target_call']!='specific' for h in data['hits']),2)
        self.assertEqual(data['proteins']['A\x1fc0000001_1']['aa'],'MK*')
        self.assertEqual(data['proteins']['A\x1fc0000001_1']['nt'],'ATGAAATAA')
        self.assertEqual(next(r for r in data['components'] if r['bin_id']=='A' and r['component']=='c3')['value'],'NA')
        self.assertEqual(next(r for r in data['bins'] if r['bin_id']=='A')['accepted_proteins'],1)

    def test_panel_links_describe_configured_models_and_unmeasured_steps(self):
        data=self.data();genes={r['component']:r for r in data['panel_genes']}
        self.assertEqual(genes['c1']['gene'],'g1')
        self.assertEqual(genes['c1']['models'],'SYNTHETIC_c1')
        self.assertTrue(genes['c1']['counted_in_coverage'])
        self.assertFalse(genes['c3']['measured'])
        self.assertFalse(genes['c3']['counted_in_coverage'])
        html=view.render_pathways(data)
        shown=json.loads(re.search(r'id="metahopper-pathways-data">(.*?)</script>',html,re.S)[1])
        self.assertNotIn('components',shown)
        self.assertNotIn('neighborhoods',shown)
        self.assertNotIn('operons',shown)
        self.assertIn('components',data)  # The source evidence is retained.
        self.assertEqual(shown['proteins']['A\x1fc0000001_1']['aa'],'MK*')

    def test_compact_component_states_preserve_candidates_without_failed_or_stale_calls(self):
        content = view.render_pathways(self.data())
        shown = json.loads(re.search(r'id="metahopper-pathways-data">(.*?)</script>', content, re.S)[1])
        states = {(r['bin_id'], r['component']): r for r in shown['component_states']}
        self.assertEqual({name for name, _ in states}, {'A', 'Zero'})
        self.assertEqual(states['Zero', 'c1']['state'], 'not_detected')
        self.assertTrue(states['Zero', 'c1']['has_hits'])
        self.assertFalse(states['Zero', 'c2']['has_hits'])
        self.assertEqual(states['A', 'c3']['state'], 'not_assayed')
        self.assertEqual(set(states['Zero', 'c2']), {'bin_id', 'component', 'state', 'has_hits'})

    def test_gene_matrix_contains_actual_searched_targets_and_all_negative_calls(self):
        data = self.data()
        self.assertEqual([d['component'] for d in data['gene_definitions']], ['g1', 'g2'])
        self.assertEqual({r['bin_id'] for r in data['gene_presence']}, {'A', 'Zero'})
        self.assertEqual({(r['bin_id'], r['component'], r['state']) for r in data['gene_presence']},
                         {('A', 'g1', 'detected'), ('A', 'g2', 'detected'),
                          ('Zero', 'g1', 'not_detected'), ('Zero', 'g2', 'not_detected')})
        self.assertTrue(any(r['state'] == 'not_assayed' for r in data['components']))
        self.assertEqual(len(data['model_catalog']), 2)

    def test_gene_presence_uses_hmm_matches_independently_of_route_adjudication(self):
        rules = {
            'one': dict(target='g1'), 'alternate': dict(target='g1', min_hmm_coverage=0.9),
            'context': dict(target='g2', context_only=True), 'ambiguous': dict(target='g3'),
            'competing': dict(target='g4'), 'fragment': dict(target='g5'),
            'strict': dict(target='g6', min_hmm_coverage=0.9), 'unsearched': dict(target='g7')}
        config = dict(model_rules=rules, components={'placeholder': {'assay_scope': 'not_assayed'}},
                      pathways=[dict(id='p1', target_genes=['g1', 'g2', 'g3', 'g4', 'g5', 'g6']),
                                dict(id='p2', target_genes=['g1'])])
        catalog = [dict(accession=a, target=r['target'], search_group='main')
                   for a, r in rules.items() if a != 'unsearched']
        bins = [dict(bin_id='A', status='ok', source_state='current'),
                dict(bin_id='Zero', status='ok', source_state='current'),
                dict(bin_id='Failed', status='failed', source_state='current')]
        def hit(accession, status='accepted', coverage=0.8):
            return dict(bin_id='A', model_accession=accession, protein=accession, status=status,
                        hmm_coverage=coverage, pseudogene=True, annotation_partial=True)
        hits = [hit('one'), hit('alternate'), hit('context', 'context_candidate'),
                hit('ambiguous', 'ambiguous'), hit('competing', 'competing_hit'),
                hit('fragment', 'fragment_candidate', 0.6), hit('strict'), hit('unsearched')]
        before = json.dumps([config, bins, hits, catalog], sort_keys=True)
        definitions, calls = view.build_gene_presence(config, bins, hits, catalog)
        self.assertEqual([d['component'] for d in definitions], ['g1', 'g2', 'g3', 'g4', 'g5', 'g6'])
        self.assertEqual(definitions[0]['pathways'], ['p1', 'p2'])
        self.assertEqual(definitions[0]['model_accessions'], ['one', 'alternate'])
        actual = {r['component']: r for r in calls if r['bin_id'] == 'A'}
        self.assertEqual([actual[f'g{i}']['state'] for i in range(1, 7)],
                         ['detected'] * 4 + ['not_detected'] * 2)
        self.assertEqual(actual['g1']['model_accessions'], ['one'])
        self.assertTrue(all(r['state'] == 'not_detected' for r in calls if r['bin_id'] == 'Zero'))
        self.assertFalse(any(r['bin_id'] == 'Failed' for r in calls))
        self.assertEqual(json.dumps([config, bins, hits, catalog], sort_keys=True), before)

    def test_same_bin_name_in_different_samples_does_not_share_gene_calls(self):
        config = dict(model_rules={'m': dict(target='gene')}, pathways=[])
        catalog = [dict(accession='m', target='gene', search_group='main')]
        bins = [dict(bin_id='same', sample=s, symbiont=s, status='ok', source_state='current')
                for s in ['Sample1', 'Sample2']]
        hits = [dict(sample='Sample1', bin_id='same', model_accession='m', protein='p',
                     status='accepted', hmm_coverage=0.8)]
        definitions, calls = view.build_gene_presence(config, bins, hits, catalog)
        self.assertEqual(definitions[0]['pathway'], 'other')
        self.assertEqual([(r['sample'], r['symbiont'], r['state']) for r in calls],
                         [('Sample1', 'Sample1', 'detected'), ('Sample2', 'Sample2', 'not_detected')])

    def test_catalog_uses_recorded_models_and_verifies_legacy_bundle_checksums(self):
        config = dict(model_rules={'one': dict(target='g1'), 'context': dict(target='g2')})
        panel = Path(self.tmp.name) / 'panel'
        (panel / 'libraries').mkdir(parents=True)
        source = panel / 'libraries/pathway_gene_models.hmm'
        source.write_text('HMMER3/f\nNAME one\nACC one\n//\n')
        manifest = dict(libraries=[dict(group='main', sha256=view.sha256(source))])
        catalog = view.searched_model_catalog(config, manifest, panel)
        self.assertEqual(catalog, [dict(accession='one', target='g1', search_group='main')])
        with source.open('a') as handle:
            handle.write('# changed\n')
        with self.assertRaisesRegex(ValueError, 'unavailable or changed'):
            view.searched_model_catalog(config, manifest, panel)
        # A recorded portable catalog remains usable without local bundles.
        manifest['model_catalog'] = catalog
        self.assertEqual(view.searched_model_catalog(config, manifest, panel), catalog)
        manifest['model_catalog'] = catalog + catalog
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            view.searched_model_catalog(config, manifest, panel)

    def test_missing_searched_inventory_never_creates_absent_calls(self):
        path = self.output / 'run_manifest.json'
        manifest = json.loads(path.read_text())
        manifest.pop('model_catalog', None)
        manifest.pop('libraries', None)
        path.write_text(json.dumps(manifest))
        data = self.data()
        self.assertEqual(data['gene_definitions'], [])
        self.assertEqual(data['gene_presence'], [])
        self.assertTrue(any('Gene presence matrix unavailable' in w for w in data['warnings']))
        self.assertEqual(len(data['summary']), 4)

    def test_legacy_results_are_discovered_without_running_tools(self):
        legacy=self.root/'final/bins/pathwaygenie';shutil.move(str(self.output),legacy)
        layout=report.RunLayout(self.root,'final');data=view.collect_pathways(layout)
        self.assertEqual(data['directory'],'final/bins/pathwaygenie')
        fragment=report.render_annotation(layout)
        self.assertIn('id="annotation-pathways-tab"',fragment)
        self.assertIn('id="pathway-heatmap"',fragment)

    def test_unfinished_or_locked_results_are_not_presented_as_complete(self):
        (self.output/'.pathwaygenie.lock').write_text('123')
        with self.assertRaisesRegex(ValueError,'locked'):self.data()
        (self.output/'.pathwaygenie.lock').unlink()
        path=self.output/'run_manifest.json';m=json.loads(path.read_text());m.pop('finished_utc');path.write_text(json.dumps(m))
        with self.assertRaisesRegex(ValueError,'finished'):self.data()

    def test_active_wrapper_is_locked_but_a_released_lock_is_safe(self):
        with backend.result_lock(self.output):
            with self.assertRaisesRegex(ValueError,'active'):self.data()
        self.assertEqual(len(self.data()['bins']),4)

    def test_different_rule_file_is_rejected(self):
        (self.output/'config_used.json').write_text('{}')
        with self.assertRaisesRegex(ValueError,'checksum'):self.data()

    def test_duplicate_summary_pairs_are_rejected(self):
        p=self.output/'pathway_summary.long.csv';lines=p.read_text().splitlines();p.write_text('\n'.join(lines+[lines[1]])+'\n')
        with self.assertRaisesRegex(ValueError,'duplicate'):self.data()

    def test_symlink_outside_sample_is_rejected(self):
        p=self.output/'all_model_hits.csv';outside=Path(self.tmp.name)/'outside.csv';p.replace(outside);p.symlink_to(outside)
        with self.assertRaisesRegex(ValueError,'outside'):self.data()

    def test_embedded_data_escapes_script_terminators_and_preserves_text(self):
        data=self.data();data['hits'][0]['source_product']='</script><img src=x onerror=alert(1)>'
        content=view.render_pathways(data);self.assertNotIn('</script><img',content)
        parsed=json.loads(re.search(r'id="metahopper-pathways-data">(.*?)</script>',content,re.S)[1])
        self.assertEqual(parsed['hits'][0]['source_product'],data['hits'][0]['source_product'])

    def test_asset_hashes_match_and_input_snapshot_is_sample_relative(self):
        data=self.data();self.assertTrue(data['files']);self.assertEqual(len(data['inputs']),4)
        for item in data['files']:
            p=self.root/item['path'];self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),item['sha256'])
            self.assertEqual(p.stat().st_size,item['size'])
        self.assertTrue(all(not Path(r['path']).is_absolute() for r in data['inputs']))

    def test_import_preserves_originals_and_requires_matching_sample(self):
        source=Path(self.tmp.name)/'outside-results';shutil.move(str(self.output),source)
        data=backend.import_results(self.root,source)
        self.assertEqual(data['directory'],'final/pathways/genus')
        self.assertTrue((source/'accepted_hits.csv').exists() or (source/'all_model_hits.csv').exists())
        with self.assertRaisesRegex(ValueError,'already exists'):backend.import_results(self.root,source)
        backend.import_results(self.root,source,force=True)
        self.assertEqual(len(list(self.output.parent.glob('genus.before-import-*'))),1)

    def test_import_wrong_sample_never_replaces_existing_output(self):
        source=Path(self.tmp.name)/'wrong-output';shutil.copytree(self.output,source)
        p=source/'run_manifest.json';m=json.loads(p.read_text());
        for item in m['bin_inputs']:item['sha256']='f'*64
        p.write_text(json.dumps(m));before=(self.output/'run_manifest.json').read_bytes()
        with self.assertRaisesRegex(ValueError,'No PathwayGenie input'):backend.import_results(self.root,source,force=True)
        self.assertEqual((self.output/'run_manifest.json').read_bytes(),before)

    def test_invalid_extra_arguments_cannot_override_managed_inputs(self):
        hmm=Path(self.tmp.name)/'HMMs';hmm.mkdir();(hmm/'download_manifest.json').write_text('{}')
        config=dict(pathwaygenie_hmm_dir=str(hmm),tools={'pathwaygenie':[sys.executable]},pathwaygenie_args=['--out=somewhere'])
        with self.assertRaisesRegex(ValueError,'override'):backend.runtime_config(config)

    def test_run_forwards_resources_force_and_retains_partial_evidence(self):
        hmm=Path(self.tmp.name)/'HMMs';hmm.mkdir();(hmm/'download_manifest.json').write_text('{}')
        observed=[]
        class Result:returncode=1
        def fake_run(command,**kwargs):observed.append(command);return Result()
        with patch.object(backend,'preflight_runtime',return_value=([sys.executable,'fake.py'],hmm,self.output/'config_used.json',[])),patch.object(backend,'bakta_inputs',return_value=self.root/'bakta_manifest.json'),patch.object(backend.subprocess,'run',side_effect=fake_run):
            result=backend.run_pathways(self.root,threads=8,jobs=2,force=False,log=lambda _:None)
            self.assertEqual(result['status'],'partial');self.assertEqual(result['failed_bins'],['Failed'])
            self.assertNotIn('--force',observed[-1]);self.assertIn('--bakta-annotations',observed[-1]);self.assertIn('8',observed[-1]);self.assertIn('2',observed[-1])
            backend.run_pathways(self.root,threads=8,jobs=2,force=True,log=lambda _:None)
            self.assertIn('--force',observed[-1])
        state=json.loads((self.root/'pathwaygenie.genus.status.json').read_text());self.assertEqual(state['status'],'partial')

    def test_preflight_checks_the_selected_python_environment_before_heavy_steps(self):
        hmm=Path(self.tmp.name)/'HMMs';hmm.mkdir();(hmm/'download_manifest.json').write_text('{}')
        config=dict(pathwaygenie_hmm_dir=str(hmm),pathwaygenie_env='')
        with patch.object(backend,'validate_panel',return_value={}),patch.object(backend.subprocess,'run',return_value=__import__('subprocess').CompletedProcess([],0,stdout='OK')) as run:
            backend.preflight_runtime(config,threads=4,jobs=2)
        self.assertEqual(run.call_count,2)
        self.assertIn('--version',run.call_args_list[0].args[0])
        self.assertIn('-c',run.call_args_list[1].args[0])
        self.assertIn('hmmsearch',run.call_args_list[1].args[0][-1])

    def test_missing_runtime_tools_fail_with_an_environment_message(self):
        hmm=Path(self.tmp.name)/'HMMs';hmm.mkdir();(hmm/'download_manifest.json').write_text('{}')
        config=dict(pathwaygenie_hmm_dir=str(hmm),pathwaygenie_env='')
        error=__import__('subprocess').CalledProcessError(1,['python'],output='Missing PathwayGenie tools: hmmsearch')
        with patch.object(backend,'validate_panel',return_value={}),patch.object(backend.subprocess,'run',side_effect=error):
            with self.assertRaisesRegex(ValueError,'environment/dependency.*hmmsearch'):
                backend.preflight_runtime(config)

    def test_missing_biopython_identifies_selected_python_before_bakta(self):
        environment = Path(self.tmp.name) / 'selected-env'
        (environment / 'bin').mkdir(parents=True)
        python = environment / 'bin/python'
        python.symlink_to(sys.executable)
        script = environment / 'PathwayGenie.py'
        script.write_text('print("synthetic version probe")\n')
        (environment / 'Bio.py').write_text('raise ModuleNotFoundError("No module named Bio")\n')
        hmm = environment / 'HMMs'
        hmm.mkdir()
        (hmm / 'download_manifest.json').write_text('{}')
        rules = environment / 'rules.json'
        rules.write_text('{}')
        config = dict(pathwaygenie_script=str(script), pathwaygenie_hmm_dir=str(hmm),
                      pathwaygenie_config=str(rules), tools={'pathwaygenie': [str(python), str(script)]})
        before = (self.output / 'run_manifest.json').read_bytes()
        with patch.dict(os.environ, {'PYTHONPATH': str(environment)}), \
             patch.object(backend, 'validate_panel', return_value={}), \
             patch.object(backend, 'bakta_inputs') as bakta:
            with self.assertRaises(ValueError) as failure:
                backend.run_pathways(self.root, config=config, threads=4, jobs=2)
        message = str(failure.exception)
        self.assertIn('Biopython (Bio)', message)
        self.assertIn('PathwayGenie Python: ' + str(python), message)
        self.assertIn(str(python) + ' -m pip install biopython', message)
        self.assertNotIn('Traceback', message)
        bakta.assert_not_called()
        self.assertEqual((self.output / 'run_manifest.json').read_bytes(), before)

    def test_default_install_uses_nested_resources_and_active_python(self):
        home=Path(self.tmp.name)/'relocated-repo';nested=home/'pathwaygenie';nested.mkdir(parents=True)
        (nested/'PathwayGenie.py').write_text('# fixture')
        (nested/'pathwaygenie_config.json').write_text('{}')
        hmm=nested/'Pathway_Gene_HMMs';hmm.mkdir();(hmm/'download_manifest.json').write_text('{}')
        with patch.object(backend,'HERE',home):
            prefix,found,rules,_=backend.runtime_config({},threads=4,jobs=2)
        self.assertEqual(prefix,[sys.executable,str(nested/'PathwayGenie.py')])
        self.assertEqual(found,hmm)
        self.assertEqual(rules,nested/'pathwaygenie_config.json')
        self.assertNotIn('conda',prefix)

    def test_bundled_panel_includes_verified_vitamin_profiles_and_libraries(self):
        prefix,hmm,rules,extra=backend.runtime_config({})
        result=backend.validate_panel(Path(prefix[-1]),hmm,rules,extra)
        self.assertEqual(result['profiles'],545)
        self.assertEqual(result['panel_profiles'],545)
        self.assertEqual(result['libraries'],3+len(json.loads(rules.read_text())['extra_libraries']))

    def test_corrupted_bundled_source_hmm_fails_integrity_check(self):
        prefix,hmm,rules,_=backend.runtime_config({})
        damaged=Path(self.tmp.name)/'damaged-panel';shutil.copytree(hmm,damaged)
        manifest=json.loads((damaged/'download_manifest.json').read_text())
        source=damaged/manifest['models'][0]['relative_file']
        with source.open('ab') as handle:handle.write(b'\n# changed\n')
        with self.assertRaisesRegex(ValueError,'checksum'):
            backend.validate_panel(Path(prefix[-1]),damaged,rules)

    def test_permanent_report_contains_three_main_tabs_and_scoped_download_fix(self):
        args=__import__('argparse').Namespace(title=None,min_length=1000,max_points=100,include_uncoordinated=False,no_fasta_stats=False,skip_graphs=True)
        content=report.build_report(report.RunLayout(self.root,'final'),args)
        self.assertIn('"id": "annotation"',content)
        self.assertNotIn('"id": "pathways", "label"',content)
        self.assertNotIn('__DOWNLOAD_LAYOUT_CSS__',content)
        self.assertIn('flex-wrap:nowrap!important',content)
        self.assertIn('"source_state":"stale_input"',content)


if __name__=='__main__':unittest.main()
