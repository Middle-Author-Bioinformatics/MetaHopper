"""Check vitamin route semantics, model provenance and native search libraries."""
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / 'pathwaygenie/Pathway_Gene_HMMs'


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    sys.modules[name] = value
    spec.loader.exec_module(value)
    return value


genie = module('vitamin_panel_native_test', ROOT / 'pathwaygenie/PathwayGenie.py')
downloader = module('vitamin_panel_downloader_test', PANEL / 'download_hmms.py')


class VitaminPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = json.loads((ROOT / 'pathwaygenie/pathwaygenie_config.json').read_text())
        cls.paths = {p['id']: p for p in cls.config['pathways']}
        cls.manifest = json.loads((PANEL / 'download_manifest.json').read_text())

    def hit(self, component, protein='protein', accession='synthetic'):
        return genie.Hit(protein, accession, component, 'main', 'specific', 100, 100,
                         1e-20, 1e-20, 1, [(1, 100)], [(1, 100)], 1, [component])

    def summary(self, pid, hits, genes=None):
        result = dict(bin_id='bin', status='completed', operons=[],
                      evidence=genie.component_evidence(hits, self.config, genes))
        return genie.summarize_pathway(result, self.paths[pid], self.config)

    def test_all_vitamins_are_default_and_existing_pathways_are_retained(self):
        genie.validate_config(self.config)
        self.assertEqual({p['vitamin'] for p in self.paths.values() if 'vitamin' in p},
                         {'B1', 'B2', 'B3', 'B5', 'B6', 'B7', 'B9', 'B12'})
        self.assertTrue({'tryptophan', 'cysteine', 'histidine', 'riboflavin', 'biotin'} <= self.paths.keys())
        self.assertIn('bioH_activity', self.paths['biotin']['scored_components'])
        self.assertEqual(len(self.config['model_rules']), 545)

    def test_pdxst_route_is_independent_of_dxp_and_pseudogenes_do_not_complete_it(self):
        hits = [self.hit('pdxS', 'one'), self.hit('pdxT', 'two')]
        self.assertEqual(self.summary('pyridoxal_pdxST', hits)['route_status'], 'supported_selected_route')
        self.assertEqual(self.summary('pyridoxal_dxp', hits)['panel_percent'], 0)
        genes = {'two': genie.ORF('two', 'contig', 'contig', 1, 300, 1, '', 100, pseudogene=True)}
        summary = self.summary('pyridoxal_pdxST', hits, genes)
        self.assertEqual(summary['panel_percent'], 50)
        self.assertEqual(summary['pseudogene_components'], 'pdxT')

    def test_measured_b12_panel_does_not_hide_unassayed_route_steps(self):
        path = self.paths['cobalamin_nucleotide_loop']
        hits = [self.hit(c, c) for c in path['scored_components']]
        summary = self.summary(path['id'], hits)
        self.assertEqual(summary['panel_percent'], 100)
        self.assertEqual(summary['route_status'], 'unresolved_unmeasured_steps')
        self.assertEqual(set(summary['unmeasured_route_steps'].split(';')), {'cobR', 'pduX'})
        self.assertEqual(self.config['components']['bzaC']['assay_scope'], 'not_assayed')
        self.assertFalse(any('bzaC' in r['components'] for r in self.config['model_rules'].values()))
        self.assertTrue((PANEL / 'review_only/BzaC.hmm').is_file())

    def test_shared_profiles_count_one_activity_and_repeated_hits_count_one_protein(self):
        rule = self.config['model_rules']['TIGR01466.1']
        self.assertEqual(rule['components'], ['corrin_C17_methylase'])
        self.assertEqual(rule['target_call'], 'shared_family')
        hits = [self.hit('corrin_C17_methylase', accession=a) for a in ('one', 'two')]
        evidence = genie.component_evidence(hits, self.config)
        self.assertEqual(evidence['corrin_C17_methylase']['count'], 1)
        self.assertTrue(all(not r['components'] for r in self.config['model_rules'].values() if r['context_only']))

    def test_skip_context_keeps_all_core_vitamin_profiles_with_native_cutoffs(self):
        models, mapping, libraries, manifest = genie.load_panel(PANEL, self.config, include_context=False)
        expected = 1 + sum(not lib['context_only'] for lib in self.config['extra_libraries'])
        self.assertEqual(len(libraries), expected)
        self.assertTrue(all(m['group'] != 'context_only' for m in models.values()))
        self.assertTrue(all(lib['cutoff_mode'] == 'trusted' for lib in libraries))
        self.assertTrue(all('TC' in m['header'] for m in models.values()))
        self.assertIn('SHELTON2019_BzaF', models)
        self.assertTrue(any(r['model_accession'] == 'TIGR01466.1' for r in mapping))

    def test_author_model_redownload_verifies_original_then_bookkeeping_header(self):
        model = next(m for m in self.manifest['models'] if m['accession'] == 'SHELTON2019_BzaA')
        derived = (PANEL / model['relative_file']).read_bytes()
        original = re.sub(rb'(?m)^ACC   SHELTON2019_BzaA\n', b'', derived, count=1)
        self.assertEqual(hashlib.sha256(original).hexdigest(), model['upstream_sha256'])
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with patch.object(downloader.urllib.request, 'urlopen', return_value=io.BytesIO(original)):
                downloader.fetch(model, root)
            self.assertEqual((root / model['relative_file']).read_bytes(), derived)
            downloader.build_libraries([model], root)
            headers = genie.model_headers(root / 'libraries' / model['library'])
            self.assertEqual(set(headers), {'SHELTON2019_BzaA'})
            self.assertEqual((root / 'libraries/pathway_gene_models.hmm').read_bytes(), b'')


if __name__ == '__main__':
    unittest.main()
