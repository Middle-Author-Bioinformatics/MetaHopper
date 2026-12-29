"""Core plots hide extras without discarding their contributing HMM evidence."""
import copy
import unittest

from bin._internal.metahopper_pathway_core import build_core_display


def fixture():
    core = ['ribA', 'ribB', 'ribD', 'ribH', 'ribC']
    targets = core + ['ribBA', 'ribF', 'rib_reductase_domain']
    catalog = [dict(accession=target + '_hmm', target=target, search_group='main')
               for target in targets]
    rules = {row['accession']: dict(target=row['target'], components=[row['target']])
             for row in catalog}
    rules['ribBA_hmm']['components'] = ['ribA', 'ribB']
    rules['rib_reductase_domain_hmm']['components'] = []
    bins = [dict(sample='Sample', symbiont=b, bin_id=b, status='ok', source_state='current')
            for b in ['Present', 'Zero']]
    calls = [dict(sample=b['sample'], bin_id=b['bin_id'], component=target,
                  state='detected' if b['bin_id'] == 'Present' else 'not_detected',
                  model_accessions=[target + '_hmm'] if b['bin_id'] == 'Present' else [],
                  proteins=target + '_protein' if b['bin_id'] == 'Present' else '')
             for b in bins for target in targets]
    data = dict(pathways=[dict(id='B2', scored_components=core,
                              extra_components=['ribBA', 'ribF', 'rib_reductase_domain'])],
                definitions=[dict(pathway='B2', component=c, label=c) for c in targets],
                bins=bins, gene_presence=calls, model_catalog=catalog, hits=[])
    return data, dict(model_rules=rules)


class CoreProjectionTests(unittest.TestCase):
    def test_core_order_excludes_alternatives_downstream_and_domain_columns(self):
        data, config = fixture()
        before = copy.deepcopy((data, config))
        definitions, calls = build_core_display(data, config)
        self.assertEqual([row['component'] for row in definitions], ['ribA', 'ribB', 'ribD', 'ribH', 'ribC'])
        self.assertEqual(len(calls), 10)
        self.assertTrue(all(row['state'] == 'detected' for row in calls if row['bin_id'] == 'Present'))
        self.assertTrue(all(row['state'] == 'not_detected' for row in calls if row['bin_id'] == 'Zero'))
        self.assertEqual((data, config), before)

    def test_fusion_evidence_remains_on_each_core_component(self):
        data, config = fixture()
        for row in data['gene_presence']:
            if row['component'] in ['ribA', 'ribB']:
                row.update(state='not_detected', model_accessions=[], proteins='')
        definitions, calls = build_core_display(data, config)
        for component in ['ribA', 'ribB']:
            definition = next(row for row in definitions if row['component'] == component)
            self.assertIn('ribBA_hmm', definition['model_accessions'])
            call = next(row for row in calls if row['component'] == component and row['bin_id'] == 'Present')
            self.assertEqual(call['state'], 'detected')
            self.assertEqual(call['model_accessions'], ['ribBA_hmm'])
            self.assertEqual(call['proteins'], 'ribBA_protein')

    def test_failed_stale_and_same_named_bins_in_other_samples_are_isolated(self):
        data, config = fixture()
        data['bins'] += [dict(sample='Other', symbiont='other', bin_id='Present', status='ok', source_state='current'),
                         dict(sample='Sample', bin_id='Failed', status='failed', source_state='current'),
                         dict(sample='Sample', bin_id='Stale', status='ok', source_state='stale_input')]
        data['gene_presence'] += [dict(row, sample='Other', state='not_detected', model_accessions=[], proteins='')
                                  for row in data['gene_presence'] if row['bin_id'] == 'Present']
        definitions, calls = build_core_display(data, config)
        self.assertEqual(len(calls), 15)
        self.assertFalse(any(row['bin_id'] in ['Failed', 'Stale'] for row in calls))
        self.assertTrue(all(row['state'] == 'not_detected' for row in calls if row['sample'] == 'Other'))

    def test_missing_assessments_are_not_absence_calls(self):
        data, config = fixture()
        # RibA remains measured by direct and alternative models. RibD has no
        # other model, so its missing assessment removes that comparison column.
        data['gene_presence'] = [row for row in data['gene_presence']
                                 if not (row['bin_id'] == 'Zero' and row['component'] == 'ribD')]
        definitions, calls = build_core_display(data, config)
        self.assertNotIn('ribD', {row['component'] for row in definitions})
        self.assertEqual(len(calls), 8)
        data['model_catalog'] = []
        self.assertEqual(build_core_display(data, config), ([], []))

    def test_positive_evidence_does_not_require_every_alternative_assessment(self):
        data, config = fixture()
        data['gene_presence'] = [row for row in data['gene_presence']
                                 if not (row['bin_id'] == 'Present' and row['component'] == 'ribBA')]
        definitions, calls = build_core_display(data, config)
        self.assertEqual(len(definitions), 5)
        self.assertTrue(all(row['state'] == 'detected' for row in calls if row['bin_id'] == 'Present'))

    def test_multiple_pathways_keep_separate_core_columns_and_recorded_links(self):
        data, config = fixture()
        data['pathways'].append(dict(id='another', scored_components=['ribA', 'ribA', 'missing']))
        definitions, calls = build_core_display(data, config)
        self.assertEqual([(r['pathway'], r['component']) for r in definitions if r['pathway'] == 'another'],
                         [('another', 'ribA')])
        self.assertEqual(len(calls), 12)
        # Without the config, recorded component links still identify a fusion.
        data['hits'] = [dict(model_accession='ribBA_hmm', components='ribA;ribB')]
        definitions, _ = build_core_display(data)
        self.assertIn('ribBA_hmm', definitions[0]['model_accessions'])


if __name__ == '__main__':
    unittest.main()
