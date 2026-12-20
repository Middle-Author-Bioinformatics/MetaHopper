"""Marker-data limits must stay distinct from successful bins and tool failures."""
from pathlib import Path
import tempfile
import unittest

from helper_scripts._internal.metahopper_v2_comebin import marker_evidence


def marker_rows(ids, repeated=False, unmapped=False):
    rows = []
    # Match the BUG SPH0633 counts: 55 hits, 42 qualifying hits, 40 families.
    for marker in range(40):
        for copy in range(2 if repeated or marker >= 38 else 1):
            rows.append((ids[copy], 'BA'+str(marker), 80))
    rows += [(ids[0], 'partial'+str(i), 20) for i in range(13)]
    if unmapped: rows[0] = ('unmatched', rows[0][1], rows[0][2])
    return '# synthetic HMMER domain rows\n' + ''.join(
        f'{cid}_1_300_+ - 100 {marker} - 100 1e-20 50 0 1 1 1e-20 1e-20 50 0 1 {end} 1 80 1 80 0.99 -\n'
        for cid, marker, end in rows)


class MarkerOutcomeTests(unittest.TestCase):
    def test_actual_reported_counts_reproduce_the_single_seed_limit(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);reference=root/'contigs.fasta';hmm=root/'markers.hmmout'
            reference.write_text('>native_1\n'+'A'*3000+'\n>native_2\n'+'C'*3000+'\n')
            hmm.write_text(marker_rows(['native_1','native_2']))
            result=marker_evidence(reference,hmm)
            self.assertEqual(result,dict(raw_hits=55,mapped_hits=55,accepted_hits=42,marker_families=40,
                                         contigs_per_marker={1:38,2:2},seed_selector_median=1))
            hmm.write_text(marker_rows(['native_1','native_2'],repeated=True))
            self.assertEqual(marker_evidence(reference,hmm)['seed_selector_median'],2)
            hmm.write_text(marker_rows(['native_1','native_2'],unmapped=True))
            result=marker_evidence(reference,hmm);self.assertLess(result['mapped_hits'],result['raw_hits'])

    def test_malformed_coordinates_are_not_a_biological_data_limit(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory);reference=root/'contigs.fasta';hmm=root/'markers.hmmout'
            reference.write_text('>native_1\n'+'A'*3000+'\n>native_2\n'+'C'*3000+'\n')
            hmm.write_text(marker_rows(['native_1','native_2']).replace(' 1 80 1 80 1 80 ', ' 1 180 1 80 1 80 '))
            with self.assertRaisesRegex(ValueError,'coordinates'):marker_evidence(reference,hmm)
            hmm.write_text('malformed marker table\n')
            with self.assertRaisesRegex(ValueError,'Malformed'):marker_evidence(reference,hmm)
