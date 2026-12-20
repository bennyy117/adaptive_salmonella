import unittest
import pandas as pd
from catalog_match import reference_classification, classify_query


class CatalogTests(unittest.TestCase):
    def test_wildtype_point_reference_does_not_become_amr_gene(self):
        rows = pd.DataFrame([dict(type='AMR', subtype='POINT', gene_family='gyrA', blacklisted_taxa='')])
        self.assertEqual(reference_classification('WP_1.1|1|1', rows, set(), set())['reference_status'], 'point_only_reference')

    def test_stress_retains_its_own_type_and_salmonella_suppression_is_respected(self):
        rows = pd.DataFrame([dict(type='STRESS', subtype='METAL', gene_family='metal', blacklisted_taxa='',
                                  product_name='metal protein', **{'class':'METAL', 'subclass':'NICKEL'})])
        self.assertEqual(reference_classification('WP_1.1|1|1', rows, set(), set())['type'], 'STRESS')
        self.assertEqual(reference_classification('WP_1.1|1|1', rows, set(), {'WP_1.1'})['reference_status'], 'suppressed_for_salmonella')

    def test_rounded_percent_identity_is_not_exact_sequence_equality(self):
        refs = pd.DataFrame([dict(reference_id='r1', accession='WP_1', reference_status='eligible',
                                  type='AMR', gene_family='family', subtype='AMR', class_name='BETA', subclass='X')]).set_index('reference_id')
        hits = pd.DataFrame([dict(query_id='q', string_id='r1', identity=100.0, query_coverage=100,
                                  subject_coverage=100, evalue=1e-20, bitscore=100)])
        result = classify_query('q', 'A'*999+'B', hits, refs, {'r1':'A'*1000})
        self.assertEqual(result['status'], 'homolog_candidate')
        self.assertFalse(result['exact_protein_match'])


if __name__ == '__main__':
    unittest.main()
