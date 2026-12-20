import unittest
import numpy as np
import pandas as pd
from annotate import feature_consensus, family_presence


class FamilyTests(unittest.TestCase):
    def test_disagreement_or_missing_sequence_prevents_family_call(self):
        meta = pd.DataFrame(dict(feature=['g','g'], query_id=['q1','q2'], origin=['old','old']))
        a = pd.DataFrame([dict(query_id='q1', status='homolog_candidate', type='AMR', gene_family='a'),
                          dict(query_id='q2', status='homolog_candidate', type='AMR', gene_family='b')])
        self.assertEqual(feature_consensus(meta,a).iloc[0].status, 'incomplete_or_ambiguous_catalog_evidence')
        a.loc[1, 'status'] = 'no_catalog_hit'
        self.assertEqual(feature_consensus(meta,a).iloc[0].status, 'incomplete_or_ambiguous_catalog_evidence')

    def test_or_merges_clusters_preserves_type_and_audits_unmapped(self):
        a = pd.DataFrame(dict(feature=['g1','g2','g3'],status=['homolog_candidate']*3,
                              type=['AMR','AMR','STRESS'],gene_family=['f','f','f'],
                              string_mapping_status=['accepted','no_query_sequence','accepted']))
        x = np.array([[1,0,0],[0,1,1],[1,1,0],[0,0,1]])
        p, inv, members = family_presence(x,['g1','g2','g3'],a)
        np.testing.assert_array_equal(p[:,0],[1,1,1,0])
        self.assertEqual(inv.iloc[0].n_present_genomes,3)
        self.assertEqual(inv.iloc[0].n_genomes_only_unmapped_cluster,1)
        self.assertEqual(inv.family_key.tolist(),['AMR::f','STRESS::f'])
        self.assertEqual(len(members),3)


if __name__ == '__main__':
    unittest.main()
