import unittest
import numpy as np
from graph_validation import lookup,metrics


class GraphValidationTests(unittest.TestCase):
    def test_lookup_counts_only_training_labels_and_uses_training_prior_for_new_signature(self):
        rows=lookup(['a','a','b'],[1,0,1],['a','new','a'])
        np.testing.assert_array_equal(rows.n_train_support,[2,0,2])
        np.testing.assert_allclose(rows.probability,[.5,2/3,.5])
        self.assertEqual(rows.subgroup.tolist(),['seen_in_train','not_seen_in_train','seen_in_train'])

    def test_single_class_subgroup_is_not_given_defined_ap_or_auroc(self):
        result=metrics([0,0],[.1,.7],.5)
        self.assertIsNone(result['average_precision']);self.assertIsNone(result['auroc']);self.assertIsNone(result['recall'])
        self.assertEqual(result['fp'],1);self.assertEqual(result['n_positive'],0)


if __name__=='__main__':unittest.main()
