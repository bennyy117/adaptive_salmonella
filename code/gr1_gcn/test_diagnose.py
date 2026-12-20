"""Small counterexamples for graph conflicts and the two coverage denominators."""
import unittest

import numpy as np
import pandas as pd

from diagnose import conflict_counts, constant_bce, coverage_table, head_activity


class DiagnosisTests(unittest.TestCase):
    def test_conflict_bound_counts_minority_labels_not_all_duplicates(self):
        result = conflict_counts(["a", "a", "a", "b", "b", "c"], [0, 0, 1, 1, 1, 0])
        self.assertEqual(result["n_unique_signatures"], 3)
        self.assertEqual(result["n_conflicting_signatures"], 1)
        self.assertEqual(result["n_samples_in_conflicting_signatures"], 3)
        self.assertEqual(result["identical_graph_min_errors"], 1)

    def test_mapping_coverage_uses_present_genes_per_genome(self):
        matrix = np.array([[1, 1, 0, 0], [0, 1, 1, 1]], dtype=np.uint8)
        mapping = pd.DataFrame(dict(feature=["g1", "g1", "g2"],
                                    status=["accepted", "accepted", "rejected"]))
        result = coverage_table(matrix, np.array(["g1", "g2", "g3", "g4"]), mapping)
        np.testing.assert_allclose(result.fraction_present_genes_mapped, [.5, 0.])
        self.assertEqual(result.n_present_mapped_genes.tolist(), [1, 0])

    def test_constant_bce_evaluates_train_prior_without_refitting_to_validation(self):
        observed = constant_bce(np.array([1, 1, 1]), .1)
        self.assertAlmostEqual(observed, -np.log(.1))

    def test_inactive_positive_head_does_not_raise_logits_above_bias(self):
        activations = np.array([[0., 1., 0.], [0., 0., 0.]])
        weights = np.array([2., -3., 0.])
        result = head_activity(activations, weights, .1)
        self.assertEqual(result["active_positive_weight_units"], 0)
        self.assertEqual(result["active_negative_weight_units"], 1)
        self.assertEqual(result["inactive_positive_weight_units"], 1)
        self.assertEqual(result["samples_with_all_zero_head"], 1)
        self.assertTrue(((activations @ weights + .1) <= .1).all())


if __name__ == "__main__":
    unittest.main()
