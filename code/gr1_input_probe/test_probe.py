"""Scientific counterexamples: membership, group leakage and fit-only preprocessing."""
import unittest
import numpy as np
import pandas as pd
from probe import protein_presence, graph_summary, grouped_folds, make_probe, metrics


class ProbeTests(unittest.TestCase):
    def test_many_to_one_protein_mapping_uses_or_without_gene_order_assumption(self):
        x = np.array([[0, 1, 0, 1], [1, 0, 1, 0]], dtype=np.uint8)
        genes = np.array(["c", "a", "outside", "b"])
        mapping = pd.DataFrame({"feature": ["a", "b", "c", "outside"],
                                "status": ["accepted", "accepted", "accepted", "no_query_sequence"],
                                "string_id": ["p2", "p2", "p1", None]})
        presence, nodes, mask = protein_presence(x, genes, mapping)
        self.assertEqual(nodes.tolist(), ["p1", "p2"])
        self.assertEqual(presence.tolist(), [[False, True], [True, False]])
        self.assertEqual(mask.tolist(), [True, True, False, True])

    def test_graph_summary_uses_per_graph_bounds_and_raw_zero_degree(self):
        x = np.array([[0, 0, 100], [2, 500, 300], [4, 900, 50]], dtype=float)
        summary = graph_summary(x, np.array([0, 2, 3]))
        np.testing.assert_allclose(summary[0], [2, 1, 250, 200, 1, 250, 100])
        np.testing.assert_allclose(summary[1], [1, 4, 900, 50, 0, 0, 0])

    def test_groups_are_disjoint_and_original_holdout_never_enters_folds(self):
        groups = np.repeat(np.arange(15), 2)
        labels = np.tile([0, 1], 15)
        train = np.arange(6, 30)
        seen = []
        for fit, evaluate in grouped_folds(train, labels, groups):
            self.assertFalse(set(groups[fit]) & set(groups[evaluate]))
            self.assertTrue(set(fit) <= set(train))
            self.assertTrue(set(evaluate) <= set(train))
            seen.extend(evaluate)
        self.assertEqual(sorted(seen), train.tolist())

    def test_eval_only_gene_is_removed_using_fit_data(self):
        x = np.array([[0, 0], [1, 0], [0, 0], [1, 0]], dtype=float)
        model = make_probe("mapped_protein_presence")
        model.fit(x, [0, 1, 0, 1])
        self.assertEqual(model.named_steps["variancethreshold"].get_support().tolist(), [True, False])
        p = model.predict_proba([[0, 0], [0, 1000]])
        np.testing.assert_allclose(p[0], p[1])

    def test_summary_scaler_does_not_fit_evaluation_extreme(self):
        model = make_probe("graph_summary_7")
        model.fit(np.array([[0], [2], [4], [6]], dtype=float), [0, 0, 1, 1])
        model.predict_proba([[10000]])
        self.assertAlmostEqual(model.named_steps["standardscaler"].mean_[0], 3.0)

    def test_high_accuracy_can_coexist_with_zero_positive_recall(self):
        result = metrics(np.array([0, 0, 0, 1]), np.array([.05, .1, .2, .4]))
        self.assertEqual(result["recall"], 0)
        self.assertEqual(result["f1"], 0)
        self.assertEqual(result["auroc"], 1)
        self.assertEqual(result["fn"], 1)


if __name__ == "__main__":
    unittest.main()
