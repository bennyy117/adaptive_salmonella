"""Checks that the audit rejects overlapping splits and uses train-only baselines."""
import unittest

import numpy as np

from audit_results import check_split, regression_baselines, regression_metrics


class AuditTests(unittest.TestCase):
    def test_duplicate_accession_is_rejected_even_when_split_sizes_match(self):
        split = dict(train=list(range(816)), val=list(range(816, 933)), test=list(range(933, 1167)))
        check_split(split, 1167)
        split["test"][0] = 0
        with self.assertRaisesRegex(ValueError, "without overlap"):
            check_split(split, 1167)

    def test_baseline_constants_come_from_train_even_under_target_shift(self):
        result = regression_baselines(np.array([1., 1., 10.]), np.array([100., 200.]))
        self.assertEqual(result["train_mean_MIC"], 4.)
        self.assertEqual(result["train_median_MIC"], 1.)
        self.assertAlmostEqual(result["mean_baseline_rmse"], np.sqrt((96**2 + 196**2) / 2))
        self.assertEqual(result["median_baseline_mae"], 149.)

    def test_regression_metrics_use_the_observed_test_variance(self):
        result = regression_metrics(np.array([1., 3.]), np.array([2., 2.]))
        self.assertEqual(result, dict(mae=1., rmse=1., r2=0.))


if __name__ == "__main__":
    unittest.main()
