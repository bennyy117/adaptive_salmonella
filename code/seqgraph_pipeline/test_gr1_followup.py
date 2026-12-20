"""Checks of decision objectives and safeguards, not model-score assertions."""
import unittest
import numpy as np
import pandas as pd
from overnight_mic import ea_decision
from overnight_threshold import calibration_thresholds, strict_family_matrix
from overnight_external import parse_measurement, aggregate_ast, interval_ea
from overnight_joint import constrained_ea


class DecisionTests(unittest.TestCase):
    def test_ea_action_can_differ_from_conditional_mean(self):
        classes = np.array([0., 4., 5.])
        probabilities = np.array([[.4, .3, .3]])
        prediction = ea_decision(classes, probabilities)[0]
        self.assertEqual(prediction, 4.)
        self.assertGreater(np.sum(probabilities[0, np.abs(classes-prediction) <= 1]),
                           np.sum(probabilities[0, np.abs(classes-np.rint(probabilities @ classes)[0]) <= 1]))

    def test_single_mic_class_is_not_shifted(self):
        np.testing.assert_array_equal(ea_decision(np.array([8.]), np.ones((2, 1))), [8., 8.])

    def test_one_class_calibration_preserves_source_policy(self):
        thresholds = calibration_thresholds(np.zeros(10), np.linspace(.1, .8, 10), .4, 10)
        self.assertEqual(set(thresholds.values()), {.4})

    def test_low_resistance_support_activates_guard(self):
        y = np.array([0, 0, 0, 0, 1])
        p = np.array([.01, .02, .03, .04, .2])
        t = calibration_thresholds(y, p, .5, 5)
        self.assertEqual(t["guard_3R3S"], .5)
        self.assertLess(t["free_F1"], t["shrunk_F1"])
        self.assertLess(t["shrunk_F1"], .5)

    def test_native_folp_does_not_imply_acquired_sul(self):
        x = pd.DataFrame({"folP": [1, 0], "sul2": [0, 1]})
        out = strict_family_matrix(x)
        np.testing.assert_array_equal(out.sul.to_numpy(), [0, 1])

    def test_strict_censor_endpoint_is_not_an_exact_mic(self):
        low, high, _, _ = parse_measurement(">256")
        self.assertGreater(low, 8.)
        self.assertTrue(np.isinf(high))
        certain, possible = interval_ea([7., 8.], [low, low], [high, high])
        np.testing.assert_array_equal(certain, [False, False])
        np.testing.assert_array_equal(possible, [False, True])

    def test_conflicting_measurement_intervals_are_excluded(self):
        base = dict(genome_id="g1", antibiotic="ampicillin", measurement_unit="mg/L",
                    laboratory_typing_method="Broth dilution", resistant_phenotype="Susceptible")
        _, audit = aggregate_ast([{**base, "measurement": ">1"}, {**base, "measurement": "<=1"}])
        self.assertIn("inconsistent_measurement_intervals", audit.reason.tolist())

    def test_closed_bounds_can_identify_an_exact_point(self):
        base = dict(genome_id="g1", antibiotic="ampicillin", measurement_unit="mg/L",
                    laboratory_typing_method="Broth dilution", resistant_phenotype="Susceptible")
        mic, _ = aggregate_ast([{**base, "measurement": ">=1"}, {**base, "measurement": "<=1"}])
        self.assertTrue(mic.iloc[0].exact)
        self.assertEqual(mic.iloc[0].lower_log2, 0.)

    def test_joint_action_preserves_resistance_decision_in_ea_plateau(self):
        classes, probabilities = np.array([4., 8.]), np.array([[.2, .8]])
        unconstrained = ea_decision(classes, probabilities)[0]
        constrained, pr = constrained_ea(classes, probabilities, 8., .5)
        self.assertLess(unconstrained, 8.)
        self.assertGreaterEqual(constrained[0], 8.)
        self.assertEqual(pr[0], .8)


if __name__ == "__main__":
    unittest.main()
