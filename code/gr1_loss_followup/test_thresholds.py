import unittest
import numpy as np
import pandas as pd
from audit_thresholds import thresholds,score,validate_rows


class ThresholdTests(unittest.TestCase):
    def test_train_prior_is_exact_weight_equivalent_and_rejects_invalid_labels(self):
        labels=np.r_[np.ones(97),np.zeros(719)]
        self.assertAlmostEqual(thresholds(labels)['native_train_prior'],1/(1+719/97))
        for bad in [[],[0,0],[1,1],[0,2],[0,float('nan')]]:
            with self.assertRaises(ValueError): thresholds(bad)

    def test_threshold_changes_calls_but_preserves_ranking_scores(self):
        y=[0,1,0,1]; p=[.1,.2,.3,.4]
        a=score(y,p,.5); b=score(y,p,.2)
        self.assertEqual(a['tp'],0);self.assertEqual(b['tp'],2);self.assertEqual(b['fp'],1)
        for key in ['average_precision','auroc','bce_from_probabilities']:
            self.assertEqual(a[key],b[key])

    def test_validation_guard_rejects_test_prediction_before_scoring(self):
        bad=pd.DataFrame(dict(split=['test'],variant=['native_seed42'],genome_id=['g'],y=[0],probability=[.1]))
        with self.assertRaisesRegex(ValueError,'train/validation'):
            validate_rows(bad,None,None,None)


if __name__=='__main__': unittest.main()
