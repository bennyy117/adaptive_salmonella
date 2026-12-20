import unittest
import numpy as np
import torch
from loss_pilot import average_precision, evaluate
from train import GR1GCN
from test_seed_pilot import TinyGraphs


class WeightedPilotTests(unittest.TestCase):
    def test_ap_handles_ties_and_ranking(self):
        self.assertAlmostEqual(average_precision([0,1,1,0],[.5]*4),.5)
        self.assertAlmostEqual(average_precision([1,0,1],[.8,.8,.1]),(1/2+2/3)/2)
        self.assertAlmostEqual(average_precision([1,1,0],[.8,.6,.1]),1.)

    def test_test_split_refused_and_evaluation_does_not_change_rng(self):
        with self.assertRaisesRegex(ValueError,'train/validation'):
            evaluate(None,None,None,None,'test')
        model = GR1GCN().train()
        before = torch.get_rng_state().clone()
        score,_ = evaluate(model,TinyGraphs(),np.array([0,1]),np.array([0.,1.]),'val')
        torch.testing.assert_close(torch.get_rng_state(),before,rtol=0,atol=0)
        self.assertTrue(model.training)
        self.assertTrue(0 <= score['average_precision'] <= 1)

    def test_weight_only_changes_positive_term(self):
        logits = torch.zeros(2)
        y = torch.tensor([0.,1.])
        a = torch.nn.BCEWithLogitsLoss(reduction='none')(logits,y)
        b = torch.nn.BCEWithLogitsLoss(pos_weight=torch.tensor(677/139),reduction='none')(logits,y)
        torch.testing.assert_close(a[0],b[0])
        torch.testing.assert_close(a[1]*(677/139),b[1])


if __name__ == '__main__':
    unittest.main()
