"""Prevent holdout evaluation and accidental RNG changes from diagnostic probes."""
import io
import unittest

import numpy as np
import torch

from seed_pilot import evaluate
from train import GR1GCN


class TinyGraphs:
    ids = np.array(["sample0", "sample1"])

    def batch(self, indices):
        return (torch.ones(len(indices), 3) * .2,
                torch.eye(len(indices)).to_sparse_csr(), [1] * len(indices))


class SeedPilotTests(unittest.TestCase):
    def test_evaluation_refuses_test_split_before_reading_data(self):
        with self.assertRaisesRegex(ValueError, "train/validation"):
            evaluate(None, None, None, None, "test")

    def test_activation_probe_preserves_rng_and_model_training_mode(self):
        torch.manual_seed(5)
        model = GR1GCN().train()
        before = torch.get_rng_state().clone()
        metrics, predictions = evaluate(model, TinyGraphs(), np.array([0, 1]), np.array([0., 1.]), "train")
        self.assertTrue(model.training)
        torch.testing.assert_close(torch.get_rng_state(), before, rtol=0, atol=0)
        self.assertEqual(metrics["n"], 2)
        self.assertEqual(set(predictions.split), {"train"})
        # Resume uses weights_only=True: no NumPy scalar objects may enter the checkpoint.
        buffer = io.BytesIO()
        torch.save(dict(trace=[metrics], order_rng=np.random.default_rng(42).bit_generator.state), buffer)
        buffer.seek(0)
        restored = torch.load(buffer, weights_only=True)
        self.assertEqual(restored["trace"], [metrics])

    def test_resume_rng_restores_next_dropout_mask_and_minibatch_order(self):
        torch.manual_seed(7)
        dropout = torch.nn.Dropout(.3).train()
        generator = np.random.default_rng(42)
        generator.permutation(8)
        torch_rng = torch.get_rng_state().clone()
        order_rng = generator.bit_generator.state
        expected_mask = dropout(torch.ones(32))
        expected_order = generator.permutation(8)
        torch.set_rng_state(torch_rng)
        generator.bit_generator.state = order_rng
        torch.testing.assert_close(dropout(torch.ones(32)), expected_mask, rtol=0, atol=0)
        np.testing.assert_array_equal(generator.permutation(8), expected_order)


if __name__ == "__main__":
    unittest.main()
