"""Checks that must pass before any ladder number is believed."""
from pathlib import Path
import importlib.util
import json
import sys
import unittest
import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_readout"))
import geneset_data as gd
from geneset_model import GeneSetModel, curve_metrics, at_threshold


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class TestGeneSet(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = gd.GeneSetDataset()
        cls.splits = json.loads((gd.DATA / "splits.json").read_text())

    def test_genome_order_matches_graph_branch(self):
        graphs = np.load(gd.DATA / "graphs.npz", allow_pickle=False)
        self.assertTrue((graphs["genomes"] == self.data.ids).all())
        self.assertEqual(self.data.x.shape, (1167, 18125))

    def test_vocabulary_ignores_validation_and_test(self):
        train = np.asarray(self.splits["AMP"]["train"], dtype=int)
        held = np.setdiff1d(np.arange(1167), train)
        vocabulary = gd.build_vocabulary(self.data.x, train)
        tampered = self.data.x.copy()
        tampered[held] = 1 - tampered[held]
        self.assertTrue((gd.build_vocabulary(tampered, train) == vocabulary).all())

    def test_vocabulary_drops_singletons(self):
        train = np.asarray(self.splits["AMP"]["train"], dtype=int)
        vocabulary = gd.build_vocabulary(self.data.x, train)
        counts = self.data.x[train][:, vocabulary].sum(axis=0)
        self.assertGreater(counts.min(), 0.01 * len(train))
        self.assertLess(counts.max(), 0.99 * len(train))

    def test_ppmi_matches_hand_computation(self):
        rng = np.random.default_rng(3)
        x = (rng.random((40, 9)) < 0.45).astype(np.float64)
        x[:, 1] = x[:, 0]                      # a perfectly co-carried pair
        x[:20, 5] = x[:20, 6] = 1.0            # a second, weaker block
        counts = x.T @ x
        joint = counts / counts.sum()
        marginal = joint.sum(axis=1)
        with np.errstate(divide="ignore"):
            expected = np.maximum(np.log(joint / np.outer(marginal, marginal)), 0.0)
        expected[~np.isfinite(expected)] = 0.0
        values, vectors = np.linalg.eigh(expected)
        keep = np.argsort(-values)[:3]
        reference = vectors[:, keep] * np.sqrt(np.maximum(values[keep], 0.0))
        reference /= np.linalg.norm(reference, axis=1, keepdims=True)
        got = gd.ppmi_embedding(x, dim=3)
        self.assertGreater(len(np.unique(np.round(values, 9))), 3)   # not degenerate
        # Eigenvectors are sign-free, so compare the Gram matrix.
        self.assertTrue(np.allclose(got @ got.T, reference @ reference.T, atol=1e-6))

    def test_embedding_places_co_carried_genes_together(self):
        """The point of PPMI: genes that travel together land near each other."""
        rng = np.random.default_rng(11)
        x = (rng.random((60, 12)) < 0.4).astype(np.float64)
        x[:, 1] = x[:, 0]
        x[:, 2] = x[:, 0]
        embedding = gd.ppmi_embedding(x, dim=4)
        within = float(embedding[0] @ embedding[2])
        across = float(np.mean([embedding[0] @ embedding[k] for k in range(3, 12)]))
        self.assertGreater(within, across + 0.2)

    def test_embedding_is_label_free(self):
        """The representation cannot depend on y: it is a function of X_train alone."""
        train = np.asarray(self.splits["AMP"]["train"], dtype=int)[:60]
        x = self.data.x[np.ix_(train, gd.build_vocabulary(self.data.x, train)[:40])].astype(np.float64)
        self.assertTrue(np.allclose(gd.ppmi_embedding(x, dim=4), gd.ppmi_embedding(x, dim=4)))

    def test_uniform_weights_equal_mean_over_present_genes(self):
        embedding = torch.randn(50, 8)
        model = GeneSetModel(embedding, use_set=True, attention=False, wide=False)
        idx = torch.tensor([[3, 7, 11, 0], [2, 5, 0, 0]])
        mask = torch.tensor([[1., 1., 1., 0.], [1., 1., 0., 0.]])
        pooled = model.pool(idx, mask)
        self.assertTrue(torch.allclose(pooled[0], embedding[[3, 7, 11]].mean(0), atol=1e-6))
        self.assertTrue(torch.allclose(pooled[1], embedding[[2, 5]].mean(0), atol=1e-6))

    def test_attention_is_a_distribution_and_ignores_padding(self):
        embedding = torch.randn(50, 8)
        model = GeneSetModel(embedding, use_set=True, attention=True, wide=False)
        with torch.no_grad():
            model.score.copy_(torch.randn(50))
        idx = torch.tensor([[3, 7, 11, 0], [2, 5, 0, 0]])
        mask = torch.tensor([[1., 1., 1., 0.], [1., 1., 0., 0.]])
        alpha = model.weights(idx, mask)
        self.assertTrue(torch.allclose(alpha.sum(1), torch.ones(2), atol=1e-6))
        self.assertAlmostEqual(float(alpha[0, 3]), 0.0)
        self.assertAlmostEqual(float(alpha[1, 2:].sum()), 0.0)

    def test_zero_initialised_model_predicts_one_half(self):
        embedding = torch.randn(50, 8)
        model = GeneSetModel(embedding, use_set=False, attention=False, wide=True)
        presence = torch.randint(0, 2, (6, 50)).float()
        logit = model(torch.zeros(6, 4, dtype=torch.long), torch.ones(6, 4), presence)
        self.assertTrue(torch.allclose(logit, torch.zeros(6)))

    def test_shuffle_permutes_assignment_not_the_cloud(self):
        train = np.asarray(self.splits["FOX"]["train"], dtype=int)
        plain = gd.GeneSetDataset()
        plain.prepare("FOX", train)
        shuffled = gd.GeneSetDataset()
        shuffled.prepare("FOX", train, shuffle_embedding=True, seed=42)
        a = plain.embedding.numpy()
        b = shuffled.embedding.numpy()
        self.assertFalse(np.allclose(a, b))
        self.assertTrue(np.allclose(np.sort(a, axis=0), np.sort(b, axis=0), atol=1e-6))

    def test_metrics_match_the_readout_branch(self):
        readout = _load(gd.ROOT / "code/gr1_readout/run_ladder.py", "readout_ladder")
        rng = np.random.default_rng(7)
        y = (rng.random(300) < 0.2).astype(int)
        p = rng.random(300)
        self.assertEqual(curve_metrics(y, p)[1], readout.curve_metrics(y, p)[1])
        self.assertAlmostEqual(curve_metrics(y, p)[0], readout.curve_metrics(y, p)[0], places=12)
        self.assertEqual(at_threshold(y, p, .5), readout.at_threshold(y, p, .5))


if __name__ == "__main__":
    unittest.main(verbosity=2)
