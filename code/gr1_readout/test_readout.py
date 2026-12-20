"""Checks that the readout experiment keeps the native backbone exactly."""
import json
import unittest
import numpy as np
import torch
import readout_model as rm


class TestReadout(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        torch.set_num_threads(2)
        cls.data = rm.ReadoutDataset()
        cls.splits = json.loads((rm.DATA / "splits.json").read_text())
        cls.train = np.asarray(cls.splits["AMP"]["train"], dtype=int)
        cls.data.prepare(cls.train, weight_mode="bernoulli")

    def test_node_protein_alignment(self):
        index = rm.node_protein_index()
        presence = rm.presence_matrix()
        self.assertEqual(len(index), len(self.data.x))
        for i in [0, 5, 600, 1166]:
            n0, n1 = self.data.node_ptr[i:i + 2]
            np.testing.assert_array_equal(index[n0:n1], np.flatnonzero(presence[i]))

    def test_native_checkpoint_reproduces_gr1_logits(self):
        """M0 must be the native model: load the stored GR1 checkpoint into it."""
        checkpoint = torch.load(rm.ROOT / "results/gr1_gcn/models/classification_AMP_best.pt",
                                weights_only=False)
        native = rm.gr1_train.GR1GCN()
        native.load_state_dict(checkpoint["state_dict"])
        mine = rm.ReadoutGCN(moments=("mean",), normalize=False)
        mine.load_state_dict(checkpoint["state_dict"])
        native.eval(); mine.eval()
        ix = self.train[:32]
        with torch.no_grad():
            a = native(*rm.gr1_train.GraphDataset.batch(self.data, ix))
            b = mine(*self.data.batch(ix, use_edges=True))
        np.testing.assert_allclose(a.numpy(), b.numpy(), atol=1e-6)

    def test_same_seed_gives_native_initialisation(self):
        torch.manual_seed(42); native = rm.gr1_train.GR1GCN()
        torch.manual_seed(42); mine = rm.ReadoutGCN(moments=("mean",), normalize=False)
        for key, value in native.state_dict().items():
            np.testing.assert_allclose(value.numpy(), mine.state_dict()[key].numpy(), atol=0)

    def test_edge_ablation_is_identity_operator(self):
        ix = self.train[:4]
        ax, adj, sizes, _ = self.data.batch(ix, use_edges=False)
        dense = adj.to_dense()
        np.testing.assert_allclose(dense.numpy(), np.eye(len(dense)), atol=0)
        np.testing.assert_allclose((torch.sparse.mm(adj, ax)).numpy(), ax.numpy(), atol=1e-6)

    def test_weights_are_label_free_and_zero_on_train_core(self):
        presence = rm.presence_matrix()
        p = presence[self.train].mean(axis=0)
        index = rm.node_protein_index()
        expected = (p * (1 - p))[index]
        np.testing.assert_allclose(self.data.node_weight.numpy(), expected.astype(np.float32), atol=1e-7)
        self.assertGreater(int((expected == 0).sum()), 0)

    def test_moment_readout_values(self):
        h = torch.tensor([[1., 2.], [3., 6.]])
        w = torch.tensor([1., 3.])
        out = rm.moment_readout([h], [w], ("mean", "std", "max", "wmean"))
        np.testing.assert_allclose(out[:, :2].numpy(), [[2., 4.]], atol=1e-6)
        np.testing.assert_allclose(out[:, 2:4].numpy(), [[1., 2.]], atol=1e-6)
        np.testing.assert_allclose(out[:, 4:6].numpy(), [[3., 6.]], atol=1e-6)
        np.testing.assert_allclose(out[:, 6:8].numpy(), [[2.5, 5.]], atol=1e-6)

    def test_uniform_weighted_mean_equals_mean(self):
        self.data.prepare(self.train, weight_mode="uniform")
        ix = self.train[:8]
        ax, adj, sizes, w = self.data.batch(ix, use_edges=True)
        model = rm.ReadoutGCN(moments=("mean", "wmean"), normalize=False)
        with torch.no_grad():
            pooled = model.pool(ax, adj, sizes, w)
        np.testing.assert_allclose(pooled[:, :128].numpy(), pooled[:, 128:].numpy(), atol=1e-5)
        self.data.prepare(self.train, weight_mode="bernoulli")


if __name__ == "__main__":
    unittest.main(verbosity=2)
