"""Numerical graph/batch checks for the GR1 GCN implementation."""
import unittest
import numpy as np
import torch
from train import GR1GCN, GraphDataset


class GCNTests(unittest.TestCase):
    def setUp(self):
        torch.manual_seed(7)
        self.model = GR1GCN().eval()
        self.a = torch.tensor([[.5, .5, 0.], [.5, .5, 0.], [0., 0., 1.]])
        self.x = torch.tensor([[1., .9, 250.], [1., .9, 300.], [0., 0., 200.]]) / 100

    def test_node_permutation_does_not_change_graph_prediction(self):
        p = torch.tensor([2, 0, 1])
        a2, x2 = self.a[p][:, p], self.x[p]
        with torch.no_grad():
            first = self.model(self.a @ self.x, self.a.to_sparse_csr(), [3])
            second = self.model(a2 @ x2, a2.to_sparse_csr(), [3])
        torch.testing.assert_close(first, second, atol=1e-6, rtol=1e-6)

    def test_block_batch_matches_individual_graphs_and_keeps_gradients_separate(self):
        b = torch.eye(2)
        x2 = torch.tensor([[.2, .3, .4], [.4, .2, .1]])
        a = self.a.to_sparse_csr()
        b = b.to_sparse_csr()
        dataset = object.__new__(GraphDataset)
        dataset.node_ptr = np.array([0, 3, 5])
        dataset.edge_ptr = np.array([0, a._nnz(), a._nnz()+b._nnz()])
        dataset.t_crow = torch.cat([a.crow_indices(), b.crow_indices()])
        dataset.t_columns = torch.cat([a.col_indices(), b.col_indices()])
        dataset.t_values = torch.cat([a.values(), b.values()])
        dataset.scaled_ax = torch.cat([self.a @ self.x, x2])
        features, adjacency, sizes = dataset.batch([0, 1])
        torch.testing.assert_close(adjacency.to_dense(), torch.block_diag(self.a, torch.eye(2)))
        features = features.clone().requires_grad_(True)
        batch = self.model(features, adjacency, sizes)
        singles = torch.cat([self.model(self.a @ self.x, a, [3]), self.model(x2, b, [2])])
        torch.testing.assert_close(batch, singles, atol=1e-6, rtol=1e-6)
        batch[0].backward()
        torch.testing.assert_close(features.grad[3:], torch.zeros_like(features.grad[3:]))


if __name__ == "__main__":
    unittest.main()
