"""Readout-operator experiment on the frozen GR1 Salmonella protein graphs.

Backbone (GCN 3->128 -> ReLU -> GCN 128->128 -> ReLU), split, Adam lr=1e-3,
batch 32, 200 epochs, seed 42 and checkpoint selection by unweighted validation
BCE are all kept exactly as in code/gr1_gcn/train.py. The only things that change
are the graph readout operator and, for reporting only, the decision threshold.

Motivation is measured, not assumed: see measure_collapse.py. Two genomes in this
cohort differ in ~28 of ~744 present proteins, so uniform mean pooling contracts
the discriminative component by rho = E|V_G delta V_G'| / E n_G = 0.0376, and the
trained native readout shows mean ||eps_G|| / ||mu|| = 0.027 with 41 of 64 head
units dead for all 1167 graphs.
"""
from pathlib import Path
import importlib.util
import numpy as np
import pandas as pd
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
EXP = DATA / "readout_20261114"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]

_spec = importlib.util.spec_from_file_location("gr1_train", ROOT / "code/gr1_gcn/train.py")
gr1_train = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gr1_train)


def node_protein_index():
    """Protein column index of every node, in the same order prepare_graphs.py emits.

    prepare_graphs.py selects nodes with np.flatnonzero(present), so node order
    inside a graph is the sorted protein index. Recomputed from the same frozen
    accessory matrix and the same accepted mapping rows; cached on disk.
    """
    EXP.mkdir(parents=True, exist_ok=True)
    cache = EXP / "node_protein.npy"
    if cache.exists():
        return np.load(cache)
    z = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    a = pd.DataFrame(z["X"], index=z["genomes"], columns=z["genes"])
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    presence = np.column_stack([a[mapping.loc[mapping.string_id == n, "feature"]].max(axis=1)
                                for n in nodes]).astype(bool)
    np.save(EXP / "presence.npy", presence)
    index = np.concatenate([np.flatnonzero(row) for row in presence]).astype(np.int32)
    np.save(cache, index)
    return index


def presence_matrix():
    node_protein_index()
    return np.load(EXP / "presence.npy")


class ReadoutDataset(gr1_train.GraphDataset):
    """Adds the raw (edge-free) feature view and per-node informativeness weights."""

    def prepare(self, train, weight_mode="uniform"):
        super().prepare(train)
        mean = np.asarray(self.scaler["mean"])
        scale = np.asarray(self.scaler["scale"])
        self.scaled_x = torch.from_numpy(((self.x - mean) / scale).astype(np.float32))
        protein = node_protein_index()
        if len(protein) != len(self.x):
            raise ValueError("node_protein cache does not match graphs.npz node count")
        if weight_mode == "uniform":
            w = np.ones(len(self.x), dtype=np.float32)
        elif weight_mode == "bernoulli":
            # Label-free informativeness: Var[1{protein present}] on TRAIN genomes only.
            # A protein present in every train genome carries no discriminative signal
            # and gets weight 0; a protein present in half of them gets the maximum.
            presence = presence_matrix()
            p = presence[train].mean(axis=0)
            w = (p * (1 - p)).astype(np.float32)[protein]
        else:
            raise ValueError(weight_mode)
        self.node_weight = torch.from_numpy(w)
        self.weight_mode = weight_mode

    def batch(self, indices, use_edges=True):
        features, csr, col, value, sizes, weights = [], [], [], [], [], []
        node_offset, edge_offset = 0, 0
        source = self.scaled_ax if use_edges else self.scaled_x
        for i in indices:
            n0, n1 = self.node_ptr[i:i + 2]
            e0, e1 = self.edge_ptr[i:i + 2]
            sizes.append(int(n1 - n0))
            features.append(source[n0:n1])
            weights.append(self.node_weight[n0:n1])
            if use_edges:
                csr.append(self.t_crow[n0 + i:n1 + i] + edge_offset)
                col.append(self.t_columns[e0:e1] + node_offset)
                value.append(self.t_values[e0:e1])
                edge_offset += e1 - e0
            node_offset += n1 - n0
        if use_edges:
            csr.append(torch.tensor([edge_offset], dtype=torch.int64))
            adjacency = torch.sparse_csr_tensor(torch.cat(csr), torch.cat(col), torch.cat(value),
                                                size=(node_offset, node_offset))
        else:
            # Edge ablation: A = I, which is what the GCN operator reduces to when a
            # node has no incident edge, so the backbone degenerates to a node-wise MLP.
            ar = torch.arange(node_offset + 1, dtype=torch.int64)
            adjacency = torch.sparse_csr_tensor(ar, ar[:-1], torch.ones(node_offset),
                                                size=(node_offset, node_offset))
        return torch.cat(features), adjacency, sizes, torch.cat(weights)


def moment_readout(parts, weights, moments, eps=1e-6):
    out = []
    for h, w in zip(parts, weights):
        pieces = []
        for name in moments:
            if name == "mean":
                pieces.append(h.mean(dim=0))
            elif name == "std":
                pieces.append(h.std(dim=0, unbiased=False))
            elif name == "max":
                pieces.append(h.max(dim=0).values)
            elif name in ("wmean", "wstd"):
                total = w.sum()
                if float(total) <= eps:
                    centre = h.mean(dim=0)
                    pieces.append(centre if name == "wmean" else h.std(dim=0, unbiased=False))
                    continue
                wn = (w / total).unsqueeze(-1)
                centre = (wn * h).sum(dim=0)
                if name == "wmean":
                    pieces.append(centre)
                else:
                    pieces.append(torch.sqrt((wn * (h - centre) ** 2).sum(dim=0) + eps))
            else:
                raise ValueError(name)
        out.append(torch.cat(pieces))
    return torch.stack(out)


class ReadoutGCN(nn.Module):
    """GR1 backbone, configurable readout. Parameters are created in the same order
    as GR1GCN so that an identical seed reproduces the native initialisation."""

    def __init__(self, moments=("mean",), normalize=False, hidden=128):
        super().__init__()
        self.moments = tuple(moments)
        self.w1 = nn.Parameter(torch.empty(3, hidden))
        self.b1 = nn.Parameter(torch.zeros(hidden))
        self.w2 = nn.Parameter(torch.empty(hidden, hidden))
        self.b2 = nn.Parameter(torch.zeros(hidden))
        nn.init.xavier_uniform_(self.w1)
        nn.init.xavier_uniform_(self.w2)
        dim = hidden * len(self.moments)
        # BatchNorm here IS the affine standardisation of the readout by training
        # statistics: it subtracts the common mean mu that pins every head ReLU into
        # one fixed sign pattern, and rescales the between-graph deviation to unit
        # variance. It adds no information (invertible affine map) and at eval time
        # uses running statistics accumulated from training batches only.
        self.norm = nn.BatchNorm1d(dim) if normalize else nn.Identity()
        self.head = nn.Sequential(nn.Linear(dim, 64), nn.ReLU(), nn.Dropout(.3), nn.Linear(64, 1))

    def embed(self, normalized_ax, adjacency):
        h = torch.relu(normalized_ax @ self.w1 + self.b1)
        return torch.relu(torch.sparse.mm(adjacency, h) @ self.w2 + self.b2)

    def pool(self, normalized_ax, adjacency, sizes, weights):
        h = self.embed(normalized_ax, adjacency)
        return moment_readout(torch.split(h, sizes), torch.split(weights, sizes), self.moments)

    def forward(self, normalized_ax, adjacency, sizes, weights):
        return self.head(self.norm(self.pool(normalized_ax, adjacency, sizes, weights))).squeeze(-1)


LADDER = {
    # name: (moments, normalize, weight_mode, use_edges)
    "M0_native":     (("mean",), False, "uniform", True),
    "M1_norm":       (("mean",), True, "uniform", True),
    "M2_moments":    (("mean", "std", "max"), True, "uniform", True),
    "M3_weighted":   (("wmean", "wstd", "max"), True, "bernoulli", True),
    "A1_M2_noedge":  (("mean", "std", "max"), True, "uniform", False),
    "A2_M3_noedge":  (("wmean", "wstd", "max"), True, "bernoulli", False),
}
