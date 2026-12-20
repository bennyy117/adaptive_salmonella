"""Gene-set view of a genome for the GR1 pipeline.

A genome is a SET of present accessory genes over a frequency-filtered
vocabulary, not a 18125-vector and not a protein graph.  Vocabulary and gene
embeddings are built from the TRAINING genomes of one drug only, and never use
labels, so neither validation nor test influences the representation.

Embedding: PPMI of the gene-by-gene co-occurrence matrix, truncated by
eigendecomposition (PPMI is symmetric), rows normalised to unit norm.
"""
from pathlib import Path
import hashlib
import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/geneset_20261115"

LOW, HIGH = 0.01, 0.99          # frozen in PLAN.md section 2.1
EMBED_DIM = 64                  # frozen in PLAN.md section 2.2


def build_vocabulary(x, train):
    """Columns whose frequency among the training genomes lies in (LOW, HIGH)."""
    frequency = x[train].mean(axis=0)
    return np.flatnonzero((frequency > LOW) & (frequency < HIGH)).astype(np.int64)


def ppmi_embedding(x_train, dim=EMBED_DIM):
    """Label-free gene embedding from co-occurrence across training genomes."""
    counts = (x_train.T @ x_train).astype(np.float64)
    total = counts.sum()
    if total <= 0:
        raise FloatingPointError("empty co-occurrence matrix")
    joint = counts / total
    marginal = joint.sum(axis=1)
    outer = np.outer(marginal, marginal)
    with np.errstate(divide="ignore", invalid="ignore"):
        pmi = np.log(np.where(joint > 0, joint, 1.0) / np.where(outer > 0, outer, 1.0))
    ppmi = np.where((joint > 0) & (outer > 0), np.maximum(pmi, 0.0), 0.0)
    values, vectors = np.linalg.eigh(ppmi)           # ascending
    keep = np.argsort(-values)[:dim]
    embedding = vectors[:, keep] * np.sqrt(np.maximum(values[keep], 0.0))
    norm = np.linalg.norm(embedding, axis=1, keepdims=True)
    embedding = embedding / np.where(norm > 1e-12, norm, 1.0)
    if not np.isfinite(embedding).all():
        raise FloatingPointError("non-finite embedding")
    return embedding.astype(np.float32)


class GeneSetDataset:
    """Accessory presence matrix, prepared per drug against that drug's train split."""

    def __init__(self):
        archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
        self.x = archive["X"].astype(np.uint8)
        self.ids = archive["genomes"]
        self.genes = archive["genes"]
        graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
        if not (graphs["genomes"] == self.ids).all():
            raise ValueError("accessory and graph genome order differ")
        self.drugs = list(graphs["drugs"])
        self.y = graphs["y"]
        self.sha = hashlib.sha256((DATA / "accessory_original.npz").read_bytes()).hexdigest()

    def prepare(self, drug, train, shuffle_embedding=False, seed=42):
        cache = OUT / "cache" / f"vocab_{drug}.npz"
        cache.parent.mkdir(parents=True, exist_ok=True)
        if cache.exists():
            stored = np.load(cache)
            if stored["train_hash"] != _hash_indices(train):
                raise ValueError(f"cached vocabulary for {drug} was built on a different train split")
            self.vocab, embedding = stored["vocab"], stored["embedding"]
        else:
            self.vocab = build_vocabulary(self.x, train)
            embedding = ppmi_embedding(self.x[np.ix_(train, self.vocab)].astype(np.float64))
            np.savez_compressed(cache, vocab=self.vocab, embedding=embedding,
                                train_hash=_hash_indices(train))
        self.presence = self.x[:, self.vocab].astype(np.float32)
        if shuffle_embedding:
            # Ablation: keep the embedding cloud, destroy which gene owns which vector.
            order = np.random.default_rng(seed).permutation(len(self.vocab))
            embedding = embedding[order]
        self.embedding = torch.from_numpy(np.ascontiguousarray(embedding))
        self.members = [np.flatnonzero(row).astype(np.int64) for row in self.presence]
        self.t_presence = torch.from_numpy(self.presence)
        return dict(n_vocabulary=int(len(self.vocab)), embedding_dim=int(embedding.shape[1]),
                    set_size_median=float(np.median([len(m) for m in self.members])),
                    set_size_max=int(max(len(m) for m in self.members)),
                    accessory_sha256=self.sha)

    def batch(self, indices):
        """Padded gene indices, a float mask, and the wide presence rows."""
        sets = [self.members[i] for i in indices]
        width = max(len(s) for s in sets)
        idx = np.zeros((len(sets), width), dtype=np.int64)
        mask = np.zeros((len(sets), width), dtype=np.float32)
        for row, member in enumerate(sets):
            idx[row, :len(member)] = member
            mask[row, :len(member)] = 1.0
        return (torch.from_numpy(idx), torch.from_numpy(mask),
                self.t_presence[torch.from_numpy(np.asarray(indices, dtype=np.int64))])


def _hash_indices(indices):
    return hashlib.sha256(np.asarray(indices, dtype=np.int64).tobytes()).hexdigest()
