"""The five pre-declared rungs of the gene-set ladder (PLAN.md section 3)."""
import numpy as np
import torch
from torch import nn

LADDER = {
    "G0_mean":      dict(use_set=True,  attention=False, wide=False, shuffle=False),
    "G1_attn":      dict(use_set=True,  attention=True,  wide=False, shuffle=False),
    "G2_wide":      dict(use_set=False, attention=False, wide=True,  shuffle=False),
    "G3_wide_attn": dict(use_set=True,  attention=True,  wide=True,  shuffle=False),
    "A1_shuffle":   dict(use_set=True,  attention=True,  wide=True,  shuffle=True),
}
SELECTABLE = ["G0_mean", "G1_attn", "G2_wide", "G3_wide_attn"]


class GeneSetModel(nn.Module):
    def __init__(self, embedding, use_set, attention, wide, hidden=32, dropout=0.3):
        super().__init__()
        self.use_set, self.attention, self.use_wide = use_set, attention, wide
        self.register_buffer("embedding", embedding)          # frozen, label-free
        vocabulary, dim = embedding.shape
        if use_set:
            self.score = nn.Parameter(torch.zeros(vocabulary)) if attention else None
            self.norm = nn.BatchNorm1d(dim)
            self.head = nn.Sequential(nn.Linear(dim, hidden), nn.ReLU(),
                                      nn.Dropout(dropout), nn.Linear(hidden, 1))
        if wide:
            self.wide = nn.Parameter(torch.zeros(vocabulary))
        self.bias = nn.Parameter(torch.zeros(1))

    def weights(self, idx, mask):
        if self.attention:
            score = self.score[idx].masked_fill(mask == 0, float("-inf"))
            return torch.softmax(score, dim=1)
        return mask / mask.sum(dim=1, keepdim=True)

    def pool(self, idx, mask):
        alpha = self.weights(idx, mask)
        return torch.einsum("bl,bld->bd", alpha, self.embedding[idx])

    def forward(self, idx, mask, presence):
        logit = self.bias.expand(idx.shape[0]).clone()
        if self.use_wide:
            logit = logit + presence @ self.wide
        if self.use_set:
            logit = logit + self.head(self.norm(self.pool(idx, mask))).squeeze(-1)
        return logit

    def parameter_groups(self, weight_decay):
        """Only the wide path is penalised; the declared value is not tuned."""
        wide = [self.wide] if self.use_wide else []
        other = [p for n, p in self.named_parameters() if n != "wide"]
        groups = [dict(params=other, weight_decay=0.0)]
        if wide:
            groups.append(dict(params=wide, weight_decay=weight_decay))
        return groups


def curve_metrics(y, p):
    order = np.argsort(-p)
    ys = y[order]
    pos, neg = int((y == 1).sum()), int((y == 0).sum())
    ranks = _average_rank(p)
    auc = (ranks[y == 1].sum() - pos * (pos + 1) / 2) / (pos * neg) if pos and neg else None
    tp = np.cumsum(ys == 1)
    precision = tp / np.arange(1, len(ys) + 1)
    ap = float((precision * (ys == 1)).sum() / pos) if pos else None
    return auc, ap


def _average_rank(p):
    order = np.argsort(p, kind="mergesort")
    ranks = np.empty(len(p), dtype=np.float64)
    sorted_p, i = p[order], 0
    while i < len(p):
        j = i
        while j + 1 < len(p) and sorted_p[j + 1] == sorted_p[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def at_threshold(y, p, tau):
    pred = p >= tau
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred & r).sum()), int((pred & s).sum()), int((~pred & r).sum()), int((~pred & s).sum())
    return dict(threshold=float(tau), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fp + fn, 1),
                accuracy=(tp + tn) / len(y),
                vme=fn / max(tp + fn, 1), me=fp / max(fp + tn, 1))
