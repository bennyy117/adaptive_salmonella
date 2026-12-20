"""Metric functions for stage 2, copied verbatim from the stage 1 modules.

`curve_metrics` and `at_threshold` are character-for-character the versions in
`code/gr1_geneset/geneset_model.py`, and the paired statistics are the versions
in `code/gr1_geneset/compare_to_bar.py`, with one defect fixed, see MCNEMAR
below. They are duplicated rather than imported because those modules import
torch, and the summary runs under .venv-string, which has no torch.

`test_lineage.py` asserts the duplication is exact by importing both under
.venv-gr1 and comparing outputs on random inputs.

MCNEMAR: stage 1 recorded the two discordant counts under swapped names, so
`comparison_*.csv` of 15/11/2026 labels the model's wins as the bar's and the
other way round. The p value is unaffected because the test is symmetric. Here
the counts are returned explicitly named.
"""
from math import comb
import numpy as np

BOOTSTRAP, BOOTSTRAP_SEED = 2000, 12345      # stage 1 convention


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


def at_threshold(y, p, tau):
    pred = p >= tau
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred & r).sum()), int((pred & s).sum()), int((~pred & r).sum()), int((~pred & s).sum())
    return dict(threshold=float(tau), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fp + fn, 1),
                accuracy=(tp + tn) / len(y),
                vme=fn / max(tp + fn, 1), me=fp / max(fp + tn, 1))


def average_precision(y, p):
    pos = int((y == 1).sum())
    if pos == 0:
        return np.nan
    ys = y[np.argsort(-p, kind="mergesort")]
    tp = np.cumsum(ys == 1)
    precision = tp / np.arange(1, len(ys) + 1)
    return float((precision * (ys == 1)).sum() / pos)


def average_precision_tie_aware(y, p):
    """Average precision that does not depend on how tied scores are ordered.

    NOT a copy of anything in stage 1, and NOT a replacement for the two
    functions above. New on 17/11/2026 for audit A13, which found that both
    `curve_metrics` and `average_precision` order tied scores arbitrarily, so
    their output moves with the order of the input rows whenever a model emits
    the same probability twice. See AUDIT_AP_20261117.md.

    This is the step function over DISTINCT thresholds, summing
    (recall_k - recall_{k-1}) * precision_k, which is what scikit-learn's
    `average_precision_score` computes. Published numbers are deliberately left
    as they are; this function exists for the sensitivity tables and for new work.
    """
    y = np.asarray(y).astype(int)
    p = np.asarray(p, dtype=float)
    pos = int((y == 1).sum())
    if pos == 0:
        return np.nan
    order = np.argsort(-p, kind="mergesort")
    ys, ps = y[order], p[order]
    tp = np.cumsum(ys == 1)
    fp = np.cumsum(ys == 0)
    # keep only the last index of each run of equal scores, so a tie contributes
    # one point on the curve instead of several arbitrary ones
    last = np.r_[np.flatnonzero(np.diff(ps) != 0), len(ps) - 1]
    recall = tp[last] / pos
    precision = tp[last] / (tp[last] + fp[last])
    return float(np.sum(np.diff(np.r_[0.0, recall]) * precision))


def f1_at(y, p, tau=.5):
    pred = p >= tau
    tp = int((pred & (y == 1)).sum())
    fp = int((pred & (y == 0)).sum())
    fn = int((~pred & (y == 1)).sum())
    return 2 * tp / max(2 * tp + fp + fn, 1)


def mcnemar_exact(y, p_model, p_bar, tau=.5):
    """Exact two-sided McNemar on the decisions. Counts are named, not positional."""
    model_ok = (p_model >= tau) == (y == 1)
    bar_ok = (p_bar >= tau) == (y == 1)
    model_only = int((model_ok & ~bar_ok).sum())
    bar_only = int((bar_ok & ~model_ok).sum())
    n = model_only + bar_only
    if n == 0:
        return dict(model_only_correct=0, bar_only_correct=0, p=1.0)
    k = min(model_only, bar_only)
    tail = sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return dict(model_only_correct=model_only, bar_only_correct=bar_only,
                p=float(min(1.0, 2 * tail)))


def paired_bootstrap(y, p_model, p_bar, n=BOOTSTRAP, seed=BOOTSTRAP_SEED):
    """Percentile interval of the paired difference in AP and in F1."""
    rng = np.random.default_rng(seed)
    d_ap, d_f1 = [], []
    for _ in range(n):
        ix = rng.integers(0, len(y), len(y))
        if len(np.unique(y[ix])) < 2:
            continue
        d_ap.append(average_precision(y[ix], p_model[ix]) - average_precision(y[ix], p_bar[ix]))
        d_f1.append(f1_at(y[ix], p_model[ix]) - f1_at(y[ix], p_bar[ix]))
    if not d_ap:
        return dict(delta_ap_lo=np.nan, delta_ap_hi=np.nan,
                    delta_f1_lo=np.nan, delta_f1_hi=np.nan, n_resamples=0)
    return dict(delta_ap_lo=float(np.percentile(d_ap, 2.5)),
                delta_ap_hi=float(np.percentile(d_ap, 97.5)),
                delta_f1_lo=float(np.percentile(d_f1, 2.5)),
                delta_f1_hi=float(np.percentile(d_f1, 97.5)),
                n_resamples=len(d_ap))


def benjamini_hochberg(pvalues):
    """Benjamini Hochberg adjusted q values, returned in the input order.

    NOT a copy of anything in stage 1. New in stage 2 for amendment A10, which
    screens thousands of columns at once and needs false discovery rate control
    rather than the family wise control `holm` below gives.
    """
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return np.empty(0)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    return q


def holm(pvalues):
    """Holm step-down adjusted p values, returned in the input order."""
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    m = len(p)
    adjusted = np.empty(m, dtype=float)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * p[i])
        adjusted[i] = min(1.0, running)
    return adjusted
