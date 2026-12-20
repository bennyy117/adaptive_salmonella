"""Paired comparison of the gene-set model against the 18125-column LR bar.

Same convention as results/STATISTICAL_VALIDATION_C4.md: paired bootstrap with
2000 resamples, seed 12345, percentile interval, plus an exact McNemar test on
the decisions at threshold 0.5.

Runs under .venv-string: it reads prediction CSV files, not checkpoints.
"""
from pathlib import Path
from math import comb
import argparse
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[2] / "results/gr1_gcn/geneset_20261115"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
BOOTSTRAP, SEED = 2000, 12345


def average_precision(y, p):
    pos = int((y == 1).sum())
    if pos == 0:
        return np.nan
    ys = y[np.argsort(-p, kind="mergesort")]
    tp = np.cumsum(ys == 1)
    precision = tp / np.arange(1, len(ys) + 1)
    return float((precision * (ys == 1)).sum() / pos)


def f1(y, p, tau=.5):
    pred = p >= tau
    tp = int((pred & (y == 1)).sum())
    fp = int((pred & (y == 0)).sum())
    fn = int((~pred & (y == 1)).sum())
    return 2 * tp / max(2 * tp + fp + fn, 1)


def mcnemar_exact(y, pa, pb, tau=.5):
    a, b = (pa >= tau) == (y == 1), (pb >= tau) == (y == 1)
    only_a, only_b = int((a & ~b).sum()), int((b & ~a).sum())
    n = only_a + only_b
    if n == 0:
        return only_a, only_b, 1.0
    k = min(only_a, only_b)
    tail = sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return only_a, only_b, float(min(1.0, 2 * tail))


def main(rung, split):
    rows = []
    for drug in DRUGS:
        model = pd.read_csv(OUT / f"{'test_predictions_' + rung + '_' + drug if split == 'test' else rung + '_' + split + '_' + drug}.csv")
        bar = pd.read_csv(OUT / f"lr18125_{split}_{drug}.csv")
        if not (model.genome_id.to_numpy() == bar.genome_id.to_numpy()).all():
            raise ValueError("genome order differs between the two prediction files")
        y = model.y.to_numpy().astype(int)
        pa, pb = model.probability.to_numpy(), bar.probability.to_numpy()
        rng = np.random.default_rng(SEED)
        deltas_ap, deltas_f1 = [], []
        for _ in range(BOOTSTRAP):
            ix = rng.integers(0, len(y), len(y))
            if len(np.unique(y[ix])) < 2:
                continue
            deltas_ap.append(average_precision(y[ix], pa[ix]) - average_precision(y[ix], pb[ix]))
            deltas_f1.append(f1(y[ix], pa[ix]) - f1(y[ix], pb[ix]))
        only_a, only_b, p = mcnemar_exact(y, pa, pb)
        rows.append(dict(drug=drug, split=split, rung=rung, n=len(y), n_pos=int((y == 1).sum()),
                         model_ap=average_precision(y, pa), bar_ap=average_precision(y, pb),
                         model_f1=f1(y, pa), bar_f1=f1(y, pb),
                         delta_ap=average_precision(y, pa) - average_precision(y, pb),
                         delta_ap_lo=float(np.percentile(deltas_ap, 2.5)),
                         delta_ap_hi=float(np.percentile(deltas_ap, 97.5)),
                         delta_f1=f1(y, pa) - f1(y, pb),
                         delta_f1_lo=float(np.percentile(deltas_f1, 2.5)),
                         delta_f1_hi=float(np.percentile(deltas_f1, 97.5)),
                         # only_a counts where the MODEL alone was right, since pa is the
                         # model; these two were recorded swapped until 16/11/2026.
                         mcnemar_model_only_correct=only_a, mcnemar_bar_only_correct=only_b,
                         mcnemar_p=p))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / f"comparison_{rung}_vs_lr18125_{split}.csv", index=False)
    print(frame[["drug", "model_ap", "bar_ap", "delta_ap", "delta_ap_lo", "delta_ap_hi",
                 "model_f1", "bar_f1", "delta_f1", "mcnemar_p"]].round(4).to_string(index=False))
    print("\nmean delta AP", round(frame.delta_ap.mean(), 4),
          "| mean delta F1", round(frame.delta_f1.mean(), 4),
          "| drugs with CI excluding zero (AP):",
          int(((frame.delta_ap_lo > 0) | (frame.delta_ap_hi < 0)).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rung", default="G3_wide_attn")
    parser.add_argument("--split", default="test", choices=["validation", "test"])
    main(**vars(parser.parse_args()))
