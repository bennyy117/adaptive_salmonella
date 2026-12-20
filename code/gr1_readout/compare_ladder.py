"""Paired comparison between ladder rungs on the validation split.

Recomputes validation probabilities from the saved checkpoints, then for each
drug compares a rung against the native rung with a paired bootstrap over the
117 validation cases (same convention as results/STATISTICAL_VALIDATION_C4.md:
2000 resamples, seed 12345, percentile interval) plus an exact McNemar test on
the decisions at threshold 0.5.

Validation was used to select checkpoints, so these intervals describe the
comparison on that split; they are not an out-of-sample claim.
"""
import json
from math import comb
import numpy as np
import pandas as pd
import torch
import readout_model as rm
from run_ladder import at_threshold, curve_metrics

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"
BOOTSTRAP, SEED = 2000, 12345


def probabilities(data, drug, name, indices):
    moments, normalize, weight_mode, use_edges = rm.LADDER[name]
    checkpoint = torch.load(OUT / "models" / f"{name}_{drug}_best.pt", weights_only=False)
    model = rm.ReadoutGCN(moments=moments, normalize=normalize)
    model.load_state_dict(checkpoint["state_dict"])
    model.eval()
    logits = []
    with torch.no_grad():
        for start in range(0, len(indices), 32):
            ix = indices[start:start + 32]
            logits.extend(model(*data.batch(ix, use_edges=use_edges)).numpy())
    return 1 / (1 + np.exp(-np.asarray(logits)))


def mcnemar_exact(y, pa, pb, tau=.5):
    a, b = pa >= tau, pb >= tau
    only_b = int((~(a == y) & (b == y)).sum())
    only_a = int(((a == y) & ~(b == y)).sum())
    n = only_a + only_b
    if n == 0:
        return only_a, only_b, 1.0
    k = min(only_a, only_b)
    tail = sum(comb(n, i) for i in range(k + 1)) / 2 ** n
    return only_a, only_b, float(min(1.0, 2 * tail))


def run(baseline="M0_native", rungs=("M1_norm", "M2_moments", "M3_weighted", "A1_M2_noedge", "A2_M3_noedge")):
    torch.set_num_threads(2)
    data = rm.ReadoutDataset()
    splits = json.loads((rm.DATA / "splits.json").read_text())
    rows = []
    for drug in rm.DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        val = np.asarray(splits[drug]["val"], dtype=int)
        y = data.y[:, list(data.drugs).index(drug)][val]
        cache = {}
        for name in (baseline,) + tuple(rungs):
            moments, normalize, weight_mode, use_edges = rm.LADDER[name]
            data.prepare(train, weight_mode=weight_mode)
            cache[name] = probabilities(data, drug, name, val)
        rng = np.random.default_rng(SEED)
        draws = [rng.integers(0, len(val), len(val)) for _ in range(BOOTSTRAP)]
        draws = [d for d in draws if 0 < y[d].sum() < len(d)]
        for name in rungs:
            pa, pb = cache[baseline], cache[name]
            deltas = {"ap": [], "auroc": [], "f1": []}
            for d in draws:
                aa, apa = curve_metrics(y[d], pa[d])
                ab, apb = curve_metrics(y[d], pb[d])
                deltas["ap"].append(apb - apa)
                deltas["auroc"].append(ab - aa)
                deltas["f1"].append(at_threshold(y[d], pb[d], .5)["f1"] - at_threshold(y[d], pa[d], .5)["f1"])
            row = dict(drug=drug, rung=name, baseline=baseline, n=len(val), n_pos=int(y.sum()),
                       resamples=len(draws))
            for key in deltas:
                arr = np.asarray(deltas[key])
                lo, hi = np.percentile(arr, [2.5, 97.5])
                row[f"d_{key}"] = float(np.mean(arr))
                row[f"d_{key}_lo"] = float(lo)
                row[f"d_{key}_hi"] = float(hi)
                row[f"d_{key}_sig"] = bool(lo > 0 or hi < 0)
            wins_base, wins_rung, p = mcnemar_exact(y, pa, pb)
            row.update(mcnemar_native_only_correct=wins_base, mcnemar_rung_only_correct=wins_rung,
                       mcnemar_p=p)
            rows.append(row)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "paired_comparison.csv", index=False)
    cols = ["drug", "rung", "n_pos", "d_ap", "d_ap_lo", "d_ap_hi", "d_ap_sig",
            "d_f1", "d_f1_lo", "d_f1_hi", "d_f1_sig",
            "mcnemar_native_only_correct", "mcnemar_rung_only_correct", "mcnemar_p"]
    print(frame[cols].round(4).to_string(index=False))


if __name__ == "__main__":
    run()
