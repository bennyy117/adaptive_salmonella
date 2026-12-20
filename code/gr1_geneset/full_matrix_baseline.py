"""The hardest honest bar: logistic regression on all 18125 accessory columns.

Same split, same hyper-parameters as the published 08/11 control (raw binary,
L2, C=1, liblinear, unweighted, constant-on-train columns dropped). Writes the
per-genome probabilities so the comparison can be paired.

Runs under .venv-string (scikit-learn); imports no torch.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/geneset_20261115"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def at_threshold(y, p, tau):
    pred = p >= tau
    r, s = y == 1, y == 0
    tp, fp, fn, tn = int((pred & r).sum()), int((pred & s).sum()), int((~pred & r).sum()), int((~pred & s).sum())
    return dict(threshold=float(tau), n=len(y), n_pos=int(r.sum()), tp=tp, fp=fp, fn=fn, tn=tn,
                precision=tp / max(tp + fp, 1), recall=tp / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fp + fn, 1), accuracy=(tp + tn) / len(y),
                vme=fn / max(tp + fn, 1), me=fp / max(fp + tn, 1))


def curves(y, p):
    pos, neg = int((y == 1).sum()), int((y == 0).sum())
    ranks = pd.Series(p).rank(method="average").to_numpy()
    auc = (ranks[y == 1].sum() - pos * (pos + 1) / 2) / (pos * neg) if pos and neg else None
    ys = y[np.argsort(-p)]
    tp = np.cumsum(ys == 1)
    prec = tp / np.arange(1, len(ys) + 1)
    return auc, (float((prec * (ys == 1)).sum() / pos) if pos else None)


def run():
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.float64)
    ids = archive["genomes"]
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((DATA / "splits.json").read_text())
    rows = []
    for drug in DRUGS:
        parts = {k: np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]}
        y = y_all[:, drugs.index(drug)]
        keep = np.flatnonzero(x[parts["train"]].std(axis=0) > 0)
        model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear", random_state=42, max_iter=1000)
        model.fit(x[np.ix_(parts["train"], keep)], y[parts["train"]])
        tau = float(y[parts["train"]].mean())
        for split, ix in [("train", parts["train"]), ("validation", parts["val"]), ("test", parts["test"])]:
            p = model.predict_proba(x[np.ix_(ix, keep)])[:, 1]
            pd.DataFrame(dict(genome_id=ids[ix], y=y[ix], probability=p)).to_csv(
                OUT / f"lr18125_{split}_{drug}.csv", index=False)
            auc, ap = curves(y[ix], p)
            for name, t in [("0.50", .5), ("prior", tau)]:
                rows.append(dict(drug=drug, model="LR_18125", split=split, threshold_rule=name,
                                 n_columns_kept=len(keep), auroc=auc, average_precision=ap,
                                 **at_threshold(y[ix], p, t)))
        print(drug, "columns", len(keep), "val AP", round(
            [r for r in rows if r["drug"] == drug and r["split"] == "validation"][0]["average_precision"], 4),
            flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "full_matrix_baseline.csv", index=False)
    for split in ("validation", "test"):
        sub = frame[(frame.split == split) & (frame.threshold_rule == "0.50")]
        print(split, "mean AP", round(sub.average_precision.mean(), 4),
              "mean F1", round(sub.f1.mean(), 4), "mean recall", round(sub.recall.mean(), 4))


if __name__ == "__main__":
    run()
