"""Honest bar for every drug: logistic regression on the 810 protein presence bits.

Same split and seed as the GCN, same hyper-parameters as the 08/11 AMP control
(L2, C=1, liblinear, unweighted, constant-on-train columns dropped). One single
configuration is fitted; nothing is selected on validation. Reported at the 0.5
threshold and at the train prevalence threshold, exactly like the ladder.

Runs under .venv-string (scikit-learn); imports no torch.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
EXP = DATA / "readout_20261114"
OUT = ROOT / "results/gr1_gcn/readout_20261114"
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
    return auc, float((prec * (ys == 1)).sum() / pos) if pos else None


def run():
    presence = np.load(EXP / "presence.npy").astype(np.float64)
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((DATA / "splits.json").read_text())
    rows = []
    for drug in DRUGS:
        parts = {k: np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]}
        y = y_all[:, drugs.index(drug)]
        keep = np.flatnonzero(presence[parts["train"]].std(axis=0) > 0)
        model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear", random_state=42, max_iter=1000)
        model.fit(presence[np.ix_(parts["train"], keep)], y[parts["train"]])
        tau = float(y[parts["train"]].mean())
        for split, ix in [("train", parts["train"]), ("validation", parts["val"]), ("test", parts["test"])]:
            p = model.predict_proba(presence[np.ix_(ix, keep)])[:, 1]
            auc, ap = curves(y[ix], p)
            for name, t in [("0.50", .5), ("prior", tau)]:
                rows.append(dict(drug=drug, model="LR_presence", split=split, threshold_rule=name,
                                 n_columns_kept=len(keep), auroc=auc, average_precision=ap,
                                 **at_threshold(y[ix], p, t)))
    frame = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    frame.to_csv(OUT / "presence_baseline.csv", index=False)
    view = frame[(frame.split == "validation") & (frame.threshold_rule == "0.50")]
    print(view[["drug", "n", "n_pos", "tp", "fp", "fn", "f1", "recall", "precision",
                "average_precision", "auroc"]].round(4).to_string(index=False))


if __name__ == "__main__":
    run()
