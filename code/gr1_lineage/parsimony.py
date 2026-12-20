"""How many gene columns does the problem actually need? Plan amendment A2.

For each fold and drug, fit the 18125 column model on the inner training genomes,
keep the k largest coefficients, refit on just those, and predict the held-out
fold. Selection of the k columns uses the inner training genomes only, so the
held-out lineage never takes part in choosing them.

The whole curve is reported. No k is chosen.

  .venv-string/bin/python code/gr1_lineage/parsimony.py --schemes L150v R150
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, scheme_spec, N_FOLDS          # noqa: E402
from metrics import curve_metrics, at_threshold              # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
KS = [5, 10, 20, 50, 100, 500]          # frozen in amendment A2
SEED = 42


def fit(xtr, ytr, xte):
    if len(np.unique(ytr)) < 2:
        return np.full(len(xte), float(ytr.mean())), None
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model.predict_proba(xte)[:, 1], model.coef_[0]


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(np.float64)
    genomes = list(archive["genomes"])
    genes = [str(g) for g in archive["genes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    table = pd.read_csv(OUT / "folds.csv")

    predictions, chosen = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            keep = np.flatnonzero(x[itrain].std(axis=0) > 0)
            print(f"[{scheme} fold {fold}] inner_train {len(itrain)} usable columns {len(keep)}",
                  flush=True)
            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                _, coef = fit(x[np.ix_(itrain, keep)], y[itrain], x[np.ix_(held, keep)])
                if coef is None:
                    continue
                order = np.argsort(-np.abs(coef))
                for k in args.ks:
                    picked = keep[order[:k]]
                    prob, _ = fit(x[np.ix_(itrain, picked)], y[itrain],
                                  x[np.ix_(held, picked)])
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, k=k,
                        genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    if k == 20:
                        chosen.extend(dict(scheme=scheme, fold=fold, drug=drug,
                                           rank=r + 1, gene=genes[c])
                                      for r, c in enumerate(picked))
            print(f"    done {scheme} fold {fold}", flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    rows = []
    for (scheme, drug, k), part in frame.groupby(["scheme", "drug", "k"]):
        truth = part.y.to_numpy().astype(int)
        prob = part.probability.to_numpy()
        auc, ap = curve_metrics(truth, prob)
        point = at_threshold(truth, prob, .5)
        rows.append(dict(scheme=scheme, drug=drug, k=k, n=len(truth),
                         n_pos=int(truth.sum()), auroc=auc, average_precision=ap,
                         f1=point["f1"], recall=point["recall"], tp=point["tp"]))
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "parsimony_curve.csv", index=False)
    # keep the per genome predictions of the largest k so the trimmed model can
    # be compared against the full column model with a paired test
    biggest = max(args.ks)
    frame[frame.k == biggest].to_csv(OUT / f"parsimony_predictions_k{biggest}.csv",
                                     index=False)
    pd.DataFrame(chosen).to_csv(OUT / "parsimony_selected_k20.csv", index=False)

    pd.set_option("display.width", 220)
    print("\n===== AP against number of columns kept =====")
    print(summary.pivot_table(index=["scheme", "k"], columns="drug",
                              values="average_precision").round(4).to_string())
    print("\nmean over the five drugs:")
    print(summary.groupby(["scheme", "k"])[["average_precision", "f1", "recall"]]
          .mean().round(4).to_string())
    print("\nwrote parsimony_curve.csv and parsimony_selected_k20.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    p.add_argument("--ks", nargs="+", type=int, default=KS)
    run(p.parse_args())
