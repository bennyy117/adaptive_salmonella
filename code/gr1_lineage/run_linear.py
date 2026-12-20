"""Stage 2 linear baselines on the same folds: the honest bar, and the confound probe.

Three models, all closed-form fits with no checkpoint selection:

  LR18125_matched   logistic regression on all 18125 accessory columns, trained
                    on exactly the inner training genomes the torch models saw,
                    so the paired comparison is not confounded by training size
  LR18125_full      the same, trained on all four training folds, which is the
                    most favourable honest setting for the linear bar
  LINEAGE_ONLY      logistic regression on a one-hot of the lineage cluster and
                    nothing else. Under scheme L the held-out clusters never
                    appear in training, so every held-out row is all zeros and
                    the model can only return its intercept. Under scheme R the
                    same clusters appear on both sides, so whatever this model
                    scores is exactly the part of a random-split result that
                    lineage memorisation alone can explain.

Runs under .venv-string (scikit-learn), as stage 1 did.

  .venv-string/bin/python code/gr1_lineage/run_linear.py --schemes L150 R150
"""
from pathlib import Path
import argparse
import sys
import time
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, one_hot, scheme_spec, N_FOLDS        # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42


def fit_predict(xtr, ytr, xte):
    """L2, C=1, liblinear, unweighted: the published baseline's settings."""
    if len(np.unique(ytr)) < 2:                 # degenerate fold, return the prior
        return np.full(len(xte), float(ytr.mean()))
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model.predict_proba(xte)[:, 1]


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.float64)
    genomes = list(archive["genomes"])
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    if list(graphs["genomes"]) != genomes:
        raise ValueError("accessory and graph genome order differ")

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    rows, records = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            train_mask = assignment != fold
            itrain_mask, _ = inner_split(scheme, clusters, train_mask, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            full = np.flatnonzero(train_mask)
            lineage_features = one_hot(clusters, full)
            n_unseen = int(sum(lineage_features[held].sum(axis=1) == 0))
            print(f"[{scheme} fold {fold}] held {len(held)} matched_train {len(itrain)} "
                  f"full_train {len(full)} held rows with an unseen cluster {n_unseen}",
                  flush=True)

            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                plans = [
                    ("LR18125_matched", x, itrain),
                    ("LR18125_full", x, full),
                    ("LINEAGE_ONLY", lineage_features, full),
                ]
                for name, features, train_idx in plans:
                    t0 = time.time()
                    if name.startswith("LR18125"):
                        keep = np.flatnonzero(features[train_idx].std(axis=0) > 0)
                        xtr = features[np.ix_(train_idx, keep)]
                        xte = features[np.ix_(held, keep)]
                        n_cols = len(keep)
                    else:
                        xtr, xte = features[train_idx], features[held]
                        n_cols = features.shape[1]
                    prob = fit_predict(xtr, y[train_idx], xte)
                    rows.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=name,
                        readout="fit", genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    records.append(dict(scheme=scheme, fold=fold, drug=drug, config=name,
                                        n_train=len(train_idx), n_columns=n_cols,
                                        n_held=len(held), n_held_pos=int(y[held].sum()),
                                        n_train_pos=int(y[train_idx].sum()),
                                        held_rows_unseen_cluster=n_unseen,
                                        seconds=time.time() - t0))
                print(f"    {drug} done", flush=True)

    suffix = "_".join(args.schemes)
    pd.concat(rows, ignore_index=True).to_csv(OUT / f"linear_predictions_{suffix}.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / f"linear_runs_{suffix}.csv", index=False)
    print(f"wrote linear_predictions_{suffix}.csv and linear_runs_{suffix}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150", "R150"])
    run(p.parse_args())
