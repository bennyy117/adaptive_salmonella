"""Choose how many gene columns to keep without ever seeing the held-out fold.
Plan amendment A4.

Amendment A2 swept k and found k=500 ahead of the full column model, but k was
read off the finished curve, so that figure is optimistic. Here k is chosen
inside the training data by a second split, and the held-out lineage takes part
in nothing: not in ranking the columns, not in choosing k.

Baseline for the paired test is LR18125_matched from run_linear.py, fitted on
exactly the same inner training genomes.

  .venv-string/bin/python code/gr1_lineage/nested_k.py --schemes L150v R150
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
from folds import inner_split, inner_split_random, scheme_spec, N_FOLDS   # noqa: E402
from metrics import (curve_metrics, at_threshold, average_precision,      # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm)

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
KS = [5, 10, 20, 50, 100, 500]      # the A2 grid, plus "all" added below
SEED = 42
SELECT_SEED = 7                     # frozen in A4 rule 17
SELECT_SHARE = 0.15                 # frozen in A4 rule 17
BOOT = 2000
BOOT_SEED = 12345


def fit(xtr, ytr, xte):
    if len(np.unique(ytr)) < 2:
        return np.full(len(xte), float(ytr.mean())), None
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model.predict_proba(xte)[:, 1], model.coef_[0]


def choose_k(x, y, select_train, select_val, ks):
    """Rank columns on select_train, score each k on select_val, return the best."""
    keep = np.flatnonzero(x[select_train].std(axis=0) > 0)
    _, coef = fit(x[np.ix_(select_train, keep)], y[select_train],
                  x[np.ix_(select_val, keep)])
    if coef is None:
        return "all", []
    order = np.argsort(-np.abs(coef))
    scored = []
    for k in ks:
        picked = keep if k == "all" else keep[order[:k]]
        prob, _ = fit(x[np.ix_(select_train, picked)], y[select_train],
                      x[np.ix_(select_val, picked)])
        scored.append((k, average_precision(y[select_val], prob)))
    # highest AP wins; a tie goes to the smaller k, and "all" is the largest
    rank = {k: i for i, k in enumerate(ks)}
    best = max(scored, key=lambda kv: (kv[1], -rank[kv[0]]))
    return best[0], scored


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    x = archive["X"].astype(np.float64)
    genomes = [str(g) for g in archive["genomes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise SystemExit("fold table and cohort order differ")
    ks = list(args.ks) + ["all"]

    predictions, choices = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            # the second, selection-only split, inside the inner training data
            sel_train_mask, sel_val_mask = inner_split_random(
                itrain_mask, seed=SELECT_SEED, share=SELECT_SHARE)
            itrain = np.flatnonzero(itrain_mask)
            sel_train = np.flatnonzero(sel_train_mask)
            sel_val = np.flatnonzero(sel_val_mask)
            assert not (set(sel_val) & set(held)), "selection set touches the held fold"
            assert not (set(sel_train) & set(held)), "selection set touches the held fold"
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"select_train {len(sel_train)} select_val {len(sel_val)}", flush=True)

            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                k, scored = choose_k(x, y, sel_train, sel_val, ks)
                # refit on the whole inner training set, columns re-ranked there
                keep = np.flatnonzero(x[itrain].std(axis=0) > 0)
                _, coef = fit(x[np.ix_(itrain, keep)], y[itrain], x[np.ix_(held, keep)])
                picked = keep if (k == "all" or coef is None) else \
                    keep[np.argsort(-np.abs(coef))[:k]]
                prob, _ = fit(x[np.ix_(itrain, picked)], y[itrain], x[np.ix_(held, picked)])
                predictions.append(pd.DataFrame(dict(
                    scheme=scheme, fold=fold, drug=drug, config="LR_nested_k",
                    chosen_k=str(k), genome_id=[genomes[i] for i in held],
                    y=y[held], probability=prob)))
                choices.append(dict(scheme=scheme, fold=fold, drug=drug,
                                    chosen_k=str(k), n_columns=len(picked),
                                    n_candidates=len(keep),
                                    **{f"val_ap_k{kk}": round(v, 4) for kk, v in scored}))
                print(f"    {drug}: chose k={k} ({len(picked)} columns)", flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / "nested_k_predictions.csv", index=False)
    pd.DataFrame(choices).to_csv(OUT / "nested_k_choices.csv", index=False)

    # pooled metrics, and the paired comparison against the full column model
    base = pd.read_csv(OUT / "linear_predictions_L150v.csv")
    base2 = OUT / "linear_predictions_L150_R150.csv"
    if base2.exists():
        base = pd.concat([base, pd.read_csv(base2)], ignore_index=True)
    base = base[base.config == "LR18125_matched"]

    rows, tests = [], []
    for scheme in args.schemes:
        for drug in DRUGS:
            mine = frame[(frame.scheme == scheme) & (frame.drug == drug)]
            theirs = base[(base.scheme == scheme) & (base.drug == drug)]
            if theirs.empty:
                print(f"  no LR18125_matched predictions for {scheme} {drug}, "
                      f"paired test skipped")
                continue
            merged = mine.merge(theirs[["genome_id", "y", "probability"]],
                                on="genome_id", suffixes=("_k", "_full"))
            if len(merged) != len(mine):
                raise SystemExit(f"{scheme} {drug}: predictions do not line up")
            assert (merged.y_k.to_numpy() == merged.y_full.to_numpy()).all()
            truth = merged.y_k.to_numpy().astype(int)
            pk, pf = merged.probability_k.to_numpy(), merged.probability_full.to_numpy()
            for name, prob in (("LR_nested_k", pk), ("LR18125_matched", pf)):
                auc, ap = curve_metrics(truth, prob)
                point = at_threshold(truth, prob, .5)
                rows.append(dict(scheme=scheme, drug=drug, config=name, n=len(truth),
                                 n_pos=int(truth.sum()), auroc=auc,
                                 average_precision=ap, f1=point["f1"],
                                 recall=point["recall"], precision=point["precision"],
                                 tp=point["tp"]))
            boot = paired_bootstrap(truth, pk, pf, n=BOOT, seed=BOOT_SEED)
            mc = mcnemar_exact(truth, pk, pf, tau=.5)
            delta = average_precision(truth, pk) - average_precision(truth, pf)
            lo, hi = boot["delta_ap_lo"], boot["delta_ap_hi"]
            tests.append(dict(scheme=scheme, drug=drug, delta_ap=delta,
                              ci_low=lo, ci_high=hi,
                              ci_excludes_zero=bool(lo > 0 or hi < 0),
                              chosen_ks=" ".join(sorted(set(
                                  mine.chosen_k.astype(str)))), **mc, **boot))
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "nested_k_pooled.csv", index=False)
    stats = pd.DataFrame(tests)
    for scheme in stats.scheme.unique():
        m = stats.scheme == scheme
        stats.loc[m, "p_holm"] = holm(stats.loc[m, "p"].tolist())
    stats["significant_after_holm"] = stats.p_holm < .05
    stats.to_csv(OUT / "nested_k_tests.csv", index=False)

    pd.set_option("display.width", 240)
    print("\n===== chosen k, per fold and drug =====")
    print(pd.DataFrame(choices).pivot_table(index=["scheme", "drug"], columns="fold",
                                            values="chosen_k", aggfunc="first")
          .to_string())
    print("\n===== pooled, nested selection against the full column model =====")
    print(summary.pivot_table(index=["scheme", "config"], columns="drug",
                              values="average_precision").round(4).to_string())
    print("\nmean over the five drugs:")
    print(summary.groupby(["scheme", "config"])[["average_precision", "f1", "recall"]]
          .mean().round(4).to_string())
    print("\n===== paired tests, nested minus full =====")
    print(stats[["scheme", "drug", "delta_ap", "ci_low", "ci_high",
                 "ci_excludes_zero", "model_only_correct", "bar_only_correct",
                 "p", "p_holm", "significant_after_holm"]]
          .round(4).to_string(index=False))

    # A4 rule 15
    for scheme in args.schemes:
        s = stats[stats.scheme == scheme]
        mean_delta = float(s.delta_ap.mean())
        n_ci = int(s.ci_excludes_zero.sum() and (s[s.ci_excludes_zero].delta_ap > 0).sum())
        verdict = "CONFIRMED" if (mean_delta > 0 and n_ci >= 3) else "NOT CONFIRMED"
        print(f"\nA4 rule 15 for {scheme}: mean delta AP {mean_delta:+.4f}, "
              f"CI excludes zero in the right direction on {n_ci} of 5 drugs "
              f"-> trimming is {verdict}")
    print("\nwrote nested_k_predictions.csv, nested_k_choices.csv, "
          "nested_k_pooled.csv and nested_k_tests.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    p.add_argument("--ks", nargs="+", type=int, default=KS)
    run(p.parse_args())
