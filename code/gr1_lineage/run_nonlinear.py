"""Does the 71 allele panel hold interaction structure a linear model misses? A14.

A12 left one question open: feed the panel to the gene-set architecture. This
file does NOT answer that. It answers the cheaper mechanism question behind it,
and rule 55 forbids presenting it as a measurement about the architecture.

  N0_lr         logistic regression on the panel, identical to A7's P0_panel
  N1_lr_pairs   N0 plus every pairwise product among the common alleles
  N2_forest     a random forest on the panel, library defaults
  N3_boost      histogram gradient boosting on the panel, library defaults

Hyperparameters are deliberately NOT tuned; see the A14 section of PLAN.md for
why, and read it as a limitation rather than a strength.

Average precision is reported tie aware, following audit A13, because tree
models emit many tied scores.

  .venv-string/bin/python code/gr1_lineage/run_nonlinear.py --schemes L150v R150
"""
from pathlib import Path
import argparse
import sys
import time
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from folds import inner_split, scheme_spec, N_FOLDS                      # noqa: E402
from metrics import (average_precision, average_precision_tie_aware,     # noqa: E402
                     curve_metrics, at_threshold, mcnemar_exact,
                     paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42
PAIR_MIN_CARRIERS = 20            # frozen in A14
CONFIGS = ["N0_lr", "N1_lr_pairs", "N2_forest", "N3_boost"]


def build(name, block, pair_columns):
    if name in ("N0_lr", "N2_forest", "N3_boost"):
        return block
    extra = [block[:, i] * block[:, j] for i, j in pair_columns]
    return np.hstack([block, np.column_stack(extra)]) if extra else block


def model_for(name):
    if name in ("N0_lr", "N1_lr_pairs"):
        return LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                                  random_state=SEED, max_iter=1000)
    if name == "N2_forest":
        return RandomForestClassifier(n_estimators=500, random_state=SEED, n_jobs=1)
    return HistGradientBoostingClassifier(random_state=SEED)


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=False)
    genomes = [str(g) for g in archive["genomes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], [str(d) for d in graphs["drugs"]]

    panel_frame = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(panel_frame.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    panel = panel_frame.to_numpy().astype(np.float64)

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    predictions, records = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            cols = np.flatnonzero(panel[itrain].std(axis=0) > 0)
            block = panel[:, cols]
            common = [k for k in range(len(cols))
                      if block[itrain, k].sum() >= PAIR_MIN_CARRIERS]
            pairs = [(a, b) for i, a in enumerate(common) for b in common[i + 1:]]
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"panel {len(cols)} common alleles {len(common)} pairs {len(pairs)}",
                  flush=True)
            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                for config in CONFIGS:
                    t0 = time.time()
                    features = build(config, block, pairs)
                    if len(np.unique(y[itrain])) < 2:
                        prob = np.full(len(held), float(y[itrain].mean()))
                    else:
                        estimator = model_for(config)
                        estimator.fit(features[itrain], y[itrain])
                        prob = estimator.predict_proba(features[held])[:, 1]
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=config,
                        genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    records.append(dict(scheme=scheme, fold=fold, drug=drug,
                                        config=config, n_features=features.shape[1],
                                        n_train=len(itrain), n_held=len(held),
                                        n_held_pos=int(y[held].sum()),
                                        seconds=time.time() - t0))
                print(f"    {drug} done", flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / "nonlinear_predictions.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / "nonlinear_runs.csv", index=False)

    pooled = []
    for (scheme, drug, config), part in frame.groupby(["scheme", "drug", "config"]):
        part = part.sort_values("genome_id")
        truth = part.y.to_numpy().astype(int)
        prob = part.probability.to_numpy()
        auc, ap_old = curve_metrics(truth, prob)
        point = at_threshold(truth, prob, .5)
        pooled.append(dict(scheme=scheme, drug=drug, config=config, n=len(truth),
                           n_pos=int(truth.sum()), auroc=auc,
                           average_precision=average_precision_tie_aware(truth, prob),
                           ap_curve_metrics_for_comparison=ap_old,
                           distinct_scores=int(len(np.unique(prob))),
                           f1=point["f1"], precision=point["precision"],
                           recall=point["recall"], tp=point["tp"], fp=point["fp"]))
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(OUT / "nonlinear_pooled.csv", index=False)

    tests, verdicts = [], []
    for scheme in frame.scheme.unique():
        base_pooled = pooled[(pooled.scheme == scheme)
                             & (pooled.config == "N0_lr")].set_index("drug")
        for config in CONFIGS[1:]:
            rows = []
            for drug in DRUGS:
                a = frame[(frame.scheme == scheme) & (frame.drug == drug)
                          & (frame.config == config)].sort_values("genome_id")
                b = frame[(frame.scheme == scheme) & (frame.drug == drug)
                          & (frame.config == "N0_lr")].sort_values("genome_id")
                if list(a.genome_id) != list(b.genome_id):
                    raise AssertionError("prediction rows are not paired")
                truth = a.y.to_numpy().astype(int)
                pa, pb = a.probability.to_numpy(), b.probability.to_numpy()
                boot = paired_bootstrap(truth, pa, pb, n=BOOTSTRAP, seed=BOOTSTRAP_SEED)
                mc = mcnemar_exact(truth, pa, pb, tau=.5)
                rows.append(dict(scheme=scheme, config=config, drug=drug,
                                 delta_ap_tie_aware=float(
                                     average_precision_tie_aware(truth, pa)
                                     - average_precision_tie_aware(truth, pb)),
                                 delta_ap=float(average_precision(truth, pa)
                                                - average_precision(truth, pb)),
                                 **boot, **mc))
            part = pd.DataFrame(rows)
            part["p_holm"] = holm(part.p.to_numpy())
            tests.append(part)
            other = pooled[(pooled.scheme == scheme)
                           & (pooled.config == config)].set_index("drug")
            clear = int(((part.set_index("drug").delta_ap_tie_aware > 0)
                         & (part.set_index("drug").delta_ap_lo > 0)).sum())
            tp_down = int((other.tp < base_pooled.tp).sum())
            verdicts.append(dict(scheme=scheme, config=config,
                                 mean_delta_ap_tie_aware=float(
                                     part.delta_ap_tie_aware.mean()),
                                 drugs_clear_of_zero=clear,
                                 drugs_with_fewer_true_positives=tp_down,
                                 total_tp=int(other.tp.sum()),
                                 total_tp_baseline=int(base_pooled.tp.sum()),
                                 passes_rule_53=bool(clear >= 3 and tp_down == 0
                                                     and part.delta_ap_tie_aware.mean() > 0)))
    tests = pd.concat(tests, ignore_index=True)
    tests.to_csv(OUT / "nonlinear_tests.csv", index=False)
    verdicts = pd.DataFrame(verdicts)
    verdicts.to_csv(OUT / "nonlinear_verdicts.csv", index=False)

    pd.set_option("display.width", 250)
    print("\n===== pooled average precision, tie aware per audit A13 =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="average_precision").round(4).to_string())
    print("\n===== resistant cases caught at 0.50 =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="tp").to_string())
    print("\n===== distinct score values, which is why A13 matters here =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="distinct_scores").to_string())
    print("\n===== paired differences against N0_lr =====")
    print(tests[["scheme", "config", "drug", "delta_ap_tie_aware", "delta_ap_lo",
                 "delta_ap_hi", "p", "p_holm"]].round(4).to_string(index=False))
    print("\n===== rule 53 verdicts =====")
    print(verdicts.round(4).to_string(index=False))
    print("\nwrote nonlinear_predictions.csv nonlinear_pooled.csv "
          "nonlinear_tests.csv nonlinear_verdicts.csv nonlinear_runs.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    run(p.parse_args())
