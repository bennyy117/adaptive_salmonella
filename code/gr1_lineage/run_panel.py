"""Does the pangenome do any work a 71 allele panel does not? Amendment A7.

Four models on the same leave-lineage-out folds as the rest of stage 2:

  P0_panel   logistic regression on the 71 named allele columns
  P1_raw     logistic regression on every usable Roary column, A6's F0
  P2_both    the panel and the Roary columns together
  P3_rule    no fitted parameter at all: carries any allele of the drug's class

Read rule 30 of PLAN.md before quoting any P0 number. The allele table comes
from an independent sequence pipeline and cannot be derived from the Roary
matrix, so P0 is not a simpler model on the same input, it is a different and
better input.

  .venv-string/bin/python code/gr1_lineage/run_panel.py --schemes L150v R150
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
from folds import inner_split, scheme_spec, N_FOLDS                   # noqa: E402
from metrics import (average_precision, curve_metrics, at_threshold,  # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)
from colmerge import class_rule, PHENICOL                             # noqa: E402

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42                  # the model seed, never changed
INNER_SEED = 42            # the inner split seed; A16 varies this one only
CONFIGS = ["P0_panel", "P1_raw", "P2_both", "P3_rule"]
# the frozen class rule and its allele list live in colmerge.py, so the test
# suite can check them under .venv-gr1, which has no scikit-learn
COMPARISONS = [("P0_panel", "P1_raw"), ("P2_both", "P0_panel"), ("P3_rule", "P0_panel")]


def fit_predict(xtr, ytr, xte):
    """Exactly the settings of run_linear.py."""
    if len(np.unique(ytr)) < 2:
        return np.full(len(xte), float(ytr.mean()))
    model = LogisticRegression(penalty="l2", C=1.0, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model.predict_proba(xte)[:, 1]


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.float64)
    genomes = [str(g) for g in archive["genomes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drug_order = graphs["y"], list(graphs["drugs"])
    if [str(g) for g in graphs["genomes"]] != genomes:
        raise ValueError("accessory and graph genome order differ")

    frame_al = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    if list(frame_al.index) != genomes:
        raise ValueError("allele table and cohort order differ")
    panel = frame_al.to_numpy().astype(np.float64)
    names = list(frame_al.columns)
    print(f"panel {panel.shape[1]} alleles, {int((panel.sum(axis=0) > 0).sum())} "
          f"of them carried by at least one genome", flush=True)

    table = pd.read_csv(OUT / "folds.csv")
    if list(table.genome_id) != genomes:
        raise ValueError("fold table and cohort order differ")

    rules = {}
    for drug in DRUGS:
        rules[drug], members = class_rule(panel.astype(bool), names, drug)
        print(f"  rule for {drug}: {len(members)} alleles, "
              f"{int(rules[drug].sum())} genomes flagged", flush=True)

    predictions, records = [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold,
                                         seed=args.inner_seed)
            itrain = np.flatnonzero(itrain_mask)
            usable_raw = np.flatnonzero(x[itrain].std(axis=0) > 0)
            usable_panel = np.flatnonzero(panel[itrain].std(axis=0) > 0)
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"raw columns {len(usable_raw)} panel columns {len(usable_panel)}",
                  flush=True)
            blocks = {
                "P0_panel": panel[:, usable_panel],
                "P1_raw": x[:, usable_raw],
                "P2_both": np.hstack([panel[:, usable_panel], x[:, usable_raw]]),
            }
            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                for config in CONFIGS:
                    t0 = time.time()
                    if config == "P3_rule":
                        prob = rules[drug][held]
                        n_features = 1
                    else:
                        feat = blocks[config]
                        prob = fit_predict(feat[itrain], y[itrain], feat[held])
                        n_features = feat.shape[1]
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=config,
                        genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    records.append(dict(scheme=scheme, fold=fold, drug=drug,
                                        config=config, n_features=n_features,
                                        n_train=len(itrain), n_held=len(held),
                                        n_held_pos=int(y[held].sum()),
                                        seconds=time.time() - t0))
                print(f"    {drug} done", flush=True)

    # A7 wrote the plain names; A16 must not overwrite them, rule 66
    tag = ""
    if args.inner_seed != INNER_SEED:
        tag += f"_seed{args.inner_seed}"
    if sorted(args.schemes) != ["L150v", "R150"]:
        tag += "_" + "_".join(args.schemes)
    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / f"panel_predictions{tag}.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / f"panel_runs{tag}.csv", index=False)

    pooled = []
    for (scheme, drug, config), part in frame.groupby(["scheme", "drug", "config"]):
        part = part.sort_values("genome_id")
        truth = part.y.to_numpy().astype(int)
        prob = part.probability.to_numpy()
        auc, ap = curve_metrics(truth, prob)
        point = at_threshold(truth, prob, .5)
        pooled.append(dict(scheme=scheme, drug=drug, config=config, n=len(truth),
                           n_pos=int(truth.sum()), auroc=auc, average_precision=ap,
                           f1=point["f1"], precision=point["precision"],
                           recall=point["recall"], tp=point["tp"], fp=point["fp"],
                           fn=point["fn"]))
    pooled = pd.DataFrame(pooled)
    pooled.to_csv(OUT / f"panel_pooled{tag}.csv", index=False)

    tests = []
    for scheme in frame.scheme.unique():
        for model, against in COMPARISONS:
            rows = []
            for drug in DRUGS:
                a = frame[(frame.scheme == scheme) & (frame.drug == drug)
                          & (frame.config == model)].sort_values("genome_id")
                b = frame[(frame.scheme == scheme) & (frame.drug == drug)
                          & (frame.config == against)].sort_values("genome_id")
                if list(a.genome_id) != list(b.genome_id):
                    raise AssertionError("prediction rows are not paired")
                truth = a.y.to_numpy().astype(int)
                pa, pb = a.probability.to_numpy(), b.probability.to_numpy()
                boot = paired_bootstrap(truth, pa, pb, n=BOOTSTRAP, seed=BOOTSTRAP_SEED)
                mc = mcnemar_exact(truth, pa, pb, tau=.5)
                rows.append(dict(scheme=scheme, model=model, against=against, drug=drug,
                                 delta_ap=float(average_precision(truth, pa)
                                                - average_precision(truth, pb)),
                                 **boot, **mc))
            part = pd.DataFrame(rows)
            part["p_holm"] = holm(part.p.to_numpy())
            tests.append(part)
    tests = pd.concat(tests, ignore_index=True)
    tests.to_csv(OUT / f"panel_tests{tag}.csv", index=False)

    pd.set_option("display.width", 240)
    print("\n===== pooled average precision =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="average_precision").round(4).to_string())
    print("\n===== pooled F1 at 0.50 =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="f1").round(4).to_string())
    print("\n===== paired differences =====")
    print(tests[["scheme", "model", "against", "drug", "delta_ap", "delta_ap_lo",
                 "delta_ap_hi", "model_only_correct", "bar_only_correct",
                 "p", "p_holm"]].round(4).to_string(index=False))
    print("\nmean delta AP over the five drugs:")
    print(tests.groupby(["scheme", "model", "against"]).delta_ap.mean().round(4).to_string())
    print(f"\nwrote panel_predictions{tag}.csv panel_pooled{tag}.csv "
          f"panel_tests{tag}.csv panel_runs{tag}.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    p.add_argument("--inner-seed", type=int, default=INNER_SEED,
                   help="A16 only; the default reproduces every A7 number")
    run(p.parse_args())
