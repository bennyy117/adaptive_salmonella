"""Is A7's "the pangenome adds nothing" only a regularisation artefact? A9.

A7 concatenated the 71 panel columns with the 18125 Roary columns and fitted one
L2 penalty over all 18196. In that setup the panel cannot be kept while the rest
is shrunk away, because the penalty is one sum over every weight. So A7's own
headline conclusion has an obvious attack, and this file is that attack.

Five models, the same folds as the rest of stage 2:

  S0_panel            the panel at C=1, identical to A7's P0_panel
  S1_stack            panel model and raw model fitted separately, then a two
                      feature combiner learned on a selection split
  S2_both_tuned       panel and raw together, C chosen on the selection split
  S3_panel_tuned      panel alone, C chosen the same way        <- the control
  S4_panel_plus_topk  panel plus the k best raw columns, k chosen the same way

Read rule 35 before reading the numbers: S2 is compared against S3, never
against S0, so the effect of changing C does not get counted as an effect of
adding columns.

  .venv-string/bin/python code/gr1_lineage/run_fair.py --schemes L150v R150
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
from folds import inner_split, inner_split_random, scheme_spec, N_FOLDS   # noqa: E402
from metrics import (average_precision, curve_metrics, at_threshold,      # noqa: E402
                     mcnemar_exact, paired_bootstrap, holm, BOOTSTRAP, BOOTSTRAP_SEED)

DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_gcn/lineage_20261116"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42
SELECT_SEED, SELECT_SHARE = 7, 0.15        # frozen in A4, reused by A6 and A9
CS = [0.01, 0.1, 1.0, 10.0]                # frozen in A9
TOPKS = [10, 50, 200]                      # frozen in A9
CONFIGS = ["S0_panel", "S1_stack", "S2_both_tuned", "S3_panel_tuned",
           "S4_panel_plus_topk"]
COMPARISONS = [("S1_stack", "S0_panel"),
               ("S2_both_tuned", "S3_panel_tuned"),      # rule 35
               ("S4_panel_plus_topk", "S0_panel")]
EPS = 1e-6


def fit(xtr, ytr, c=1.0):
    if len(np.unique(ytr)) < 2:
        return None
    model = LogisticRegression(penalty="l2", C=c, solver="liblinear",
                               random_state=SEED, max_iter=1000)
    model.fit(xtr, ytr)
    return model


def predict(model, xte, ytr):
    if model is None:
        return np.full(len(xte), float(ytr.mean()))
    return model.predict_proba(xte)[:, 1]


def logit(p):
    p = np.clip(p, EPS, 1 - EPS)
    return np.log(p / (1 - p))


def run(args):
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.float64)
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

    predictions, choices, curve, records = [], [], [], []
    for scheme in args.schemes:
        spec = scheme_spec(scheme)
        clusters = table[spec["cluster_column"]].to_numpy()
        assignment = table[spec["fold_column"]].to_numpy()
        for fold in range(N_FOLDS):
            held = np.flatnonzero(assignment == fold)
            itrain_mask, _ = inner_split(scheme, clusters, assignment != fold, seed=SEED)
            itrain = np.flatnonzero(itrain_mask)
            sel_train_mask, sel_val_mask = inner_split_random(
                itrain_mask, seed=SELECT_SEED, share=SELECT_SHARE)
            sel_train = np.flatnonzero(sel_train_mask)
            sel_val = np.flatnonzero(sel_val_mask)
            if set(sel_val) & set(held) or set(sel_train) & set(held):
                raise AssertionError("the selection split touches the held fold")

            raw_cols = np.flatnonzero(x[itrain].std(axis=0) > 0)
            panel_cols = np.flatnonzero(panel[itrain].std(axis=0) > 0)
            P = panel[:, panel_cols]
            R = x[:, raw_cols]
            B = np.hstack([P, R])
            print(f"[{scheme} fold {fold}] held {len(held)} inner_train {len(itrain)} "
                  f"select_val {len(sel_val)} panel {len(panel_cols)} raw {len(raw_cols)}",
                  flush=True)

            for drug in DRUGS:
                y = y_all[:, drug_order.index(drug)].astype(int)
                usable_sel = len(np.unique(y[sel_val])) >= 2

                # ---- choices made only on the selection split
                picked = {}
                for name, block in [("S2_both_tuned", B), ("S3_panel_tuned", P)]:
                    if not usable_sel:
                        picked[name] = 1.0
                        continue
                    scored = {}
                    for c in CS:
                        m = fit(block[sel_train], y[sel_train], c=c)
                        scored[c] = float(average_precision(
                            y[sel_val], predict(m, block[sel_val], y[sel_train])))
                        curve.append(dict(scheme=scheme, fold=fold, drug=drug,
                                          config=name, setting=f"C={c}",
                                          select_val_ap=scored[c]))
                    rank = {c: i for i, c in enumerate([1.0] + [v for v in CS if v != 1.0])}
                    picked[name] = min(scored.items(), key=lambda kv: (-kv[1], rank[kv[0]]))[0]
                    choices.append(dict(scheme=scheme, fold=fold, drug=drug, config=name,
                                        choice=str(picked[name]),
                                        ap_at_choice=scored[picked[name]],
                                        ap_at_default=scored[1.0]))

                ranker = fit(R[itrain], y[itrain], c=1.0)
                order = (np.argsort(-np.abs(ranker.coef_[0])) if ranker is not None
                         else np.arange(len(raw_cols)))
                if not usable_sel:
                    picked["S4_panel_plus_topk"] = min(TOPKS)
                else:
                    scored = {}
                    for k in TOPKS:
                        block = np.hstack([P, R[:, order[:k]]])
                        m = fit(block[sel_train], y[sel_train], c=1.0)
                        scored[k] = float(average_precision(
                            y[sel_val], predict(m, block[sel_val], y[sel_train])))
                        curve.append(dict(scheme=scheme, fold=fold, drug=drug,
                                          config="S4_panel_plus_topk", setting=f"k={k}",
                                          select_val_ap=scored[k]))
                    rank = {k: i for i, k in enumerate(sorted(TOPKS))}
                    picked["S4_panel_plus_topk"] = min(
                        scored.items(), key=lambda kv: (-kv[1], rank[kv[0]]))[0]
                    choices.append(dict(scheme=scheme, fold=fold, drug=drug,
                                        config="S4_panel_plus_topk",
                                        choice=str(picked["S4_panel_plus_topk"]),
                                        ap_at_choice=scored[picked["S4_panel_plus_topk"]],
                                        ap_at_default=scored[min(TOPKS)]))

                # ---- the stacked model, each block keeping its own penalty
                base_p = fit(P[sel_train], y[sel_train], c=1.0)
                base_r = fit(R[sel_train], y[sel_train], c=1.0)
                meta_x = np.column_stack([
                    logit(predict(base_p, P[sel_val], y[sel_train])),
                    logit(predict(base_r, R[sel_val], y[sel_train]))])
                meta = fit(meta_x, y[sel_val], c=1.0)
                full_p = fit(P[itrain], y[itrain], c=1.0)
                full_r = fit(R[itrain], y[itrain], c=1.0)
                held_meta = np.column_stack([
                    logit(predict(full_p, P[held], y[itrain])),
                    logit(predict(full_r, R[held], y[itrain]))])
                if meta is None:
                    stack_prob = predict(full_p, P[held], y[itrain])
                    stack_note = "meta degenerate, fell back to the panel"
                else:
                    stack_prob = meta.predict_proba(held_meta)[:, 1]
                    stack_note = (f"meta weights panel {meta.coef_[0][0]:.3f} "
                                  f"raw {meta.coef_[0][1]:.3f}")
                choices.append(dict(scheme=scheme, fold=fold, drug=drug,
                                    config="S1_stack", choice=stack_note,
                                    ap_at_choice=np.nan, ap_at_default=np.nan))

                for config in CONFIGS:
                    t0 = time.time()
                    if config == "S1_stack":
                        prob, n_feat, setting = stack_prob, P.shape[1] + R.shape[1], "stack"
                    elif config == "S0_panel":
                        m = fit(P[itrain], y[itrain], c=1.0)
                        prob, n_feat, setting = predict(m, P[held], y[itrain]), P.shape[1], "C=1.0"
                    elif config == "S3_panel_tuned":
                        c = picked[config]
                        m = fit(P[itrain], y[itrain], c=c)
                        prob, n_feat, setting = predict(m, P[held], y[itrain]), P.shape[1], f"C={c}"
                    elif config == "S2_both_tuned":
                        c = picked[config]
                        m = fit(B[itrain], y[itrain], c=c)
                        prob, n_feat, setting = predict(m, B[held], y[itrain]), B.shape[1], f"C={c}"
                    else:
                        k = picked[config]
                        block = np.hstack([P, R[:, order[:k]]])
                        m = fit(block[itrain], y[itrain], c=1.0)
                        prob = predict(m, block[held], y[itrain])
                        n_feat, setting = block.shape[1], f"k={k}"
                    predictions.append(pd.DataFrame(dict(
                        scheme=scheme, fold=fold, drug=drug, config=config,
                        setting=setting, genome_id=[genomes[i] for i in held],
                        y=y[held], probability=prob)))
                    records.append(dict(scheme=scheme, fold=fold, drug=drug,
                                        config=config, setting=setting,
                                        n_features=n_feat, n_train=len(itrain),
                                        n_held=len(held), n_held_pos=int(y[held].sum()),
                                        seconds=time.time() - t0))
                print(f"    {drug} done, {stack_note}, S2 C={picked['S2_both_tuned']} "
                      f"S3 C={picked['S3_panel_tuned']} S4 k={picked['S4_panel_plus_topk']}",
                      flush=True)

    frame = pd.concat(predictions, ignore_index=True)
    frame.to_csv(OUT / "fair_predictions.csv", index=False)
    pd.DataFrame(choices).to_csv(OUT / "fair_choices.csv", index=False)
    pd.DataFrame(curve).to_csv(OUT / "fair_select_curve.csv", index=False)
    pd.DataFrame(records).to_csv(OUT / "fair_runs.csv", index=False)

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
    pooled.to_csv(OUT / "fair_pooled.csv", index=False)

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
    tests.to_csv(OUT / "fair_tests.csv", index=False)

    pd.set_option("display.width", 240)
    print("\n===== pooled average precision =====")
    print(pooled.pivot_table(index=["scheme", "config"], columns="drug",
                             values="average_precision").round(4).to_string())
    print("\n===== the three pre-declared comparisons =====")
    print(tests[["scheme", "model", "against", "drug", "delta_ap", "delta_ap_lo",
                 "delta_ap_hi", "p", "p_holm"]].round(4).to_string(index=False))
    print("\nmean delta AP over the five drugs:")
    print(tests.groupby(["scheme", "model", "against"]).delta_ap.mean().round(4).to_string())
    print("\nchoices made on the selection split:")
    ch = pd.DataFrame(choices)
    print(ch[ch.config != "S1_stack"].pivot_table(
        index=["scheme", "config", "drug"], columns="fold", values="choice",
        aggfunc="first").to_string())
    print("\nwrote fair_pooled.csv fair_tests.csv fair_choices.csv "
          "fair_select_curve.csv fair_runs.csv fair_predictions.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--schemes", nargs="+", default=["L150v", "R150"])
    run(p.parse_args())
