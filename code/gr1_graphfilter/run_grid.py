"""Stage 1 and 2 of the declared operator search (PLAN.md appendix A).

Stage 1: all 32 operator configurations, repeated CV inside train only, mean AP.
         Selection-biased by construction; the whole table is published.
Stage 2: nested CV. The configuration is re-selected inside every outer fold using
         only inner folds of that fold's training part, so the reported number
         measures the select-then-fit procedure and carries no selection bias.

Runs under .venv-string.
"""
from pathlib import Path
import argparse
import itertools
import json
import time
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
import importlib.util

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("rf", Path(__file__).resolve().parent / "run_filter.py")
rf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rf)

OUT = ROOT / "results/gr1_gcn/graphfilter_20261115"
DRUGS = rf.DRUGS
THETAS = [0, 400, 700, 900]
WEIGHTS = ["unweighted", "score"]
KS = [1, 2]
FORMS = ["filtered", "concat"]
GRID = [dict(theta=t, weight=w, k=k, form=f)
        for t, w, k, f in itertools.product(THETAS, WEIGHTS, KS, FORMS)]
BASELINE = dict(theta=0, weight="unweighted", k=0, form="filtered")


def build_operator(theta, weight):
    mapping = pd.read_csv(rf.DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    index = {node: i for i, node in enumerate(nodes)}
    edges = pd.read_csv(rf.DATA / "string_edges.csv")
    edges = edges[edges.combined_score >= theta]
    left = edges.protein1.map(index).to_numpy()
    right = edges.protein2.map(index).to_numpy()
    score = edges.combined_score.to_numpy(dtype=np.float64)
    keep = np.isfinite(left) & np.isfinite(right) & (left != right)
    left, right, score = left[keep].astype(int), right[keep].astype(int), score[keep]
    value = np.ones(len(left)) if weight == "unweighted" else score / 1000.0
    n = len(nodes)
    a = sparse.coo_matrix((value, (left, right)), shape=(n, n)).tocsr()
    a = a.maximum(a.T)
    return a, int(a.nnz // 2)


CACHE = {}


def feature_matrix(presence, config):
    key = (config["theta"], config["weight"], config["k"])
    if key not in CACHE:
        a, _ = build_operator(config["theta"], config["weight"])
        operator = rf.normalise(a)
        CACHE[key] = rf.features(presence, operator, config["k"])
    filtered = CACHE[key]
    if config["form"] == "concat":
        return np.hstack([presence.astype(np.float64), filtered])
    return filtered


def score_config(x, y, train_index, folds, repeats, seed=rf.SEED, metric="average_precision"):
    splitter = RepeatedStratifiedKFold(n_splits=folds, n_repeats=repeats, random_state=seed)
    values = []
    for inner, held in splitter.split(train_index, y[train_index]):
        a, b = train_index[inner], train_index[held]
        values.append(rf.fit_eval(x[a], y[a], x[b], y[b], float(y[a].mean()))[metric])
    return np.asarray(values)


def stage1(presence, y_all, drugs, splits):
    base_rows, rows = [], []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        base = score_config(feature_matrix(presence, BASELINE), y, train, rf.FOLDS, rf.REPEATS)
        base_rows.append(dict(drug=drug, mean_ap=float(base.mean())))
        for config in GRID:
            values = score_config(feature_matrix(presence, config), y, train, rf.FOLDS, rf.REPEATS)
            delta = values - base
            rows.append(dict(drug=drug, **config, n_features=feature_matrix(presence, config).shape[1],
                             mean_ap=float(values.mean()), mean_ap_k0=float(base.mean()),
                             d_ap=float(delta.mean()),
                             t_p=float(stats.ttest_rel(values, base).pvalue),
                             wilcoxon_p=float(stats.wilcoxon(values, base).pvalue) if np.any(delta != 0) else 1.0))
        print(f"  stage1 {drug} done", flush=True)
    frame = pd.DataFrame(rows)
    for config in GRID:
        mask = (frame.theta == config["theta"]) & (frame.weight == config["weight"]) & \
               (frame.k == config["k"]) & (frame.form == config["form"])
        frame.loc[mask, "t_p_holm"] = rf.holm(frame.loc[mask, "t_p"].to_numpy())
    frame.to_csv(OUT / "grid_stage1.csv", index=False)
    summary = frame.groupby(["theta", "weight", "k", "form"]).agg(
        mean_ap=("mean_ap", "mean"), mean_d_ap=("d_ap", "mean"),
        drugs_positive=("d_ap", lambda s: int((s > 0).sum())),
        drugs_holm_sig=("t_p_holm", lambda s: int((s < .05).sum())),
        n_features=("n_features", "first")).reset_index().sort_values("mean_ap", ascending=False)
    summary.to_csv(OUT / "grid_stage1_summary.csv", index=False)
    print("\nbaseline k=0 mean AP per drug:",
          {r['drug']: round(r['mean_ap'], 4) for r in base_rows}, flush=True)
    print(f"baseline k=0 mean AP over drugs: {np.mean([r['mean_ap'] for r in base_rows]):.4f}\n", flush=True)
    print(summary.round(4).to_string(index=False), flush=True)
    return summary


def stage2(presence, y_all, drugs, splits, inner_folds=3):
    """Nested CV: selection happens inside each outer fold, so no selection bias."""
    rows = []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        outer = RepeatedStratifiedKFold(n_splits=rf.FOLDS, n_repeats=rf.REPEATS, random_state=rf.SEED)
        picks = []
        for fold, (inner_ix, held_ix) in enumerate(outer.split(train, y[train])):
            fit_part, eval_part = train[inner_ix], train[held_ix]
            best, best_value = None, -np.inf
            for config in GRID:
                x = feature_matrix(presence, config)
                values = score_config(x, y, fit_part, inner_folds, 1, seed=rf.SEED + fold)
                if values.mean() > best_value:
                    best, best_value = config, values.mean()
            x_best = feature_matrix(presence, best)
            x_base = feature_matrix(presence, BASELINE)
            tau = float(y[fit_part].mean())
            selected = rf.fit_eval(x_best[fit_part], y[fit_part], x_best[eval_part], y[eval_part], tau)
            baseline = rf.fit_eval(x_base[fit_part], y[fit_part], x_base[eval_part], y[eval_part], tau)
            picks.append(f"t{best['theta']}_{best['weight'][0]}_k{best['k']}_{best['form'][0]}")
            rows.append(dict(drug=drug, fold=fold, picked=picks[-1],
                             ap_nested=selected["average_precision"], ap_k0=baseline["average_precision"],
                             f1_nested=selected["f1_050"], f1_k0=baseline["f1_050"],
                             auroc_nested=selected["auroc"], auroc_k0=baseline["auroc"]))
            if fold == 0:
                print(f"  stage2 {drug}: first outer fold picked {picks[-1]}", flush=True)
        print(f"  stage2 {drug} done; most picked {pd.Series(picks).value_counts().index[0]}", flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "nested_folds.csv", index=False)
    out = []
    for drug in DRUGS:
        part = frame[frame.drug == drug]
        d = part.ap_nested.to_numpy() - part.ap_k0.to_numpy()
        out.append(dict(drug=drug, folds=len(part), mean_ap_k0=part.ap_k0.mean(),
                        mean_ap_nested=part.ap_nested.mean(), d_ap=d.mean(),
                        d_f1=(part.f1_nested - part.f1_k0).mean(),
                        t_p=float(stats.ttest_rel(part.ap_nested, part.ap_k0).pvalue),
                        wilcoxon_p=float(stats.wilcoxon(part.ap_nested, part.ap_k0).pvalue) if np.any(d != 0) else 1.0,
                        modal_pick=part.picked.value_counts().index[0],
                        modal_share=part.picked.value_counts().iloc[0] / len(part)))
    summary = pd.DataFrame(out)
    summary["t_p_holm"] = rf.holm(summary.t_p.to_numpy())
    summary.to_csv(OUT / "nested_summary.csv", index=False)
    print("\n" + summary.round(4).to_string(index=False), flush=True)
    print(f"\nnested mean d_AP over drugs: {summary.d_ap.mean():+.4f}", flush=True)
    return summary


def run(args):
    presence = np.load(rf.EXP / "presence.npy")
    z = np.load(rf.DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((rf.DATA / "splits.json").read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    sizes = {t: build_operator(t, "unweighted")[1] for t in THETAS}
    print("edges kept per confidence threshold:", sizes, flush=True)
    (OUT / "operator_sizes.json").write_text(json.dumps(sizes, indent=2))
    started = time.time()
    if args.stage in ("1", "all"):
        stage1(presence, y_all, drugs, splits)
        print(f"stage1 {time.time()-started:.0f}s", flush=True)
    if args.stage in ("2", "all"):
        stage2(presence, y_all, drugs, splits, inner_folds=args.inner_folds)
        print(f"total {time.time()-started:.0f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["1", "2", "all"], default="1")
    p.add_argument("--inner-folds", type=int, default=3)
    run(p.parse_args())
