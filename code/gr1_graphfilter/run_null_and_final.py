"""Stage 3 and 4 of the declared protocol (PLAN.md appendix A).

Stage 3: degree-preserving rewiring null on the winning operator. The statistic is
         the mean delta AP over the five drugs from repeated CV inside train. The
         empirical p-value is (#null >= real + 1) / (n_null + 1).
Stage 4: the winning configuration is fitted on the whole training split, checked
         once on validation, and evaluated once on test.
"""
from pathlib import Path
import argparse
import json
import time
import numpy as np
import pandas as pd
from scipy import sparse
import importlib.util

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
_rf = importlib.util.spec_from_file_location("rf", HERE / "run_filter.py")
rf = importlib.util.module_from_spec(_rf); _rf.loader.exec_module(rf)
_rg = importlib.util.spec_from_file_location("rg", HERE / "run_grid.py")
rg = importlib.util.module_from_spec(_rg); _rg.loader.exec_module(rg)

OUT = rg.OUT
DRUGS = rf.DRUGS


def rewire_preserving_degree(a, seed, swaps_per_edge=3):
    """Double edge swap on the binary topology; original weights are reassigned
    at random to the new edges so the weight multiset is preserved too."""
    import networkx as nx
    binary = (a > 0).astype(np.int8)
    graph = nx.from_scipy_sparse_array(sparse.triu(binary, k=1), create_using=nx.Graph)
    m = graph.number_of_edges()
    if m > 2:
        nx.double_edge_swap(graph, nswap=swaps_per_edge * m, max_tries=400 * m, seed=int(seed))
    rewired = nx.to_scipy_sparse_array(graph, format="coo", dtype=np.float64)
    weights = np.asarray(sparse.triu(a, k=1).tocoo().data)
    rng = np.random.default_rng(seed)
    upper = sparse.triu(rewired, k=1).tocoo()
    assigned = rng.permutation(weights)[:upper.nnz] if len(weights) >= upper.nnz else \
        rng.choice(weights, upper.nnz, replace=True)
    out = sparse.coo_matrix((assigned, (upper.row, upper.col)), shape=a.shape).tocsr()
    return out.maximum(out.T)


BASE_CACHE = {}


def baseline_scores(presence, y_all, drugs, splits, drug):
    """The k=0 fold scores never change, so they are computed once per drug."""
    if drug not in BASE_CACHE:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        BASE_CACHE[drug] = rg.score_config(rg.feature_matrix(presence, rg.BASELINE), y, train,
                                           rf.FOLDS, rf.REPEATS)
    return BASE_CACHE[drug]


def mean_delta_ap(presence, y_all, drugs, splits, operator, config):
    deltas = []
    filtered = rf.features(presence, operator, config["k"])
    x = np.hstack([presence.astype(np.float64), filtered]) if config["form"] == "concat" else filtered
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        values = rg.score_config(x, y, train, rf.FOLDS, rf.REPEATS)
        deltas.append(float((values - baseline_scores(presence, y_all, drugs, splits, drug)).mean()))
    return float(np.mean(deltas)), deltas


def stage3(presence, y_all, drugs, splits, config, n_null):
    a, edges = rg.build_operator(config["theta"], config["weight"])
    real_operator = rf.normalise(a)
    real, per_drug = mean_delta_ap(presence, y_all, drugs, splits, real_operator, config)
    print(f"real graph (theta {config['theta']}, {config['weight']}, k {config['k']}, "
          f"{config['form']}, {edges} edges): mean dAP {real:+.4f}", flush=True)
    rows = []
    for i in range(n_null):
        rewired = rewire_preserving_degree(a, seed=1000 + i)
        value, _ = mean_delta_ap(presence, y_all, drugs, splits, rf.normalise(rewired), config)
        rows.append(dict(draw=i, kind="degree_preserving_rewire", mean_d_ap=value))
        if (i + 1) % 5 == 0:
            arr = np.array([r["mean_d_ap"] for r in rows])
            print(f"  null {i+1}/{n_null}: mean {arr.mean():+.4f}, max {arr.max():+.4f}", flush=True)
    null = pd.DataFrame(rows)
    null.to_csv(OUT / "null_rewire.csv", index=False)
    arr = null.mean_d_ap.to_numpy()
    p = (int((arr >= real).sum()) + 1) / (len(arr) + 1)
    payload = dict(config=config, n_edges=edges, real_mean_d_ap=real, real_per_drug=per_drug,
                   null_draws=len(arr), null_mean=float(arr.mean()), null_sd=float(arr.std()),
                   null_max=float(arr.max()), null_p95=float(np.percentile(arr, 95)),
                   empirical_p=p,
                   verdict=("topology carries signal beyond smoothing" if p <= .05
                            else "smoothing helps; topology not demonstrated"))
    (OUT / "NULL_REWIRE.json").write_text(json.dumps(payload, indent=2))
    print(json.dumps(payload, indent=2), flush=True)
    return payload


def stage4(presence, y_all, drugs, splits, config):
    rows = []
    for drug in DRUGS:
        parts = {k: np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]}
        y = y_all[:, drugs.index(drug)]
        tau = float(y[parts["train"]].mean())
        for label, cfg in [("k0_baseline", rg.BASELINE), ("selected", config)]:
            x = rg.feature_matrix(presence, cfg)
            for split in ["validation", "test"]:
                ix = parts["val" if split == "validation" else "test"]
                metrics = rf.fit_eval(x[parts["train"]], y[parts["train"]], x[ix], y[ix], tau)
                rows.append(dict(drug=drug, model=label, split=split, n=len(ix),
                                 n_pos=int((y[ix] == 1).sum()), **metrics))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "final_validation_test.csv", index=False)
    for split in ["validation", "test"]:
        view = frame[frame.split == split].pivot_table(
            index="drug", columns="model", values=["average_precision", "f1_050", "recall_050"])
        print(f"\n=== {split} ===", flush=True)
        print(view.round(4).to_string(), flush=True)
    return frame


def run(args):
    presence = np.load(rf.EXP / "presence.npy")
    z = np.load(rf.DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((rf.DATA / "splits.json").read_text())
    if args.config:
        config = json.loads(args.config)
    else:
        summary = pd.read_csv(OUT / "grid_stage1_summary.csv").iloc[0]
        config = dict(theta=int(summary.theta), weight=str(summary.weight),
                      k=int(summary.k), form=str(summary.form))
    print("configuration under test:", config, flush=True)
    started = time.time()
    if args.stage in ("3", "all"):
        stage3(presence, y_all, drugs, splits, config, args.n_null)
        print(f"stage3 {time.time()-started:.0f}s", flush=True)
    if args.stage in ("4", "all"):
        stage4(presence, y_all, drugs, splits, config)
        print(f"total {time.time()-started:.0f}s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=["3", "4", "all"], default="3")
    p.add_argument("--n-null", type=int, default=50)
    p.add_argument("--config", default="")
    run(p.parse_args())
