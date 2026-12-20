"""Does the STRING protein graph carry predictive signal beyond gene presence?

Features are phi_k(G) = S^k x_G with S = D^-1/2 (A+I) D^-1/2 fixed over the 810
mapped proteins and x_G the presence vector. k=0 reproduces the published logistic
regression bar exactly, and every k has the same 810 features, so a win at k>0
cannot be a capacity effect.

Protocol is fixed in results/gr1_gcn/graphfilter_20261115/PLAN.md: k is chosen by
repeated stratified cross-validation inside the training split only; validation is
a held-out check; test is evaluated once for the chosen configuration.

Runs under .venv-string (scikit-learn, scipy, networkx); no torch.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
EXP = DATA / "readout_20261114"
OUT = ROOT / "results/gr1_gcn/graphfilter_20261115"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
SEED = 42
REPEATS, FOLDS = 5, 5


def protein_graph():
    """Fixed STRING adjacency over the 810 mapped proteins, unweighted."""
    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    index = {node: i for i, node in enumerate(nodes)}
    edges = pd.read_csv(DATA / "string_edges.csv")
    left = edges.protein1.map(index).to_numpy()
    right = edges.protein2.map(index).to_numpy()
    keep = np.isfinite(left) & np.isfinite(right) & (left != right)
    left, right = left[keep].astype(int), right[keep].astype(int)
    n = len(nodes)
    a = sparse.coo_matrix((np.ones(len(left)), (left, right)), shape=(n, n))
    a = ((a + a.T) > 0).astype(np.float64)
    return a.tocsr(), nodes


def normalise(a):
    n = a.shape[0]
    with_loops = a + sparse.eye(n, format="csr")
    degree = np.asarray(with_loops.sum(axis=1)).ravel()
    inverse = sparse.diags(1.0 / np.sqrt(degree))
    return (inverse @ with_loops @ inverse).tocsr()


def rewire(a, seed, swaps_per_edge=10):
    """Degree-preserving double edge swap of the upper triangle."""
    import networkx as nx
    graph = nx.from_scipy_sparse_array(a)
    nx.double_edge_swap(graph, nswap=swaps_per_edge * graph.number_of_edges(),
                        max_tries=200 * graph.number_of_edges(), seed=int(seed))
    return nx.to_scipy_sparse_array(graph, format="csr", dtype=np.float64)


def erdos_renyi(a, seed):
    import networkx as nx
    n, m = a.shape[0], int(a.nnz // 2)
    graph = nx.gnm_random_graph(n, m, seed=int(seed))
    return nx.to_scipy_sparse_array(graph, format="csr", dtype=np.float64)


def features(presence, operator, k):
    out = presence.astype(np.float64)
    for _ in range(k):
        out = out @ operator.T
    return np.asarray(out)


def fit_eval(x_train, y_train, x_eval, y_eval, tau_prior, standardise=True):
    # A tolerance is needed, not a strict > 0 test: numpy's pairwise summation can
    # return exactly 0 or a denormal for the same near-constant column depending on
    # the array's memory layout, which silently produced NaN features.
    tolerance = 1e-10
    keep = np.flatnonzero(np.ascontiguousarray(x_train).std(axis=0) > tolerance)
    xt = np.ascontiguousarray(x_train[:, keep])
    xe = np.ascontiguousarray(x_eval[:, keep])
    if standardise:
        mean, scale = xt.mean(axis=0), xt.std(axis=0)
        scale = np.where(scale > tolerance, scale, 1.0)
        xt = (xt - mean) / scale
        xe = (xe - mean) / scale
    if not (np.isfinite(xt).all() and np.isfinite(xe).all()):
        raise FloatingPointError("non-finite feature after standardisation")
    model = LogisticRegression(C=1.0, solver="liblinear", random_state=SEED, max_iter=2000)
    model.fit(xt, y_train)
    p = model.predict_proba(xe)[:, 1]
    pos, neg = int((y_eval == 1).sum()), int((y_eval == 0).sum())
    ranks = pd.Series(p).rank(method="average").to_numpy()
    auc = (ranks[y_eval == 1].sum() - pos * (pos + 1) / 2) / (pos * neg) if pos and neg else np.nan
    order = np.argsort(-p)
    ys = y_eval[order]
    tp = np.cumsum(ys == 1)
    ap = float((tp / np.arange(1, len(ys) + 1) * (ys == 1)).sum() / pos) if pos else np.nan
    out = dict(auroc=auc, average_precision=ap, n_features=len(keep))
    for name, tau in [("050", .5), ("prior", tau_prior)]:
        pred = p >= tau
        tp_ = int((pred & (y_eval == 1)).sum())
        fp_ = int((pred & (y_eval == 0)).sum())
        fn_ = int((~pred & (y_eval == 1)).sum())
        out[f"f1_{name}"] = 2 * tp_ / max(2 * tp_ + fp_ + fn_, 1)
        out[f"recall_{name}"] = tp_ / max(tp_ + fn_, 1)
        out[f"precision_{name}"] = tp_ / max(tp_ + fp_, 1)
        out[f"vme_{name}"] = fn_ / max(tp_ + fn_, 1)
    return out


def cv_scores(presence, y, train, operator, k, standardise=True):
    splitter = RepeatedStratifiedKFold(n_splits=FOLDS, n_repeats=REPEATS, random_state=SEED)
    x = features(presence, operator, k) if k else presence.astype(np.float64)
    rows = []
    for fold, (inner, held) in enumerate(splitter.split(train, y[train])):
        a, b = train[inner], train[held]
        tau = float(y[a].mean())
        rows.append(dict(fold=fold, **fit_eval(x[a], y[a], x[b], y[b], tau, standardise)))
    return pd.DataFrame(rows)


def holm(pvalues):
    order = np.argsort(pvalues)
    adjusted = np.empty(len(pvalues))
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(pvalues) - rank) * pvalues[i])
        adjusted[i] = min(1.0, running)
    return adjusted


def run(args):
    presence = np.load(EXP / "presence.npy")
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((DATA / "splits.json").read_text())
    adjacency, nodes = protein_graph()
    operator = normalise(adjacency)
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"protein graph: {adjacency.shape[0]} nodes, {int(adjacency.nnz//2)} edges", flush=True)

    # --- part 1: real graph, k = 0..3, repeated CV inside train only -------------
    cv_rows, delta_rows = [], []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        base = cv_scores(presence, y, train, operator, 0)
        for k in range(0, args.max_k + 1):
            frame = base if k == 0 else cv_scores(presence, y, train, operator, k)
            frame = frame.assign(drug=drug, k=k)
            cv_rows.append(frame)
            if k == 0:
                continue
            row = dict(drug=drug, k=k, folds=len(frame))
            for metric in ["average_precision", "f1_050", "auroc", "recall_050"]:
                d = frame[metric].to_numpy() - base[metric].to_numpy()
                row[f"d_{metric}"] = float(np.mean(d))
                row[f"mean_{metric}_k0"] = float(np.mean(base[metric]))
                row[f"mean_{metric}_k"] = float(np.mean(frame[metric]))
                if metric == "average_precision":
                    row["t_p"] = float(stats.ttest_rel(frame[metric], base[metric]).pvalue)
                    row["wilcoxon_p"] = float(stats.wilcoxon(frame[metric], base[metric]).pvalue) \
                        if np.any(d != 0) else 1.0
            delta_rows.append(row)
            print(f"  {drug} k={k}: dAP {row['d_average_precision']:+.4f} "
                  f"(k0 {row['mean_average_precision_k0']:.4f} -> {row['mean_average_precision_k']:.4f}) "
                  f"t p={row['t_p']:.2e}", flush=True)
    cv = pd.concat(cv_rows, ignore_index=True)
    cv.to_csv(OUT / "cv_folds.csv", index=False)
    delta = pd.DataFrame(delta_rows)
    for k in sorted(delta.k.unique()):
        mask = delta.k == k
        delta.loc[mask, "t_p_holm"] = holm(delta.loc[mask, "t_p"].to_numpy())
        delta.loc[mask, "wilcoxon_p_holm"] = holm(delta.loc[mask, "wilcoxon_p"].to_numpy())
    delta.to_csv(OUT / "delta_vs_k0.csv", index=False)
    print("\n" + delta[["drug", "k", "mean_average_precision_k0", "mean_average_precision_k",
                        "d_average_precision", "t_p", "t_p_holm", "d_f1_050"]].round(4).to_string(index=False),
          flush=True)
    (OUT / "graph_manifest.json").write_text(json.dumps(
        dict(n_nodes=int(adjacency.shape[0]), n_edges=int(adjacency.nnz // 2),
             operator="D^-1/2 (A+I) D^-1/2 over the fixed 810 protein graph",
             protocol=dict(repeats=REPEATS, folds=FOLDS, seed=SEED, C=1.0,
                           selection="repeated CV inside train only"),
             source_sha256={p: hashlib.sha256((DATA / p).read_bytes()).hexdigest()
                            for p in ["string_edges.csv", "gene_protein_mapping.csv", "splits.json"]}),
        indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--max-k", type=int, default=3)
    run(p.parse_args())
