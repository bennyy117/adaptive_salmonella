"""Paired, nested-threshold evaluation of a sequence-mapped STRING feature pilot.

All comparisons share samples, outer/inner splits and fixed LR hyperparameters.
Gene selection, scaling and threshold calibration see training data only.
Default: 5 drugs, 3 x 5-fold CV, random and core-SNP K100 blocked regimes,
plus 5 degree-preserving rewired-network controls. No GNN or GPU required.
"""
from __future__ import annotations

import os
# Keep this laptop experiment bounded, including numerical-library thread pools.
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(key, "1")
import argparse
import json
from pathlib import Path
import time
import warnings

import networkx as nx
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.feature_selection import chi2
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler

from string_prepare import DATA, OUT, ROOT, load_accessory

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def graph_features(node_x, graph, nodes, max_modules=20):
    """Fixed external graph; features vary only with observed gene presence.

    Per community: fraction of proteins present and fraction of edge weight
    with both endpoints present. STRING scores are confidence weights, not affinity.
    Unmapped genes remain available to every baseline.
    """
    ni = {n: i for i, n in enumerate(nodes)}
    communities = nx.community.louvain_communities(graph, weight="weight", seed=1729) if graph.number_of_edges() else []
    communities = sorted((sorted(c) for c in communities if len(c) >= 3), key=lambda c: (-len(c), c))[:max_modules]
    values, names, members = [], [], []
    for k, community in enumerate(communities):
        ids = [ni[n] for n in community]
        values.append(node_x[:, ids].mean(axis=1))
        names.append(f"module_{k:02d}_presence")
        edge_list = list(graph.subgraph(community).edges(data=True))
        weights = np.array([d["weight"] for _, _, d in edge_list])
        left = [ni[u] for u, _, _ in edge_list]
        right = [ni[v] for _, v, _ in edge_list]
        values.append(((node_x[:, left] * node_x[:, right]) @ weights) / weights.sum())
        names.append(f"module_{k:02d}_active_edges")
        members.extend(dict(module=k, string_id=n, size=len(community)) for n in community)
    if not values:
        return np.zeros((len(node_x), 0), dtype=np.float32), names, members
    return np.column_stack(values).astype(np.float32), names, members


def build_representations(a, nulls, score):
    mapping = pd.read_csv(OUT / "mapping_audit.csv")
    mapping = mapping[mapping.status == "accepted"]
    nodes = sorted(mapping.string_id.unique())
    node_x = np.column_stack([a[mapping.loc[mapping.string_id == n, "feature"]].max(axis=1).to_numpy()
                              for n in nodes]).astype(np.float32)
    edges = pd.read_csv(OUT / "string_edges.csv")
    edges = edges[(edges.combined_score >= score) & (edges.protein1 != edges.protein2)]
    g = nx.Graph()
    g.add_nodes_from(nodes)
    for r in edges.itertuples():
        g.add_edge(r.protein1, r.protein2, weight=r.combined_score / 1000)
    result = {"baseline": np.zeros((len(a), 0), np.float32), "matched_nodes": node_x}
    result["string"], names, members = graph_features(node_x, g, nodes)
    pd.DataFrame(members).merge(mapping[["string_id", "feature", "preferred_name"]], on="string_id").to_csv(
        OUT / "modules.csv", index=False)
    pd.DataFrame(result["string"], index=a.index, columns=names).to_csv(OUT / "network_features.csv")
    rows = [dict(graph="string", n_nodes=len(nodes), n_edges=g.number_of_edges(),
                 n_features=result["string"].shape[1], edge_change_fraction=0.)]
    original = {tuple(sorted(e)) for e in g.edges()}
    for seed in range(nulls):
        h = g.copy()
        count = h.number_of_edges()
        if count >= 2:
            try:
                nx.double_edge_swap(h, nswap=10 * count, max_tries=200 * count, seed=seed + 100)
            except nx.NetworkXAlgorithmError:
                # The graph remains degree-preserving after any successful swaps.
                pass
        assert dict(h.degree()) == dict(g.degree()), "Rewiring changed degrees"
        rng = np.random.default_rng(seed + 100)
        weights = [d["weight"] for _, _, d in g.edges(data=True)]
        rng.shuffle(weights)
        for (u, v), weight in zip(h.edges(), weights):
            h[u][v]["weight"] = weight
        name = f"rewired_{seed}"
        result[name], _, _ = graph_features(node_x, h, nodes)
        new = {tuple(sorted(e)) for e in h.edges()}
        rows.append(dict(graph=name, n_nodes=len(nodes), n_edges=count, n_features=result[name].shape[1],
                         edge_change_fraction=1 - len(original & new) / max(len(original), 1)))
    # Sensitivity to text-mining-only associations, using the original release evidence channels.
    evidence = [c for c in ["experimental", "database", "coexpression", "neighborhood", "fusion", "cooccurence"] if c in edges]
    strict = g.copy()
    for r in edges.to_dict("records"):
        if not any(r[c] > 0 for c in evidence):
            strict.remove_edge(r["protein1"], r["protein2"])
    result["string_nontext"], _, _ = graph_features(node_x, strict, nodes)
    rows.append(dict(graph="string_nontext", n_nodes=len(nodes), n_edges=strict.number_of_edges(),
                     n_features=result["string_nontext"].shape[1], edge_change_fraction=np.nan))
    pd.DataFrame(rows).to_csv(OUT / "graph_audit.csv", index=False)
    return result


def choose_accessory(x_train, y_train, k=200):
    scores, _ = chi2(x_train, y_train)
    scores = np.nan_to_num(scores, nan=-np.inf)
    # Stable tie-breaking by original matrix order, fitted separately in inner/outer train.
    return np.argsort(-scores, kind="stable")[:min(k, len(scores))]


def fit_prob(xtr, ytr, xte):
    if len(np.unique(ytr)) != 2:
        raise ValueError("Single-class model training fold")
    keep = np.ptp(xtr, axis=0) > 0
    if not keep.any():
        return np.full(len(xte), np.mean(ytr))
    scaler = StandardScaler(with_mean=False)
    xt = scaler.fit_transform(sparse.csr_matrix(xtr[:, keep]))
    xv = scaler.transform(sparse.csr_matrix(xte[:, keep]))
    m = LogisticRegression(C=1.0, solver="liblinear", class_weight="balanced", max_iter=2000,
                           random_state=1729, tol=1e-5)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        m.fit(xt, ytr)
    if any("converg" in str(w.message).lower() for w in caught):
        raise RuntimeError("LR failed to converge")
    return m.predict_proba(xv)[:, 1]


def best_threshold(y, p):
    # No access to outer labels. Fixed candidate grid shared by all representations.
    candidates = np.unique(np.r_[.5, np.linspace(.01, .99, 99), p])
    pred = p[None, :] >= candidates[:, None]
    tp = (pred & (y == 1)).sum(axis=1)
    fp = (pred & (y == 0)).sum(axis=1)
    fn = ((~pred) & (y == 1)).sum(axis=1)
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    tied = np.flatnonzero(f1 == f1.max())
    return float(candidates[tied[np.argmin(np.abs(candidates[tied] - .5))]])


def splitter(y, groups, n_splits, seed, blocked):
    if blocked:
        return StratifiedGroupKFold(n_splits, shuffle=True, random_state=seed).split(np.zeros(len(y)), y, groups)
    return StratifiedKFold(n_splits, shuffle=True, random_state=seed).split(np.zeros(len(y)), y)


def metrics(y, pred, prob):
    tp = ((y == 1) & (pred == 1)).sum()
    fn = ((y == 1) & (pred == 0)).sum()
    fp = ((y == 0) & (pred == 1)).sum()
    tn = ((y == 0) & (pred == 0)).sum()
    return dict(f1=2 * tp / max(2 * tp + fp + fn, 1), auprc=average_precision_score(y, prob),
                auc=roc_auc_score(y, prob), vme=fn / max(tp + fn, 1), me=fp / max(tn + fp, 1),
                bacc=.5 * (tp / max(tp + fn, 1) + tn / max(tn + fp, 1)))


def evaluate(repeats=3, nulls=5, score=700, group_col="cluster_K100"):
    a = load_accessory()
    labels = pd.read_csv(ROOT / "results/seqgraph_data/labels.csv", index_col=0)
    markers = pd.read_csv(ROOT / "results/seqgraph_data/determ_allele.csv", index_col=0)
    groups_df = pd.read_csv(ROOT / "results/seqgraph_data/lineage_clusters.csv", index_col=0)
    assert a.index.equals(labels.index) and a.index.equals(markers.index)
    assert groups_df.index.is_unique and groups_df.reindex(a.index)[group_col].notna().all()
    x = a.to_numpy(dtype=np.float32)
    marker_x = markers.to_numpy(dtype=np.float32)
    extras = build_representations(a, nulls, score)
    all_predictions, fold_rows, summary_rows = [], [], []
    begin = time.time()
    for drug in DRUGS:
        valid = labels[drug].notna().to_numpy()
        y = labels.loc[valid, drug].to_numpy(dtype=int)
        gx = groups_df.reindex(a.index).loc[valid, group_col].to_numpy()
        xa, xm = x[valid], marker_x[valid]
        ex = {k: v[valid] for k, v in extras.items()}
        ids = a.index[valid].to_numpy()
        assert set(np.unique(y)) == {0, 1}
        for regime in ("random", "lineage"):
            blocked = regime == "lineage"
            for rep in range(repeats):
                prob = {k: np.full(len(y), np.nan) for k in ex}
                pred = {k: np.full(len(y), -1, dtype=int) for k in ex}
                fold_ids = np.full(len(y), -1, dtype=int)
                for fold, (tr, te) in enumerate(splitter(y, gx, 5, 1729 + rep, blocked)):
                    if blocked:
                        assert set(gx[tr]).isdisjoint(gx[te]), "Outer lineage leakage"
                    if len(np.unique(y[tr])) != 2:
                        raise ValueError(f"{drug} {regime}: outer train has one class")
                    inner = list(splitter(y[tr], gx[tr], 3, 992 + rep * 5 + fold, blocked))
                    inner = [(tr[it], tr[iv]) for it, iv in inner
                             if len(np.unique(y[tr[it]])) == 2 and len(np.unique(y[tr[iv]])) == 2]
                    it, iv = inner[0] if inner else (None, None)
                    if blocked and inner:
                        assert set(gx[it]).isdisjoint(gx[iv]), "Inner lineage leakage"
                    selected = choose_accessory(xa[tr], y[tr])
                    base_tr = np.column_stack([xm[tr], xa[tr][:, selected]])
                    base_te = np.column_stack([xm[te], xa[te][:, selected]])
                    if inner:
                        si = choose_accessory(xa[it], y[it])
                        base_it = np.column_stack([xm[it], xa[it][:, si]])
                        base_iv = np.column_stack([xm[iv], xa[iv][:, si]])
                    for name, ext in ex.items():
                        threshold = .5
                        if inner:
                            pi = fit_prob(np.column_stack([base_it, ext[it]]), y[it], np.column_stack([base_iv, ext[iv]]))
                            threshold = best_threshold(y[iv], pi)
                        p = fit_prob(np.column_stack([base_tr, ext[tr]]), y[tr], np.column_stack([base_te, ext[te]]))
                        prob[name][te] = p
                        pred[name][te] = p >= threshold
                        fold_rows.append(dict(drug=drug, regime=regime, repeat=rep, fold=fold, model=name,
                                              n_train=len(tr), n_test=len(te), train_R=int(y[tr].sum()),
                                              test_R=int(y[te].sum()), threshold=threshold,
                                              inner_threshold_fallback=not bool(inner),
                                              group_overlap=len(set(gx[tr]) & set(gx[te])),))
                    fold_ids[te] = fold
                for name in ex:
                    assert np.isfinite(prob[name]).all() and (fold_ids >= 0).all()
                    summary_rows.append(dict(drug=drug, regime=regime, repeat=rep, model=name,
                                             n=len(y), n_R=int(y.sum()), **metrics(y, pred[name], prob[name])))
                    all_predictions.append(pd.DataFrame(dict(genome_id=ids, drug=drug, regime=regime,
                                                              repeat=rep, fold=fold_ids, model=name,
                                                              group=gx, y=y, probability=prob[name], prediction=pred[name])))
                print(f"{drug} {regime} rep={rep}: baseline F1={summary_rows[-len(ex)]['f1']:.3f}; "
                      f"STRING F1={next(r['f1'] for r in summary_rows[-len(ex):] if r['model']=='string'):.3f} "
                      f"({time.time()-begin:.0f}s)", flush=True)
        # Durable partial progress if the job is interrupted.
        pd.DataFrame(summary_rows).to_csv(OUT / "metrics_by_repeat.csv", index=False)
        pd.DataFrame(fold_rows).to_csv(OUT / "fold_audit.csv", index=False)
        pd.concat(all_predictions, ignore_index=True).to_csv(OUT / "oof_predictions.csv.gz", index=False)
    summary = pd.DataFrame(summary_rows).groupby(["regime", "drug", "model"])[
        ["f1", "auprc", "auc", "vme", "me", "bacc"]].agg(["mean", "std"])
    summary.columns = ["_".join(c) for c in summary.columns]
    summary.to_csv(OUT / "metrics_summary.csv")
    manifest = json.loads((OUT / "manifest.json").read_text())
    manifest["evaluation"] = dict(drugs=DRUGS, repeats=repeats, outer_folds=5, inner_folds=3,
                                  threshold="F1 on first valid inner validation fold; refit on outer train",
                                  model="LR C=1 balanced liblinear", base_features="71 determinants + train-selected chi2 top200 accessory",
                                  group_column=group_col, score=score, null_graphs=nulls,
                                  split_seed=1729, elapsed_seconds=round(time.time()-begin, 1),
                                  largest_group=int(groups_df[group_col].value_counts().max()),
                                  single_class_test_folds=int((pd.DataFrame(fold_rows).query("model == 'baseline'")
                                                                .eval("(test_R == 0) | (test_R == n_test)")).sum()))
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))


def paired_statistics(draws=2000):
    """Paired cluster bootstrap CIs + cluster-wise prediction-swap permutation.

    Whole core-SNP groups are the unit for BOTH regimes; repeats are dependent
    predictions, never independent observations. Confidence intervals remain
    exploratory with few effective groups. Holm correction across 5 drugs for
    each regime/comparator, not across repeated folds.
    """
    df = pd.read_csv(OUT / "oof_predictions.csv.gz")
    comparisons = ["baseline", "matched_nodes"] + sorted(n for n in df.model.unique() if n.startswith("rewired_"))
    rows = []
    rng = np.random.default_rng(20261017)
    for regime in df.regime.unique():
        for drug in DRUGS:
            part = df[(df.regime == regime) & (df.drug == drug)]
            s = part[part.model == "string"].sort_values(["repeat", "genome_id"])
            gids = sorted(s.group.unique())
            # Aggregated TP/FP/FN contributions per group and repeat.
            def counts(frame):
                frame = frame.sort_values(["repeat", "genome_id"])
                assert np.array_equal(frame[["repeat", "genome_id", "y"]].values,
                                      s[["repeat", "genome_id", "y"]].values)
                z = frame.assign(tp=((frame.y == 1) & (frame.prediction == 1)).astype(float),
                                 fp=((frame.y == 0) & (frame.prediction == 1)).astype(float),
                                 fn=((frame.y == 1) & (frame.prediction == 0)).astype(float))
                return np.stack([z[z.repeat == r].groupby("group")[["tp", "fp", "fn"]].sum().reindex(gids).to_numpy()
                                 for r in sorted(z.repeat.unique())])
            def f1(c):
                return 2 * c[..., 0] / np.maximum(2 * c[..., 0] + c[..., 1] + c[..., 2], 1)
            cs = counts(s)
            weights = rng.multinomial(len(gids), np.full(len(gids), 1 / len(gids)), size=draws)
            swaps = rng.integers(0, 2, size=(draws, len(gids)))
            for comparator in comparisons:
                cb = counts(part[part.model == comparator])
                observed = (f1(cs.sum(axis=1)) - f1(cb.sum(axis=1))).mean()
                bs_s = np.einsum("bg,rgc->brc", weights, cs)
                bs_b = np.einsum("bg,rgc->brc", weights, cb)
                valid = ((bs_s[..., 0] + bs_s[..., 2]) > 0).all(axis=1)
                bs_delta = (f1(bs_s) - f1(bs_b)).mean(axis=1)[valid]
                diff = np.einsum("bg,rgc->brc", swaps, cs-cb)
                null = (f1(cb.sum(axis=1)[None, :, :] + diff)
                        - f1(cs.sum(axis=1)[None, :, :] - diff)).mean(axis=1)
                p = (1 + np.sum(np.abs(null) >= abs(observed) - 1e-12)) / (draws + 1)
                rows.append(dict(regime=regime, drug=drug, comparator=comparator,
                                 delta_f1=observed, ci_lo=np.quantile(bs_delta, .025),
                                 ci_hi=np.quantile(bs_delta, .975), permutation_p=p,
                                 bootstrap_valid=len(bs_delta), n_groups=len(gids)))
    res = pd.DataFrame(rows)
    for _, idx in res.groupby(["regime", "comparator"]).groups.items():
        idx = list(idx)
        order = np.argsort(res.loc[idx, "permutation_p"].to_numpy())
        p = res.loc[idx, "permutation_p"].to_numpy()[order]
        adjusted = np.minimum(1, np.maximum.accumulate(p * np.arange(len(p), 0, -1)))
        for k, value in zip(order, adjusted):
            res.loc[idx[k], "holm_p"] = value
    order = np.argsort(res.permutation_p.to_numpy())
    p = res.permutation_p.to_numpy()[order]
    adjusted = np.minimum(1, np.maximum.accumulate(p * np.arange(len(p), 0, -1)))
    for k, value in zip(order, adjusted):
        res.loc[k, "holm_p_all"] = value
    res.to_csv(OUT / "paired_statistics.csv", index=False)
    print(res[res.comparator == "baseline"].round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--nulls", type=int, default=5)
    p.add_argument("--score", type=int, default=700)
    p.add_argument("--group-column", default="cluster_K100")
    p.add_argument("--stats-only", action="store_true")
    p.add_argument("--draws", type=int, default=2000)
    args = p.parse_args()
    if not args.stats_only:
        evaluate(args.repeats, args.nulls, args.score, args.group_column)
    paired_statistics(args.draws)
