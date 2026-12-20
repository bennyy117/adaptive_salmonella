"""Follow-up A: nested C/graph-block shrinkage with a baseline fallback gate.

Exploratory, frozen grids. It is not an independent confirmation of the first pilot.
All tuning/thresholding uses complete inner OOF. Outer lineage test stays untouched.
"""
from overnight_common import *
import time
from scipy import sparse
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import average_precision_score
from string_evaluate import build_representations, choose_accessory, best_threshold
import string_evaluate as original_pilot
import shutil

CS = [.01, .1, 1.]
WEIGHTS = [.05, .2, 1.]
MARGIN = .01


def scaled(base_train, extra_train, base_test, extra_test):
    values = []
    for x, z in [(base_train, base_test), (extra_train, extra_test)]:
        keep = np.ptp(x, axis=0) > 0
        if not keep.any():
            values.append((sparse.csr_matrix((len(x), 0)), sparse.csr_matrix((len(z), 0))))
        else:
            s = StandardScaler(with_mean=False)
            values.append((s.fit_transform(sparse.csr_matrix(x[:, keep])), s.transform(sparse.csr_matrix(z[:, keep]))))
    return values


def predict(prepared, y, c, weight):
    (bt, bv), (et, ev) = prepared
    xtr = sparse.hstack([bt, et * weight], format="csr") if weight else bt
    xte = sparse.hstack([bv, ev * weight], format="csr") if weight else bv
    model = LogisticRegression(C=c, solver="liblinear", max_iter=3000, tol=1e-5,
                               class_weight="balanced", random_state=20261017)
    model.fit(xtr, y)
    return model.predict_proba(xte)[:, 1]


def run():
    dest = OUT / "string_nested"
    dest.mkdir(exist_ok=True)
    a, labels, markers, groups = source_data()
    # Reuse the frozen, original STRING mapping/graphs; save and verify the
    # original feature table rather than running a different mapping search.
    original_out = original_pilot.OUT
    for filename in ["mapping_audit.csv", "string_edges.csv"]:
        shutil.copyfile(original_out / filename, dest / filename)
    original_pilot.OUT = dest
    try:
        extras = build_representations(a, 1, 700)
    finally:
        original_pilot.OUT = original_out
    ex_all = {"string": extras["string"], "rewired": extras["rewired_0"]}
    x, marker = a.to_numpy(dtype=np.float32), markers.to_numpy(dtype=np.float32)
    predictions, choices, metrics = [], [], []
    start = time.time()
    for group_col in ["cluster_K100", "cluster_K200"]:
        for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
            mask = labels[drug].notna().to_numpy()
            y = labels.loc[mask, drug].to_numpy(dtype=int)
            xa, xm = x[mask], marker[mask]
            gx = groups.loc[mask, group_col].to_numpy()
            ids = a.index[mask].to_numpy()
            for rep in range(2):
                hp = {name: np.full(len(y), -1) for name in ["baseline_tuned", "string_gated", "rewired_gated"]}
                pp = {name: np.full(len(y), np.nan) for name in hp}
                outer = StratifiedGroupKFold(5, shuffle=True, random_state=20261017 + rep)
                for fold, (tr, te) in enumerate(outer.split(xa, y, gx)):
                    assert set(gx[tr]).isdisjoint(gx[te])
                    inner = StratifiedGroupKFold(3, shuffle=True, random_state=500 + fold + rep * 5)
                    prepared = {name: [] for name in ex_all}
                    for it0, iv0 in inner.split(xa[tr], y[tr], gx[tr]):
                        it, iv = tr[it0], tr[iv0]
                        assert set(gx[it]).isdisjoint(gx[iv])
                        assert len(np.unique(y[it])) == 2
                        sel = choose_accessory(xa[it], y[it])
                        bt = np.column_stack([xm[it], xa[it][:, sel]])
                        bv = np.column_stack([xm[iv], xa[iv][:, sel]])
                        for name, extra in ex_all.items():
                            ext = extra[mask]
                            prepared[name].append((it0, iv0, scaled(bt, ext[it], bv, ext[iv])))
                    def score_candidate(name, c, w):
                        pr = np.full(len(tr), np.nan)
                        for it0, iv0, data in prepared[name]:
                            pr[iv0] = predict(data, y[tr[it0]], c, w)
                        assert np.isfinite(pr).all()
                        threshold = best_threshold(y[tr], pr)
                        return metric_counts(y[tr], pr >= threshold)["f1"], threshold
                    base = []
                    for c in CS:
                        f, t = score_candidate("string", c, 0.)
                        base.append((f, c, 0., t))
                    # Deterministic ties prefer stronger regularization, lower graph weight.
                    base_best = max(base, key=lambda v: (round(v[0], 10), -v[1]))
                    selected = {"baseline_tuned": ("string", base_best)}
                    for graph_name in ex_all:
                        trials = []
                        for c in CS:
                            for w in WEIGHTS:
                                f, t = score_candidate(graph_name, c, w)
                                trials.append((f, c, w, t))
                        best = max(trials, key=lambda v: (round(v[0], 10), -v[2], -v[1]))
                        if best[0] < base_best[0] + MARGIN:
                            best = base_best
                        selected[graph_name + "_gated"] = (graph_name, best)
                    sel = choose_accessory(xa[tr], y[tr])
                    bt = np.column_stack([xm[tr], xa[tr][:, sel]])
                    bv = np.column_stack([xm[te], xa[te][:, sel]])
                    for model, (name, (f, c, w, t)) in selected.items():
                        ext = ex_all[name][mask]
                        pr = predict(scaled(bt, ext[tr], bv, ext[te]), y[tr], c, w)
                        pp[model][te], hp[model][te] = pr, pr >= t
                        choices.append(dict(grouping=group_col, drug=drug, repeat=rep, fold=fold,
                                            model=model, C=c, graph_weight=w, threshold=t, inner_f1=f,
                                            inner_baseline_f1=base_best[0], group_overlap=0))
                for name in hp:
                    assert np.isfinite(pp[name]).all() and (hp[name] >= 0).all()
                    scores = metric_counts(y, hp[name])
                    scores["auprc"] = average_precision_score(y, pp[name])
                    metrics.append(dict(grouping=group_col, drug=drug, repeat=rep, model=name, **scores))
                    predictions.append(pd.DataFrame(dict(grouping=group_col, drug=drug, repeat=rep,
                                                         model=name, genome_id=ids, group=gx, y=y,
                                                         probability=pp[name], prediction=hp[name])))
                print(group_col, drug, rep, {n: round(metric_counts(y, hp[n])["f1"], 3) for n in hp},
                      f"{time.time()-start:.0f}s", flush=True)
            pd.DataFrame(metrics).to_csv(dest / "metrics.csv", index=False)
            pd.DataFrame(choices).to_csv(dest / "choices.csv", index=False)
            pd.concat(predictions, ignore_index=True).to_csv(dest / "oof.csv.gz", index=False)
    json_save(dest / "config.json", dict(C=CS, weights=WEIGHTS, gate_margin=MARGIN, inner_folds=3,
                                         outer_folds=5, repeats=2, groupings=["cluster_K100", "cluster_K200"],
                                         seed=20261017, elapsed=time.time()-start))


if __name__ == "__main__":
    run()
