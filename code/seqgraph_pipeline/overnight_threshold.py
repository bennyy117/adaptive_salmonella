"""Follow-up C: realistic random target calibration, with source-anchor safeguards.

No rejection sampling to guarantee resistant calibration isolates. Fixed label-blind
target evaluation split, and exactly the same eval genomes for every policy at a k.
"""
from overnight_common import *
import hashlib
import time
from scipy.special import expit, logit
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from string_evaluate import best_threshold
import canon


def strict_family_matrix(data, vocab=None):
    # Native folP is not interchangeable with acquired sul1/sul2/sul3.
    return canon.to_family_matrix(data.drop(columns=["folP"], errors="ignore"), vocab)


def fit_probability(x, y, target):
    keep = np.ptp(x, axis=0) > 0
    sc = StandardScaler(with_mean=False)
    xt = sc.fit_transform(x[:, keep])
    xv = sc.transform(target[:, keep])
    model = LogisticRegression(C=1., solver="liblinear", class_weight="balanced",
                               max_iter=2000, random_state=20261017)
    model.fit(xt, y)
    return model.predict_proba(xv)[:, 1]


def calibration_thresholds(y, p, source, k):
    nr, ns = int(np.sum(y == 1)), int(np.sum(y == 0))
    if nr == 0 or ns == 0:
        return {name: source for name in ["source", "free_F1", "shrunk_F1", "guard_3R3S"]}
    free = best_threshold(y, p)
    alpha = k / (k + 50.)
    shrunk = expit((1-alpha)*logit(np.clip(source, 1e-6, 1-1e-6))
                   + alpha*logit(np.clip(free, 1e-6, 1-1e-6)))
    return dict(source=source, free_F1=free, shrunk_F1=shrunk,
                guard_3R3S=free if nr >= 3 and ns >= 3 else source)


def run():
    dest = OUT / "threshold"
    dest.mkdir(exist_ok=True)
    _, labels, determinants, groups = source_data()
    root = ROOT / "results/seqgraph_data"
    external = pd.read_csv(root / "external_determ.csv", index_col=0, dtype={0: str})
    metadata = pd.read_csv(root / "external_meta.csv", index_col=0, dtype={0: str})
    phenotypes = pd.read_csv(ROOT / "results/external_labels_brothMIC.csv", index_col=0, dtype={0: str})
    assert external.index.is_unique and phenotypes.index.is_unique and metadata.index.is_unique
    source = strict_family_matrix(determinants)
    target = strict_family_matrix(external, list(source.columns))
    # A source-only vocabulary: target labels and target-only determinant families
    # have no role in fitting or representation selection.
    xt = source.to_numpy(dtype=float)
    target = target.join(metadata[["serovar", "mlst"]])
    predictions, decisions, cell_rows, metric_rows, source_rows = [], [], [], [], []
    start = time.time()
    for drug in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
        valid = labels[drug].notna().to_numpy()
        y = labels.loc[valid, drug].to_numpy(dtype=int)
        x = xt[valid]
        g = groups.loc[valid, "cluster_K100"].to_numpy()
        oof = np.full(len(y), np.nan)
        for tr, va in StratifiedGroupKFold(5, shuffle=True, random_state=20261017).split(x, y, g):
            assert set(g[tr]).isdisjoint(g[va])
            oof[va] = fit_probability(x[tr], y[tr], x[va])
        threshold = best_threshold(y, oof)
        tv = phenotypes[drug].reindex(target.index).notna() & target.serovar.notna()
        gids = target.index[tv]
        yy = phenotypes.loc[gids, drug].to_numpy(dtype=int)
        sv = target.loc[gids, "serovar"].to_numpy()
        mlst = target.loc[gids, "mlst"].to_numpy()
        probabilities = fit_probability(x, y, target.loc[gids, source.columns].to_numpy(dtype=float))
        source_rows.append(pd.DataFrame(dict(genome_id=gids, drug=drug, y=yy, serovar=sv, mlst=mlst,
                                             probability=probabilities, source_threshold=threshold)))
        eval_flags = np.array([int(hashlib.sha256((str(i)+":gr1-eval-v1").encode()).hexdigest()[:8], 16)
                               / 2**32 < .4 for i in gids])
        for k in [10, 20, 50]:
            eligible = []
            for serovar in sorted(set(sv)):
                loc = np.flatnonzero(sv == serovar)
                cal = loc[~eval_flags[loc]]
                ev = loc[eval_flags[loc]]
                if len(cal) >= k and len(ev) >= 5:
                    eligible.append((serovar, cal, ev))
            for rep in range(20):
                pooled_y, pooled_p = [], {p: [] for p in ["source", "free_F1", "shrunk_F1", "guard_3R3S"]}
                for cell, (serovar, pool, ev) in enumerate(eligible):
                    # Same permutation for all k: k=10 is a subset of k=20/50
                    # whenever that cell is eligible; no label-conditioned redraws.
                    stable = int(hashlib.sha256((drug+":"+serovar).encode()).hexdigest()[:8], 16)
                    rng = np.random.default_rng(stable + rep)
                    cal = rng.permutation(pool)[:k]
                    assert set(gids[cal]).isdisjoint(gids[ev])
                    ts = calibration_thresholds(yy[cal], probabilities[cal], threshold, k)
                    nr, ns = int(yy[cal].sum()), int((yy[cal] == 0).sum())
                    decisions.append(dict(drug=drug, serovar=serovar, k=k, repeat=rep, cal_R=nr, cal_S=ns,
                                          n_eval=len(ev), eval_R=int(yy[ev].sum()), source_threshold=threshold,
                                          free_threshold=ts["free_F1"], shrunk_threshold=ts["shrunk_F1"],
                                          guarded_threshold=ts["guard_3R3S"], guard_fallback=nr < 3 or ns < 3,
                                          one_class_calibration=nr == 0 or ns == 0,
                                          calibration_genomes=";".join(gids[cal])))
                    pooled_y.extend(yy[ev])
                    for policy, t in ts.items():
                        predicted = probabilities[ev] >= t
                        pooled_p[policy].extend(predicted)
                        cell_rows.append(dict(drug=drug, serovar=serovar, k=k, repeat=rep, policy=policy,
                                              n_eval=len(ev), **metric_counts(yy[ev], predicted)))
                        predictions.append(pd.DataFrame(dict(drug=drug, serovar=serovar, k=k, repeat=rep,
                                                             policy=policy, genome_id=gids[ev], mlst=mlst[ev],
                                                             y=yy[ev], probability=probabilities[ev],
                                                             prediction=predicted.astype(int), threshold=t)))
                if pooled_y:
                    for policy, pred in pooled_p.items():
                        metric_rows.append(dict(drug=drug, k=k, repeat=rep, policy=policy,
                                                n_eval=len(pooled_y), n_serovars=len(eligible),
                                                **metric_counts(pooled_y, pred)))
        print(drug, "n target labeled", len(yy), "source threshold", round(threshold, 4),
              f"{time.time()-start:.0f}s", flush=True)
        pd.DataFrame(metric_rows).to_csv(dest / "metrics.csv", index=False)
        pd.DataFrame(decisions).to_csv(dest / "calibration_audit.csv", index=False)
        pd.DataFrame(cell_rows).to_csv(dest / "cells.csv", index=False)
        pd.concat(predictions, ignore_index=True).to_csv(dest / "predictions.csv.gz", index=False)
        pd.concat(source_rows, ignore_index=True).to_csv(dest / "source_target_predictions.csv", index=False)
    json_save(dest / "config.json", dict(k=[10, 20, 50], repeats=20, eval_fraction=.4,
                                         eval_assignment="SHA256 genome_id:gr1-eval-v1, label-blind",
                                         shrinkage="logit threshold, alpha=k/(k+50)", guard="min 3R and 3S",
                                         source="balanced LR C1; source-only vocabulary; group-OOF threshold",
                                         dropped_native_folP=True,
                                         caveats=["Convenience target sample; not population prevalence.",
                                                  "MIC-filtered labels are the pre-existing snapshot, not re-audited raw AST.",
                                                  "Calibration/eval can share MLST; target serovars are unseen by source model.",
                                                  "k conditions may include different eligible cells; compare policies within a k.",
                                                  "Repeated calibration draws are dependent; do not treat as independent t-test samples."],
                                         elapsed=time.time()-start))


if __name__ == "__main__":
    run()
