"""Follow-up B: optimize reported-MIC essential agreement rather than squared loss.

Outputs concern reported numeric MIC values; original censoring flags are unavailable.
All feature selection and phenotypic cutoffs are learned within training folds.
"""
from overnight_common import *
import time
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.feature_selection import f_regression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler


def ea_decision(classes, probabilities):
    """Bayes action for loss 1{|predicted log2 MIC - observed log2 MIC| > 1}.

    Predict an integer dilution; tie-break toward the conditional mean.
    Zero-probability classes and gaps between observed dilutions are supported.
    """
    classes = np.asarray(classes, dtype=float)
    candidates = np.arange(np.floor(classes.min()), np.ceil(classes.max()) + 1)
    mass = probabilities @ (np.abs(classes[:, None] - candidates[None, :]) <= 1)
    mean = probabilities @ classes
    # Tiny tie-breaker is only applied among numerically equal maxima.
    maxima = mass.max(axis=1, keepdims=True)
    distance = np.abs(candidates[None, :] - mean[:, None])
    distance[np.abs(mass - maxima) > 1e-12] = np.inf
    return candidates[np.argmin(distance, axis=1)]


def ordinal_probabilities(xtr, ytr, xte):
    classes = np.unique(ytr)
    if len(classes) == 1:
        return classes, np.ones((len(xte), 1))
    keep = np.ptp(xtr, axis=0) > 0
    scaler = StandardScaler(with_mean=False)
    train = scaler.fit_transform(xtr[:, keep])
    test = scaler.transform(xte[:, keep])
    cdf = []
    for level in classes[:-1]:
        y = (ytr <= level).astype(int)
        model = LogisticRegression(C=1., solver="liblinear", max_iter=2000, random_state=20261017)
        model.fit(train, y)
        cdf.append(model.predict_proba(test)[:, 1])
    # Monotone rearrangement makes the separately fitted cumulative models coherent.
    cdf = np.sort(np.column_stack(cdf), axis=1)
    probabilities = np.diff(np.column_stack([np.zeros(len(xte)), cdf, np.ones(len(xte))]), axis=1)
    assert (probabilities >= -1e-10).all()
    return classes, probabilities


def run():
    dest = OUT / "mic"
    dest.mkdir(exist_ok=True)
    a, labels, markers, groups, mic = mic_data()
    xa, xm = a.to_numpy(dtype=np.float32), markers.to_numpy(dtype=np.float32)
    graph = pd.read_csv(ROOT / "results/string_pilot/network_features.csv", index_col=0).reindex(a.index).to_numpy(dtype=np.float32)
    predictions, rows = [], []
    start = time.time()
    models = ["constant_EA", "RF_regression", "RF_distribution_mean", "RF_distribution_EA", "ordinal_EA", "RF_distribution_EA_STRING"]
    for grouping in ["cluster_K100", "cluster_K200"]:
        gx = groups[grouping].to_numpy()
        for drug in mic:
            y = mic[drug].to_numpy()
            stratum = (y > np.median(y)).astype(int)
            for rep in range(2):
                pp = {name: np.full(len(y), np.nan) for name in models}
                pheno_cutoff = np.full(len(y), np.nan)
                outer = StratifiedGroupKFold(5, shuffle=True, random_state=20261017 + rep)
                for fold, (tr, te) in enumerate(outer.split(xa, stratum, gx)):
                    assert set(gx[tr]).isdisjoint(gx[te])
                    scores, _ = f_regression(xa[tr], y[tr])
                    sel = np.argsort(-np.nan_to_num(scores, nan=-np.inf), kind="stable")[:200]
                    xt = np.column_stack([xm[tr], xa[tr][:, sel]])
                    xv = np.column_stack([xm[te], xa[te][:, sel]])
                    classes, counts = np.unique(y[tr], return_counts=True)
                    constant = ea_decision(classes, (counts / counts.sum())[None, :])[0]
                    pp["constant_EA"][te] = constant
                    forest_args = dict(n_estimators=200, min_samples_leaf=2, max_features="sqrt",
                                       n_jobs=1, random_state=20261017 + rep * 5 + fold)
                    reg = RandomForestRegressor(**forest_args).fit(xt, y[tr])
                    pp["RF_regression"][te] = reg.predict(xv)
                    forest = RandomForestClassifier(**forest_args).fit(xt, y[tr])
                    probability = forest.predict_proba(xv)
                    pp["RF_distribution_mean"][te] = probability @ forest.classes_
                    pp["RF_distribution_EA"][te] = ea_decision(forest.classes_, probability)
                    cls, probability = ordinal_probabilities(xt, y[tr], xv)
                    pp["ordinal_EA"][te] = ea_decision(cls, probability)
                    forest_graph = RandomForestClassifier(**forest_args).fit(np.column_stack([xt, graph[tr]]), y[tr])
                    pp["RF_distribution_EA_STRING"][te] = ea_decision(
                        forest_graph.classes_, forest_graph.predict_proba(np.column_stack([xv, graph[te]])))
                    actual_R = labels[drug].to_numpy()[tr] == 1
                    pheno_cutoff[te] = y[tr][actual_R].min()
                for name, p in pp.items():
                    assert np.isfinite(p).all()
                    dilution = np.rint(p)
                    ea = np.abs(dilution - y) <= 1
                    row = dict(grouping=grouping, drug=drug, repeat=rep, model=name, n=len(y),
                               EA=ea.mean(), exact=(dilution == y).mean(),
                               rmse=np.sqrt(np.mean((p-y)**2)), bias=np.mean(p-y))
                    ym = labels[drug].notna().to_numpy()
                    row.update({"SR_"+k: v for k, v in metric_counts(labels.loc[ym, drug].to_numpy(), dilution[ym] >= pheno_cutoff[ym]).items()})
                    rows.append(row)
                    predictions.append(pd.DataFrame(dict(genome_id=a.index, group=gx, grouping=grouping,
                                                         drug=drug, repeat=rep, model=name, y_log2=y,
                                                         prediction_raw=p, prediction_dilution=dilution,
                                                         reported_EA=ea)))
                print(grouping, drug, rep, {r["model"]: round(r["EA"], 3) for r in rows[-len(models):]},
                      f"{time.time()-start:.0f}s", flush=True)
            pd.DataFrame(rows).to_csv(dest / "metrics.csv", index=False)
            pd.concat(predictions, ignore_index=True).to_csv(dest / "oof.csv.gz", index=False)
    json_save(dest / "config.json", dict(outer_folds=5, repeats=2, seed=20261017, trees=200,
                                         min_leaf=2, max_features="sqrt", groups=["K100", "K200"],
                                         censoring_flags_available=False, elapsed=time.time()-start,
                                         measurement="reported log2 MIC; all point predictions rounded to nearest dilution for EA"))


if __name__ == "__main__":
    run()
