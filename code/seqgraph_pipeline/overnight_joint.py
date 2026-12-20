"""Joint MIC/SR decoding to expose and avoid the +/-1-dilution objective loophole."""
from overnight_common import *
from overnight_mic import ordinal_probabilities, ea_decision
from string_evaluate import best_threshold
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.feature_selection import f_regression
import time


def constrained_ea(classes, probabilities, resistant_cutoff, probability_threshold=.5):
    classes = np.asarray(classes)
    pr = probabilities[:, classes >= resistant_cutoff].sum(axis=1)
    resistant = pr >= probability_threshold
    candidates = np.arange(np.floor(classes.min()), np.ceil(classes.max())+1)
    masses = probabilities @ (np.abs(classes[:, None]-candidates[None, :]) <= 1)
    mean = probabilities @ classes
    allowed = (candidates[None, :] >= resistant_cutoff) == resistant[:, None]
    if not allowed.any(axis=1).all():
        raise ValueError("No MIC action available on one side of resistance threshold")
    masses[~allowed] = -np.inf
    distance = np.abs(candidates[None, :]-mean[:, None])
    distance[np.abs(masses-masses.max(axis=1, keepdims=True)) > 1e-12] = np.inf
    decision = candidates[np.argmin(distance, axis=1)]
    assert np.array_equal(decision >= resistant_cutoff, resistant)
    return decision, pr


def select_matrix(x, markers, y, tr, te):
    scores, _ = f_regression(x[tr], y[tr])
    selected = np.argsort(-np.nan_to_num(scores, nan=-np.inf), kind="stable")[:200]
    return np.column_stack([markers[tr], x[tr][:, selected]]), np.column_stack([markers[te], x[te][:, selected]])


def run():
    dest = OUT / "joint_mic"
    dest.mkdir(exist_ok=True)
    a, labels, markers, groups, mic = mic_data()
    xa, xm = a.to_numpy(dtype=np.float32), markers.to_numpy(dtype=np.float32)
    metrics, predictions, audit = [], [], []
    start = time.time()
    for grouping in ["cluster_K100", "cluster_K200"]:
        gx = groups[grouping].to_numpy()
        for drug in mic:
            y = mic[drug].to_numpy()
            sy = labels[drug].to_numpy()
            stratum = (y > np.median(y)).astype(int)
            for rep in range(2):
                pp = {name: np.full(len(y), np.nan) for name in ["ordinal_MAP", "ordinal_median", "EA_joint_half", "EA_joint_innerF1"]}
                cutoffs = np.full(len(y), np.nan)
                for fold, (tr, te) in enumerate(StratifiedGroupKFold(5, shuffle=True, random_state=20261017+rep).split(xa, stratum, gx)):
                    assert set(gx[tr]).isdisjoint(gx[te])
                    cutoff = y[tr][sy[tr] == 1].min()
                    oof_pr = np.full(len(tr), np.nan)
                    for it0, iv0 in StratifiedGroupKFold(3, shuffle=True, random_state=700+rep*5+fold).split(xa[tr], stratum[tr], gx[tr]):
                        it, iv = tr[it0], tr[iv0]
                        assert set(gx[it]).isdisjoint(gx[iv])
                        bt, bv = select_matrix(xa, xm, y, it, iv)
                        cls, probability = ordinal_probabilities(bt, y[it], bv)
                        oof_pr[iv0] = probability[:, cls >= cutoff].sum(axis=1)
                    known = np.isfinite(sy[tr])
                    threshold = best_threshold(sy[tr][known].astype(int), oof_pr[known])
                    bt, bv = select_matrix(xa, xm, y, tr, te)
                    cls, probability = ordinal_probabilities(bt, y[tr], bv)
                    pp["ordinal_MAP"][te] = cls[np.argmax(probability, axis=1)]
                    pp["ordinal_median"][te] = cls[np.argmax(probability.cumsum(axis=1) >= .5, axis=1)]
                    pp["EA_joint_half"][te], _ = constrained_ea(cls, probability, cutoff, .5)
                    pp["EA_joint_innerF1"][te], _ = constrained_ea(cls, probability, cutoff, threshold)
                    cutoffs[te] = cutoff
                    audit.append(dict(grouping=grouping, drug=drug, repeat=rep, fold=fold,
                                      source_R_cutoff_log2=cutoff, inner_probability_threshold=threshold, group_overlap=0))
                for name, predicted in pp.items():
                    assert np.isfinite(predicted).all()
                    known = np.isfinite(sy)
                    scores = metric_counts(sy[known], predicted[known] >= cutoffs[known])
                    metrics.append(dict(grouping=grouping, drug=drug, repeat=rep, model=name,
                                        EA=(np.abs(predicted-y) <= 1).mean(), exact=(predicted == y).mean(),
                                        rmse=np.sqrt(np.mean((predicted-y)**2)), **{"SR_"+k: v for k, v in scores.items()}))
                    predictions.append(pd.DataFrame(dict(genome_id=a.index, group=gx, grouping=grouping,
                                                         drug=drug, repeat=rep, model=name, y_log2=y, prediction=predicted,
                                                         reported_EA=np.abs(predicted-y) <= 1, SR_y=sy,
                                                         SR_prediction=(predicted >= cutoffs).astype(int))))
                print(grouping, drug, rep, {r["model"]: (round(r["EA"], 3), round(r["SR_f1"], 3)) for r in metrics[-4:]},
                      f"{time.time()-start:.0f}s", flush=True)
            pd.DataFrame(metrics).to_csv(dest / "metrics.csv", index=False)
            pd.DataFrame(audit).to_csv(dest / "fold_audit.csv", index=False)
            pd.concat(predictions, ignore_index=True).to_csv(dest / "oof.csv.gz", index=False)
    json_save(dest / "config.json", dict(repeats=2, folds=5, inner_folds=3, seed=20261017,
                                         source_SR_cutoff="minimum MIC among R in outer training only",
                                         decoder="EA maximization constrained to probability(R) decision",
                                         experimental=True, elapsed=time.time()-start))


if __name__ == "__main__":
    run()
