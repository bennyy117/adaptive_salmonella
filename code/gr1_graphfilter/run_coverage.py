"""Appendix B: what does restricting the input to the 810 mapped proteins cost?

Same single logistic regression configuration and the same repeated CV inside the
training split as every other rung, applied to three feature sets: the 810 mapped
proteins the graph branch actually uses, all original accessory columns, and the
unmapped complement. No hyper-parameter search; this measures coverage, not models.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
import importlib.util

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
_rf = importlib.util.spec_from_file_location("rf", HERE / "run_filter.py")
rf = importlib.util.module_from_spec(_rf); _rf.loader.exec_module(rf)
OUT = ROOT / "results/gr1_gcn/graphfilter_20261115"
DRUGS = rf.DRUGS


def feature_sets():
    z = np.load(rf.DATA / "accessory_original.npz", allow_pickle=False)
    accessory = pd.DataFrame(z["X"], index=z["genomes"], columns=z["genes"])
    mapping = pd.read_csv(rf.DATA / "gene_protein_mapping.csv")
    mapping = mapping[mapping.status == "accepted"]
    mapped_columns = set(mapping.feature)
    graphs = np.load(rf.DATA / "graphs.npz", allow_pickle=False)
    order = list(graphs["genomes"])
    accessory = accessory.reindex(order)
    is_mapped = np.array([c in mapped_columns for c in accessory.columns])
    presence810 = np.load(rf.EXP / "presence.npy").astype(np.float64)
    full = accessory.to_numpy(dtype=np.float64)
    return {"mapped810": presence810,
            "all18125": full,
            "unmapped": full[:, ~is_mapped]}, int(is_mapped.sum()), full.shape[1]


def run():
    sets, n_mapped_columns, n_total = feature_sets()
    z = np.load(rf.DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((rf.DATA / "splits.json").read_text())
    print(f"accessory columns {n_total}; mapped to a STRING protein {n_mapped_columns}; "
          f"unmapped {n_total - n_mapped_columns}", flush=True)
    for name, matrix in sets.items():
        print(f"  {name}: {matrix.shape[1]} columns", flush=True)
    rows = []
    for drug in DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        folds = {}
        for name, matrix in sets.items():
            splitter = rf.RepeatedStratifiedKFold(n_splits=rf.FOLDS, n_repeats=rf.REPEATS,
                                                  random_state=rf.SEED)
            values = []
            for inner, held in splitter.split(train, y[train]):
                a, b = train[inner], train[held]
                values.append(rf.fit_eval(matrix[a], y[a], matrix[b], y[b], float(y[a].mean())))
            folds[name] = pd.DataFrame(values)
            print(f"  {drug} {name}: AP {folds[name].average_precision.mean():.4f} "
                  f"F1 {folds[name].f1_050.mean():.4f}", flush=True)
        for name in sets:
            base = folds["mapped810"]
            part = folds[name]
            d = part.average_precision.to_numpy() - base.average_precision.to_numpy()
            rows.append(dict(drug=drug, feature_set=name, n_columns=sets[name].shape[1],
                             mean_ap=part.average_precision.mean(),
                             mean_f1_050=part.f1_050.mean(),
                             mean_recall_050=part.recall_050.mean(),
                             mean_auroc=part.auroc.mean(),
                             d_ap_vs_mapped=d.mean(),
                             t_p=float(stats.ttest_rel(part.average_precision,
                                                       base.average_precision).pvalue)
                             if name != "mapped810" else np.nan))
    frame = pd.DataFrame(rows)
    for name in sets:
        if name == "mapped810":
            continue
        mask = frame.feature_set == name
        frame.loc[mask, "t_p_holm"] = rf.holm(frame.loc[mask, "t_p"].to_numpy())
    frame.to_csv(OUT / "coverage.csv", index=False)
    print("\n" + frame.round(4).to_string(index=False), flush=True)
    summary = frame.groupby("feature_set").agg(
        mean_ap=("mean_ap", "mean"), mean_f1=("mean_f1_050", "mean"),
        mean_d_ap=("d_ap_vs_mapped", "mean"),
        drugs_holm_sig=("t_p_holm", lambda s: int((s < .05).sum()))).reset_index()
    summary.to_csv(OUT / "coverage_summary.csv", index=False)
    print("\n" + summary.round(4).to_string(index=False), flush=True)


if __name__ == "__main__":
    run()
