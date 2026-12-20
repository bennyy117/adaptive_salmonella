"""Put the three models on the same validation split so the two gaps separate.

The coverage experiment measures feature sets by repeated CV inside train, and the
readout experiment reports the fixed validation split. This script evaluates the
linear models on that same validation split, so the architecture gap and the input
coverage gap can be read off one table.

One logistic regression configuration, fitted on train, evaluated once on validation.
No tuning, no test.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import importlib.util

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
_rf = importlib.util.spec_from_file_location("rf", HERE / "run_filter.py")
rf = importlib.util.module_from_spec(_rf); _rf.loader.exec_module(rf)
_rc = importlib.util.spec_from_file_location("rc", HERE / "run_coverage.py")
rc = importlib.util.module_from_spec(_rc); _rc.loader.exec_module(rc)
OUT = ROOT / "results/gr1_gcn/graphfilter_20261115"
LADDER = ROOT / "results/gr1_gcn/readout_20261114"


def run():
    sets, _, _ = rc.feature_sets()
    z = np.load(rf.DATA / "graphs.npz", allow_pickle=False)
    y_all, drugs = z["y"], list(z["drugs"])
    splits = json.loads((rf.DATA / "splits.json").read_text())
    rows = []
    for drug in rf.DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        val = np.asarray(splits[drug]["val"], dtype=int)
        y = y_all[:, drugs.index(drug)]
        tau = float(y[train].mean())
        gcn = json.loads((LADDER / f"M1_norm_{drug}.json").read_text())["validation"]
        native = json.loads((LADDER / f"M0_native_{drug}.json").read_text())["validation"]
        rows.append(dict(drug=drug, model="GCN gốc, 810 protein",
                         average_precision=native["average_precision"], f1_050=native["at_050"]["f1"],
                         recall_050=native["at_050"]["recall"], auroc=native["auroc"]))
        rows.append(dict(drug=drug, model="GCN đã sửa, 810 protein",
                         average_precision=gcn["average_precision"], f1_050=gcn["at_050"]["f1"],
                         recall_050=gcn["at_050"]["recall"], auroc=gcn["auroc"]))
        # Raw binary, no column scaling: the convention of the published 08/11 control.
        for name, label in [("mapped810", "Hồi quy logistic, 810 protein"),
                            ("all18125", "Hồi quy logistic, 18.125 cột")]:
            matrix = sets[name]
            metrics = rf.fit_eval(matrix[train], y[train], matrix[val], y[val], tau,
                                  standardise=False)
            rows.append(dict(drug=drug, model=label, average_precision=metrics["average_precision"],
                             f1_050=metrics["f1_050"], recall_050=metrics["recall_050"],
                             auroc=metrics["auroc"]))
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "same_split_comparison.csv", index=False)
    order = ["GCN gốc, 810 protein", "GCN đã sửa, 810 protein",
             "Hồi quy logistic, 810 protein", "Hồi quy logistic, 18.125 cột"]
    for metric in ["f1_050", "average_precision"]:
        view = frame.pivot(index="drug", columns="model", values=metric)[order]
        view.loc["Trung bình"] = view.mean()
        print(f"\n=== {metric} trên cùng tập validation ===")
        print(view.round(4).to_string())


if __name__ == "__main__":
    run()
