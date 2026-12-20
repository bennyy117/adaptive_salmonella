"""Collect the ladder's validation numbers. Reads result files only."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geneset_data as gd
from geneset_model import LADDER, SELECTABLE

OUT = gd.OUT


def main():
    rows = []
    for name in LADDER:
        for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
            path = OUT / f"{name}_{drug}.json"
            if not path.exists():
                continue
            record = json.loads(path.read_text())
            if record["epochs"] != 200 or record["seed"] != 42:
                raise ValueError(f"{path} is not a 200-epoch seed-42 run")
            validation = record["validation"]
            rows.append(dict(rung=name, drug=drug, parameters=record["parameters"],
                             n_vocabulary=record["n_vocabulary"], best_epoch=record["best_epoch"],
                             val_bce=validation["bce"], val_auroc=validation["auroc"],
                             val_ap=validation["average_precision"],
                             val_f1=validation["at_050"]["f1"],
                             val_recall=validation["at_050"]["recall"],
                             val_precision=validation["at_050"]["precision"],
                             val_tp=validation["at_050"]["tp"], val_n_pos=validation["n_pos"],
                             val_vme=validation["at_050"]["vme"],
                             max_probability=validation["max_probability"],
                             attention_concentration=record["attention"].get("concentration_ratio"),
                             seconds=record["elapsed_seconds"]))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "ladder_validation.csv", index=False)
    summary = table.groupby("rung").agg(mean_val_bce=("val_bce", "mean"),
                                        mean_val_ap=("val_ap", "mean"),
                                        mean_val_f1=("val_f1", "mean"),
                                        mean_val_auroc=("val_auroc", "mean"),
                                        R_detected=("val_tp", "sum"),
                                        R_total=("val_n_pos", "sum"),
                                        drugs=("drug", "count")).sort_values("mean_val_bce")
    summary.to_csv(OUT / "ladder_summary.csv")
    print(summary.round(4).to_string())
    complete = summary[summary.drugs == 5]
    eligible = complete[complete.index.isin(SELECTABLE)]
    if len(eligible):
        print("\nselection rule (lowest mean validation BCE among selectable rungs):",
              eligible.index[0])
    print("\nexternal bars: LR 18125 columns val AP 0.9438 F1 0.8613 | "
          "fixed GCN val AP 0.7021, test F1 0.6767")


if __name__ == "__main__":
    main()
