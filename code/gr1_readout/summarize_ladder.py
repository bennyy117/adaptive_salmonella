"""Rebuild the ladder summary table from the per-run JSON records."""
import json
from pathlib import Path
import pandas as pd
import readout_model as rm

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"


def rows(split="validation"):
    out = []
    for path in sorted(OUT.glob("*.json")):
        r = json.loads(path.read_text())
        if "config" not in r or split not in r:
            continue
        m = r[split]
        out.append(dict(drug=r["drug"], config=r["config"], seed=r.get("seed", 42), best_epoch=r["best_epoch"],
                        n=m["n"], n_pos=m["n_pos"], bce=round(m["bce"], 4),
                        auroc=round(m["auroc"], 4) if m["auroc"] is not None else None,
                        ap=round(m["average_precision"], 4) if m["average_precision"] is not None else None,
                        f1_050=round(m["at_050"]["f1"], 4), recall_050=round(m["at_050"]["recall"], 4),
                        precision_050=round(m["at_050"]["precision"], 4),
                        vme_050=round(m["at_050"]["vme"], 4), me_050=round(m["at_050"]["me"], 4),
                        f1_prior=round(m["at_prior"]["f1"], 4), recall_prior=round(m["at_prior"]["recall"], 4),
                        tau_prior=round(r["tau_prior"], 4),
                        dead_head_units=r["diagnostics"]["units_dead_on_all_graphs"],
                        max_prob_cohort=round(r["diagnostics"]["max_probability_cohort"], 4),
                        train_f1_050=round(r["train"]["at_050"]["f1"], 4),
                        parameters=r["parameters"], seconds=round(r["elapsed_seconds"])))
    order = list(rm.LADDER)
    frame = pd.DataFrame(out)
    if frame.empty:
        return frame
    frame["rank"] = frame.config.map({k: i for i, k in enumerate(order)})
    return frame.sort_values(["drug", "rank", "seed"]).drop(columns="rank")


if __name__ == "__main__":
    for split in ["validation", "test"]:
        frame = rows(split)
        if frame.empty:
            continue
        frame.to_csv(OUT / f"ladder_{split}.csv", index=False)
        print("=== " + split + " ===")
        print(frame.to_string(index=False))
