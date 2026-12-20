"""The single allowed test evaluation (PLAN.md section 4).

Selection has already happened on validation; this script only reads that
ranking, evaluates the chosen rung plus the G2_wide bar on test, and stops.
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
import torch
from torch import nn

sys.path.insert(0, str(Path(__file__).resolve().parent))
import geneset_data as gd
from geneset_model import GeneSetModel, LADDER, SELECTABLE, curve_metrics, at_threshold
from run_ladder import evaluate

OUT = gd.OUT
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def main():
    table = pd.read_csv(OUT / "ladder_validation.csv")
    complete = table.groupby("rung").drug.count()
    ranking = (table[table.rung.isin(SELECTABLE)].groupby("rung").val_bce.mean()
               .loc[[r for r in SELECTABLE if complete.get(r, 0) == 5]].sort_values())
    chosen = ranking.index[0]
    rungs = [chosen] if chosen == "G2_wide" else [chosen, "G2_wide"]
    print("validation ranking:\n", ranking.round(5).to_string())
    print("chosen:", chosen, "| also evaluated as the in-code bar: G2_wide")

    data = gd.GeneSetDataset()
    splits = json.loads((gd.DATA / "splits.json").read_text())
    rows = []
    for rung in rungs:
        config = LADDER[rung]
        for drug in DRUGS:
            train, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "test"]]
            y = data.y[:, data.drugs.index(drug)].astype(np.float32)
            data.prepare(drug, train, shuffle_embedding=config["shuffle"])
            checkpoint = torch.load(OUT / "models" / f"{rung}_{drug}_best.pt", weights_only=False)
            model = GeneSetModel(data.embedding, config["use_set"], config["attention"], config["wide"])
            model.load_state_dict(checkpoint["state_dict"])
            metrics, probability = evaluate(model, data, test, y, nn.BCEWithLogitsLoss(),
                                            float(y[train].mean()))
            pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=probability)).to_csv(
                OUT / f"test_predictions_{rung}_{drug}.csv", index=False)
            flat = dict(rung=rung, drug=drug, n=metrics["n"], n_pos=metrics["n_pos"],
                        bce=metrics["bce"], auroc=metrics["auroc"],
                        average_precision=metrics["average_precision"],
                        max_probability=metrics["max_probability"])
            for key, value in metrics["at_050"].items():
                flat[f"{key}_050"] = value
            for key in ("f1", "recall", "precision"):
                flat[f"{key}_prior"] = metrics["at_prior"][key]
            rows.append(flat)
            print(rung, drug, "test F1", round(flat["f1_050"], 4),
                  "AP", round(flat["average_precision"], 4), flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "test_evaluation.csv", index=False)
    selection = dict(chosen_rung=chosen, rule="lowest mean validation BCE over 5 drugs",
                     validation_ranking={k: float(v) for k, v in ranking.items()},
                     evaluated=rungs,
                     test_mean={r: dict(f1=float(frame[frame.rung == r].f1_050.mean()),
                                        recall=float(frame[frame.rung == r].recall_050.mean()),
                                        average_precision=float(frame[frame.rung == r].average_precision.mean()),
                                        auroc=float(frame[frame.rung == r].auroc.mean()),
                                        vme=float(frame[frame.rung == r].vme_050.mean()))
                                for r in rungs},
                     reference=dict(fixed_gcn_test_f1=0.6767, native_gcn_test_f1=0.0942,
                                    lr18125_validation_ap=0.9438))
    (OUT / "TEST_SELECTION.json").write_text(json.dumps(selection, indent=2))
    print(json.dumps(selection["test_mean"], indent=2))


if __name__ == "__main__":
    main()
