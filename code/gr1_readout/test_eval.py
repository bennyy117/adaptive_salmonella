"""The single test evaluation allowed by the frozen plan.

The plan selects the configuration with the lowest mean validation BCE over the
five drugs and evaluates it on test exactly once. The native rung is evaluated
alongside it only because its test numbers are already published in
results/gr1_gcn, so this adds no new look at the test split for it.
"""
import json
import numpy as np
import pandas as pd
import torch
from torch import nn
import readout_model as rm
from run_ladder import evaluate

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"


def mean_val_bce(rung):
    return float(np.mean([json.loads((OUT / f"{rung}_{d}.json").read_text())["validation"]["bce"]
                          for d in rm.DRUGS]))


def run():
    torch.set_num_threads(2)
    ranking = sorted(rm.LADDER, key=mean_val_bce)
    chosen = ranking[0]
    print("mean validation BCE per rung:")
    for rung in ranking:
        print(f"  {rung:14s} {mean_val_bce(rung):.4f}")
    print(f"selected by the frozen rule: {chosen}\n")
    data = rm.ReadoutDataset()
    splits = json.loads((rm.DATA / "splits.json").read_text())
    criterion = nn.BCEWithLogitsLoss()
    rows = []
    for rung in ["M0_native", chosen]:
        moments, normalize, weight_mode, use_edges = rm.LADDER[rung]
        for drug in rm.DRUGS:
            train = np.asarray(splits[drug]["train"], dtype=int)
            test = np.asarray(splits[drug]["test"], dtype=int)
            y = data.y[:, list(data.drugs).index(drug)]
            tau = float(y[train].mean())
            data.prepare(train, weight_mode=weight_mode)
            checkpoint = torch.load(OUT / "models" / f"{rung}_{drug}_best.pt", weights_only=False)
            model = rm.ReadoutGCN(moments=moments, normalize=normalize)
            model.load_state_dict(checkpoint["state_dict"])
            model.eval()
            metrics, probability = evaluate(model, data, test, y, criterion, use_edges, tau)
            rows.append(dict(rung=rung, drug=drug, n=metrics["n"], n_pos=metrics["n_pos"],
                             bce=metrics["bce"], auroc=metrics["auroc"],
                             average_precision=metrics["average_precision"],
                             f1_050=metrics["at_050"]["f1"], recall_050=metrics["at_050"]["recall"],
                             precision_050=metrics["at_050"]["precision"],
                             vme_050=metrics["at_050"]["vme"], me_050=metrics["at_050"]["me"],
                             f1_prior=metrics["at_prior"]["f1"], recall_prior=metrics["at_prior"]["recall"],
                             max_probability=metrics["max_probability"]))
            pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=probability)).to_csv(
                OUT / f"test_predictions_{rung}_{drug}.csv", index=False)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "test_evaluation.csv", index=False)
    (OUT / "TEST_SELECTION.json").write_text(json.dumps(
        dict(rule="lowest mean validation BCE over the five drugs, fixed before running",
             mean_validation_bce={r: mean_val_bce(r) for r in ranking}, selected=chosen,
             note="test evaluated once; no threshold or epoch was chosen on test"), indent=2))
    print(frame.round(4).to_string(index=False))
    for rung in ["M0_native", chosen]:
        part = frame[frame.rung == rung]
        print(f"\n{rung}: mean test F1 {part.f1_050.mean():.4f}, mean AP {part.average_precision.mean():.4f}, "
              f"mean recall {part.recall_050.mean():.4f}")


if __name__ == "__main__":
    run()
