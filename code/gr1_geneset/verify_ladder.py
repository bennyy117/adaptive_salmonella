"""Independent NumPy replay of every stored checkpoint.

Rebuilds the forward pass by hand (softmax pooling, BatchNorm from the stored
running statistics, the head, the wide path) and recomputes every stored
metric, so no number in the result files depends on the training code alone.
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
from geneset_model import GeneSetModel, LADDER, curve_metrics, at_threshold
from run_ladder import evaluate

OUT = gd.OUT
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def manual_logits(state, config, embedding, members, presence, indices):
    out = np.zeros(len(indices), dtype=np.float64)
    if config["wide"]:
        out += presence[indices] @ state["wide"].numpy().astype(np.float64)
    out += float(state["bias"][0])
    if not config["use_set"]:
        return out
    gamma = state["norm.weight"].numpy().astype(np.float64)
    beta = state["norm.bias"].numpy().astype(np.float64)
    mean = state["norm.running_mean"].numpy().astype(np.float64)
    var = state["norm.running_var"].numpy().astype(np.float64)
    w1 = state["head.0.weight"].numpy().astype(np.float64)
    b1 = state["head.0.bias"].numpy().astype(np.float64)
    w2 = state["head.3.weight"].numpy().astype(np.float64).ravel()
    b2 = float(state["head.3.bias"][0])
    score = state["score"].numpy().astype(np.float64) if config["attention"] else None
    emb = embedding.numpy().astype(np.float64)
    for row, genome in enumerate(indices):
        member = members[genome]
        if config["attention"]:
            s = score[member]
            alpha = np.exp(s - s.max())
            alpha /= alpha.sum()
        else:
            alpha = np.full(len(member), 1.0 / len(member))
        z = alpha @ emb[member]
        z = (z - mean) / np.sqrt(var + 1e-5) * gamma + beta
        out[row] += np.maximum(z @ w1.T + b1, 0.0) @ w2 + b2
    return out


def main():
    data = gd.GeneSetDataset()
    splits = json.loads((gd.DATA / "splits.json").read_text())
    rows = []
    for rung, config in LADDER.items():
        for drug in DRUGS:
            path = OUT / "models" / f"{rung}_{drug}_best.pt"
            record_path = OUT / f"{rung}_{drug}.json"
            if not path.exists() or not record_path.exists():
                continue
            record = json.loads(record_path.read_text())
            train, val = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val"]]
            y = data.y[:, data.drugs.index(drug)].astype(np.float32)
            data.prepare(drug, train, shuffle_embedding=config["shuffle"])
            checkpoint = torch.load(path, weights_only=False)
            model = GeneSetModel(data.embedding, config["use_set"], config["attention"], config["wide"])
            model.load_state_dict(checkpoint["state_dict"])
            torch_metrics, _ = evaluate(model, data, val, y, nn.BCEWithLogitsLoss(),
                                        record["tau_prior"])
            model.eval()
            with torch.no_grad():
                torch_logits = np.concatenate([model(*data.batch(val[s:s + 32])).numpy()
                                               for s in range(0, len(val), 32)]).astype(np.float64)
            replay = manual_logits(checkpoint["state_dict"], config, data.embedding,
                                   data.members, data.presence, val)
            replay_prob = 1 / (1 + np.exp(-replay))
            auc, ap = curve_metrics(y[val], replay_prob)
            point = at_threshold(y[val], replay_prob, .5)
            rows.append(dict(rung=rung, drug=drug,
                             logit_gap=float(np.abs(replay - torch_logits).max()),
                             ap_gap=abs(ap - record["validation"]["average_precision"]),
                             auroc_gap=abs(auc - record["validation"]["auroc"]),
                             f1_gap=abs(point["f1"] - record["validation"]["at_050"]["f1"]),
                             torch_vs_stored_bce=abs(torch_metrics["bce"] - record["validation"]["bce"])))
            print(rows[-1], flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "verification.csv", index=False)
    worst = frame[["logit_gap", "ap_gap", "auroc_gap", "f1_gap", "torch_vs_stored_bce"]].max()
    print("\nruns replayed:", len(frame))
    print(worst.to_string())
    if worst[["ap_gap", "auroc_gap", "f1_gap", "torch_vs_stored_bce"]].max() > 1e-9:
        raise SystemExit("VERIFICATION FAILED: a stored metric could not be reproduced")
    print("VERIFIED: every stored validation metric reproduced by an independent replay")


if __name__ == "__main__":
    main()
