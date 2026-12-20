"""Independent replay of every finished ladder run.

For each saved checkpoint this recomputes the readout, the batch-norm affine map
and the head in plain NumPy, compares the logits against the torch forward pass,
then recomputes the reported validation metrics from scratch. Fails loudly.
"""
import json
import numpy as np
import pandas as pd
import torch
from torch import nn
import readout_model as rm
from run_ladder import at_threshold, curve_metrics, evaluate

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"


def numpy_logits(checkpoint, data, indices, use_edges, moments):
    state = checkpoint["state_dict"]
    w1, b1 = state["w1"].numpy(), state["b1"].numpy()
    w2, b2 = state["w2"].numpy(), state["b2"].numpy()
    logits = []
    for i in indices:
        ax, adj, sizes, weights = data.batch([i], use_edges=use_edges)
        h = np.maximum(ax.numpy() @ w1 + b1, 0)
        h = np.maximum(adj.to_dense().numpy() @ h @ w2 + b2, 0)
        w = weights.numpy()
        pieces = []
        for name in moments:
            if name == "mean":
                pieces.append(h.mean(axis=0))
            elif name == "std":
                pieces.append(h.std(axis=0))
            elif name == "max":
                pieces.append(h.max(axis=0))
            elif name == "wmean":
                pieces.append((w[:, None] * h).sum(axis=0) / w.sum())
            elif name == "wstd":
                centre = (w[:, None] * h).sum(axis=0) / w.sum()
                pieces.append(np.sqrt((w[:, None] * (h - centre) ** 2).sum(axis=0) / w.sum() + 1e-6))
        pooled = np.concatenate(pieces)
        if "norm.weight" in state:
            mean = state["norm.running_mean"].numpy()
            var = state["norm.running_var"].numpy()
            pooled = (pooled - mean) / np.sqrt(var + 1e-5) * state["norm.weight"].numpy() + state["norm.bias"].numpy()
        hidden = np.maximum(pooled @ state["head.0.weight"].numpy().T + state["head.0.bias"].numpy(), 0)
        logits.append(float(hidden @ state["head.3.weight"].numpy().ravel() + float(state["head.3.bias"])))
    return np.asarray(logits)


def run():
    torch.set_num_threads(2)
    data = rm.ReadoutDataset()
    splits = json.loads((rm.DATA / "splits.json").read_text())
    criterion = nn.BCEWithLogitsLoss()
    rows = []
    for path in sorted(OUT.glob("*.json")):
        record = json.loads(path.read_text())
        if "config" not in record:
            continue
        drug, name = record["drug"], record["config"]
        moments, normalize, weight_mode, use_edges = rm.LADDER[name]
        train = np.asarray(splits[drug]["train"], dtype=int)
        val = np.asarray(splits[drug]["val"], dtype=int)
        y = data.y[:, list(data.drugs).index(drug)]
        data.prepare(train, weight_mode=weight_mode)
        checkpoint = torch.load(OUT / "models" / f"{name}_{drug}_best.pt", weights_only=False)
        model = rm.ReadoutGCN(moments=moments, normalize=normalize)
        model.load_state_dict(checkpoint["state_dict"])
        model.eval()
        replay, _ = evaluate(model, data, val, y, criterion, use_edges, record["tau_prior"])
        stored = record["validation"]
        checks = {k: abs(replay[k] - stored[k]) for k in ["bce", "auroc", "average_precision"]}
        checks["f1_050"] = abs(replay["at_050"]["f1"] - stored["at_050"]["f1"])
        checks["f1_prior"] = abs(replay["at_prior"]["f1"] - stored["at_prior"]["f1"])
        probe = val[:8]
        with torch.no_grad():
            torch_logits = np.concatenate([model(*data.batch([i], use_edges=use_edges)).reshape(1)
                                           for i in probe])
        gap = float(np.abs(torch_logits - numpy_logits(checkpoint, data, probe, use_edges, moments)).max())
        ok = max(checks.values()) < 1e-9 and gap < 2e-4
        rows.append(dict(config=name, drug=drug, metric_max_gap=max(checks.values()),
                         numpy_vs_torch_max_logit_gap=gap, passed=bool(ok)))
        print(("PASS " if ok else "FAIL ") + f"{name}_{drug}  metrics gap {max(checks.values()):.2e}  "
              f"numpy/torch logit gap {gap:.2e}", flush=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "verification.csv", index=False)
    print(f"\n{int(frame.passed.sum())}/{len(frame)} runs replayed exactly")
    if not frame.passed.all():
        raise SystemExit("verification failed")


if __name__ == "__main__":
    run()
