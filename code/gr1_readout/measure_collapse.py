"""Measure the readout collapse that motivates the experiment. Reproducible.

Writes results/gr1_gcn/readout_20261114/collapse_measurements.json and prints a
table. Nothing here is a model result; it is a description of the frozen graphs
and of the already-trained native checkpoints.
"""
import json
import numpy as np
import pandas as pd
import torch
import readout_model as rm

OUT = rm.ROOT / "results/gr1_gcn/readout_20261114"


def geometry(presence, train, pairs=400, seed=0):
    n = presence.sum(axis=1)
    freq_all = presence.mean(axis=0)
    p = presence[train].mean(axis=0)
    w = p * (1 - p)
    rng = np.random.default_rng(seed)
    sample = rng.choice(len(presence), pairs, replace=False)
    sub = presence[sample]
    delta, size, delta_w, size_w = [], [], [], []
    for i in range(len(sub)):
        for j in range(i + 1, len(sub)):
            d = sub[i] ^ sub[j]
            delta.append(int(d.sum()))
            size.append(int(sub[i].sum()))
            delta_w.append(float(w[d].sum()))
            size_w.append(float(w[sub[i]].sum()))
    rho = float(np.mean(delta) / np.mean(size))
    rho_w = float(np.mean(delta_w) / np.mean(size_w))
    return dict(n_proteins=int(presence.shape[1]), n_genomes=int(presence.shape[0]),
                nodes_min=int(n.min()), nodes_median=float(np.median(n)), nodes_max=int(n.max()),
                proteins_in_all_genomes=int((freq_all == 1).sum()),
                proteins_ge_95pct=int((freq_all >= .95).sum()),
                proteins_variable_5_95pct=int(((freq_all > .05) & (freq_all < .95)).sum()),
                proteins_rare_le_5pct=int((freq_all <= .05).sum()),
                symmetric_difference_mean=float(np.mean(delta)),
                symmetric_difference_median=float(np.median(delta)),
                symmetric_difference_p95=float(np.percentile(delta, 95)),
                rho_uniform_pooling=rho, rho_weighted_pooling=rho_w,
                predicted_amplification=rho_w / rho,
                weight_share_variable=float(w[(p > .05) & (p < .95)].sum() / w.sum()),
                weight_share_near_core=float(w[p >= .95].sum() / w.sum()),
                weight_zero_nodes=int((w <= 1e-12).sum()), pairs_sampled=pairs)


def checkpoint_collapse(data, drug, train):
    checkpoint = torch.load(rm.ROOT / f"results/gr1_gcn/models/classification_{drug}_best.pt",
                            weights_only=False)
    model = rm.ReadoutGCN(moments=("mean",), normalize=False)
    model.load_state_dict(checkpoint["state_dict"])
    model.eval()
    pooled = []
    with torch.no_grad():
        for start in range(0, len(data.y), 32):
            ix = np.arange(start, min(start + 32, len(data.y)))
            pooled.append(model.pool(*data.batch(ix, use_edges=True)))
    z = torch.cat(pooled).numpy()
    mu = z[train].mean(axis=0)
    ratio = np.linalg.norm(z - mu, axis=1) / np.linalg.norm(mu)
    w1 = model.head[0].weight.detach().numpy()
    b1 = model.head[0].bias.detach().numpy()
    w2 = model.head[3].weight.detach().numpy().ravel()
    b2 = float(model.head[3].bias.detach())
    pre = z @ w1.T + b1
    active = (pre > 0).any(axis=0)
    logit = np.maximum(pre, 0) @ w2 + b2
    nodes = np.array([data.node_ptr[i + 1] - data.node_ptr[i] for i in range(len(data.y))], dtype=float)
    centred = z - z.mean(axis=0)
    design = np.c_[np.ones(len(z)), (nodes - nodes.mean()) / nodes.std()]
    fitted = design @ np.linalg.lstsq(design, centred, rcond=None)[0]
    return dict(drug=drug, pooled_norm_mu=float(np.linalg.norm(mu)),
                eps_over_mu_mean=float(ratio.mean()), eps_over_mu_p95=float(np.percentile(ratio, 95)),
                variance_explained_by_graph_size=float(1 - ((centred - fitted) ** 2).sum() / (centred ** 2).sum()),
                head_units=int(len(active)), units_dead_on_all_graphs=int((~active).sum()),
                active_units_with_positive_output_weight=int(((w2 > 0) & active).sum()),
                positive_weight_units_dead=int(((w2 > 0) & ~active).sum()),
                sigmoid_final_bias=float(1 / (1 + np.exp(-b2))),
                max_probability_cohort=float(1 / (1 + np.exp(-logit.max()))))


def run():
    torch.set_num_threads(2)
    presence = rm.presence_matrix()
    splits = json.loads((rm.DATA / "splits.json").read_text())
    data = rm.ReadoutDataset()
    out = {"geometry": geometry(presence, np.asarray(splits["AMP"]["train"], dtype=int)), "checkpoints": []}
    for drug in rm.DRUGS:
        train = np.asarray(splits[drug]["train"], dtype=int)
        data.prepare(train, weight_mode="uniform")
        out["checkpoints"].append(checkpoint_collapse(data, drug, train))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "collapse_measurements.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out["geometry"], indent=2))
    print(pd.DataFrame(out["checkpoints"]).round(4).to_string(index=False))


if __name__ == "__main__":
    run()
