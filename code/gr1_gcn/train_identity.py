"""GR1 GCN plus a learned node identity embedding (round CF, 08/12/2026, night nineteen).

Copy of train.py with one change: layer one also aggregates a 16 dimensional learned embedding of each node's
protein identity through the same normalized adjacency. Everything else is kept: layer two, mean pooling, head,
Adam 0.001, batch 32, 200 epochs, seed 42, the published split, checkpoint by validation loss. train.py is untouched.
Node identities are rebuilt in prepare_graphs.py order and checked against the stored protein length feature.

  /c/Python313/python.exe code/gr1_gcn/train_identity.py > results/gr1_era_20261208/cf_train_console.txt
"""
from pathlib import Path
import argparse
import copy
import json
import random
import sys
import time
import numpy as np
import pandas as pd
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_gcn"))
import train as T  # noqa: E402

OUT = ROOT / "results/gr1_era_20261208/cf_identity"
DATA = T.DATA
EMB = 16


def node_ids(data):
    z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    a = pd.DataFrame(z["X"], index=z["genomes"], columns=z["genes"])
    mp = pd.read_csv(DATA / "gene_protein_mapping.csv"); mp = mp[mp.status == "accepted"]
    nodes = sorted(mp.string_id.unique())
    pres = np.column_stack([a[mp.loc[mp.string_id == nd, "feature"]].max(axis=1) for nd in nodes]).astype(bool)
    ids = np.concatenate([np.flatnonzero(pres[i]) for i in range(len(pres))])
    assert len(ids) == len(data.x), "so nut dung lai khong khop"
    info = pd.read_csv(DATA / "string_protein_info.txt.gz", sep="\t", index_col=0)
    sizes = info.reindex(nodes).protein_size.to_numpy(dtype=np.float32)
    assert np.allclose(sizes[ids], data.x[:, 2]), "dinh danh dung lai khong khop do dai protein da luu"
    return torch.from_numpy(ids.astype(np.int64)), len(nodes)


class GR1Identity(nn.Module):
    def __init__(self, n_nodes):
        super().__init__()
        self.w1 = nn.Parameter(torch.empty(3, 128))
        self.e = nn.Embedding(n_nodes, EMB)
        self.w1e = nn.Parameter(torch.empty(EMB, 128))
        self.b1 = nn.Parameter(torch.zeros(128))
        self.w2 = nn.Parameter(torch.empty(128, 128))
        self.b2 = nn.Parameter(torch.zeros(128))
        for w in (self.w1, self.w1e, self.w2):
            nn.init.xavier_uniform_(w)
        self.head = nn.Sequential(nn.Linear(128, 64), nn.ReLU(), nn.Dropout(.3), nn.Linear(64, 1))

    def forward(self, normalized_ax, adjacency, sizes, ids):
        h = torch.relu(normalized_ax @ self.w1 + torch.sparse.mm(adjacency, self.e(ids)) @ self.w1e + self.b1)
        h = torch.relu(torch.sparse.mm(adjacency, h) @ self.w2 + self.b2)
        pooled = torch.stack([part.mean(dim=0) for part in torch.split(h, sizes)])
        return self.head(pooled).squeeze(-1)


def batch(data, ids_all, indices):
    feats, adj, sizes = data.batch(indices)
    ids = torch.cat([ids_all[data.node_ptr[i]:data.node_ptr[i+1]] for i in indices])
    return feats, adj, sizes, ids


def inference(model, data, ids_all, indices, y, loss):
    total, preds = 0., []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(indices), 32):
            ix = indices[start:start+32]
            p = model(*batch(data, ids_all, ix))
            total += loss(p, torch.from_numpy(y[ix].astype(np.float32))).item()*len(ix)
            preds.extend(p.numpy())
    return total/len(indices), np.asarray(preds)


def run(args):
    torch.set_num_threads(args.threads); torch.set_num_interop_threads(1)
    out = Path(args.out) if args.out else OUT
    out.mkdir(parents=True, exist_ok=True)
    data = T.GraphDataset()
    ids_all, n_nodes = node_ids(data)
    print(f"dinh danh nut dung lai: {len(ids_all)} nut, {n_nodes} protein, khop do dai protein: co", flush=True)
    splits = json.loads((DATA / "splits.json").read_text())
    for drug in args.drugs:
        if (out / f"{drug}_test_predictions.csv").exists() and not args.force:
            print(drug, "da xong", flush=True); continue
        random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        data.prepare(train)
        y = data.y[:, list(data.drugs).index(drug)]
        crit = nn.BCEWithLogitsLoss()
        model = GR1Identity(n_nodes)
        opt = torch.optim.Adam(model.parameters(), lr=.001)
        rng = np.random.default_rng(args.seed)
        best, best_ep, best_state = np.inf, None, None
        t0 = time.time()
        for ep in range(1, args.epochs+1):
            model.train()
            order = rng.permutation(train)
            for start in range(0, len(order), 32):
                ix = order[start:start+32]
                opt.zero_grad(set_to_none=True)
                loss = crit(model(*batch(data, ids_all, ix)), torch.from_numpy(y[ix].astype(np.float32)))
                loss.backward(); opt.step()
            vl, _ = inference(model, data, ids_all, val, y, crit)
            if vl < best:
                best, best_ep, best_state = vl, ep, copy.deepcopy(model.state_dict())
            if ep == 1 or ep % 20 == 0:
                print(drug, ep, "val", round(vl, 5), "best", best_ep, f"{time.time()-t0:.0f}s", flush=True)
        model.load_state_dict(best_state)
        _, pr = inference(model, data, ids_all, test, y, crit)
        prob = 1/(1+np.exp(-pr))
        m = T.classification_metrics(y[test], prob)
        pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=prob)).to_csv(out / f"{drug}_test_predictions.csv", index=False)
        m.update(drug=drug, best_epoch=best_ep, best_val_loss=best, seconds=time.time()-t0)
        (out / f"{drug}_metrics.json").write_text(json.dumps(m, indent=2))
        if args.save_model:
            torch.save(dict(state_dict=best_state, epoch=best_ep, val_loss=best), out / f"{drug}_best.pt")
        print("XONG", drug, json.dumps({k: m[k] for k in ("auroc", "f1", "best_epoch")}), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="+", default=["AMP", "AUG", "AXO", "CHL", "FOX"])
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--seed", type=int, default=42)          # them dem thu hai muoi; mac dinh giu dung lan chay goc
    ap.add_argument("--out", default="")                     # rong: thu muc goc cua script
    ap.add_argument("--save-model", action="store_true")      # luu checkpoint tot nhat (dot CV can)
    run(ap.parse_args())
