"""GR1 GCN plus node identity plus AMR gene family nodes (round CL, 08/12/2026, night nineteen).

Builds on train_identity.py (round CF). Each graph gains one isolated node (self loop only) for every one of the 30
AMRFinderPlus gene families the genome carries; that node has its own identity embedding row and the three old
features set to zero before scaling. Everything else is as in round CF. train.py and train_identity.py are untouched.

  /c/Python313/python.exe code/gr1_gcn/train_identity_amr.py > results/gr1_era_20261208/cl_train_console.txt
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
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import train as T  # noqa: E402
import train_identity as TI  # noqa: E402
import cat as K  # noqa: E402

OUT = ROOT / "results/gr1_era_20261208/cl_identity_amr"
DATA = T.DATA


class Batcher:
    def __init__(self, data, ids_all, n_nodes, fam):
        self.d, self.ids_all, self.n_nodes, self.fam = data, ids_all, n_nodes, fam

    def prepare(self, train):
        self.d.prepare(train)
        mean = np.asarray(self.d.scaler["mean"]); scale = np.asarray(self.d.scaler["scale"])
        self.extra_feat = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))

    def __call__(self, indices):
        """Ma tran ke dang CSR dung thang, khong sap xep: hang cua tung do thi da theo thu tu, nut ho gene noi sau."""
        d = self.d
        feats, crow, cols, vals, ids, sizes = [], [], [], [], [], []
        eoff = noff = 0
        for i in indices:
            n0, n1 = d.node_ptr[i:i+2]; e0, e1 = d.edge_ptr[i:i+2]
            n = int(n1 - n0)
            rc = d.crow[n0+i:n1+i+1] - d.crow[n0+i]
            e_real = int(rc[-1])
            fams = np.flatnonzero(self.fam[i]); k = len(fams)
            feats.append(d.scaled_ax[n0:n1])
            crow.append(rc[:-1] + eoff); cols.append(d.columns[e0:e1] + noff); vals.append(d.values[e0:e1])
            if k:
                feats.append(self.extra_feat.repeat(k, 1))
                crow.append(eoff + e_real + np.arange(k)); cols.append(noff + n + np.arange(k))
                vals.append(np.ones(k, dtype=np.float32))
            ids.append(self.ids_all[n0:n1]); ids.append(torch.from_numpy((self.n_nodes + fams).astype(np.int64)))
            sizes.append(n + k); eoff += e_real + k; noff += n + k
        crow.append(np.array([eoff]))
        adj = torch.sparse_csr_tensor(torch.from_numpy(np.concatenate(crow).astype(np.int64)),
                                      torch.from_numpy(np.concatenate(cols).astype(np.int64)),
                                      torch.from_numpy(np.concatenate(vals).astype(np.float32)), size=(noff, noff))
        return torch.cat(feats), adj, sizes, torch.cat(ids)

    def coo(self, indices):
        """Ban COO cu, chi de doi chieu ban CSR."""
        d = self.d
        rows, cols, vals = [], [], []
        off = 0
        for i in indices:
            n0, n1 = d.node_ptr[i:i+2]; e0, e1 = d.edge_ptr[i:i+2]
            n = int(n1 - n0)
            crow = d.crow[n0+i:n1+i+1] - d.crow[n0+i]
            rows.append(np.repeat(np.arange(n), np.diff(crow)) + off); cols.append(d.columns[e0:e1] + off); vals.append(d.values[e0:e1])
            k = int(self.fam[i].sum())
            if k:
                diag = np.arange(n, n + k) + off
                rows.append(diag); cols.append(diag); vals.append(np.ones(k, dtype=np.float32))
            off += n + k
        idx = torch.from_numpy(np.vstack([np.concatenate(rows), np.concatenate(cols)]).astype(np.int64))
        return torch.sparse_coo_tensor(idx, torch.from_numpy(np.concatenate(vals).astype(np.float32)), (off, off)).coalesce()


def inference(model, batcher, indices, y, loss):
    total, preds = 0., []
    model.eval()
    with torch.no_grad():
        for start in range(0, len(indices), 32):
            ix = indices[start:start+32]
            p = model(*batcher(ix))
            total += loss(p, torch.from_numpy(y[ix].astype(np.float32))).item()*len(ix)
            preds.extend(p.numpy())
    return total/len(indices), np.asarray(preds)


def run(args):
    torch.set_num_threads(args.threads); torch.set_num_interop_threads(1)
    out = Path(args.out) if args.out else OUT
    out.mkdir(parents=True, exist_ok=True)
    data = T.GraphDataset()
    ids_all, n_nodes = TI.node_ids(data)
    Xfam, _, _, _ = K.load_internal()
    fam = (Xfam.reindex(data.ids).to_numpy() > 0)
    assert not np.isnan(Xfam.reindex(data.ids).to_numpy().astype(float)).any()
    print(f"nut protein {n_nodes}, ho gene {fam.shape[1]}, trung binh ho moi bo gen {fam.sum(1).mean():.2f}", flush=True)
    B = Batcher(data, ids_all, n_nodes, fam)
    sp = Path(args.splits) if args.splits else DATA / "splits.json"
    if not sp.is_absolute():
        sp = ROOT / sp
    splits = json.loads(sp.read_text())
    for drug in args.drugs:
        if (out / f"{drug}_test_predictions.csv").exists() and not args.force:
            print(drug, "da xong", flush=True); continue
        random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        B.prepare(train)
        y = data.y[:, list(data.drugs).index(drug)]
        crit = nn.BCEWithLogitsLoss()
        model = TI.GR1Identity(n_nodes + fam.shape[1])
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
                loss = crit(model(*B(ix)), torch.from_numpy(y[ix].astype(np.float32)))
                loss.backward(); opt.step()
            vl, _ = inference(model, B, val, y, crit)
            if vl < best:
                best, best_ep, best_state = vl, ep, copy.deepcopy(model.state_dict())
            if ep == 1 or ep % 20 == 0:
                print(drug, ep, "val", round(vl, 5), "best", best_ep, f"{time.time()-t0:.0f}s", flush=True)
        model.load_state_dict(best_state)
        _, pr = inference(model, B, test, y, crit)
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
    ap.add_argument("--splits", default="")                   # them dem thu hai muoi hai (dot DF); rong: phep chia da cong bo
    run(ap.parse_args())
