"""GR1 GCN voi CHI cac nut ho gene (dem thu hai muoi hai, dot CX, CZ, DA).

Giu dung kien truc cua train_identity_amr.py (dot CL) va bo toan bo 810 nut protein cung moi canh STRING.
Moi bo gen thanh mot do thi gom k nut co lap (chi tu vong), k la so ho gene AMRFinderPlus no mang trong 30 ho.
Dac trung ba chieu cua nut ho gene va bang nhung dinh danh giu nguyen nhu dot CL, nen hai ban chi khac nhau o
chuyen co hay khong co nut protein. Bo gen khong mang ho nao (k = 0) duoc gop bang vector khong, tuc mo hinh
cho moi bo gen nhu the cung mot diem; luat chot truoc, viet o PREREGISTRATION_CX.md.

  /c/Python313/python.exe code/gr1_gcn/train_families.py --out results/gr1_era_20261209/cx_ho_gene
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
import train as T            # noqa: E402
import train_identity as TI  # noqa: E402
import cat as K              # noqa: E402

DATA = T.DATA
DIM = 128


class FamModel(TI.GR1Identity):
    """Chi doi phep gop: bo gen khong co nut nao thi gop ra vector khong thay vi NaN.

    pool "sum" (them dem thu hai muoi hai, dot DG) gop bang tong thay vi trung binh; mac dinh giu "mean".
    """

    def __init__(self, n_nodes, pool="mean"):
        super().__init__(n_nodes)
        self.pool = pool

    def forward(self, normalized_ax, adjacency, sizes, ids):
        if sum(sizes) == 0:
            return self.head(torch.zeros(len(sizes), DIM)).squeeze(-1)
        h = torch.relu(normalized_ax @ self.w1 + torch.sparse.mm(adjacency, self.e(ids)) @ self.w1e + self.b1)
        h = torch.relu(torch.sparse.mm(adjacency, h) @ self.w2 + self.b2)
        parts = torch.split(h, sizes)
        zero = torch.zeros(DIM)
        gop = (lambda q: q.sum(dim=0)) if getattr(self, "pool", "mean") == "sum" else (lambda q: q.mean(dim=0))
        return self.head(torch.stack([gop(p) if p.shape[0] else zero for p in parts])).squeeze(-1)


class FamBatcher:
    """Do thi chi gom nut ho gene: k nut co lap, tu vong trong so 1."""

    def __init__(self, fam, n_nodes, extra_feat):
        self.fam, self.n_nodes, self.extra = fam, n_nodes, extra_feat

    def __call__(self, indices):
        feats, crow, cols, ids, sizes = [], [], [], [], []
        off = 0
        for i in indices:
            f = np.flatnonzero(self.fam[i]); k = len(f)
            if k:
                feats.append(self.extra.repeat(k, 1))
                crow.append(off + np.arange(k)); cols.append(off + np.arange(k))
                ids.append(torch.from_numpy((self.n_nodes + f).astype(np.int64)))
            sizes.append(k); off += k
        if off == 0:
            return torch.zeros(0, 3), None, sizes, torch.zeros(0, dtype=torch.int64)
        crow.append(np.array([off]))
        adj = torch.sparse_csr_tensor(torch.from_numpy(np.concatenate(crow).astype(np.int64)),
                                      torch.from_numpy(np.concatenate(cols).astype(np.int64)),
                                      torch.ones(off), size=(off, off))
        return torch.cat(feats), adj, sizes, torch.cat(ids)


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


def predict(model, batcher, n):
    out = []
    model.eval()
    with torch.no_grad():
        for start in range(0, n, 32):
            out.extend(model(*batcher(np.arange(start, min(start+32, n)))).numpy())
    return np.asarray(out)


def run(args):
    torch.set_num_threads(args.threads); torch.set_num_interop_threads(1)
    out = Path(args.out)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=True)
    data = T.GraphDataset()
    _, n_nodes = TI.node_ids(data)
    if args.features == "allele":                      # them dem thu hai muoi tu (dot DR)
        sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
        import allele as AL                             # noqa: E402
        Xfam = AL.load()[0]
        raw = Xfam.reindex(data.ids).to_numpy().astype(float)
        assert not np.isnan(raw).any(), "co bo gen khong co trong ma tran allele"
    else:
        Xfam, _, _, _ = K.load_internal()
        raw = Xfam.reindex(data.ids).to_numpy().astype(float)
        assert not np.isnan(raw).any()
    fam = raw > 0
    Xe = Ye = sv = None
    if args.external:
        Xe, Ye, sv = K.load_external()
        if args.features == "allele":
            Xe2 = Xfam.reindex(Xe.index)          # ma tran allele co ca hai cohort, lay dung khoa ngoai
            assert not Xe2.isna().to_numpy().any()
            fam_e = Xe2.to_numpy() > 0
        else:
            fam_e = Xe.to_numpy() > 0
            assert list(Xe.columns) == list(Xfam.columns)
    print(f"nut protein bo het ({n_nodes} ho co the), ho gene {fam.shape[1]}, trung binh moi bo gen {fam.sum(1).mean():.2f}, "
          f"bo gen khong ho nao {int((fam.sum(1) == 0).sum())}", flush=True)
    sp_path = Path(args.splits) if args.splits else DATA / "splits.json"
    if not sp_path.is_absolute():
        sp_path = ROOT / sp_path
    splits = json.loads(sp_path.read_text())
    for drug in args.drugs:
        tag = f"{drug}_test_predictions.csv"
        if (out / tag).exists() and not args.force:
            print(drug, "da xong", flush=True); continue
        random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        if args.ntrain and args.ntrain < len(train):
            train = np.sort(np.random.default_rng(args.seed).choice(train, args.ntrain, replace=False))
        data.prepare(train)                      # thang do van khop tu nut protein cua tap huan luyen, nhu dot CL
        mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
        extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
        B = FamBatcher(fam, n_nodes, extra)
        y = data.y[:, list(data.drugs).index(drug)]
        crit = nn.BCEWithLogitsLoss()
        model = FamModel(n_nodes + fam.shape[1], pool=args.pool)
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
            if ep == 1 or ep % 50 == 0:
                print(drug, ep, "val", round(vl, 5), "best", best_ep, f"{time.time()-t0:.0f}s", flush=True)
        model.load_state_dict(best_state)
        _, pr = inference(model, B, test, y, crit)
        prob = 1/(1+np.exp(-pr))
        m = T.classification_metrics(y[test], prob)
        pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=prob)).to_csv(out / tag, index=False)
        m.update(drug=drug, best_epoch=best_ep, best_val_loss=best, seconds=time.time()-t0,
                 n_train=int(len(train)), seed=args.seed)
        (out / f"{drug}_metrics.json").write_text(json.dumps(m, indent=2))
        torch.save(dict(state_dict=best_state, epoch=best_ep, val_loss=best), out / f"{drug}_best.pt")
        if args.external:
            Be = FamBatcher(fam_e, n_nodes, extra)
            pe = 1/(1+np.exp(-predict(model, Be, len(Xe))))
            pd.DataFrame(dict(key=Xe.index, serovar=sv.to_numpy(), y=Ye[drug].to_numpy(), probability=pe)) \
                .to_csv(out / f"{drug}_external_predictions.csv", index=False)
        print("XONG", drug, json.dumps({k: m[k] for k in ("auroc", "f1", "best_epoch")}), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="+", default=["AMP", "AUG", "AXO", "CHL", "FOX"])
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--ntrain", type=int, default=0)
    ap.add_argument("--external", action="store_true")
    ap.add_argument("--pool", default="mean", choices=["mean", "sum"])   # them dem thu hai muoi hai (dot DG)
    ap.add_argument("--features", default="family", choices=["family", "allele"])   # them dem thu hai muoi tu (dot DR)
    ap.add_argument("--splits", default="")               # rong: phep chia da cong bo (dot DC dua phep chia khac vao)
    ap.add_argument("--out", required=True)
    run(ap.parse_args())
