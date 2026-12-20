"""Dot DI: huan luyen ban chi co nut ho gene TREN cohort ngoai, bo mot serovar ra ngoai (dem thu hai muoi hai).

Giu dung kien truc cua train_families.py (dot CX); khac hai cho, da ghi trong PREREGISTRATION_DI.md:
  - du lieu la cohort ngoai, chia theo serovar (bo mot serovar ra lam tap kiem);
  - 100 epoch thay vi 200, vi tap huan luyen lon gap chung hai lan ruoi.
Vector dac trung ba chieu cua nut ho gene lay dung nhu CX (thang do khop tren nut protein cua tap huan luyen noi bo).

  /c/Python313/python.exe code/gr1_gcn/train_external_loso.py --drugs AMP --out results/gr1_era_20261209/di_loso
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
import train_families as TF  # noqa: E402
import cat as K              # noqa: E402

DATA = T.DATA


def run(args):
    torch.set_num_threads(args.threads); torch.set_num_interop_threads(1)
    out = ROOT / args.out
    out.mkdir(parents=True, exist_ok=True)
    data = T.GraphDataset()
    _, n_nodes = TI.node_ids(data)
    Xi, _, _, _ = K.load_internal()
    Xe, Ye, sv = K.load_external()
    assert list(Xe.columns) == list(Xi.columns)
    fam = Xe.to_numpy() > 0
    splits = json.loads((DATA / "splits.json").read_text())
    for drug in args.drugs:
        data.prepare(np.asarray(splits[drug]["train"], dtype=int))
        mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
        extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
        B = TF.FamBatcher(fam, n_nodes, extra)
        lab = Ye[drug]
        co = lab.notna().to_numpy()
        y = np.where(co, lab.to_numpy(), 0).astype(np.float32)
        for giu in args.serovars or sorted(sv.unique()):
            tag = f"{drug}_{giu}_test_predictions.csv"
            if (out / tag).exists() and not args.force:
                print(drug, giu, "da xong", flush=True); continue
            random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
            la = (sv.to_numpy() == giu)
            te = np.where(co & la)[0]
            hoc = np.where(co & ~la)[0]
            rng = np.random.default_rng(args.seed)
            perm = rng.permutation(hoc)
            nv = max(1, int(round(0.10 * len(perm))))
            val, train = perm[:nv], perm[nv:]
            crit = nn.BCEWithLogitsLoss()
            model = TF.FamModel(n_nodes + fam.shape[1])
            opt = torch.optim.Adam(model.parameters(), lr=.001)
            rng2 = np.random.default_rng(args.seed + 1)   # dong rieng cho bo ngau nhien va cat co, de thu tu batch
            if args.ntrain and args.ntrain < len(train):    # giong het dot DI
                train = np.sort(rng2.choice(train, args.ntrain, replace=False))
            best, best_ep, best_state = np.inf, None, None
            t0 = time.time()
            for ep in range(1, args.epochs + 1):
                model.train()
                order = rng.permutation(train)
                if args.drop > 0:
                    # bo ngau nhien ho gene chi khi huan luyen (dot DL), rut lai moi epoch, khong dung danh muc
                    Bt = TF.FamBatcher(fam & (rng2.random(fam.shape) >= args.drop), n_nodes, extra)
                else:
                    Bt = B
                for start in range(0, len(order), 32):
                    ix = order[start:start+32]
                    opt.zero_grad(set_to_none=True)
                    loss = crit(model(*Bt(ix)), torch.from_numpy(y[ix]))
                    loss.backward(); opt.step()
                vl, _ = TF.inference(model, B, val, y, crit)
                if vl < best:
                    best, best_ep, best_state = vl, ep, copy.deepcopy(model.state_dict())
                if ep == 1 or ep % 25 == 0:
                    print(drug, giu, ep, "val", round(vl, 5), "best", best_ep, f"{time.time()-t0:.0f}s", flush=True)
            model.load_state_dict(best_state)
            _, pr = TF.inference(model, B, te, y, crit)
            prob = 1/(1+np.exp(-pr))
            pd.DataFrame(dict(key=Xe.index[te], serovar=giu, y=y[te], probability=prob)).to_csv(out / tag, index=False)
            if args.save_model:
                torch.save(dict(state_dict=best_state, epoch=best_ep, val_loss=best), out / f"{drug}_{giu}_best.pt")
            m = T.classification_metrics(y[te].astype(int), prob)
            m.update(drug=drug, serovar=giu, best_epoch=best_ep, n_train=int(len(train)), n_test=int(len(te)),
                     seconds=time.time()-t0)
            (out / f"{drug}_{giu}_metrics.json").write_text(json.dumps(m, indent=2))
            print("XONG", drug, giu, json.dumps({k: m[k] for k in ("auroc", "f1", "n_test")}), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="+", default=["AMP", "CHL"])
    ap.add_argument("--serovars", nargs="*", default=None)
    ap.add_argument("--epochs", type=int, default=100)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--save-model", action="store_true")       # them dem thu hai muoi ba (dot DK)
    ap.add_argument("--drop", type=float, default=0.0)          # them dem thu hai muoi ba (dot DL)
    ap.add_argument("--ntrain", type=int, default=0)            # them dem thu hai muoi ba (dot DN)
    ap.add_argument("--out", required=True)
    run(ap.parse_args())
