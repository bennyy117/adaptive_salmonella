"""GR1 GCN nguyen ban, huan luyen lau hon (dot CM, 08/12/2026, dem thu hai muoi mot).

Giu dung train.py: kien truc, hat 42, thu tu minibatch, Adam 0,001, batch 32, BCE khong trong so, chon checkpoint theo
BCE validation thap nhat. Chi khac so epoch: it nhat 200, nhieu nhat 1.000, dung khi 100 epoch lien khong ha duoc BCE
validation. Giu song song hai checkpoint: tot nhat trong 200 epoch dau (de doi chieu voi ket qua goc, phai trung) va tot
nhat ca lan chay. train.py khong bi sua.

  /c/Python313/python.exe code/gr1_gcn/train_long.py --drugs AMP --threads 2 > results/gr1_era_20261208/cm_train_AMP.txt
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

OUT = ROOT / "results/gr1_era_20261208/cm_long"
OUT_REG = ROOT / "results/gr1_era_20261208/ct_long_reg"   # them dem thu hai muoi: nhanh hoi quy (dot CT)


def run(args):
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    out_dir = OUT_REG if args.task == "regression" else OUT
    out_dir.mkdir(parents=True, exist_ok=True)
    data = T.GraphDataset()
    splits = json.loads((T.DATA / "splits.json").read_text())
    for drug in args.drugs:
        if (out_dir / f"{drug}_metrics.json").exists() and not args.force:
            print(drug, "da xong", flush=True); continue
        random.seed(42); np.random.seed(42); torch.manual_seed(42)
        train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
        data.prepare(train)
        if args.task == "regression":
            raw_y = pd.read_csv(T.DATA / "mic.csv", index_col=0).reindex(data.ids)[drug].to_numpy(dtype=np.float32)
            t_mean, t_scale = float(raw_y[train].mean()), float(raw_y[train].std())
            y = (raw_y - t_mean) / max(t_scale, 1e-8)
            crit = nn.MSELoss()
        else:
            y = data.y[:, list(data.drugs).index(drug)]
            crit = nn.BCEWithLogitsLoss()
        model = T.GR1GCN()
        opt = torch.optim.Adam(model.parameters(), lr=.001)
        rng = np.random.default_rng(42)
        best, best_ep, best_state = np.inf, None, None
        best200 = None
        hist = []
        t0 = time.time()
        for ep in range(1, args.max_epochs + 1):
            model.train()
            total = 0.
            order = rng.permutation(train)
            for start in range(0, len(order), 32):
                ix = order[start:start+32]
                opt.zero_grad(set_to_none=True)
                loss = crit(model(*data.batch(ix)), torch.from_numpy(y[ix].astype(np.float32)))
                if not torch.isfinite(loss):
                    raise FloatingPointError("Non-finite training loss")
                loss.backward(); opt.step()
                total += loss.item()*len(ix)
            vl, _ = T.inference(model, data, val, y, crit)
            hist.append(dict(epoch=ep, train_loss=total/len(train), val_loss=vl, elapsed=time.time()-t0))
            if vl < best:
                best, best_ep, best_state = vl, ep, copy.deepcopy(model.state_dict())
            if ep == 200:
                best200 = (best, best_ep, copy.deepcopy(best_state))
            if ep == 1 or ep % 20 == 0:
                print(drug, ep, "train", round(total/len(train), 5), "val", round(vl, 5), "best", best_ep, f"{time.time()-t0:.0f}s", flush=True)
                pd.DataFrame(hist).to_csv(out_dir / f"{drug}_history.csv", index=False)
            if ep >= args.min_epochs and ep - best_ep >= args.patience:
                break
        pd.DataFrame(hist).to_csv(out_dir / f"{drug}_history.csv", index=False)
        if best200 is None:
            best200 = (best, best_ep, copy.deepcopy(best_state))   # chi khi chay duoi 200 epoch (thu nhanh)
        out = {}
        for tag, (bl, be, st) in (("200", best200), ("dai", (best, best_ep, best_state))):
            model.load_state_dict(st)
            tl, pr = T.inference(model, data, test, y, crit)
            fn = f"{drug}_test_predictions.csv" if tag == "dai" else f"{drug}_test_predictions_200.csv"
            if args.task == "regression":
                pm = pr * t_scale + t_mean; ob = raw_y[test]; e = pm - ob
                m = dict(n=len(test), mae=float(np.abs(e).mean()), rmse=float(np.sqrt((e ** 2).mean())),
                         r2=float(1 - (e ** 2).sum() / ((ob - ob.mean()) ** 2).sum()))
                pd.DataFrame(dict(genome_id=data.ids[test], MIC=ob, prediction_MIC=pm)).to_csv(out_dir / fn, index=False)
            else:
                prob = 1/(1+np.exp(-pr))
                m = T.classification_metrics(y[test], prob)
                pd.DataFrame(dict(genome_id=data.ids[test], y=y[test], probability=prob)).to_csv(out_dir / fn, index=False)
            m.update(best_epoch=be, best_val_loss=bl, test_loss=tl)
            out[tag] = m
            torch.save(dict(state_dict=st, epoch=be, val_loss=bl, scaler=data.scaler), out_dir / f"{drug}_best_{tag}.pt")
        out.update(drug=drug, epochs_run=len(hist), seconds=time.time()-t0, threads=args.threads,
                   val_loss_at_200=hist[199]["val_loss"] if len(hist) >= 200 else None)
        (out_dir / f"{drug}_metrics.json").write_text(json.dumps(out, indent=2))
        keys = ("r2", "rmse", "best_epoch") if args.task == "regression" else ("auroc", "f1", "best_epoch")
        print("XONG", drug, json.dumps({t: {k: out[t][k] for k in keys} for t in ("200", "dai")}),
              "epochs", len(hist), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--drugs", nargs="+", default=["AMP", "AUG", "AXO", "CHL", "FOX"])
    ap.add_argument("--min-epochs", type=int, default=200)
    ap.add_argument("--max-epochs", type=int, default=1000)
    ap.add_argument("--patience", type=int, default=100)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--task", choices=["classification", "regression"], default="classification")
    run(ap.parse_args())
