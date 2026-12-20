"""Dot AD: huan luyen lai tap gene G3 duoi cach chia theo thoi ky, va cham ban cong bo tren tap kiem.

  python code/gr1_era/geneset_era.py --direction ngau_nhien      # chi cham, khong huan luyen
  python code/gr1_era/geneset_era.py --direction train_moi_kiem_cu
  python code/gr1_era/geneset_era.py --direction train_cu_kiem_moi

Moi tien trinh mot chieu: torch.set_num_interop_threads chi goi duoc mot lan trong mot tien trinh
(da cay o dot Q). Khong sua code/gr1_geneset/run_ladder.py: nap no nhu module roi tro DATA sang
mot thu muc tam co accessory_original.npz va graphs.npz (lien ket cung) cung mot splits.json moi.
"""
import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from torch import nn

ROOT = Path(__file__).resolve().parents[2]
OUTDIR = ROOT / "results/gr1_era_20261208"
SCRATCH = Path(os.environ.get("TEMP", "/tmp")) / "geneset_era_splits"
sys.path.insert(0, str(ROOT / "code/gr1_geneset"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import geneset_data as gd          # noqa: E402
import common as C                 # noqa: E402

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
RUNGS = ["G3_wide_attn", "G2_wide"]
DIRS = {"train_moi_kiem_cu": ("moi", "cu"), "train_cu_kiem_moi": ("cu", "moi")}


def era_splits(ids, era, direction):
    tr_era, te_era = DIRS[direction]
    pool = np.random.default_rng(42).permutation(np.where(era == tr_era)[0])
    test = np.where(era == te_era)[0]
    n_val = int(round(0.10 * len(pool)))
    val, train = pool[:n_val], pool[n_val:]
    return {d: dict(train=sorted(int(i) for i in train), val=sorted(int(i) for i in val),
                    test=sorted(int(i) for i in test)) for d in DRUGS}


def link_data():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for name in ("accessory_original.npz", "graphs.npz"):
        dst = SCRATCH / name
        if not dst.exists():
            try:
                os.link(ROOT / "data/gr1_gcn" / name, dst)
            except OSError:
                shutil.copy2(ROOT / "data/gr1_gcn" / name, dst)
    return SCRATCH


def score(data, model, indices, y, tau):
    from run_ladder import evaluate
    metrics, prob = evaluate(model, data, indices, y, nn.BCEWithLogitsLoss(), tau)
    return metrics, prob


def main(direction, epochs, threads):
    import run_ladder as RL
    from geneset_model import GeneSetModel, LADDER

    z = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
    ids = list(z["genomes"])
    s, _, _ = C.load()
    era = np.array(["cu" if s.year[i] <= 2016 else "moi" for i in ids])
    print(f"{len(ids)} bo gen | cu {int((era == 'cu').sum())} | moi {int((era == 'moi').sum())}",
          flush=True)

    rows, probs = [], []
    if direction == "ngau_nhien":
        # cham ban da cong bo tren 234 bo gen kiem, khong huan luyen lai
        data = gd.GeneSetDataset()
        splits = json.loads((gd.DATA / "splits.json").read_text())
        for rung in RUNGS:
            for d in DRUGS:
                path = gd.OUT / "models" / f"{rung}_{d}_best.pt"
                if not path.exists():
                    print("thieu", path.name, flush=True)
                    continue
                tr, va, te = [np.asarray(splits[d][k], dtype=int) for k in ("train", "val", "test")]
                y = data.y[:, data.drugs.index(d)].astype(np.float32)
                data.prepare(d, tr, shuffle_embedding=LADDER[rung]["shuffle"])
                model = GeneSetModel(data.embedding, LADDER[rung]["use_set"],
                                     LADDER[rung]["attention"], LADDER[rung]["wide"])
                model.load_state_dict(torch.load(path, weights_only=False)["state_dict"])
                tau = float(y[tr].mean())
                for split, ix in (("validation", va), ("test", te)):
                    m, p = score(data, model, ix, y, tau)
                    rows.append(dict(nhanh="ngau nhien (ban cong bo)", thang=rung, thuoc=d,
                                     tap=split, **flat(m)))
                    if split == "test":
                        probs.append(pd.DataFrame(dict(nhanh="ngau nhien", thang=rung, thuoc=d,
                                                       genome=np.asarray(ids)[ix], y=y[ix], p=p)))
                print("cham xong", rung, d, flush=True)
    else:
        data_dir = link_data()
        (data_dir / "splits.json").write_text(json.dumps(era_splits(ids, era, direction)))
        out = OUTDIR / ("geneset_" + direction)
        (out / "models").mkdir(parents=True, exist_ok=True)
        gd.DATA, gd.OUT, RL.OUT = data_dir, out, out
        splits = json.loads((data_dir / "splits.json").read_text())
        print("=" * 20, direction, {k: len(v) for k, v in splits["AMP"].items()}, flush=True)
        started = time.time()
        RL.run(argparse.Namespace(drugs=DRUGS, configs=RUNGS, epochs=epochs, threads=threads,
                                  seed=42, force=False, benchmark=False))
        print(f"huan luyen xong sau {(time.time() - started) / 60:.1f} phut", flush=True)
        data = gd.GeneSetDataset()
        for rung in RUNGS:
            for d in DRUGS:
                path = out / "models" / f"{rung}_{d}_best.pt"
                if not path.exists():
                    continue
                tr, va, te = [np.asarray(splits[d][k], dtype=int) for k in ("train", "val", "test")]
                y = data.y[:, data.drugs.index(d)].astype(np.float32)
                data.prepare(d, tr, shuffle_embedding=LADDER[rung]["shuffle"])
                model = GeneSetModel(data.embedding, LADDER[rung]["use_set"],
                                     LADDER[rung]["attention"], LADDER[rung]["wide"])
                model.load_state_dict(torch.load(path, weights_only=False)["state_dict"])
                tau = float(y[tr].mean())
                for split, ix in (("validation", va), ("test", te)):
                    m, p = score(data, model, ix, y, tau)
                    rows.append(dict(nhanh=direction, thang=rung, thuoc=d, tap=split, **flat(m)))
                    if split == "test":
                        probs.append(pd.DataFrame(dict(nhanh=direction, thang=rung, thuoc=d,
                                                       genome=np.asarray(ids)[ix], y=y[ix], p=p)))
    R = pd.DataFrame(rows)
    R.round(4).to_csv(OUTDIR / f"ad_metrics_{direction}.csv", index=False)
    pd.concat(probs, ignore_index=True).to_csv(OUTDIR / f"ad_probs_{direction}.csv", index=False)
    print(R.round(4).to_string(index=False))


def flat(m):
    return dict(n=m["n"], n_pos=m["n_pos"], ap=m["average_precision"], auc=m["auroc"],
                bce=m["bce"], max_p=m["max_probability"],
                **{f"t05_{k}": v for k, v in m["at_050"].items()})


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--direction", required=True,
                   choices=["ngau_nhien", "train_moi_kiem_cu", "train_cu_kiem_moi"])
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    main(a.direction, a.epochs, a.threads)
