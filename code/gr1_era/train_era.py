"""Dot Q: huan luyen lai GCN duoi cach chia theo thoi ky (08/12/2026).

  python code/gr1_era/train_era.py

Khong sua code/gr1_gcn/train.py: nap no nhu mot module roi tro DATA sang mot thu muc tam co
graphs.npz (lien ket cung, khong chep) va mot splits.json moi, tro OUT sang thu muc ket qua rieng.
Kien truc, optimizer, so epoch, nguong deu giu nguyen cua ban goc.

  tap kiem = tron mot thoi ky; tap huan luyen va kiem tra = thoi ky kia, chia 90 va 10.
"""
import argparse
import json
import os
import shutil
import sys
import time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUTDIR = ROOT / "results/gr1_era_20261208"
SCRATCH = Path(os.environ.get("TEMP", "/tmp")) / "gcn_era_splits"
sys.path.insert(0, str(ROOT / "code/gr1_gcn"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import train as T       # noqa: E402
import common as C      # noqa: E402

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
DIRS = {"train_moi_kiem_cu": ("moi", "cu"), "train_cu_kiem_moi": ("cu", "moi")}


def build(direction, ids, era):
    tr_era, te_era = DIRS[direction]
    pool = np.where(era == tr_era)[0]
    test = np.where(era == te_era)[0]
    rng = np.random.default_rng(42)
    pool = rng.permutation(pool)
    n_val = int(round(0.10 * len(pool)))
    val, train = pool[:n_val], pool[n_val:]
    return {d: dict(train=sorted(int(i) for i in train), val=sorted(int(i) for i in val),
                    test=sorted(int(i) for i in test)) for d in DRUGS}


def main(epochs, threads, only=None):
    z = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
    ids = list(z["genomes"])
    s, _, _ = C.load()
    era = np.array(["cu" if s.year[i] <= 2016 else "moi" for i in ids])
    print(f"{len(ids)} bo gen | cu {int((era == 'cu').sum())} | moi {int((era == 'moi').sum())}", flush=True)

    SCRATCH.mkdir(parents=True, exist_ok=True)
    link = SCRATCH / "graphs.npz"
    if not link.exists():
        try:
            os.link(ROOT / "data/gr1_gcn/graphs.npz", link)
            print("lien ket cung graphs.npz", flush=True)
        except OSError:
            shutil.copy2(ROOT / "data/gr1_gcn/graphs.npz", link)
            print("chep graphs.npz", flush=True)

    for direction in DIRS:
        if only and direction != only:
            continue
        splits = build(direction, ids, era)
        (SCRATCH / "splits.json").write_text(json.dumps(splits))
        out = OUTDIR / ("gcn_" + direction)
        out.mkdir(parents=True, exist_ok=True)
        T.DATA, T.OUT = SCRATCH, out
        n = {k: len(v) for k, v in splits["AMP"].items()}
        print("=" * 20, direction, n, flush=True)
        started = time.time()
        T.run(argparse.Namespace(task="classification", drugs=DRUGS, epochs=epochs,
                                 threads=threads, benchmark=False, force=False))
        print(f"{direction} xong sau {(time.time() - started) / 60:.1f} phut", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--direction", default=None,
                   help="train_moi_kiem_cu hoac train_cu_kiem_moi; bo trong thi chay ca hai. Chay ca hai trong MOT tien trinh se loi vi torch.set_num_interop_threads chi goi duoc mot lan.")
    a = p.parse_args()
    main(a.epochs, a.threads, a.direction)
