"""Dot DC: rut lai nam phep chia moi, cung co 816 / 117 / 234, phan tang theo nhan (dem thu hai muoi hai).

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DC.md.

  /c/Python313/python.exe code/gr1_era/part_dc_chia.py
"""
import json
import sys
from pathlib import Path

import numpy as np
from sklearn.model_selection import train_test_split

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_era_20261209"
HAT = [2026090, 2026091, 2026092, 2026093, 2026094]
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]

G = np.load(DATA / "graphs.npz", allow_pickle=False)
drugs = list(G["drugs"]); Y = G["y"]
goc = json.loads((DATA / "splits.json").read_text())
(OUT / "dc_chia").mkdir(parents=True, exist_ok=True)
for h in HAT:
    moi = {}
    for d in GD:
        idx = np.concatenate([np.asarray(goc[d][k], dtype=int) for k in ("train", "val", "test")])
        yall = Y[:, drugs.index(d)]; y = yall[idx]
        n_tr, n_va, n_te = (len(goc[d][k]) for k in ("train", "val", "test"))
        assert len(idx) == n_tr + n_va + n_te
        rest, te = train_test_split(idx, test_size=n_te, random_state=h, stratify=y)
        tr, va = train_test_split(rest, test_size=n_va, random_state=h, stratify=yall[rest])
        moi[d] = dict(train=sorted(int(i) for i in tr), val=sorted(int(i) for i in va), test=sorted(int(i) for i in te))
        assert len(moi[d]["train"]) == n_tr and len(moi[d]["val"]) == n_va and len(moi[d]["test"]) == n_te
    (OUT / "dc_chia" / f"splits_{h}.json").write_text(json.dumps(moi))
    ov = np.mean([len(set(moi[d]["test"]) & set(goc[d]["test"])) / len(goc[d]["test"]) for d in GD])
    print(f"hat {h}: xong, chong tap kiem voi phep chia da cong bo {ov:.3f}")
