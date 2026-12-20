"""Dot DE, phan lam sau (khong phai du doan chot truoc): phep gop trung binh pha loang theo so ho gene mang.

  /c/Python313/python.exe code/gr1_era/part_de_pha_loang.py > results/gr1_era_20261209/part_de_pha_loang_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
Xe, Ye, sv = K.load_external()
Xi, Yi, _, _ = K.load_internal()
ke = (Xe.to_numpy() > 0).sum(axis=1); ki = (Xi.to_numpy() > 0).sum(axis=1)
print(f"so ho gene moi bo gen: noi bo trung binh {ki.mean():.2f} (mang it nhat mot ho: {(ki>0).mean():.3f}), "
      f"ngoai cohort {ke.mean():.2f} (mang it nhat mot ho: {(ke>0).mean():.3f})")
print(f"trong nhom mang it nhat mot ho: noi bo {ki[ki>0].mean():.2f}, ngoai {ke[ke>0].mean():.2f}")
dem = pd.Series(ke).value_counts().sort_index()
print("phan bo so ho ngoai cohort:", {int(k): int(v) for k, v in dem.items()})

rows = []
for d in GD:
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    k_ = (Xe.loc[g.key].to_numpy() > 0).sum(axis=1)
    R = g.y.to_numpy() > 0
    r = spearmanr(k_[R], g.probability.to_numpy()[R]) if R.sum() > 3 else (np.nan, np.nan)
    rows.append(dict(thuoc=d, R=int(R.sum()), ho_tb_khang=float(k_[R].mean()),
                     spearman_so_ho_voi_diem=float(r[0]), p=float(r[1])))
    t = pd.DataFrame(dict(so_ho=k_[R], diem=g.probability.to_numpy()[R]))
    print(f"\n{d}: diem trung binh theo so ho mang (chi bo gen khang)\n" +
          t.groupby("so_ho").agg(n=("diem", "size"), diem_tb=("diem", "mean")).round(4).to_string())
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "de_pha_loang.csv", index=False)
print("\n" + T.round(4).to_string(index=False))
print("\n=> doc: neu tuong quan am va diem tut khi so ho tang thi chinh phep gop trung binh la co che hong.")
