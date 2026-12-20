"""Dot FF: bao nhieu phan cua danh muc la soat duoc (dem thu ba muoi ba).

  /c/Python313/python.exe code/gr1_era/part_ff.py > results/gr1_era_20261220/part_ff_console.txt

Moi dinh nghia chep tu results/gr1_era_20261220/PREREGISTRATION_FF.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261220"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
a = K.audit(Xe, Ye, K.CN.FAM_DRUG)
rows = []
for d in K.PRIMARY:
    co = [f for f in K.CN.FAM_DRUG[d] if f in Xe.columns]
    y = Ye[d].dropna()
    for f in sorted(co):
        khac = [g for g in co if g != f]
        don = [k for k in y.index if float(Xe.at[k, f]) > 0
               and not (Xe.loc[k, khac].to_numpy() > 0).any()]
        q = a[(a.thuoc == d) & (a.ho == f)]
        dong = bool(q.liet_sai.iloc[0] or q.thieu.iloc[0]) if len(q) else False
        n_don = len(don)
        M = len(y)
        if n_don >= 10:
            # co mau nho nhat (boc tu CA cohort) ma xac suat dat tu 10 bo gen don tro len vuot 0,90
            can = next((n for n in range(10, len(Xe) + 1, 10)
                        if hypergeom.sf(9, len(Xe), n_don, n) > 0.90), None)
        else:
            can = None
        rows.append(dict(thuoc=d, ho_gene=f, so_o_co_nhan=M, dem_don=n_don,
                         soat_duoc=n_don >= 10, co_mau_can=can, bi_dong_vao=dong))
T = pd.DataFrame(rows).sort_values("dem_don", ascending=False)
T.to_csv(OUT / "ff_soat_duoc.csv", index=False)
print(T.to_string(index=False))
sd = T[T.soat_duoc]
print(f"\ntong cap: {len(T)} | soat duoc (dem don tu 10): {len(sd)} | khong soat duoc: {len(T) - len(sd)}")
print(f"trung vi dem don: {T.dem_don.median():.1f}")
print(f"so cap bi phep soat dong vao: {int(T.bi_dong_vao.sum())}, cu the: "
      f"{[(r.thuoc, r.ho_gene) for _, r in T[T.bi_dong_vao].iterrows()]}")
if len(sd):
    print(f"co mau can, trong cac cap soat duoc: nho nhat {int(sd.co_mau_can.min())}, "
          f"lon nhat {int(sd.co_mau_can.max())}, trung vi {sd.co_mau_can.median():.0f}")

print("=" * 30, "cham du doan")
P = [("FF1", len(sd) < len(T) / 2, f"{len(sd)} tren {len(T)} cap soat duoc, can duoi mot nua", 75),
     ("FF2", (len(T) - len(sd)) >= 5, f"{len(T) - len(sd)} cap co dem don duoi 10, can tu 5", 60),
     ("FF3", int(sd.bi_dong_vao.sum()) == 1, f"{int(sd.bi_dong_vao.sum())} cap soat duoc bi dong vao", 55),
     ("FF4", T.dem_don.median() < 50, f"trung vi dem don {T.dem_don.median():.1f}, can duoi 50", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
