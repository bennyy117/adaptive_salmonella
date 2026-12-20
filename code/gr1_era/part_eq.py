"""Dot EQ: co hau kiem chay theo thoi gian o cohort ngoai (dem thu ba muoi).

  /c/Python313/python.exe code/gr1_era/part_eq.py > results/gr1_era_20261217/part_eq_console.txt

Moi dinh nghia chep tu results/gr1_era_20261217/PREREGISTRATION_EQ.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261217"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
print("danh muc chinh soat tren cohort noi bo; cho khac so voi danh muc ngoai:")
for d in K.PRIMARY:
    a, b = set(cat_noi.get(d, [])), set(cat_ngoai.get(d, []))
    if a != b:
        print(f"  {d} | chi noi bo: {sorted(a - b)} | chi ngoai: {sorted(b - a)}")

T = N.chay(ALS, SV, nam, Xe, Ye, cat_noi, co_serovar=True, chi_mang=True)
T.to_csv(OUT / "eq_theo_nam.csv", index=False)
g = T.groupby("nam")[["o", "khang", "o_bat", "o_sai", "o_sai_bat", "bo_sot", "bo_sot_bat"]].sum()
print("\ntheo nam (chi nam co o), danh muc chinh:")
print(g[g.o > 0].to_string())
o, bat = int(T.o.sum()), int(T.o_bat.sum())
sai, saibat = int(T.o_sai.sum()), int(T.o_sai_bat.sum())
sot, sotbat = int(T.bo_sot.sum()), int(T.bo_sot_bat.sum())
print(f"\ngop moi nam duoc cham: {o} o, {bat} o bi bat ({bat/o:.4f}), {sai} o sai, {saibat} o sai bat duoc "
      f"({saibat/max(sai,1):.4f}), gia {bat/max(saibat,1):.1f}")
print(f"  rieng o bo sot: {sot}, bat duoc {sotbat} ({sotbat/max(sot,1):.4f})")

Tn = N.chay(ALS, SV, nam, Xe, Ye, cat_ngoai, co_serovar=True, chi_mang=True)
print(f"\ndoi chieu TRONG MAU (danh muc soat tren chinh cohort ngoai): {int(Tn.o.sum())} o, "
      f"{int(Tn.o_sai.sum())} o sai, bat duoc {int(Tn.o_sai_bat.sum())}, "
      f"gia {int(Tn.o_bat.sum())/max(int(Tn.o_sai_bat.sum()),1):.1f}. Chi de so, khong dung ket luan.")

S = N.theo_serovar(ALS, SV, nam, Xe, Ye, cat_noi)
S.to_csv(OUT / "eq_theo_serovar.csv", index=False)
print("\ntheo serovar:")
print(S.to_string(index=False))
du = S[S.o_sai >= 5]
co_bat = int((S.o_sai_bat >= 1).sum())
print(f"  serovar du 5 o sai de cham rieng: {len(du)} tren {len(S)}; "
      f"serovar bat duoc it nhat mot o sai: {co_bat} tren {len(S)}")

print("=" * 30, "cham du doan")
P = [("EQ1", sotbat / max(sot, 1) >= 0.5, f"bat {sotbat}/{sot} = {sotbat/max(sot,1):.4f} o bo sot, can tu 0,50", 70),
     ("EQ2", bat / o < 0.40, f"ti le o bi bat {bat/o:.4f}, can duoi 0,40", 65),
     ("EQ3", bat / max(saibat, 1) > 3.8, f"gia {bat/max(saibat,1):.1f}, can tren 3,8", 60),
     ("EQ4", co_bat >= 6, f"{co_bat} serovar bat duoc it nhat mot o sai, can tu 6", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
