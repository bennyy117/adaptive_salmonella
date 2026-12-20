"""Dot EZ: thu hep tham lam, trong mau, di duoc toi dau (dem thu ba muoi hai).

  /c/Python313/python.exe code/gr1_era/part_ez.py > results/gr1_era_20261219/part_ez_console.txt

Moi dinh nghia chep tu results/gr1_era_20261219/PREREGISTRATION_EZ.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261219"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402
import hepdm as H    # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
tap = H.o_ngoai(ALS, nam, Xe, Ye)
s0, n0 = H.dem_sai(Xe, tap, cat_noi)
print(f"danh muc nen: {s0 + n0} o sai ({s0} bo sot, {n0} bao nham)")
print("duong di tham lam tren cohort ngoai:")
hep, D = H.tham_lam(Xe, tap, cat_noi, log=print)
D.to_csv(OUT / "ez_duong_tham_lam.csv", index=False)
s1, n1 = H.dem_sai(Xe, tap, hep)
print(f"\ndung lai o: {s1 + n1} o sai ({s1} bo sot, {n1} bao nham), bo {len(D)} cap")
bo = [(r.thuoc, r.ho_gene) for _, r in D.iterrows()]
print(f"cac cap da bo: {bo}")
with open(OUT / "ez_danh_muc_hep_ngoai.txt", "w", encoding="utf-8") as f:
    for d in K.PRIMARY:
        f.write(f"{d}: {' '.join(sorted(hep[d]))}\n")
duy_nhat = [(d, f) for d, f in bo
            if len([g for g in cat_noi[d] if g in Xe.columns]) == 1]
giam = 1 - (s1 + n1) / (s0 + n0)
print(f"muc giam tong o sai: {giam:.4f}")

print("=" * 30, "cham du doan")
P = [("EZ1", giam >= 0.20, f"tong o sai giam {giam:.4f}, can tu 0,20", 70),
     ("EZ2", len(D) <= 5, f"bo {len(D)} cap, can nhieu nhat 5", 60),
     ("EZ3", len(duy_nhat) == 0, f"so cap duy nhat cua mot thuoc bi bo: {len(duy_nhat)}", 65),
     ("EZ4", n1 < 71 / 2, f"bao nham con {n1}, can duoi 35,5", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
