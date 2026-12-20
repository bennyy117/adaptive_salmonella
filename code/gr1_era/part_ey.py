"""Dot EY: bo tung cap mot thi duoc gi mat gi (dem thu ba muoi hai).

  /c/Python313/python.exe code/gr1_era/part_ey.py > results/gr1_era_20261219/part_ey_console.txt

Moi dinh nghia chep tu results/gr1_era_20261219/PREREGISTRATION_EY.md.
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
o = sum(len(v[0]) for v in tap.values())
print(f"tap o ngoai: {o} o | danh muc nen: {s0 + n0} o sai ({s0} bo sot, {n0} bao nham)")

rows = []
for d, f in H.cap_bo_duoc(Xe, cat_noi):
    s1, n1 = H.dem_sai(Xe, tap, H.bo_cap(cat_noi, d, f))
    mang = int((Xe[f].to_numpy() > 0).sum())
    chi_mot = len([g for g in cat_noi[d] if g in Xe.columns]) == 1
    rows.append(dict(thuoc=d, ho_gene=f, so_bo_gen_mang=mang, ho_duy_nhat_cua_thuoc=chi_mot,
                     bo_sot=s1, bao_nham=n1, o_sai=s1 + n1,
                     them_bo_sot=s1 - s0, bot_bao_nham=n0 - n1, lai_rong=(s0 + n0) - (s1 + n1)))
T = pd.DataFrame(rows).sort_values("lai_rong", ascending=False)
T.to_csv(OUT / "ey_bo_tung_cap.csv", index=False)
print("\nbo tung cap mot (xep theo lai rong):")
print(T.to_string(index=False))
du = T[T.so_bo_gen_mang >= 10]
duong = T[T.lai_rong > 0]
hera = T[(T.thuoc == "AXO") & (T.ho_gene == "blaHERA")].iloc[0]
print(f"\nso cap du 10 bo gen mang de cham rieng: {len(du)} tren {len(T)}")
print(f"so cap co lai rong duong: {len(duong)} | lai rong lon nhat: {int(T.lai_rong.max())} "
      f"cua ({T.iloc[0].thuoc}, {T.iloc[0].ho_gene})")
print(f"(AXO, blaHERA): lai rong {int(hera.lai_rong)}, them {int(hera.them_bo_sot)} bo sot, "
      f"bot {int(hera.bot_bao_nham)} bao nham")

print("=" * 30, "cham du doan")
P = [("EY1", hera.lai_rong > 0, f"bo (AXO, blaHERA) lai rong {int(hera.lai_rong)}", 72),
     ("EY2", len(duong) <= 4, f"{len(duong)} cap co lai rong duong, can nhieu nhat 4", 65),
     ("EY3", bool(T.iloc[0].thuoc == "AXO" and T.iloc[0].ho_gene == "blaHERA"),
      f"cap lai rong lon nhat la ({T.iloc[0].thuoc}, {T.iloc[0].ho_gene})", 60),
     ("EY4", int(T.lai_rong.max()) <= 20, f"lai rong lon nhat {int(T.lai_rong.max())}, can khong qua 20", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
