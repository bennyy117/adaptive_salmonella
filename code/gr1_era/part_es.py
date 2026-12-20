"""Dot ES: dieu kien serovar co dang giu khi chay theo thoi gian khong (dem thu ba muoi).

  /c/Python313/python.exe code/gr1_era/part_es.py > results/gr1_era_20261217/part_es_console.txt

Moi dinh nghia chep tu results/gr1_era_20261217/PREREGISTRATION_ES.md.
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
ALS, SV, nam, Xe, Ye, cat_noi, _, _, _ = N.nap()
A = pd.read_csv(OUT / "eq_theo_nam.csv")       # ban co serovar, da chay o dot EQ
B = N.chay(ALS, SV, nam, Xe, Ye, cat_noi, co_serovar=False, chi_mang=True)
B.to_csv(OUT / "es_bo_serovar.csv", index=False)
rows = []
for ten, Tq in (("co serovar", A), ("bo serovar", B)):
    o, bat = int(Tq.o.sum()), int(Tq.o_bat.sum())
    sai, saibat = int(Tq.o_sai.sum()), int(Tq.o_sai_bat.sum())
    rows.append(dict(ban=ten, o=o, o_bat=bat, ti_le_bat=bat / o, o_sai=sai, o_sai_bat=saibat,
                     gia=bat / max(saibat, 1)))
R = pd.DataFrame(rows)
R.round(5).to_csv(OUT / "es_hai_ban.csv", index=False)
print(R.round(4).to_string(index=False))
a, b = R.iloc[0], R.iloc[1]
tang_o = (b.o_bat - a.o_bat) / a.o_bat
them_sai = int(b.o_sai_bat - a.o_sai_bat)
chi_bo = int(b.o_bat - a.o_bat)
print(f"\nbo dieu kien serovar: so o danh dau {int(a.o_bat)} len {int(b.o_bat)} (tang {tang_o:.4f}), "
      f"bat them {them_sai} o sai, gia {a.gia:.1f} len {b.gia:.1f}")
print(f"so o chi ban bo serovar danh dau: it nhat {chi_bo} (ban rong hon luon bao ban hep)")

print("=" * 30, "cham du doan")
P = [("ES1", tang_o > 0.50, f"so o danh dau tang {tang_o:.4f}, can tren 0,50", 70),
     ("ES2", them_sai <= 2, f"bat them {them_sai} o sai, can nhieu nhat 2", 60),
     ("ES3", b.gia > a.gia, f"gia {a.gia:.1f} len {b.gia:.1f}", 62),
     ("ES4", chi_bo >= 100, f"{chi_bo} o chi ban bo serovar danh dau, can tu 100", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
