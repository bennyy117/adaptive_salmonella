"""Dot ER: chay ca quy trinh tren cohort ngoai, tu dau toi cuoi (dem thu ba muoi).

  /c/Python313/python.exe code/gr1_era/part_er.py > results/gr1_era_20261217/part_er_console.txt

Moi dinh nghia chep tu results/gr1_era_20261217/PREREGISTRATION_ER.md.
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
T = pd.read_csv(OUT / "eq_theo_nam.csv")
g = T.groupby("nam")[["o", "khang", "o_bat", "o_sai", "o_sai_bat"]].sum()
g["o_sai_con"] = g.o_sai - g.o_sai_bat
g = g[g.o > 0]
g.to_csv(OUT / "er_tung_nam.csv")
print("quy trinh day du, tung nam:")
print(g.to_string())
o, sai, bat, con = int(g.o.sum()), int(g.o_sai.sum()), int(g.o_bat.sum()), int(g.o_sai_con.sum())
cat_ = 1 - con / max(sai, 1)
print(f"\ngop: {o} o, {sai} o sai truoc, {bat} lan do lai ({bat/o:.4f} so o), {con} o sai con lai, "
      f"cat {cat_:.4f}, gia {bat/max(sai-con,1):.1f}")
print(f"so nam ket thuc sach: {int((g.o_sai_con == 0).sum())} tren {len(g)}")

S = pd.read_csv(OUT / "eq_theo_serovar.csv")
S["o_sai_con"] = S.o_sai - S.o_sai_bat
S["cat"] = 1 - S.o_sai_con / S.o_sai.clip(lower=1)
S.to_csv(OUT / "er_theo_serovar.csv", index=False)
print("\ntheo serovar:")
print(S.round(4).to_string(index=False))
du = S[S.o_sai >= 5]
sach = int((du.o_sai_con == 0).sum())
print(f"  serovar du nguong: {list(du.serovar)}; so serovar ket thuc khong con o sai: {sach}")

print("=" * 30, "cham du doan")
P = [("ER1", cat_ >= 0.30, f"quy trinh cat {cat_:.4f} so o sai, can tu 0,30", 70),
     ("ER2", bat / o < 0.10, f"so lan do lai {bat/o:.4f} so o, can duoi 0,10", 60),
     ("ER3", cat_ < 0.4000, f"muc cat {cat_:.4f} so voi 0,4000 cua noi bo", 55),
     ("ER4", sach >= 1, f"{sach} serovar du nguong ket thuc khong con o sai", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
