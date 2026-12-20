"""Dot FU, HAU NGHIEM: o khoi ban ghi 590.12885 toi 590.12915, bo gen cua ban ghi n co khop serovar (va kieu hinh) cua ban ghi n cong 1 khong.

  /c/Python313/python.exe -P code/gr1_era/part_fu_lech_mot.py > results/lech_ban_ghi_20261228/part_fu_lech_mot_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_ban_ghi_20261228"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
G = pd.read_csv(OUT / "fu_da_so.csv", dtype={"bo_gen": str}).set_index("bo_gen")
thuoc = [d for d in K.PRIMARY if d in Ye.columns]
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
Xs = Xe.copy(); Xs.index = [str(k) for k in Xe.index]
luat = pd.DataFrame({d: Xs[[f for f in cat_noi[d] if f in Xs.columns]].gt(0).any(axis=1) for d in thuoc})
khoi = [f"590.{i}" for i in range(12880, 12921)]
co = [k for k in khoi if k in G.index]
rows = []
for k in co:
    nk = f"590.{int(k.split('.')[1]) + 1}"
    rows.append(dict(ban_ghi=k, ghi=G.at[k, "serovar"], bo_gen_giong=G.at[k, "da_so"], ghi_cua_n_cong_1=G.at[nk, "serovar"] if nk in G.index else "",
                     allele=ALS.get(k, ""), kieu_hinh="".join(d[0] if (k in Ys.index and Ys.at[k, d] == 1) else "." for d in thuoc)))
R = pd.DataFrame(rows)
print("khoi ban ghi (theo so hieu BV-BRC), kieu hinh tren bay thuoc theo thu tu", thuoc)
print(R.to_string(index=False))
m = R[R.ghi_cua_n_cong_1 != ""]
print(f"\nbo gen n giong serovar ghi cua n: {int((m.bo_gen_giong == m.ghi).sum())} tren {len(m)} | giong serovar ghi cua n cong 1: {int((m.bo_gen_giong == m.ghi_cua_n_cong_1).sum())} tren {len(m)}")
# kieu gene cua bo gen n so voi nhan cua ban ghi n va n cong 1
dong_n = dong_n1 = tong = 0
for k in co:
    nk = f"590.{int(k.split('.')[1]) + 1}"
    if nk not in Ys.index or k not in luat.index:
        continue
    for d in thuoc:
        a, b = Ys.at[k, d], Ys.at[nk, d]
        if pd.isna(a) or pd.isna(b):
            continue
        tong += 1; dong_n += int(bool(luat.at[k, d]) == (a == 1)); dong_n1 += int(bool(luat.at[k, d]) == (b == 1))
print(f"o thuoc: kieu gene cua bo gen n khop nhan cua ban ghi n {dong_n}/{tong}, khop nhan cua ban ghi n cong 1 {dong_n1}/{tong}")
