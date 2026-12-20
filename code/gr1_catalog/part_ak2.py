"""Dot AK, phan bo sung: so truc tiep ti le "khang ma trong ho gene" giua hai cohort.

  python code/gr1_catalog/part_ak2.py > results/gr1_catalog_20261208/part_ak2_console.txt

AK6 truot: em doan cohort ngoai se CAO hon 6,5 phan tram cua noi bo, ma no la 1,1 phan tram. Neu
1,1 phan tram la muc nen that thi 16 bo gen noi bo la mot thua so, va dot nay dem thua so ay.

Khong co du doan chot truoc. Day la phep do hau qua cua mot du doan truot.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binomtest

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
DRUGS = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
X, Y, sv = K.load_external()
src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv",
                  dtype=str, index_col=0).reindex(X.index)
nho_e = X.sum(axis=1).to_numpy() == 0
co_khang_e = np.zeros(len(X), bool)
for d in DRUGS:
    co_khang_e |= ((src[d] == "MIC") & Y[d].notna()).to_numpy() & (Y[d].fillna(0).to_numpy() > 0)

s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xi = Xi.reindex(s.index); Yi = Yi.reindex(s.index)
nho_i = Xi.sum(axis=1).to_numpy() == 0
co_khang_i = np.zeros(len(s), bool)
for d in DRUGS:
    co_khang_i |= (Yi[d].fillna(0).to_numpy() > 0)

ae = int((co_khang_e & nho_e).sum()); be = int(co_khang_e.sum())
ai = int((co_khang_i & nho_i).sum()); bi = int(co_khang_i.sum())
lo_e, hi_e = K.wilson(ae, be); lo_i, hi_i = K.wilson(ai, bi)
print("ti le bo gen CO KHANG ma mang 0 ho gene AMR, sau thuoc chung:")
print(f"  cohort ngoai (nhan MIC do that): {ae} tren {be} = {ae / be:.4f} [{lo_e:.4f}; {hi_e:.4f}]")
print(f"  cohort noi bo:                   {ai} tren {bi} = {ai / bi:.4f} [{lo_i:.4f}; {hi_i:.4f}]")
ft = fisher_exact([[ai, bi - ai], [ae, be - ae]], alternative="greater")[1]
print(f"  Fisher mot phia (noi bo cao hon): p = {ft:.3g}")

ky_vong = bi * ae / be
bt = binomtest(ai, bi, ae / be, alternative="greater")
print(f"\nneu muc nen that la {ae / be:.4f} thi trong {bi} bo gen noi bo co khang, ky vong "
      f"{ky_vong:.1f} bo gen trong ho gene; quan sat {ai}; thua {ai - ky_vong:.1f} bo gen")
print(f"  p nhi thuc mot phia = {bt.pvalue:.3g}")

old = s.year.values <= 2016
for ten, m_ in (("2015 toi 2016", old), ("2017 toi 2022", ~old)):
    a_ = int((co_khang_i & nho_i & m_).sum()); b_ = int((co_khang_i & m_).sum())
    lo_, hi_ = K.wilson(a_, b_)
    print(f"  noi bo, {ten}: {a_} tren {b_} = {a_ / b_:.4f} [{lo_:.4f}; {hi_:.4f}]; "
          f"ky vong o muc nen ngoai cohort {b_ * ae / be:.1f}")

print("\n" + "=" * 30, "cung phep so, nhung tren TUNG O chu khong tung bo gen")
rows = []
for ten, Xf, Yf, nho_, mic in (("ngoai", X, Y, nho_e, True), ("noi bo", Xi, Yi, nho_i, False)):
    for d in DRUGS:
        yv = Yf[d]
        ok = yv.notna().to_numpy().copy()
        if mic:
            ok &= (src[d] == "MIC").to_numpy()
        y = (yv.fillna(0).to_numpy() > 0) & ok
        rows.append(dict(cohort=ten, thuoc=d, R=int(y.sum()), R_trong=int((y & nho_).sum())))
T = pd.DataFrame(rows)
g = T.groupby("cohort")[["R", "R_trong"]].sum()
g["ti_le"] = (g.R_trong / g.R).round(4)
print(g.to_string())
print(T.pivot_table(index="thuoc", columns="cohort", values="R_trong", aggfunc="sum").to_string())
T.to_csv(OUT / "ak2_hai_cohort.csv", index=False)
