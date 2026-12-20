"""Dot EW: danh muc rieng theo serovar co sua duoc o bao nham khong (dem thu ba muoi mot).

  /c/Python313/python.exe code/gr1_era/part_ew.py > results/gr1_era_20261218/part_ew_console.txt

Moi dinh nghia chep tu results/gr1_era_20261218/PREREGISTRATION_EW.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261218"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 260)
ALS, SV, nam, Xe, Ye, cat_noi, _, _, _ = N.nap()
ids_co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
nams = N.nam_co_o(ALS, nam, Xe, Ye)   # nam CO o, dung nhu ban chot truoc
sero = sorted({SV.get(str(k), "") for k in ids_co_nam})
rows = []
for Y in nams[1:]:
    for sv in sero:
        kho = [k for k in ids_co_nam if SV.get(str(k), "") == sv and int(nam[str(k)]) < Y]
        ids_nam = [k for k in ids_co_nam if SV.get(str(k), "") == sv and int(nam[str(k)]) == Y and ALS.get(str(k), "")]
        if not ids_nam:
            continue
        du = len(kho) >= 50
        cat_sv = K.revise(K.audit(Xe.loc[kho], Ye.loc[kho], K.CN.FAM_DRUG), K.CN.FAM_DRUG) if du else cat_noi
        for d in K.PRIMARY:
            if d not in Ye.columns:
                continue
            y = Ye[d].dropna()
            idd = [k for k in ids_nam if k in y.index]
            if not idd:
                continue
            yv = np.array([float(y[k]) > 0 for k in idd])
            lu_c = K.rule_pred(Xe.loc[idd], cat_noi, d)
            lu_s = K.rule_pred(Xe.loc[idd], cat_sv, d)
            rows.append(dict(nam=Y, serovar=sv, thuoc=d, du_kho=du, o=len(idd),
                             bo_sot_chung=int((yv & ~lu_c).sum()), bao_nham_chung=int((~yv & lu_c).sum()),
                             bo_sot_rieng=int((yv & ~lu_s).sum()), bao_nham_rieng=int((~yv & lu_s).sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "ew_danh_muc_rieng.csv", index=False)
g = T.groupby("serovar")[["o", "bo_sot_chung", "bao_nham_chung", "bo_sot_rieng", "bao_nham_rieng"]].sum()
g["sai_chung"] = g.bo_sot_chung + g.bao_nham_chung
g["sai_rieng"] = g.bo_sot_rieng + g.bao_nham_rieng
print(g.sort_values("sai_chung", ascending=False).to_string())
sc, sr = int(g.sai_chung.sum()), int(g.sai_rieng.sum())
bnc, bnr = int(g.bao_nham_chung.sum()), int(g.bao_nham_rieng.sum())
bsc, bsr = int(g.bo_sot_chung.sum()), int(g.bo_sot_rieng.sum())
o_du = int(T[T.du_kho].o.sum()); o_khong = int(T[~T.du_kho].o.sum())
print(f"\ngop: {int(T.o.sum())} o ({o_du} o co kho du 50 bo gen, {o_khong} o phai roi ve danh muc chung)")
print(f"  danh muc chung: {sc} o sai ({bsc} bo sot, {bnc} bao nham)")
print(f"  danh muc rieng: {sr} o sai ({bsr} bo sot, {bnr} bao nham)")
print(f"  bao nham giam {1 - bnr/max(bnc,1):.4f}; bo sot {'tang' if bsr > bsc else 'khong tang'} "
      f"({bsc} len {bsr})")

print("=" * 30, "cham du doan")
P = [("EW1", sr < sc, f"tong o sai {sc} xuong {sr}", 68),
     ("EW2", (1 - bnr / max(bnc, 1)) >= 0.25, f"bao nham {bnc} xuong {bnr}, giam {1-bnr/max(bnc,1):.4f}", 72),
     ("EW3", bsr > bsc, f"bo sot {bsc} len {bsr}", 60)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
print("EW4 can ket qua co sinh doi, cham o part_ew_hau_kiem.py")
