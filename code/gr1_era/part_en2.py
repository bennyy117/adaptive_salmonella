"""Dot EN2: gia cua cho venh giua hai chinh sach trung gian (dem thu hai muoi chin).

  /c/Python313/python.exe code/gr1_era/part_en2.py > results/gr1_era_20261216/part_en2_console.txt

Moi dinh nghia chep tu results/gr1_era_20261216/PREREGISTRATION_EN2.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261216"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.width", 250)
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

rows = []
for d in K.PRIMARY:
    cl = s[f"{d}_c"].loc[Xi.index]
    y = Yi[d].dropna()
    lu_nhan = K.rule_pred(Xi.loc[y.index], CAT, d)
    yv = y.to_numpy() > 0
    sot0 = int((yv & ~lu_nhan).sum()); nham0 = int((~yv & lu_nhan).sum())
    ids_i = [k for k, f in zip(Xi.index, cl == "I") if f]
    if ids_i:
        lu_i = K.rule_pred(Xi.loc[ids_i], CAT, d)
        sot_i = int((~lu_i).sum()); nham_i = 0        # chinh sach gop: moi o trung gian la khang
    else:
        sot_i = nham_i = 0
    rows.append(dict(thuoc=d, o_co_nhan=len(y), o_trung_gian=len(ids_i),
                     bo_sot_vut=sot0, bao_nham_vut=nham0, o_sai_vut=sot0 + nham0,
                     bo_sot_them=sot_i, bao_nham_them=nham_i,
                     o_sai_gop=sot0 + nham0 + sot_i + nham_i))
T = pd.DataFrame(rows)
T.to_csv(OUT / "en2_hai_chinh_sach.csv", index=False)
print(T.to_string(index=False))
o0 = int(T.o_co_nhan.sum()); sai0 = int(T.o_sai_vut.sum())
ni = int(T.o_trung_gian.sum()); them = int(T.bo_sot_them.sum() + T.bao_nham_them.sum())
sai1 = sai0 + them
print(f"\nchinh sach vut: {o0} o, {sai0} o sai, ti le {sai0/o0:.4f}")
print(f"chinh sach gop: {o0 + ni} o, {sai1} o sai, ti le {sai1/(o0+ni):.4f}")
print(f"  trong rieng {ni} o trung gian: {them} o sai, ti le {them/ni:.4f}, "
      f"gap {(them/ni)/(sai0/o0):.1f} lan ti le cua o da co nhan")
aug = T[T.thuoc == "AUG"].iloc[0]
print(f"  rieng AUG: them {int(aug.bo_sot_them)} o bo sot tren {int(aug.o_trung_gian)} o trung gian")

print("=" * 30, "cham du doan")
P = [("EN2.1", int(T.bo_sot_them.sum()) > int(T.bao_nham_them.sum()),
      f"them {int(T.bo_sot_them.sum())} o bo sot so voi {int(T.bao_nham_them.sum())} o bao nham", 80),
     ("EN2.2", them > 40, f"tong so o sai tang them {them}, can tren 40", 70),
     ("EN2.3", (them / ni) > 10 * (sai0 / o0), f"ti le sai trong o trung gian {them/ni:.4f} so voi {sai0/o0:.4f}", 62),
     ("EN2.4", int(aug.bo_sot_them) >= 40, f"AUG them {int(aug.bo_sot_them)} o bo sot, can tu 40", 55)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
