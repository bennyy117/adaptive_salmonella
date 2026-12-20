"""Dot ET: danh muc co can soat lai hang nam o cohort ngoai khong (dem thu ba muoi).

  /c/Python313/python.exe code/gr1_era/part_et.py > results/gr1_era_20261217/part_et_console.txt

Moi dinh nghia chep tu results/gr1_era_20261217/PREREGISTRATION_ET.md.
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
ids_co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
nams = N.nam_co_o(ALS, nam, Xe, Ye)   # nam CO o, dung nhu ban chot truoc
rows = []; khac = []
for Y in nams[1:]:
    kho = [k for k in ids_co_nam if int(nam[str(k)]) < Y]
    ids = [k for k in ids_co_nam if int(nam[str(k)]) == Y and ALS.get(str(k), "")]
    if not ids:
        continue
    du_kho = len(kho) >= 50
    if du_kho:
        cat_nam = K.revise(K.audit(Xe.loc[kho], Ye.loc[kho], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    else:
        cat_nam = cat_noi
    sai_cd = sai_cn = o = 0
    for d in K.PRIMARY:
        if d not in Ye.columns:
            continue
        y = Ye[d].dropna()
        idd = [k for k in ids if k in y.index]
        if not idd:
            continue
        yv = np.array([float(y[k]) > 0 for k in idd])
        o += len(idd)
        sai_cd += int((yv != K.rule_pred(Xe.loc[idd], cat_noi, d)).sum())
        sai_cn += int((yv != K.rule_pred(Xe.loc[idd], cat_nam, d)).sum())
        if du_kho:
            a, b = set(cat_noi.get(d, [])), set(cat_nam.get(d, []))
            mang = {f: int((Xe.loc[kho][f].to_numpy() > 0).sum()) if f in Xe.columns else 0 for f in (a ^ b)}
            for f in sorted(b - a):
                khac.append(dict(nam=Y, thuoc=d, ho_gene=f, o_dau="chi danh muc nam co", so_bo_gen_kho_mang=mang[f]))
            for f in sorted(a - b):
                khac.append(dict(nam=Y, thuoc=d, ho_gene=f, o_dau="chi danh muc co dinh co", so_bo_gen_kho_mang=mang[f]))
    rows.append(dict(nam=Y, kho=len(kho), du_kho=du_kho, o=o, o_sai_co_dinh=sai_cd, o_sai_cap_nhat=sai_cn))
T = pd.DataFrame(rows)
T.to_csv(OUT / "et_danh_muc_hang_nam.csv", index=False)
print(T[T.o > 0].to_string(index=False))
KH = pd.DataFrame(khac)
KH.to_csv(OUT / "et_cho_khac.csv", index=False)
cd, cn = int(T.o_sai_co_dinh.sum()), int(T.o_sai_cap_nhat.sum())
print(f"\ngop: {int(T.o.sum())} o | danh muc co dinh {cd} o sai | danh muc cap nhat hang nam {cn} o sai")
print(f"so nam kho du de soat: {int(T.du_kho.sum())} tren {len(T)}")
if len(KH):
    cap = KH.drop_duplicates(["thuoc", "ho_gene", "o_dau"])
    hiem = cap[cap.so_bo_gen_kho_mang < 20]
    print(f"so cap (thuoc, ho gene) khac nhau: {len(cap)}, trong do {len(hiem)} cap hiem (kho mang duoi 20 bo gen)")
    print(cap.to_string(index=False))
else:
    cap = KH; hiem = KH
    print("khong co cap nao khac nhau")
tot = T[T.o_sai_cap_nhat < T.o_sai_co_dinh]
print(f"so nam ma danh muc cap nhat cho it o sai hon: {len(tot)}")

print("=" * 30, "cham du doan")
P = [("ET1", cn < cd, f"cap nhat {cn} o sai so voi co dinh {cd}", 55),
     ("ET2", len(cap) < 15, f"{len(cap)} cap khac nhau, can duoi 15", 55),
     ("ET3", len(hiem) > len(cap) / 2, f"{len(hiem)} tren {len(cap)} cap la cap hiem", 60),
     ("ET4", len(tot) >= 1, f"{len(tot)} nam danh muc cap nhat tot hon", 50)]
for n, ok, vi, tin in P:
    print(f"{n} (tin {tin}): {'DAT' if ok else 'TRUOT'} | {vi}")
