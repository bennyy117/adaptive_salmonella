"""Cham EW4: sau khi dung danh muc rieng theo serovar, phep hau kiem lay lai duoc ti le nao.

  /c/Python313/python.exe code/gr1_era/part_ew_hau_kiem.py > results/gr1_era_20261218/part_ew_hau_kiem_console.txt

Dinh nghia chep tu results/gr1_era_20261218/PREREGISTRATION_EW.md, du doan EW4.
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
nams = N.nam_co_o(ALS, nam, Xe, Ye)
ids_co_nam = [k for k in Xe.index if not pd.isna(nam.get(str(k), np.nan))]
sero = sorted({SV.get(str(k), "") for k in ids_co_nam})
rows = []
for Y in nams[1:]:
    for sv in sero:
        kho = [k for k in ids_co_nam if SV.get(str(k), "") == sv and int(nam[str(k)]) < Y]
        ids_nam = [k for k in ids_co_nam if SV.get(str(k), "") == sv and int(nam[str(k)]) == Y and ALS.get(str(k), "")]
        if not ids_nam:
            continue
        cat_sv = (K.revise(K.audit(Xe.loc[kho], Ye.loc[kho], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
                  if len(kho) >= 50 else cat_noi)
        for d in K.PRIMARY:
            if d not in Ye.columns:
                continue
            y = Ye[d].dropna()
            idd = [k for k in ids_nam if k in y.index]
            if not idd:
                continue
            kho_sd = {}
            for k in y.index:
                sk = str(k)
                if pd.isna(nam.get(sk, np.nan)) or int(nam[sk]) >= Y or not ALS.get(sk, ""):
                    continue
                kho_sd.setdefault((SV.get(sk, ""), ALS[sk]), set()).add(float(y[k]) > 0)
            for k in idd:
                sk = str(k); yv = float(y[k]) > 0
                kh = (sv, ALS[sk])
                fl = (kh in kho_sd) and ((not yv) in kho_sd[kh])
                lc = bool(K.rule_pred(Xe.loc[[k]], cat_noi, d)[0])
                ls = bool(K.rule_pred(Xe.loc[[k]], cat_sv, d)[0])
                rows.append(dict(bo_gen=sk, nam=Y, thuoc=d, serovar=sv, nhan_khang=yv,
                                 luat_chung=lc, luat_rieng=ls, co_sinh_doi=fl))
D = pd.DataFrame(rows)
D.to_csv(OUT / "ew4_hau_kiem.csv", index=False)
for ten, cot in (("danh muc chung", "luat_chung"), ("danh muc rieng theo serovar", "luat_rieng")):
    sai = D.nhan_khang != D[cot]
    bat = int((sai & D.co_sinh_doi).sum())
    print(f"{ten}: {len(D)} o, {int(sai.sum())} o sai, hau kiem bat {bat} "
          f"({bat/max(int(sai.sum()),1):.4f}), con lai {int(sai.sum()) - bat}")
s_c = (D.nhan_khang != D.luat_chung); s_r = (D.nhan_khang != D.luat_rieng)
ti_c = int((s_c & D.co_sinh_doi).sum()) / max(int(s_c.sum()), 1)
ti_r = int((s_r & D.co_sinh_doi).sum()) / max(int(s_r.sum()), 1)
print("\n" + "=" * 30, "cham du doan")
print(f"EW4 (tin 52): {'DAT' if ti_r > ti_c else 'TRUOT'} | ti le hau kiem lay lai duoc: "
      f"chung {ti_c:.4f}, rieng {ti_r:.4f}")
