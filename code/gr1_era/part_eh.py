"""Dot EH: danh muc co can cap nhat hang nam khong (dem thu hai muoi bay).

  /c/Python313/python.exe code/gr1_era/part_eh.py > results/gr1_era_20261214/part_eh_console.txt

Moi dinh nghia chep tu results/gr1_era_20261214/PREREGISTRATION_EH.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261214"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
nam = s.year
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CO_DINH = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
rows = []; khac_tat = []
for Y in sorted(int(v) for v in nam.unique())[2:]:
    kho = [k for k in Xi.index if nam[k] < Y]
    cap_nhat = K.revise(K.audit(Xi.loc[kho], Yi.loc[kho], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    khac = sorted({(d, h) for d in CO_DINH for h in CO_DINH[d] if h not in cap_nhat[d]} |
                  {(d, h) for d in cap_nhat for h in cap_nhat[d] if h not in CO_DINH[d]})
    r = dict(nam=Y, kho=len(kho), so_cho_khac=len(khac), cho_khac=" | ".join(f"{a} {b}" for a, b in khac))
    for ten, cat in (("co dinh", CO_DINH), ("cap nhat", cap_nhat)):
        fn = fp = 0
        for d in K.PRIMARY:
            y = Yi[d].dropna()
            ids = [k for k in y.index if nam[k] == Y]
            if not ids:
                continue
            yv = (y[ids].to_numpy() > 0)
            lu = K.rule_pred(Xi.loc[ids], cat, d)
            fn += int((yv & ~lu).sum()); fp += int(((~yv) & lu).sum())
        r[f"bo_sot_{ten.replace(' ', '_')}"] = fn
        r[f"bao_nham_{ten.replace(' ', '_')}"] = fp
    rows.append(r)
    for a, b in khac:
        dem = int((Xi.loc[kho][b].to_numpy() > 0).sum()) if b in Xi.columns else -1
        khac_tat.append(dict(nam=Y, thuoc=a, ho=b, so_bo_gen_trong_kho_mang_ho=dem))
T = pd.DataFrame(rows); D = pd.DataFrame(khac_tat)
T.to_csv(OUT / "eh_danh_muc_hang_nam.csv", index=False)
D.to_csv(OUT / "eh_cho_khac.csv", index=False)
pd.set_option("display.width", 240)
print(T.drop(columns="cho_khac").to_string(index=False))
print("\ncac cho khac giua danh muc cap nhat va danh muc co dinh:")
print(D.to_string(index=False) if len(D) else "  khong co cho nao khac")
g = T.sum(numeric_only=True)
print(f"\ngop sau nam: co dinh bo sot {int(g.bo_sot_co_dinh)} bao nham {int(g.bao_nham_co_dinh)}; "
      f"cap nhat bo sot {int(g.bo_sot_cap_nhat)} bao nham {int(g.bao_nham_cap_nhat)}")

print("\n" + "=" * 30, "cham du doan")
sai_cd = g.bo_sot_co_dinh + g.bao_nham_co_dinh; sai_cn = g.bo_sot_cap_nhat + g.bao_nham_cap_nhat
print(f"EH1 du doan: cap nhat khong it o sai hon co dinh -> {int(sai_cn)} so {int(sai_cd)} -> "
      f"{'dat' if sai_cn >= sai_cd else 'TRUOT'}")
n2 = int((T.so_cho_khac > 0).sum())
print(f"EH2 du doan: it nhat mot nam co danh muc khac -> {n2} nam -> {'dat' if n2 >= 1 else 'TRUOT'}")
if len(D):
    hiem = int((D.so_bo_gen_trong_kho_mang_ho < 20).sum())
    print(f"EH3 du doan: phan lon cho khac nam o cap hiem (duoi 20 bo gen trong kho) -> {hiem} tren {len(D)} -> "
          f"{'dat' if hiem > len(D) / 2 else 'TRUOT'}")
else:
    print("EH3: khong co cho khac nao, khong phai phep thu")
print(f"EH4 du doan: cap nhat gay nhieu bao nham hon -> {int(g.bao_nham_cap_nhat)} so {int(g.bao_nham_co_dinh)} -> "
      f"{'dat' if g.bao_nham_cap_nhat > g.bao_nham_co_dinh else 'TRUOT'}")
