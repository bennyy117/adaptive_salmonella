"""Dot CY, phan lam sau: tap goi cua mo hinh va cua luat o cohort ngoai (dem thu hai muoi hai).

Khong co du doan chot truoc. Dot CY chi do o tap kiem noi bo, noi hai tap trung khit; day la cung phep do ay
o cohort ngoai, de thay cho trung khit ay vo o dau.

  /c/Python313/python.exe code/gr1_era/part_cy_ngoai.py > results/gr1_era_20261209/part_cy_ngoai_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
Xe, Ye, sv = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
rows = []
for ten, thu in (("gop trung binh (CX)", "cx_ho_gene"), ("gop tong (DG)", "dg_tong")):
    for d in GD:
        f = OUT / thu / f"{d}_external_predictions.csv"
        if not f.exists():
            continue
        g = pd.read_csv(f, dtype={"key": str}); g = g[g.y.notna()].reset_index(drop=True)
        y = g.y.to_numpy() > 0; p = g.probability.to_numpy(); keys = g.key.to_numpy()
        lu = K.rule_pred(Xe.loc[keys], CAT, d); k = int(lu.sum())
        o = np.lexsort((keys, -p)); mo = np.zeros(len(keys), bool); mo[o[:k]] = True
        rows.append(dict(mo_hinh=ten, thuoc=d, n=len(keys), R=int(y.sum()), k=k, chong=int((lu & mo).sum()),
                         mo_goi_khong_mang=int((mo & ~lu).sum()), luat_bi_day_ra=int((lu & ~mo).sum()),
                         FN_luat=int((y & ~lu).sum()), FN_mo=int((y & ~mo).sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "cy_ngoai_cohort.csv", index=False)
pd.set_option("display.width", 240)
print(T.to_string(index=False))
G = T.groupby("mo_hinh").agg(k=("k", "sum"), chong=("chong", "sum"), mo_goi_khong_mang=("mo_goi_khong_mang", "sum"),
                             luat_bi_day_ra=("luat_bi_day_ra", "sum"), FN_luat=("FN_luat", "sum"), FN_mo=("FN_mo", "sum"),
                             R=("R", "sum"))
G["ti_chong"] = G.chong / G.k
print("\ngop qua nam thuoc:\n" + G.round(4).to_string())
print("\n=> o tap kiem noi bo hai tap trung khit (98 tren 98, dot CY); o cohort ngoai ti le chong tut xuong con "
      f"{G.at['gop trung binh (CX)', 'ti_chong']:.4f}, va mo hinh dung "
      f"{int(G.at['gop trung binh (CX)', 'mo_goi_khong_mang'])} lan goi cho bo gen khong mang ho nao trong danh muc.")
