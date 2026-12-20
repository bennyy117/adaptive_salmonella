"""Dinh chinh dot DA: danh muc dung o canh luat da duoc sua BANG CHINH nhan cohort ngoai (dem thu hai muoi hai).

part_da.py lay CAT = K.revise(K.audit(Xe, Ye, ...)), tuc danh muc duoc sua tren dung nhan dung de cham, nen canh luat
co loi the trong mau. Script nay chay lai canh luat voi danh muc sua tren cohort NOI BO (ngoai mau voi cohort ngoai),
va in ca hai de doc canh nhau. Khong sua part_da.py, khong sua da_ngoai_cohort.csv.

  /c/Python313/python.exe code/gr1_era/part_da2.py > results/gr1_era_20261209/part_da2_console.txt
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
Xi, Yi, _, _ = K.load_internal()
CAT_ngoai = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)      # nhu part_da.py: trong mau
CAT_noi = K.revise(K.audit(Xi, Yi, K.CN.FAM_DRUG), K.CN.FAM_DRUG)        # ngoai mau voi cohort ngoai
print("khac nhau giua hai danh muc:\n" + K.fmt_cat_diff(CAT_ngoai, CAT_noi))


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for d in GD:
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    y = (g.y.to_numpy() > 0); p = g.probability.to_numpy()
    r = dict(thuoc=d, n=len(g), R=int(y.sum()))
    for ten, C_ in (("ngoai (trong mau)", CAT_ngoai), ("noi bo (ngoai mau)", CAT_noi)):
        lu = K.rule_pred(Xe.loc[g.key], C_, d); k = int(lu.sum())
        r[f"k {ten}"] = k
        r[f"FN luat {ten}"] = int((y & ~lu).sum())
        r[f"FP luat {ten}"] = int((~y & lu).sum())
        r[f"FN mo {ten}"] = fn_q(p, y, k)
    rows.append(r)
T = pd.DataFrame(rows)
T.round(2).to_csv(OUT / "da2_hai_danh_muc.csv", index=False)
pd.set_option("display.width", 260)
print("\n" + T.round(2).to_string(index=False))
for ten in ("ngoai (trong mau)", "noi bo (ngoai mau)"):
    print(f"\ngop, danh muc sua tren {ten}: ngan sach {int(T[f'k {ten}'].sum())}, luat bo sot {int(T[f'FN luat {ten}'].sum())}, "
          f"luat bao nham {int(T[f'FP luat {ten}'].sum())}, mo hinh bo sot ky vong {T[f'FN mo {ten}'].sum():.2f}, "
          f"tren {int(T.R.sum())} ca khang")
print("\n=> ket luan cua DA2 doc theo con so ngoai mau; DA2 khong co du doan chot truoc, day la dinh chinh cach do.")
