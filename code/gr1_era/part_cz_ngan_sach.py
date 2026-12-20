"""Dot CZ, phan lam sau: duong cong co do bang BO SOT o ngan sach cua luat, khong chi bang dien tich ROC.

Khong co du doan chot truoc. Dien tich ROC la phep do xep hang; con so dang doc khi trien khai la so o bo sot o
dung ngan sach goi khang cua luat (5 tren 103).

  /c/Python313/python.exe code/gr1_era/part_cz_ngan_sach.py > results/gr1_era_20261209/part_cz_ngan_sach_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s_, _, _ = C.load()
Xf, Y, _, _ = K.load_internal(); Xf = Xf.reindex(s_.index); Y = Y.reindex(s_.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CO = [50, 100, 200, 400, 816]
HAT = [42, 7, 2026]


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for n in CO:
    for h in HAT:
        thu = (OUT / ("cx_ho_gene" if h == 42 else f"cx_ho_gene_s{h}")) if n == 816 else (OUT / f"cz_n{n}_s{h}")
        tot = 0.0; R = 0
        for d in GD:
            g = pd.read_csv(thu / f"{d}_test_predictions.csv", dtype={"genome_id": str})
            lab = Y[d].reindex(g.genome_id); keep = lab.notna().to_numpy()
            ids = g.genome_id[keep].to_numpy(); t = lab.to_numpy()[keep] == 1; p = g.probability.to_numpy()[keep]
            lu = pd.Series(K.rule_pred(Xf, CAT, d), index=s_.index).reindex(ids).to_numpy()
            tot += fn_q(p, t, int(lu.sum())); R += int(t.sum())
        rows.append(dict(co=n, hat=h, FN_ns=tot, R=R))
T = pd.DataFrame(rows)
T.round(2).to_csv(OUT / "cz_ngan_sach.csv", index=False)
pd.set_option("display.width", 200)
P = T.pivot_table(index="co", columns="hat", values="FN_ns")
P["trung binh ba hat"] = P.mean(axis=1)
print("bo sot ky vong gop o ngan sach cua luat (103 ca khang), theo co tap huan luyen:")
print(P.round(2).to_string())
print("\nluat bo sot 5 tren 103 va khong can nhan nao.")
