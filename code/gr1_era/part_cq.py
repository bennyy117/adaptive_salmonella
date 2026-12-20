"""Dot CQ: cac ban GCN da chua o dung ngan sach goi khang cua luat (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cq.py > results/gr1_era_20261208/part_cq_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CQ.md. Ngan sach, nhan va cach dem bo sot chep tu part_bv.py.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
LUAT = {d: pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index) for d in GD}
NGUON = {"da cong bo": ROOT / "results/gr1_gcn/classification_{}_test_predictions.csv",
         "chuan hoa readout": ROOT / "results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{}.csv",
         "CF": OUT / "cf_identity/{}_test_predictions.csv",
         "CL": OUT / "cl_identity_amr/{}_test_predictions.csv"}


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            continue
        g = pd.read_csv(p, dtype={"genome_id": str}).set_index("genome_id")
        lab = Y[d].reindex(g.index); keep = lab.notna().to_numpy(); t = lab.to_numpy()[keep] == 1
        ids = g.index[keep]; pg = g.probability.to_numpy()[keep]; lu = LUAT[d].reindex(ids).to_numpy(); k = int(lu.sum())
        rows.append(dict(mo_hinh=nm, thuoc=d, n=int(keep.sum()), R=int(t.sum()), ngan_sach=k, FN_luat=int((t & ~lu).sum()),
                         FN_ns=fn_q(pg, t, k)))
T = pd.DataFrame(rows)
T.round(2).to_csv(OUT / "cq_ngan_sach.csv", index=False)
pd.set_option("display.width", 200)
print(T.pivot_table(index="thuoc", columns="mo_hinh", values="FN_ns").round(2).to_string())
G = T.groupby("mo_hinh").agg(so_thuoc=("thuoc", "size"), R=("R", "sum"), FN_luat=("FN_luat", "sum"), FN_ns=("FN_ns", "sum"))
print("\ngop:\n" + G.round(2).to_string())
g0 = G.loc["da cong bo"]
assert int(g0.R) == 103 and int(g0.FN_luat) == 5 and abs(g0.FN_ns - 59.0) < 1e-9, g0     # khop dot BV

print("\n" + "=" * 30, "cham du doan")
f1 = G.at["chuan hoa readout", "FN_ns"]
print(f"CQ1 du doan: ban chuan hoa bo sot it nhat 15 -> {f1:.2f} -> {'dat' if f1 >= 15 else 'TRUOT'}")
for nm, ten, cond, txt in (("CL", "CQ2", lambda v: v <= 10, "nhieu nhat 10"), ("CF", "CQ3", lambda v: v >= 15, "it nhat 15")):
    if nm in G.index and G.at[nm, "so_thuoc"] == 5:
        v = G.at[nm, "FN_ns"]
        print(f"{ten} du doan: {nm} bo sot {txt} -> {v:.2f} -> {'dat' if cond(v) else 'TRUOT'}")
    else:
        print(f"{ten}: {nm} chua xong du nam thuoc, chua cham")
