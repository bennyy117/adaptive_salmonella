"""Dot CS: ban GCN chuan hoa bo sot ca khang lac dong (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cs.py > results/gr1_era_20261208/part_cs_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CS.md. Ngan sach chep tu part_cq.py, ti le dong lam tron nhu part_bw.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
DATA = ROOT / "data/gr1_gcn"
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
SP = json.load(open(DATA / "splits.json")); genomes = np.load(DATA / "graphs.npz", allow_pickle=True)["genomes"]
NGUON = {"chuan hoa readout": ROOT / "results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{}.csv",
         "CF": OUT / "cf_identity/{}_test_predictions.csv", "CL": OUT / "cl_identity_amr/{}_test_predictions.csv"}


def p_goi(p, k):
    hi = rankdata(-p, method="max"); lo = rankdata(-p, method="min")
    return np.where(hi <= k, 1.0, np.where(lo > k, 0.0, (k - (lo - 1)) / (hi - lo + 1)))


rows = []
for nm, pat in NGUON.items():
    for d in GD:
        p = Path(str(pat).format(d))
        if not p.exists():
            continue
        g = pd.read_csv(p).set_index("genome_id")
        lab = Y[d].reindex(g.index); keep = lab.notna().to_numpy()
        ids = g.index[keep]; t = lab.to_numpy()[keep] == 1; pg = g.probability.to_numpy()[keep]
        k = int(K.rule_pred(Xfam, CAT, d)[s.index.get_indexer(ids)].sum())
        pc = p_goi(pg, k)
        tr = genomes[np.asarray(sorted(SP[d]["train"] + SP[d]["val"]), dtype=int)]
        ltr = Y[d].reindex(tr); ltr = ltr[ltr.notna()]
        p0 = float(ltr.mean())
        cl = pd.DataFrame({"c": s.k150.reindex(ltr.index).to_numpy(), "y": ltr.to_numpy()}).groupby("c").y.agg(["sum", "count"])
        rate = ((cl["sum"] + p0) / (cl["count"] + 1)).to_dict()
        rr = np.array([rate.get(c, p0) for c in s.k150.reindex(ids).to_numpy()])
        for i in np.where(t)[0]:
            rows.append(dict(mo_hinh=nm, thuoc=d, bo_gen=ids[i], p_goi=pc[i], bi_bo_sot=int(pc[i] < 0.5), ti_le_dong=rr[i]))
D = pd.DataFrame(rows)
D.round(4).to_csv(OUT / "cs_lac_dong.csv", index=False)
assert abs((1 - D[D.mo_hinh == "chuan hoa readout"].p_goi).sum() - 36.0) < 1e-6     # khop dot CQ
pd.set_option("display.width", 200)
T = D.groupby(["mo_hinh", "bi_bo_sot"]).ti_le_dong.agg(["size", "median", "mean"])
print(T.round(4).to_string())
m = D[D.mo_hinh == "chuan hoa readout"]
a = m[m.bi_bo_sot == 1].ti_le_dong; b = m[m.bi_bo_sot == 0].ti_le_dong
pv = mannwhitneyu(a, b, alternative="less").pvalue
dm = float(b.median() - a.median())
print(f"\nban chuan hoa: {len(a)} ca bi bo sot, {len(b)} ca duoc goi; chenh trung vi {dm:.4f}; Mann Whitney mot phia p {pv:.5f}")
print("phan bo ti le dong o ca bi bo sot:", np.round(np.sort(a.to_numpy()), 3).tolist())

print("\n" + "=" * 30, "cham du doan")
print(f"CS1 du doan: chenh trung vi it nhat 0,2 va p duoi 0,05 -> {dm:.4f}, p {pv:.5f} -> {'dat' if dm >= 0.2 and pv < 0.05 else 'TRUOT'}")
