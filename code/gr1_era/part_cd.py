"""Dot CD: cho GCN cua GR1 xep nguoc trong dong co lap lai o cac lan chay vuot thoi ky khong (dem thu muoi tam).

  /c/Python313/python.exe code/gr1_era/part_cd.py > results/gr1_era_20261208/part_cd_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CD.md.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
old = (s.year <= 2016)
k150 = s.k150
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
CHIEU = {"cu": "gcn_train_moi_kiem_cu", "moi": "gcn_train_cu_kiem_moi"}


def trong_cum(y, sc, cl):
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k; r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]; hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


rows = []; H = C_ = 0.0
for d in GD:
    lab = pd.read_csv(ROOT / f"data/gr1_gcn/{d}_label.csv", index_col=0).iloc[:, 0].reindex(s.index)
    for e, thu in CHIEU.items():
        g = pd.read_csv(OUT / thu / f"classification_{d}_test_predictions.csv").set_index("genome_id")
        ids = g.index; y = g.y.to_numpy().astype(int); sc = g.probability.to_numpy()
        assert (lab.reindex(ids).to_numpy() == y).all()
        cl = k150.reindex(ids).to_numpy()
        h, c_ = trong_cum(y, sc, cl); H += h; C_ += c_
        tr_ids = s.index[(~old) if e == "cu" else old]
        ytr = lab.reindex(tr_ids).to_numpy(); ctr = k150.reindex(tr_ids).to_numpy(); p0 = ytr.mean()
        agg = pd.DataFrame({"c": ctr, "y": ytr}).groupby("c").y.agg(["sum", "count"])
        rate = ((agg["sum"] + p0) / (agg["count"] + 1)).to_dict()
        sl = np.array([rate.get(c, p0) for c in cl])
        rows.append(dict(thuoc=d, thoi_ky_kiem=e, n=len(ids), R=int(y.sum()), auc_gcn=roc_auc_score(y, sc),
                         auc_dong=roc_auc_score(y, sl), cap_trong_cum=c_, auc_trong_cum=h / c_ if c_ else np.nan,
                         cum_khong_co_o_thoi_ky_kia=int(np.mean([c not in rate for c in cl]) * 100)))
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "cd_gcn_vuot_thoi_ky.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(4).to_string(index=False))
M = T.groupby("thuoc")[["auc_gcn", "auc_dong"]].mean()
print("\ntrung binh hai chieu theo thuoc:\n" + M.round(4).to_string())
print(f"\ndien tich ROC trong cum k150, cung thoi ky, gop: {H / C_:.4f} ({C_:.0f} cap)")
print("\n" + "=" * 30, "cham du doan")
print(f"CD1 du doan: trong cum nhieu nhat 0,50 -> {H / C_:.4f} -> {'dat' if H / C_ <= 0.50 else 'TRUOT'}")
n2 = int((M.auc_dong < M.auc_gcn).sum())
print(f"CD2 du doan: bang tra dong vuot thoi ky thap hon GCN o it nhat 3 tren 5 thuoc -> {n2}/5 -> {'dat' if n2 >= 3 else 'TRUOT'}")
