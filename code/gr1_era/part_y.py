"""Dot Y: bat doi xung la chuyen nguong hay chuyen xep hang.

  python code/gr1_era/part_y.py > results/gr1_era_20261208/part_y_console.txt
"""
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402
K.utf8()
rng = np.random.default_rng(20261208)
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]


def best_f1(y, p):
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    k = int(np.argmax(f1))
    return float(f1[k]), int(fn[k]), int(fp[k])


rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]
    p_rand = np.full(len(y), np.nan); perm = rng.permutation(idx)
    for f in range(5):
        te = perm[f::5]; tr = np.setdiff1d(idx, te)
        p_rand[te] = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pc = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        t = y[te]
        f1c, fnc, fpc = best_f1(t, pc)
        f1r, fnr, fpr = best_f1(t, p_rand[te])
        rows.append(dict(thuoc=d, thoi_ky=e, n=len(te), R=int(t.sum()),
                         ap_ngau_nhien=average_precision_score(t, p_rand[te]), ap_khac=average_precision_score(t, pc),
                         auc_ngau_nhien=roc_auc_score(t, p_rand[te]), auc_khac=roc_auc_score(t, pc),
                         FN_khac=int((t & (pc < .5)).sum()), FP_khac=int(((1 - t) & (pc >= .5)).sum()),
                         FN_ngau_nhien=int((t & (p_rand[te] < .5)).sum()),
                         duong_khac=float((pc >= .5).mean()), duong_that=float(t.mean()),
                         FN_than_khac=fnc, FN_than_ngau_nhien=fnr))
V = pd.DataFrame(rows)
V.round(4).to_csv(OUT / "y_threshold.csv", index=False)
g = V.groupby("thoi_ky").agg(R=("R", "sum"), FN_nn=("FN_ngau_nhien", "sum"), FN_kt=("FN_khac", "sum"),
                             FP_kt=("FP_khac", "sum"), FN_than_nn=("FN_than_ngau_nhien", "sum"),
                             FN_than_kt=("FN_than_khac", "sum"),
                             ap_nn=("ap_ngau_nhien", "mean"), ap_kt=("ap_khac", "mean"),
                             auc_nn=("auc_ngau_nhien", "mean"), auc_kt=("auc_khac", "mean"))
g["bo_sot_nn"] = (g.FN_nn / g.R).round(4); g["bo_sot_kt"] = (g.FN_kt / g.R).round(4)
g["khoang_cach_nguong_05"] = (g.bo_sot_kt - g.bo_sot_nn).round(4)
g["bo_sot_than_nn"] = (g.FN_than_nn / g.R).round(4); g["bo_sot_than_kt"] = (g.FN_than_kt / g.R).round(4)
g["khoang_cach_nguong_than"] = (g.bo_sot_than_kt - g.bo_sot_than_nn).round(4)
g[["ap_nn", "ap_kt", "auc_nn", "auc_kt"]] = g[["ap_nn", "ap_kt", "auc_nn", "auc_kt"]].round(4)
print(g[["R", "bo_sot_nn", "bo_sot_kt", "khoang_cach_nguong_05", "bo_sot_than_nn", "bo_sot_than_kt",
         "khoang_cach_nguong_than", "ap_nn", "ap_kt", "auc_nn", "auc_kt"]].to_string())
g.round(4).to_csv(OUT / "y_pooled.csv")
d_ap = float(g.at["cu", "ap_nn"] - g.at["cu", "ap_kt"])
print(f"\nY1 du doan: AP tut duoi 0,05 o thoi ky cu -> tut {d_ap:.4f} (bo sot tut "
      f"{g.at['cu','khoang_cach_nguong_05']:.4f}) -> {'dat' if d_ap < 0.05 else 'TRUOT'}")
kt = float(g.at["cu", "khoang_cach_nguong_than"])
print(f"Y2 du doan: voi nguong than, khoang cach duoi 0,05 -> {kt:+.4f} -> {'dat' if kt < 0.05 else 'TRUOT'}")
print("\nY3 ti le du doan duong so voi ti le khang that:")
h = V.groupby("thoi_ky")[["duong_khac", "duong_that"]].mean().round(4)
print(h.to_string())
ok3 = (h.at["cu", "duong_khac"] < h.at["cu", "duong_that"]) and (h.at["moi", "duong_khac"] > h.at["moi", "duong_that"])
print(f"Y3 du doan: thieu o thoi ky cu va thua o thoi ky moi -> {'dat' if ok3 else 'TRUOT'}")
print("\nbao nham cua nhanh vuot thoi ky:", g.FP_kt.to_dict())
