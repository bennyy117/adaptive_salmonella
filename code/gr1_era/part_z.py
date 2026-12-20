"""Dot Z (chot truoc o day, truoc khi chay): L1 hon L2 vi xep hang tot hon hay vi nguong dung hon.

Y cho thay 75 phan tram muc phat la chuyen nguong. U cho thay doi L2 sang L1 lam mat 81 phan tram
muc phat. Hai dieu do co the la mot. Chot truoc:
  Z1. AP cua L1 tren thoi ky cu (nhanh vuot thoi ky) hon AP cua L2 it nhat 0,02. Tuc L1 that su
      xep hang tot hon, khong chi dat nguong dung hon.
  Z2. Khoang cach giua nguong 0,5 va nguong than cua L1 nho hon cua L2 o ca hai thoi ky. Tuc L1
      con hieu chinh tot hon.

  python code/gr1_era/part_z.py > results/gr1_era_20261208/part_z_console.txt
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
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
FITS = {"L2, C=1": dict(penalty="l2", C=1.0), "L1, C=1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}


def best_f1_fn(y, p):
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    return int(fn[int(np.argmax(f1))])


rows = []
for name, kw in FITS.items():
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            p = LogisticRegression(max_iter=5000, **kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
            t = y[te]
            rows.append(dict(phat=name, thuoc=d, thoi_ky=e, R=int(t.sum()),
                             FN05=int((t & (p < .5)).sum()), FP05=int(((1 - t) & (p >= .5)).sum()),
                             FN_than=best_f1_fn(t, p),
                             ap=average_precision_score(t, p), auc=roc_auc_score(t, p)))
Z = pd.DataFrame(rows)
Z.round(4).to_csv(OUT / "z_l1_vs_l2.csv", index=False)
g = Z.groupby(["phat", "thoi_ky"]).agg(R=("R", "sum"), FN05=("FN05", "sum"), FP05=("FP05", "sum"),
                                       FN_than=("FN_than", "sum"), ap=("ap", "mean"), auc=("auc", "mean"))
g["bo_sot_05"] = (g.FN05 / g.R).round(4)
g["bo_sot_than"] = (g.FN_than / g.R).round(4)
g["gia_cua_nguong"] = (g.bo_sot_05 - g.bo_sot_than).round(4)
g[["ap", "auc"]] = g[["ap", "auc"]].round(4)
print(g[["R", "bo_sot_05", "bo_sot_than", "gia_cua_nguong", "FP05", "ap", "auc"]].to_string())
g.round(4).to_csv(OUT / "z_pooled.csv")
d_ap = float(g.at[("L1, C=1", "cu"), "ap"] - g.at[("L2, C=1", "cu"), "ap"])
print(f"\nZ1 du doan: AP cua L1 hon L2 tu 0,02 o thoi ky cu -> {d_ap:+.4f} -> "
      f"{'dat' if d_ap >= 0.02 else 'TRUOT'}")
ok2 = all(g.at[("L1, C=1", e), "gia_cua_nguong"] < g.at[("L2, C=1", e), "gia_cua_nguong"] for e in ("cu", "moi"))
print("Z2 gia cua nguong (bo sot o 0,5 tru bo sot o nguong than):",
      {e: (float(g.at[("L2, C=1", e), "gia_cua_nguong"]), float(g.at[("L1, C=1", e), "gia_cua_nguong"]))
       for e in ("cu", "moi")}, "(L2, L1)")
print(f"Z2 du doan: L1 nho hon o ca hai thoi ky -> {'dat' if ok2 else 'TRUOT'}")
