"""Dot U: siet phat L1 co lam mat muc phat khi vuot thoi ky khong.

  python code/gr1_era/part_u.py > results/gr1_era_20261208/part_u_console.txt
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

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
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
GRID = [("L2, C=1 (hien nay)", dict(penalty="l2", C=1.0)),
        ("L1, C=1", dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)),
        ("L1, C=0,1", dict(penalty="l1", C=0.1, solver="liblinear", random_state=0)),
        ("L1, C=0,03", dict(penalty="l1", C=0.03, solver="liblinear", random_state=0)),
        ("L1, C=0,01", dict(penalty="l1", C=0.01, solver="liblinear", random_state=0))]


def fit(kw, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean())), 0
    m = LogisticRegression(max_iter=5000, **kw).fit(M[tr], y[tr])
    return m.predict_proba(M[te])[:, 1], int((m.coef_[0] != 0).sum())


rows = []
for name, kw in GRID:
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        p = np.full(len(y), np.nan); nz = []
        perm = rng.permutation(idx)
        for f in range(5):
            te = perm[f::5]
            pr, n = fit(kw, np.setdiff1d(idx, te), te, y)
            p[te] = pr; nz.append(n)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            pc, nc = fit(kw, tr, te, y)
            t = y[te] == 1
            rows.append(dict(phat=name, thuoc=d, thoi_ky=e, R=int(t.sum()),
                             FN_ngau_nhien=int((t & (p[te] < 0.5)).sum()),
                             FN_khac_thoi_ky=int((t & (pc < 0.5)).sum()),
                             FP_ngau_nhien=int((~t & (p[te] >= 0.5)).sum()),
                             FP_khac_thoi_ky=int((~t & (pc >= 0.5)).sum()),
                             TP_ngau_nhien=int((t & (p[te] >= 0.5)).sum()),
                             TP_khac_thoi_ky=int((t & (pc >= 0.5)).sum()),
                             cot_khac_0=nc, cot_khac_0_cv=float(np.mean(nz))))
U = pd.DataFrame(rows)
U.to_csv(OUT / "u_l1_sweep.csv", index=False)
g = U.groupby(["phat", "thoi_ky"]).agg(R=("R", "sum"), FN_nn=("FN_ngau_nhien", "sum"),
                                       FN_kt=("FN_khac_thoi_ky", "sum"), cot=("cot_khac_0", "mean"),
                                       FP_nn=("FP_ngau_nhien", "sum"), FP_kt=("FP_khac_thoi_ky", "sum"),
                                       TP_nn=("TP_ngau_nhien", "sum"), TP_kt=("TP_khac_thoi_ky", "sum"))
g["bo_sot_ngau_nhien"] = (g.FN_nn / g.R).round(4)
g["bo_sot_khac_thoi_ky"] = (g.FN_kt / g.R).round(4)
g["khoang_cach"] = (g.bo_sot_khac_thoi_ky - g.bo_sot_ngau_nhien).round(4)
g["cot"] = g.cot.round(0)
g["f1_ngau_nhien"] = (2 * g.TP_nn / (2 * g.TP_nn + g.FN_nn + g.FP_nn)).round(4)
g["f1_khac_thoi_ky"] = (2 * g.TP_kt / (2 * g.TP_kt + g.FN_kt + g.FP_kt)).round(4)
print(g[["R", "bo_sot_ngau_nhien", "bo_sot_khac_thoi_ky", "khoang_cach", "FP_nn", "FP_kt",
         "f1_ngau_nhien", "f1_khac_thoi_ky", "cot"]]
      .reindex([n for n, _ in GRID], level=0).to_string())
g.round(4).to_csv(OUT / "u_l1_pooled.csv")

base_nn = float(g.at[("L2, C=1 (hien nay)", "cu"), "bo_sot_ngau_nhien"])
best = None
for name, _ in GRID:
    if name.startswith("L2"):
        continue
    kc = float(g.at[(name, "cu"), "khoang_cach"]); nn = float(g.at[(name, "cu"), "bo_sot_ngau_nhien"])
    cot = float(g.at[(name, "cu"), "cot"])
    print(f"  {name}: khoang cach {kc:+.4f} | bo sot chia ngau nhien {nn:.4f} "
          f"(L2 la {base_nn:.4f}) | cot khac 0 {cot:.0f}")
    if kc < 0.05 and best is None:
        best = (name, kc, nn, cot)
print(f"U1 du doan: co mot muc L1 voi khoang cach duoi 0,05 -> "
      f"{'dat, ' + best[0] if best else 'TRUOT'}")
if best:
    print(f"U2 du doan: o muc do, bo sot chia ngau nhien khong te hon 0,02 so voi L2 -> "
          f"{best[2] - base_nn:+.4f} -> {'dat' if best[2] - base_nn <= 0.02 else 'TRUOT'}")
    print(f"U3 du doan: duoi 100 cot khac 0 -> {best[3]:.0f} -> {'dat' if best[3] < 100 else 'TRUOT'}")
