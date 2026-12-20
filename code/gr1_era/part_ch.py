"""Dot CH: luat hon mo hinh co phai nho phan biet duoc ben trong mot dong khong (dem thu muoi chin).

  /c/Python313/python.exe code/gr1_era/part_ch.py > results/gr1_era_20261208/part_ch_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CH.md.
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
T0 = time.time()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
KG = {"L1 accessory": Xacc[:, C.band(Xacc)], "L1 30 ho": Xfam.to_numpy().astype(float)}
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
cl = s.k150.to_numpy()


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(X, c, tr, y):
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def cv(X, c, idx, y, hat):
    perm = np.random.default_rng(hat).permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]; pr[te] = fit(X, c, np.setdiff1d(idx, te), y).predict_proba(X[te])[:, 1]
    return pr


def chon_C(X, idx, y):
    best, arg = -1.0, 1.0
    for c in CS:
        pr = cv(X, c, idx, y, 20261213)
        v = f1(y[idx] == 1, pr[idx] >= .5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


def trong_dong(y, sc, c):
    hon = cap = 0.0
    for k in np.unique(c):
        m = c == k; r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]; hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


tong = {}; rows = []
for d in K.PRIMARY:
    yv = Y[d]; ok = yv.notna().to_numpy(); y = np.where(ok, yv.to_numpy(), 0).astype(int); idx = np.where(ok)[0]
    diem = {"luat": K.rule_pred(Xfam, CAT, d).astype(float)}
    for kg, X in KG.items():
        c = chon_C(X, idx, y)
        diem[kg] = np.mean([cv(X, c, idx, y, h) for h in HAT], axis=0)
    for nm, sc in diem.items():
        h, c_ = trong_dong(y[idx], sc[idx], cl[idx])
        t = tong.setdefault(nm, [0.0, 0.0]); t[0] += h; t[1] += c_
        rows.append(dict(thuoc=d, mo_hinh=nm, cap=c_, auc_trong_dong=h / c_ if c_ else np.nan))
    print(f"   ... {d} xong, {time.time()-T0:.0f}s", flush=True)
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "ch_trong_dong.csv", index=False)
pd.set_option("display.width", 200)
print(T.pivot_table(index="thuoc", columns="mo_hinh", values="auc_trong_dong").round(4).to_string())
w = {nm: h / c_ for nm, (h, c_) in tong.items()}
print("\ngop bay thuoc, dien tich ROC trong dong k150:", {k: round(v, 4) for k, v in w.items()}, "| so cap", int(tong["luat"][1]))
print("\n" + "=" * 30, "cham du doan")
print(f"CH1 du doan: luat it nhat 0,93 -> {w['luat']:.4f} -> {'dat' if w['luat'] >= 0.93 else 'TRUOT'}")
print(f"CH2 du doan: luat it nhat bang L1 accessory -> {w['luat']:.4f} so voi {w['L1 accessory']:.4f} -> "
      f"{'dat' if w['luat'] >= w['L1 accessory'] else 'TRUOT'}")
print(f"CH3 du doan: L1 30 ho it nhat 0,93 -> {w['L1 30 ho']:.4f} -> {'dat' if w['L1 30 ho'] >= 0.93 else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
