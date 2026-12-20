"""Kiem toan era_pu, X1: voi L1 (C=1), khoang cach o chieu XUOI (huan luyen 2015..2016, kiem 2017..2022) co that khong.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_10_x1_l1_forward_bootstrap.py > results/gr1_audit_20261208/era_pu_10_x1_l1_forward_console.txt

Buoc 03 cho thay khoang cach (khac thoi ky tru ngau nhien) cua L1 duong o ca 20 cach chia. Day them khoang bootstrap
theo bo gen (mo hinh giu nguyen, lay mau lai tap kiem), cho ca hai chieu, voi nhanh ngau nhien la trung binh 10 hat
cua part_s (1000..1009). Chi chay L1 (liblinear, random_state=0, nhu part_u).
"""
import sys
import time
import warnings
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
D = L.load()
old = D["old"]; n = len(old)
M = D["X"][:, D["band"]].astype(np.float64)
ERA = {"cu": old, "moi": ~old}
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
KW = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0, max_iter=5000)
t0 = time.time()


def fitp(tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**KW).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


Rg = np.zeros(n); fn_c = np.zeros(n); fn_r = np.zeros(n)
for d in L.PRIMARY:
    t = OKM[d] & (YI[d] == 1); Rg += t
    p = np.ones(n)
    for e in ("cu", "moi"):
        te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
        p[te] = fitp(tr, te, YI[d])
    fn_c += t & (p < 0.5)
for seed in range(10):
    rng = np.random.default_rng(1000 + seed)
    for d in L.PRIMARY:
        t = OKM[d] & (YI[d] == 1)
        idx = np.where(OKM[d])[0]; perm = rng.permutation(idx); p = np.ones(n)
        for f in range(5):
            te = perm[f::5]
            p[te] = fitp(np.setdiff1d(idx, te), te, YI[d])
        fn_r += (t & (p < 0.5)) / 10.0
print(f"mo hinh xong [{time.time() - t0:.0f} giay]", flush=True)

g = np.random.default_rng(2718)
B = 4000
for e, label in (("cu", "chieu nguoc (kiem 2015..2016)"), ("moi", "chieu xuoi (kiem 2017..2022)")):
    ids = np.where(ERA[e])[0]
    point = (fn_c[ids].sum() - fn_r[ids].sum()) / Rg[ids].sum()
    draws = ids[g.integers(0, len(ids), size=(B, len(ids)))]
    stat = (fn_c[draws].sum(axis=1) - fn_r[draws].sum(axis=1)) / Rg[draws].sum(axis=1)
    lo, hi = np.percentile(stat, [2.5, 97.5])
    worse = int((fn_c[ids] > fn_r[ids] + 1e-9).sum()); better = int((fn_c[ids] < fn_r[ids] - 1e-9).sum())
    print(f"  L1, C=1, {label}: FN khac thoi ky {int(fn_c[ids].sum())}, FN ngau nhien tb {fn_r[ids].sum():.1f}, R {int(Rg[ids].sum())} "
          f"| khoang cach gop {point:+.4f} | bootstrap 95% theo bo gen [{lo:+.4f}; {hi:+.4f}] | ti le mau <= 0: {float((stat <= 0).mean()):.4f} "
          f"| bo gen bi bo sot nhieu hon khi vuot thoi ky {worse}, it hon {better}")
print(f"   [{time.time() - t0:.0f} giay]")
