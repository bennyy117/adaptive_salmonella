"""Dot CU: khoang tin cay bootstrap cho loi the cua bang tra khi trien khai tung nam (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cu.py > results/gr1_era_20261208/part_cu_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CU.md. Goc lan, chon C va khop chep tu part_ca.py (va part_bu.py,
cung mot cach cho L1 accessory). Khop lai, luu du doan tung o, doi chieu tong voi BU va CA, roi bootstrap theo bo gen.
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
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
yr = s.year.to_numpy()
M = Xacc[:, C.band(Xacc)]; F = Xfam.to_numpy().astype(float)
KG = {"L1 ho gene": F, "L1 accessory": M}
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DR = list(K.PRIMARY)


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(X, c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def chon_C(X, tr, y, hat=20261213):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, 1.0
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            m = fit(X, c, np.setdiff1d(tr, te), y)
            pr[te] = m.predict_proba(X[te])[:, 1] if m else float(y[tr].mean())
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


rows = []
for t_ in range(2016, 2022):
    for d in DR:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        te = np.where(ok & (yr == t_ + 1))[0]; tr = np.where(ok & (yr <= t_))[0]
        lu = K.rule_pred(Xfam, CAT, d)[te]
        pred = {"bang tra": lu.astype(bool)}
        for kg, X in KG.items():
            c = chon_C(X, tr, y); m = fit(X, c, tr, y)
            pk = m.predict_proba(X[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))
            pred[kg] = pk >= 0.5
        for j, i in enumerate(te):
            r = dict(nam=t_ + 1, thuoc=d, bo_gen=s.index[i], nhan=int(y[i]))
            for nm, p in pred.items():
                r[nm] = int(p[j])
            rows.append(r)
    print(f"   ... kiem {t_ + 1} xong, {time.time()-T0:.0f}s", flush=True)
D = pd.DataFrame(rows)
D.to_csv(OUT / "cu_du_doan_tung_o.csv", index=False)
MO = ["bang tra", "L1 ho gene", "L1 accessory"]
for nm in MO:
    D["loi " + nm] = (D[nm] != D.nhan).astype(int)
tong = {nm: (int(((D[nm] == 0) & (D.nhan == 1)).sum()), int(((D[nm] == 1) & (D.nhan == 0)).sum())) for nm in MO}
print("bo sot, bao nham:", tong)
assert tong == {"bang tra": (9, 7), "L1 ho gene": (16, 6), "L1 accessory": (64, 30)}, tong     # khop dot BU va CA
G = D.groupby("bo_gen")[["loi " + nm for nm in MO]].sum()
rng = np.random.default_rng(20261223)
B = {nm: [] for nm in MO[1:]}
for _ in range(2000):
    ix = rng.integers(0, len(G), len(G))
    g = G.iloc[ix].sum()
    for nm in MO[1:]:
        B[nm].append(g["loi " + nm] - g["loi bang tra"])
kq = {}
for nm in MO[1:]:
    obs = int(G["loi " + nm].sum() - G["loi bang tra"].sum())
    lo, hi = np.quantile(B[nm], [0.025, 0.975])
    kq[nm] = (obs, lo, hi)
    print(f"{nm} tru bang tra: hieu tong loi {obs}, khoang 95 phan tram {lo:.1f} toi {hi:.1f}")
pd.DataFrame([dict(mo_hinh=k, hieu=v[0], duoi=v[1], tren=v[2]) for k, v in kq.items()]).to_csv(OUT / "cu_bootstrap.csv", index=False)
print(f"so bo gen trien khai: {len(G)}, so o: {len(D)}")

print("\n" + "=" * 30, "cham du doan")
o, lo, hi = kq["L1 ho gene"]
print(f"CU1 du doan: khoang cua L1 ho gene tru bang tra chua 0 -> [{lo:.1f}; {hi:.1f}] -> {'dat' if lo <= 0 <= hi else 'TRUOT'}")
o, lo, hi = kq["L1 accessory"]
print(f"CU2 du doan: khoang cua L1 accessory tru bang tra khong chua 0 -> [{lo:.1f}; {hi:.1f}] -> {'dat' if not (lo <= 0 <= hi) else 'TRUOT'}")
