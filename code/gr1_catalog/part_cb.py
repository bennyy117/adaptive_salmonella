"""Dot CB: chuong bao khong can nhan khi doi serovar (dem thu muoi bay).

  /c/Python313/python.exe code/gr1_catalog/part_cb.py > results/gr1_catalog_20261208/part_cb_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CB.md.
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
T0 = time.time()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]
D9 = [d for d in K.DRUGS if d != "CIP"]
Xe, Ye, sv = K.load_external()
X = Xe.to_numpy().astype(float); svs = np.asarray(sv)
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
SER = sorted(pd.unique(svs))
print(f"{len(Xe)} bo gen | {X.shape[1]} cot | serovar {SER}")


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def du(c, tr, te, y):
    m = fit(c, tr, y)
    return m.predict_proba(X[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))


def cv(c, idx, y, hat):
    perm = np.random.default_rng(hat).permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]; pr[te] = du(c, np.setdiff1d(idx, te), te, y)
    return pr


def chon_C(tr, y):
    best, arg = -1.0, 1.0
    for c in CS:
        pr = cv(c, tr, y, 20261213)
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


rows = []
for d in D9:
    yv = Ye[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int); idx = np.where(ok)[0]
    lu = K.rule_pred(Xe, CAT, d)
    for v in SER:
        te = np.where(ok & (svs == v))[0]; tr = np.where(ok & (svs != v))[0]
        if len(te) == 0:
            continue
        c = chon_C(tr, y)
        pk = du(c, tr, te, y)
        pcv = cv(c, tr, y, 20261214)[tr]
        pn = np.mean([cv(c, idx, y, h)[te] for h in HAT], axis=0)
        t = y[te] == 1
        rows.append(dict(thuoc=d, serovar=v, C=c, n_tr=len(tr), n_te=len(te),
                         bd_nen=int(((pcv >= .5) != lu[tr]).sum()), bd_trien_khai=int(((pk >= .5) != lu[te]).sum()),
                         loi_bo=int(((pk >= .5) != t).sum()), loi_nn=int(((pn >= .5) != t).sum()),
                         loi_luat=int((lu[te] != t).sum())))
    print(f"   ... {d} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows); S.to_csv(OUT / "cb_chuong_serovar.csv", index=False)
G = S.groupby("serovar")[["n_tr", "n_te", "bd_nen", "bd_trien_khai", "loi_bo", "loi_nn", "loi_luat"]].sum()
G["nen"] = G.bd_nen / G.n_tr; G["trien_khai"] = G.bd_trien_khai / G.n_te; G["tang"] = G.trien_khai - G.nen
G["ti_so"] = G.trien_khai / G.nen; G["phat"] = (G.loi_bo - G.loi_nn) / G.n_te
pd.set_option("display.width", 200)
print("\n" + "=" * 30, "theo serovar giu lai, gop chin thuoc")
print(G.round(4).to_string())
tot = G.sum()
r1 = float((tot.bd_trien_khai / tot.n_te) / (tot.bd_nen / tot.n_tr))
rho = spearmanr(G.tang, G.phat).correlation
print(f"\ngop: bat dong nen {tot.bd_nen / tot.n_tr:.4f}, trien khai {tot.bd_trien_khai / tot.n_te:.4f}, ti so {r1:.3f} | "
      f"loi: mo hinh bo serovar {int(tot.loi_bo)}, chia ngau nhien {int(tot.loi_nn)}, luat {int(tot.loi_luat)}")
print(f"Spearman muc tang bat dong voi muc phat serovar: {rho:.3f}")
print("\n" + "=" * 30, "cham du doan")
print(f"CB1 du doan: ti so it nhat 1,5 -> {r1:.3f} -> {'dat' if r1 >= 1.5 else 'TRUOT'}")
print(f"CB2 du doan: Spearman it nhat 0,5 -> {rho:.3f} -> {'dat' if rho >= 0.5 else 'TRUOT'}")
a, b = G.phat.idxmax(), G.tang.idxmax()
print(f"CB3 du doan: serovar phat lon nhat ({a}) cung tang bat dong lon nhat ({b}) -> {'dat' if a == b else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
