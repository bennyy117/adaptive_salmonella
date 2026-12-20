"""Dot BU: trien khai tung nam mot (goc lan), luat so voi L1 va L2 (dem thu muoi lam).

  /c/Python313/python.exe code/gr1_era/part_bu.py > results/gr1_era_20261208/part_bu_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BU.md. Mo hinh va nhanh chia ngau nhien chep
tu part_br.py. Nhanh chia ngau nhien chi phu thuoc thuoc va C nen duoc tinh mot lan cho moi cap ay.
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
yr = s.year.to_numpy()
M = Xacc[:, C.band(Xacc)]
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DR = list(K.PRIMARY)
print(f"{len(s)} bo gen | {M.shape[1]} cot | nam {dict(zip(*np.unique(yr, return_counts=True)))}")


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(phat, c, tr, y):
    if len(np.unique(y[tr])) < 2:
        return None
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty=phat, C=c,
                              random_state=0).fit(M[tr], y[tr])


def chon_C(tr, y, hat=20261213):
    perm = np.random.default_rng(hat).permutation(tr)
    best, arg = -1.0, 1.0
    for c in CS:
        pr = np.full(len(y), np.nan)
        for f_ in range(5):
            te = perm[f_::5]
            m = fit("l1", c, np.setdiff1d(tr, te), y)
            pr[te] = m.predict_proba(M[te])[:, 1] if m else float(y[tr].mean())
        v = f1(y[tr] == 1, pr[tr] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


NN = {}


def ngau_nhien(d, phat, c, y, idx):
    key = (d, phat, c)
    if key not in NN:
        acc = []
        for h in HAT:
            perm = np.random.default_rng(h).permutation(idx)
            pr = np.full(len(y), np.nan)
            for f_ in range(5):
                tef = perm[f_::5]
                mm = fit(phat, c, np.setdiff1d(idx, tef), y)
                pr[tef] = mm.predict_proba(M[tef])[:, 1] if mm else float(y[idx].mean())
            acc.append(pr)
        NN[key] = np.mean(acc, axis=0)
    return NN[key]


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for t_ in range(2016, 2022):
    for d in DR:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        te = np.where(ok & (yr == t_ + 1))[0]; tr = np.where(ok & (yr <= t_))[0]
        t = y[te] == 1; R = int(t.sum())
        lu = K.rule_pred(Xfam, CAT, d)[te]
        c1 = chon_C(tr, y)
        out = dict(nam_kiem=t_ + 1, thuoc=d, n=len(te), R=R, C_l1=c1,
                   FN_luat=int((t & ~lu).sum()), FP_luat=int((~t & lu).sum()))
        for phat, c in (("l1", c1), ("l2", 1.0)):
            m = fit(phat, c, tr, y)
            pk = m.predict_proba(M[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))
            pn = ngau_nhien(d, phat, c, y, idx)[te]
            out[f"FN_{phat}"] = int((t & (pk < .5)).sum()); out[f"FP_{phat}"] = int((~t & (pk >= .5)).sum())
            out[f"FNq_{phat}_lan"] = fn_q(pk, t, R); out[f"FNq_{phat}_nn"] = fn_q(pn, t, R)
            out[f"FN_{phat}_nn05"] = int((t & (pn < .5)).sum())
        rows.append(out)
    print(f"   ... cua so toi {t_}, kiem {t_ + 1} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows)
S.to_csv(OUT / "bu_goc_lan.csv", index=False)

G = S.groupby("nam_kiem").sum(numeric_only=True)
G["phat_q_l1"] = (G.FNq_l1_lan - G.FNq_l1_nn) / G.R
G["phat_q_l2"] = (G.FNq_l2_lan - G.FNq_l2_nn) / G.R
print("\n" + "=" * 30, "tung nam kiem, gop bay thuoc")
print(G[["n", "R", "FN_luat", "FP_luat", "FN_l1", "FP_l1", "FN_l2", "FP_l2", "FNq_l1_lan", "FNq_l1_nn", "phat_q_l1",
         "phat_q_l2"]].round(4).to_string())
print("\nC chon cho L1 theo cua so:", S.groupby("nam_kiem").C_l1.apply(lambda v: sorted(v.tolist())).to_dict())


def gop(years, col_a, col_b):
    g = G.loc[years]
    return float((g[col_a].sum() - g[col_b].sum()) / g.R.sum())


tat = list(G.index); dau = [2017, 2018, 2019]; cuoi = [2020, 2021, 2022]
print("\n" + "=" * 30, "gop")
for nm, ys in (("sau nam", tat), ("ba nam dau", dau), ("ba nam cuoi", cuoi)):
    g = G.loc[ys]
    print(f"  {nm}: R {int(g.R.sum())} | bo sot o 0,5: luat {int(g.FN_luat.sum())}, L1 {int(g.FN_l1.sum())}, L2 "
          f"{int(g.FN_l2.sum())} | bao nham: luat {int(g.FP_luat.sum())}, L1 {int(g.FP_l1.sum())}, L2 {int(g.FP_l2.sum())}"
          f" | phat L1 cho cat bang nhau {gop(ys, 'FNq_l1_lan', 'FNq_l1_nn'):+.4f}, L2 {gop(ys, 'FNq_l2_lan', 'FNq_l2_nn'):+.4f}")

print("\n" + "=" * 30, "cham du doan")
b1 = (G.FN_luat < G.FN_l1)
print(f"BU1 du doan: luat bo sot it hon L1 o 0,5 o ca sau nam -> {dict(zip(G.index, zip(G.FN_luat, G.FN_l1)))} -> "
      f"{int(b1.sum())}/6 -> {'dat' if b1.all() else 'TRUOT'}")
p2 = gop(tat, "FNq_l1_lan", "FNq_l1_nn")
print(f"BU2 du doan: gop sau nam, phat L1 o cho cat bang nhau it nhat 0,03 -> {p2:+.4f} -> {'dat' if p2 >= 0.03 else 'TRUOT'}")
pd_, pc_ = gop(dau, "FNq_l1_lan", "FNq_l1_nn"), gop(cuoi, "FNq_l1_lan", "FNq_l1_nn")
print(f"BU3 du doan: ba nam cuoi nho hon ba nam dau -> {pc_:+.4f} so voi {pd_:+.4f} -> {'dat' if pc_ < pd_ else 'TRUOT'}")
b4 = (G.FN_l2 > G.FN_l1)
print(f"BU4 du doan: L2 bo sot nhieu hon L1 o it nhat 4 tren 6 nam -> {dict(zip(G.index, zip(G.FN_l2, G.FN_l1)))} -> "
      f"{int(b4.sum())}/6 -> {'dat' if b4.sum() >= 4 else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
