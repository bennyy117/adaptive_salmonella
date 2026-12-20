"""Dot CA: trien khai tung nam voi mo hinh co ho gene (dem thu muoi bay).

  /c/Python313/python.exe code/gr1_era/part_ca.py > results/gr1_era_20261208/part_ca_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CA.md. Goc lan, chon C va nhanh chia ngau nhien chep
tu part_bu.py; hai khong gian (e) va (b) chep tu part_bt.py.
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
M = Xacc[:, C.band(Xacc)]; F = Xfam.to_numpy().astype(float)
KG = {"(e)": np.column_stack([M, F]), "(b)": F}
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


NN = {}


def ngau_nhien(kg, d, c, y, idx):
    key = (kg, d, c)
    if key not in NN:
        X = KG[kg]; acc = []
        for h in HAT:
            perm = np.random.default_rng(h).permutation(idx)
            pr = np.full(len(y), np.nan)
            for f_ in range(5):
                tef = perm[f_::5]
                mm = fit(X, c, np.setdiff1d(idx, tef), y)
                pr[tef] = mm.predict_proba(X[tef])[:, 1] if mm else float(y[idx].mean())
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
        out = dict(nam_kiem=t_ + 1, thuoc=d, R=R, FN_luat=int((t & ~lu).sum()), FP_luat=int((~t & lu).sum()))
        for kg, X in KG.items():
            c = chon_C(X, tr, y)
            m = fit(X, c, tr, y)
            pk = m.predict_proba(X[te])[:, 1] if m else np.full(len(te), float(y[tr].mean()))
            pn = ngau_nhien(kg, d, c, y, idx)[te]
            out[f"C{kg}"] = c
            out[f"FN{kg}"] = int((t & (pk < .5)).sum()); out[f"FP{kg}"] = int((~t & (pk >= .5)).sum())
            out[f"FNq{kg}_lan"] = fn_q(pk, t, R); out[f"FNq{kg}_nn"] = fn_q(pn, t, R)
        rows.append(out)
    print(f"   ... kiem {t_ + 1} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows); S.to_csv(OUT / "ca_goc_lan_ho_gene.csv", index=False)
G = S.groupby("nam_kiem").sum(numeric_only=True)
for kg in KG:
    G[f"phat{kg}"] = (G[f"FNq{kg}_lan"] - G[f"FNq{kg}_nn"]) / G.R
print("\n" + "=" * 30, "tung nam kiem, gop bay thuoc")
print(G[["R", "FN_luat", "FP_luat", "FN(b)", "FP(b)", "FN(e)", "FP(e)", "phat(b)", "phat(e)"]].round(4).to_string())
tot = G.sum()
pe = float((tot["FNq(e)_lan"] - tot["FNq(e)_nn"]) / tot.R); pb = float((tot["FNq(b)_lan"] - tot["FNq(b)_nn"]) / tot.R)
print(f"\nsau nam: R {int(tot.R)} | bo sot o 0,5: luat {int(tot.FN_luat)}, (b) {int(tot['FN(b)'])}, (e) {int(tot['FN(e)'])} | "
      f"bao nham: luat {int(tot.FP_luat)}, (b) {int(tot['FP(b)'])}, (e) {int(tot['FP(e)'])} | phat cho cat bang nhau (b) {pb:+.4f}, (e) {pe:+.4f}")
print("\n" + "=" * 30, "cham du doan")
print(f"CA1 du doan: (b) bo sot nhieu nhat 18 -> {int(tot['FN(b)'])} -> {'dat' if tot['FN(b)'] <= 18 else 'TRUOT'}")
print(f"CA2 du doan: (e) bo sot nhieu nhat 18 -> {int(tot['FN(e)'])} -> {'dat' if tot['FN(e)'] <= 18 else 'TRUOT'}")
print(f"CA3 du doan: (e) phat cho cat bang nhau nhieu nhat 0,015 -> {pe:+.4f} -> {'dat' if pe <= 0.015 else 'TRUOT'}")
n4 = int((G.FN_luat < G["FN(b)"]).sum())
print(f"CA4 du doan: luat bo sot it hon (b) o it nhat 4 tren 6 nam -> {dict(zip(G.index, zip(G.FN_luat, G['FN(b)'])))} -> "
      f"{n4}/6 -> {'dat' if n4 >= 4 else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")
