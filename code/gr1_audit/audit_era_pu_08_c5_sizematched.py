"""Kiem toan era_pu, C5 (bo sung): muc phat cua L1 o chieu xuoi la do thoi ky hay do co tap huan luyen.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_08_c5_sizematched.py > results/gr1_audit_20261208/era_pu_08_c5_sizematched_console.txt

Phan B cua audit_era_pu_03 cho thay voi L1, khoang cach (khac thoi ky tru ngau nhien du co) o chieu xuoi la +0,06,
lon hon cua L2 (+0,006). Truoc khi goi do la "muc phat thoi ky" phai tach phan do co tap huan luyen (454 so voi ~933),
dung dung nhanh doi chung cat co ma chot truoc dot P doi: tap huan luyen ngau nhien tu ca hai thoi ky, cat xuong
dung so bo gen cua thoi ky kia. 10 hat (8000..8009, cung cach rut voi phan D cua audit_era_pu_02), gop theo o.
Them: quet C cua L2 (boi canh cho cau 'doi mot chu'), chi nhanh khac thoi ky.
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
t0 = time.time()
KW = {"L1, C=1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0, max_iter=5000)}
# so da tinh o audit_era_pu_03 (phan B, 10 hat cua part_s) de dat canh: bo sot ngau nhien du co va khac thoi ky
FULL = {"L1, C=1": {"cu": 0.1123, "moi": 0.1030}}
CROSS_REF = {"L1, C=1": {"cu": 52 / 413, "moi": 83 / 508}}


def fitp(kw, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


def pooled(P, e):
    R = FN = FP = 0
    for d in L.PRIMARY:
        m = OKM[d] & ERA[e]; t = YI[d] == 1; c = P[d] >= 0.5
        R += int((m & t).sum()); FN += int((m & t & ~c).sum()); FP += int((m & ~t & c).sum())
    return R, FN, FP


print("=" * 30, "doi chung cat co cho L1, C=1 (10 hat 8000..8009)")
for name, kw in KW.items():
    # nhanh khac thoi ky tinh lai tai cho de khong phu thuoc so go tay
    Pc = {}
    for d in L.PRIMARY:
        p = np.full(n, np.nan)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te] = fitp(kw, tr, te, YI[d])
        Pc[d] = np.nan_to_num(p, nan=0.0)
    cross = {e: pooled(Pc, e) for e in ("cu", "moi")}
    res = {"cu": [], "moi": []}
    for seed in range(8000, 8010):
        g = np.random.default_rng(seed)
        P = {e: {} for e in ("cu", "moi")}
        for d in L.PRIMARY:
            idx = np.where(OKM[d])[0]
            for e in ("cu", "moi"):
                te = np.where(OKM[d] & ERA[e])[0]
                n_other = int((OKM[d] & ~ERA[e]).sum())
                p = np.zeros(n)
                sub = g.permutation(te)
                for f in range(5):
                    te_f = sub[f::5]
                    pool = np.setdiff1d(idx, te_f)
                    tr_f = g.choice(pool, size=min(n_other, len(pool)), replace=False)
                    p[te_f] = fitp(kw, tr_f, te_f, YI[d])
                P[e][d] = p
        for e in ("cu", "moi"):
            res[e].append(pooled(P[e], e))
    for e in ("cu", "moi"):
        R, FNc, FPc = cross[e]
        ms = [r[1] / r[0] for r in res[e]]
        gap = [FNc / R - m for m in ms]
        print(f"  {name}, kiem tren {e}: khac thoi ky FN {FNc}/{R} = {FNc / R:.4f} (FP {FPc}) | cat co tb {np.mean(ms):.4f} "
              f"({min(ms):.4f} toi {max(ms):.4f}) FN {[r[1] for r in res[e]]} | khoang cach so voi CAT CO {np.mean(gap):+.4f} "
              f"({min(gap):+.4f} toi {max(gap):+.4f}), so hat <= 0: {int(sum(x <= 0 for x in gap))} "
              f"| ngau nhien du co (tu audit 03) {FULL[name][e]:.4f} -> phan do co tap huan luyen {np.mean(ms) - FULL[name][e]:+.4f}")
    print(f"   [{time.time() - t0:.0f} giay]", flush=True)

print("=" * 30, "boi canh: quet C cua L2, chi nhanh khac thoi ky (lbfgs, max_iter 3000)")
for C in (0.001, 0.01, 0.1, 1.0, 10.0):
    kw = dict(C=C, max_iter=3000)
    Pc = {}
    for d in L.PRIMARY:
        p = np.zeros(n)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te] = fitp(kw, tr, te, YI[d])
        Pc[d] = p
    out = []
    for e in ("cu", "moi"):
        R, FN, FP = pooled(Pc, e)
        TP = R - FN
        out.append(f"{e}: FN {FN}/{R} = {FN / R:.4f}, FP {FP}, F1 {2 * TP / (2 * TP + FN + FP):.4f}")
    print(f"  L2, C={C:g} | " + " | ".join(out))
print(f"   [{time.time() - t0:.0f} giay]")
