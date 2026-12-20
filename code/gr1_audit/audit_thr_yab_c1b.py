"""Kiem toan thr_yab, C1 phan b: W1 so MUC TUYET DOI giua hai chieu, con muc phat thoi ky la mot HIEU
(vuot thoi ky tru chia ngau nhien). Do o day: khi rut bo gen cung thoi ky ra khoi tap huan luyen thi
lang gieng gan nhat cua moi thoi ky xa them bao nhieu.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c1b.py > results/gr1_audit_20261208/thr_yab_c1b_console.txt
"""
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_thr_yab_load as L      # noqa: E402
import audit_thr_yab_metrics as M   # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
D = L.load_raw(verbose=False)
old = D["old"]; Y = D["Y"]
n = len(old)
i_cu = np.where(old)[0]; i_moi = np.where(~old)[0]
Dj = M.jaccard_matrix(D["X"][:, D["band"]] > 0)
Dself = Dj.copy(); np.fill_diagonal(Dself, np.inf)

print("=" * 20, "A. moi bo gen, lang gieng gan nhat trong tap huan luyen: chia ngau nhien 5 phan so voi khac thoi ky")
out = {"cu": [], "moi": []}
for seed in range(50):
    g = np.random.default_rng(seed)
    perm = g.permutation(n)
    d_rand = np.full(n, np.nan)
    for f in range(5):
        te = perm[f::5]; tr = np.setdiff1d(np.arange(n), te)
        d_rand[te] = Dj[np.ix_(te, tr)].min(axis=1)
    out["cu"].append(np.median(d_rand[i_cu])); out["moi"].append(np.median(d_rand[i_moi]))
d_cross = np.full(n, np.nan)
d_cross[i_cu] = Dj[np.ix_(i_cu, i_moi)].min(axis=1)
d_cross[i_moi] = Dj[np.ix_(i_moi, i_cu)].min(axis=1)
for e, ii in (("cu", i_cu), ("moi", i_moi)):
    r = float(np.mean(out[e])); c = float(np.median(d_cross[ii]))
    print(f"  kiem tren {e}: trung vi NN, chia ngau nhien (50 hat) {r:.4f} [{np.min(out[e]):.4f}; {np.max(out[e]):.4f}] "
          f"| khac thoi ky (du co) {c:.4f} | xa them x{c / r:.3f} ({c - r:+.4f})")

print("\n" + "=" * 20, "B. cung co dam may (454): lang gieng cung thoi ky (bo chinh no) so voi khac thoi ky")
g = np.random.default_rng(3)
same_cu = np.median(Dself[np.ix_(i_cu, i_cu)].min(axis=1))
cross_cu = np.mean([np.median(Dj[np.ix_(i_cu, g.choice(i_moi, 454, replace=False))].min(axis=1)) for _ in range(500)])
same_moi = []
for _ in range(200):
    sub = g.choice(i_moi, 455, replace=False)          # 455 de sau khi bo chinh no con 454
    S = Dself[np.ix_(i_moi, sub)]
    same_moi.append(np.median(S.min(axis=1)))
same_moi = float(np.mean(same_moi))
cross_moi = np.median(Dj[np.ix_(i_moi, i_cu)].min(axis=1))
print(f"  cu : toi bo gen CU khac (453) {same_cu:.4f} | toi dam may MOI (454) {cross_cu:.4f} | x{cross_cu / same_cu:.3f}")
print(f"  moi: toi bo gen MOI khac (~454) {same_moi:.4f} | toi dam may CU (454) {cross_moi:.4f} | x{cross_moi / same_moi:.3f}")

print("\n" + "=" * 20, "C. rieng cac o KHANG: lang gieng KHANG gan nhat trong tap huan luyen")
print("   (chia ngau nhien 5 phan theo tung thuoc, 30 hat; so voi dam may khang cua thoi ky kia)")
agg = {e: dict(rand=[], cross=[]) for e in ("cu", "moi")}
for seed in range(30):
    g = np.random.default_rng(100 + seed)
    pool = {e: [] for e in ("cu", "moi")}
    for j, d in enumerate(L.DRUGS7):
        ok = ~np.isnan(Y[:, j]); y = np.where(ok, Y[:, j], 0).astype(int)
        idx = np.where(ok)[0]; perm = g.permutation(idx)
        dr = np.full(n, np.nan)
        for f in range(5):
            te = perm[f::5]; tr = np.setdiff1d(idx, te)
            tr_r = tr[y[tr] == 1]; te_r = te[y[te] == 1]
            if len(te_r):
                dr[te_r] = Dj[np.ix_(te_r, tr_r)].min(axis=1)
        for e, m_ in (("cu", old), ("moi", ~old)):
            pool[e].append(dr[ok & m_ & (y == 1)])
    for e in ("cu", "moi"):
        agg[e]["rand"].append(np.median(np.concatenate(pool[e])))
for e, m_ in (("cu", old), ("moi", ~old)):
    v = []
    for j, d in enumerate(L.DRUGS7):
        ok = ~np.isnan(Y[:, j]); y = np.where(ok, Y[:, j], 0).astype(int)
        te_r = np.where(ok & m_ & (y == 1))[0]; tr_r = np.where(ok & ~m_ & (y == 1))[0]
        v.append(Dj[np.ix_(te_r, tr_r)].min(axis=1))
    c = float(np.median(np.concatenate(v))); r = float(np.mean(agg[e]["rand"]))
    print(f"  o khang thoi ky {e} ({len(np.concatenate(v))} o): NN khang, chia ngau nhien {r:.4f} | khac thoi ky {c:.4f} | xa them x{c / r:.3f} ({c - r:+.4f})")
