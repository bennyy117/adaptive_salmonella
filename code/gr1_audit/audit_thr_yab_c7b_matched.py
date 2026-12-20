"""Kiem toan thr_yab, C2 phan bo sung b: so voi moc CAT CO (giao thuc part_ac.py), o nguong than,
phan con lai cua nhanh khac thoi ky tinh ca BAO NHAM co phan biet duoc voi 0 khong. 30 hat, thoi ky cu va moi.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c7b_matched.py > results/gr1_audit_20261208/thr_yab_c7b_matched_console.txt
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_thr_yab_load as L      # noqa: E402
import audit_thr_yab_metrics as M   # noqa: E402
import audit_thr_yab_fit as F       # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
T0 = time.time()
D = L.load_raw(verbose=False)
old = D["old"]; Y = D["Y"]
Xm = D["X"][:, D["band"]]
DR = L.DRUGS7
cross = F.cross_preds(Xm, Y, old, "L2")


def f1(R, FN, FP):
    TP = R - FN
    return 2 * TP / (2 * TP + FN + FP)


for e, m_ in (("cu", old), ("moi", ~old)):
    R = sum(int(cross[(d, e)]["y"].sum()) for d in DR)
    c05 = [sum(M.counts_at(cross[(d, e)]["y"], cross[(d, e)]["p"], 0.5)[k] for d in DR) for k in (0, 1)]
    co = [sum(M.oracle_f1(cross[(d, e)]["y"], cross[(d, e)]["p"])[k] for d in DR) for k in ("FN_first", "FP_first")]
    rows = []
    for seed in range(30):
        g = np.random.default_rng(seed)
        m05 = [0, 0]; mo = [0, 0]
        for j, d in enumerate(DR):
            ok, y = F.labels(Y, j)
            idx = np.where(ok)[0]; te = np.where(ok & m_)[0]; n_other = int((ok & ~m_).sum())
            _ = g.permutation(idx)
            sub = g.permutation(te)
            p = np.full(len(y), np.nan)
            for f in range(5):
                tef = sub[f::5]
                pool = np.setdiff1d(idx, tef)
                trf = g.choice(pool, size=min(n_other, len(pool)), replace=False)
                p[tef] = F.make("L2").fit(Xm[trf], y[trf]).predict_proba(Xm[tef])[:, 1]
            a, b = M.counts_at(y[te], p[te], 0.5); m05[0] += a; m05[1] += b
            x = M.oracle_f1(y[te], p[te]); mo[0] += x["FN_first"]; mo[1] += x["FP_first"]
        rows.append((m05[0], m05[1], mo[0], mo[1]))
    A = np.array(rows, float)
    dFN = co[0] - A[:, 2]; dFP = co[1] - A[:, 3]; dTot = dFN + dFP
    dF1 = np.array([f1(R, r[2], r[3]) for r in rows]) - f1(R, co[0], co[1])
    dFN05 = c05[0] - A[:, 0]; dFP05 = c05[1] - A[:, 1]
    dF105 = np.array([f1(R, r[0], r[1]) for r in rows]) - f1(R, c05[0], c05[1])
    print(f"--- kiem tren {e}, R = {R}: khac thoi ky o 0,5 FN {c05[0]} FP {c05[1]} | o nguong than FN {co[0]} FP {co[1]}")
    print(f"  moc cat co (30 hat): o 0,5 FN {A[:, 0].mean():.1f} FP {A[:, 1].mean():.1f} | o nguong than FN {A[:, 2].mean():.1f} FP {A[:, 3].mean():.1f}")

    def line(nm, v, scale=1.0):
        print(f"  {nm:44s}: tb {v.mean() / scale:+.4f} | 10%..90% {np.quantile(v, .1) / scale:+.4f}..{np.quantile(v, .9) / scale:+.4f} "
              f"| 2,5%..97,5% {np.quantile(v, .025) / scale:+.4f}..{np.quantile(v, .975) / scale:+.4f} | so hat > 0: {int((v > 0).sum())}/30")
    line("o 0,5: thua bo sot (ti le)", dFN05, R)
    line("o 0,5: thua bao nham (o)", dFP05)
    line("o 0,5: thua tong loi (o)", dFN05 + dFP05)
    line("o 0,5: thua F1", dF105)
    line("nguong than: thua bo sot (ti le) [AC2]", dFN, R)
    line("nguong than: thua bao nham (o)", dFP)
    line("nguong than: thua tong loi (o)", dTot)
    line("nguong than: thua F1", dF1)
    print(f"     ... {time.time() - T0:.0f}s", file=sys.stderr)
print(f"\nxong, {time.time() - T0:.0f}s")
