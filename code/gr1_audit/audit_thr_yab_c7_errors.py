"""Kiem toan thr_yab, C2 phan bo sung: "75 phan tram muc phat la cho cat" chi dem o BO SOT.
Nguong than toi uu F1 doi bo sot lay bao nham. O day dem ca hai loai loi, tren 30 hat chia phan:
  - khoang cach bo sot, khoang cach bao nham, khoang cach tong loi (FN + FP), khoang cach F1 gop,
    o nguong 0,5 va o nguong than;
  - bo sot khi ep nhanh khac thoi ky co DUNG so bao nham cua nhanh ngau nhien o 0,5.
Them moc "ngau nhien cat co" theo giao thuc cua part_ac.py (10 hat) de biet phan con lai la thoi ky hay co mau.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c7_errors.py > results/gr1_audit_20261208/thr_yab_c7_errors_console.txt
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


def acct(e, P):
    """Dem FN, FP gop o 0,5 va o nguong than cho nhanh khac thoi ky va nhanh so sanh P (n x 7)."""
    o = dict(R=0, c05=[0, 0], r05=[0, 0], co=[0, 0], ro=[0, 0], cfp=[0, 0], cfn=[0, 0])
    for j, d in enumerate(DR):
        c = cross[(d, e)]; t = c["y"]; pc = c["p"]; pr = P[c["te"], j]
        o["R"] += int(t.sum())
        a, b = M.counts_at(t, pc, 0.5); o["c05"][0] += a; o["c05"][1] += b
        a2, b2 = M.counts_at(t, pr, 0.5); o["r05"][0] += a2; o["r05"][1] += b2
        x = M.oracle_f1(t, pc); o["co"][0] += x["FN_first"]; o["co"][1] += x["FP_first"]
        x = M.oracle_f1(t, pr); o["ro"][0] += x["FN_first"]; o["ro"][1] += x["FP_first"]
        lo = M.match_fp(t, pc, b2); o["cfp"][0] += lo[0]; o["cfp"][1] += lo[1]
        # nguoc lai: ep nhanh khac thoi ky co bo sot <= bo sot cua nhanh so sanh o 0,5, dem bao nham can tra
        tt, TP, FP, FN = M.cut_table(t, pc)
        k = np.where(FN <= a2)[0][0]
        o["cfn"][0] += int(FN[k]); o["cfn"][1] += int(FP[k])
    return o


def report(tag, recs):
    R = recs[0]["R"]
    A = lambda key, i: np.array([r[key][i] for r in recs], float)   # noqa: E731
    fn05 = A("c05", 0) - A("r05", 0); fp05 = A("c05", 1) - A("r05", 1)
    fno = A("co", 0) - A("ro", 0); fpo = A("co", 1) - A("ro", 1)
    f105 = np.array([f1(R, r["r05"][0], r["r05"][1]) - f1(R, r["c05"][0], r["c05"][1]) for r in recs])
    f1o = np.array([f1(R, r["ro"][0], r["ro"][1]) - f1(R, r["co"][0], r["co"][1]) for r in recs])
    fnfp = A("cfp", 0) - A("r05", 0)
    print(f"--- {tag} ({len(recs)} hat), R = {R}")
    print(f"  moc: o 0,5 FN {A('r05', 0).mean():.1f} FP {A('r05', 1).mean():.1f} | o nguong than FN {A('ro', 0).mean():.1f} FP {A('ro', 1).mean():.1f}")
    print(f"  khac thoi ky: o 0,5 FN {recs[0]['c05'][0]} FP {recs[0]['c05'][1]} | o nguong than FN {recs[0]['co'][0]} FP {recs[0]['co'][1]}")
    print(f"  o 0,5        : thua bo sot {fn05.mean():+.1f} o | thua bao nham {fp05.mean():+.1f} o | thua tong loi {(fn05 + fp05).mean():+.1f} o | thua F1 {f105.mean():+.4f}")
    print(f"  o nguong than: thua bo sot {fno.mean():+.1f} o | thua bao nham {fpo.mean():+.1f} o | thua tong loi {(fno + fpo).mean():+.1f} o | thua F1 {f1o.mean():+.4f}")
    s_fn = 1 - fno.mean() / fn05.mean(); s_tot = 1 - (fno + fpo).mean() / (fn05 + fp05).mean(); s_f1 = 1 - f1o.mean() / f105.mean()
    print(f"  phan do cho cat: theo bo sot {100 * s_fn:.1f}% | theo tong loi {100 * s_tot:.1f}% | theo F1 {100 * s_f1:.1f}%")
    v = 1 - (fno + fpo) / (fn05 + fp05); w = 1 - f1o / f105
    print(f"     tung hat: theo tong loi min {100 * v.min():.1f}% max {100 * v.max():.1f}% | theo F1 min {100 * w.min():.1f}% max {100 * w.max():.1f}%")
    print(f"  ep cung so bao nham voi moc o 0,5: khac thoi ky bo sot {A('cfp', 0).mean():.1f} (FP {A('cfp', 1).mean():.1f}) -> thua {fnfp.mean():+.1f} o = {fnfp.mean() / R:+.4f} "
          f"| phan do cho cat {100 * (1 - fnfp.mean() / fn05.mean()):.1f}%")
    print(f"  ep cung so bo sot voi moc o 0,5  : khac thoi ky can FP {A('cfn', 1).mean():.1f} (FN {A('cfn', 0).mean():.1f}) so voi moc FP {A('r05', 1).mean():.1f} -> thua bao nham {(A('cfn', 1) - A('r05', 1)).mean():+.1f} o")


print("=" * 20, "A. moc = chia ngau nhien DU CO (giao thuc part_y.py), 30 hat + hat 20261208")
for e in ("cu", "moi"):
    recs = []
    for seed in [20261208] + list(range(30)):
        P, _ = F.rand_preds(Xm, Y, seed)
        recs.append(acct(e, P))
    r0 = recs[0]
    print(f"[hat 20261208, kiem {e}] 0,5: kt FN {r0['c05'][0]} FP {r0['c05'][1]} | nn FN {r0['r05'][0]} FP {r0['r05'][1]} || than: kt FN {r0['co'][0]} FP {r0['co'][1]} | nn FN {r0['ro'][0]} FP {r0['ro'][1]}"
          f" || F1 0,5: nn {f1(r0['R'], *r0['r05']):.4f} kt {f1(r0['R'], *r0['c05']):.4f} | F1 than: nn {f1(r0['R'], *r0['ro']):.4f} kt {f1(r0['R'], *r0['co']):.4f}")
    report(f"du co, kiem {e}", recs[1:])
    print(f"     ... {time.time() - T0:.0f}s", file=sys.stderr)

print("\n" + "=" * 20, "B. moc = chia ngau nhien CAT CO (giao thuc part_ac.py: 5 phan tren thoi ky kiem, tap huan luyen rut con bang co thoi ky kia), 10 hat")
for e, m_ in (("cu", old), ("moi", ~old)):
    recs = []
    for seed in range(10):
        g = np.random.default_rng(seed)
        P = np.full(Y.shape, np.nan)
        for j, d in enumerate(DR):
            ok, y = F.labels(Y, j)
            idx = np.where(ok)[0]; te = np.where(ok & m_)[0]; n_other = int((ok & ~m_).sum())
            _ = g.permutation(idx)                      # giu dung thu tu rut so cua part_ac.py (nhanh du co rut truoc)
            sub = g.permutation(te)
            for f in range(5):
                tef = sub[f::5]
                pool = np.setdiff1d(idx, tef)
                trf = g.choice(pool, size=min(n_other, len(pool)), replace=False)
                P[tef, j] = F.make("L2").fit(Xm[trf], y[trf]).predict_proba(Xm[tef])[:, 1]
        recs.append(acct(e, P))
    report(f"cat co, kiem {e}", recs)
    print(f"     ... {time.time() - T0:.0f}s", file=sys.stderr)
print(f"\nxong, {time.time() - T0:.0f}s")
