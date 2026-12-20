"""Kiem toan thr_yab, phan bo sung: cac con so cua Y, Z, AA co phu thuoc viec lbfgs DUNG SOM khong.

Phat hien khi kiem C2: LogisticRegression(C=1, max_iter=3000) voi tol mac dinh 1e-4 dung sau 22 toi 38
vong, ham muc tieu con cach cuc tieu (AMP: 10,104 so voi 9,969) va diem tung bo gen lech toi 0,3 so voi
nghiem hoi tu. O day khop lai voi tol=1e-8 (lbfgs, max_iter=20000) cho nhanh khac thoi ky va cho nhanh
ngau nhien (hat 20261208 va 5 hat khac), roi tinh lai cac dai luong chinh.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c6_converged.py > results/gr1_audit_20261208/thr_yab_c6_converged_console.txt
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
ERAS = ("cu", "moi")
TIGHT = dict(tol=1e-8, max_iter=20000)


def pooled(c, e, P=None):
    """Cac dai luong gop cho nhanh khac thoi ky c (va nhanh ngau nhien P neu co)."""
    o = dict(R=0, n=0, FN05=0, FP05=0, FNo=0, FPo=0, FNq=0, FPq=0, FNem=0, FPem=0, FNt=0, FPt=0, ap=[], auc=[], goi=[], that=[],
             rFN05=0, rFP05=0, rFNo=0, rFPo=0, rFNq=0, rap=[], rauc=[], FNb=0, FPb=0)
    for j, d in enumerate(DR):
        t = c[(d, e)]["y"]; p = c[(d, e)]["p"]; R = int(t.sum()); n = len(t)
        o["R"] += R; o["n"] += n
        a, b = M.counts_at(t, p, 0.5); o["FN05"] += a; o["FP05"] += b
        orc = M.oracle_f1(t, p); o["FNo"] += orc["FN_first"]; o["FPo"] += orc["FP_first"]
        a, b, _, _ = M.topk_calls(t, p, R); o["FNq"] += a; o["FPq"] += b
        pem, _, _ = M.em_prior_own(p, c[(d, e)]["pi_train"]); a, b = M.counts_at(t, pem, 0.5); o["FNem"] += a; o["FPem"] += b
        a, b = M.counts_at(t, M.rescale_prior(p, c[(d, e)]["pi_train"], R / n), 0.5); o["FNt"] += a; o["FPt"] += b
        o["ap"].append(M.ap_own(t, p)); o["auc"].append(M.auc_own(t, p)); o["goi"].append(float((p >= 0.5).mean())); o["that"].append(R / n)
        if P is not None:
            pr = P[c[(d, e)]["te"], j]
            a, b = M.counts_at(t, pr, 0.5); o["rFN05"] += a; o["rFP05"] += b
            orr = M.oracle_f1(t, pr); o["rFNo"] += orr["FN_first"]; o["rFPo"] += orr["FP_first"]
            o["rFNq"] += M.topk_calls(t, pr, R)[0]
            o["rap"].append(M.ap_own(t, pr)); o["rauc"].append(M.auc_own(t, pr))
            x, y_, _, _ = M.topk_calls(t, p, (R - a) + b); o["FNb"] += x; o["FPb"] += y_
    for k in ("ap", "auc", "goi", "that", "rap", "rauc"):
        o[k] = float(np.mean(o[k])) if len(o[k]) else float("nan")
    return o


print("=" * 20, "1. nhanh khac thoi ky: mac dinh (tol 1e-4) so voi hoi tu (tol 1e-8)")
c_def = F.cross_preds(Xm, Y, old, "L2")
c_tight = F.cross_preds(Xm, Y, old, "L2", **TIGHT)
for lab, c in (("mac dinh", c_def), ("hoi tu  ", c_tight)):
    for e in ERAS:
        o = pooled(c, e); R = o["R"]
        print(f"  L2 {lab} kiem {e}: FN05 {o['FN05']} ({o['FN05'] / R:.4f}) FP05 {o['FP05']} | than FN {o['FNo']} ({o['FNo'] / R:.4f}) FP {o['FPo']} | AP {o['ap']:.4f} AUC {o['auc']:.4f} "
              f"| goi {o['goi']:.4f} that {o['that']:.4f} | EM FN {o['FNem']} FP {o['FPem']} | ti le that FN {o['FNt']} FP {o['FPt']} | phan vi FN {o['FNq']} FP {o['FPq']}")
dmax = max(float(np.abs(c_def[k]["p"] - c_tight[k]["p"]).max()) for k in c_def)
print(f"  lech diem lon nhat giua hai nghiem: {dmax:.3f}")

print("\n" + "=" * 20, "2. L1 liblinear: mac dinh (tol 1e-4) so voi tol 1e-6")
for lab, kw in (("mac dinh", dict()), ("tol 1e-6", dict(tol=1e-6, max_iter=50000))):
    c1 = F.cross_preds(Xm, Y, old, "L1", random_state=0, **kw)
    for e in ERAS:
        o = pooled(c1, e); R = o["R"]
        print(f"  L1 {lab} kiem {e}: FN05 {o['FN05']} ({o['FN05'] / R:.4f}) FP05 {o['FP05']} | than FN {o['FNo']} FP {o['FPo']} | AP {o['ap']:.4f} AUC {o['auc']:.4f}")

print("\n" + "=" * 20, "3. nhanh ngau nhien khop HOI TU, 6 hat; khoang cach va phan cua cho cat (thoi ky cu va moi)")
rows = {e: [] for e in ERAS}
for seed in (20261208, 0, 1, 2, 3, 4):
    P, _ = F.rand_preds(Xm, Y, seed, **TIGHT)
    line = [f"  hat {seed:>8d}:"]
    for e in ERAS:
        o = pooled(c_tight, e, P); R = o["R"]
        g05 = (o["FN05"] - o["rFN05"]) / R; go = (o["FNo"] - o["rFNo"]) / R; gb = (o["FNb"] - o["rFN05"]) / R
        gq = (o["FNq"] - o["rFNq"]) / R
        sh = 1 - go / g05 if g05 > 0 else float("nan")
        rows[e].append((o["rFN05"], o["rFP05"], o["rFNo"], g05, go, sh, o["rap"] - o["ap"], o["rauc"] - o["auc"], gb, gq, o["rFNq"]))
        line.append(f"[{e}] nn FN05 {o['rFN05']} FP05 {o['rFP05']} than FN {o['rFNo']} FP {o['rFPo']} | kc05 {g05:+.4f} kc_than {go:+.4f} phan cho cat {100 * sh:.1f}% "
                    f"| AP tut {o['rap'] - o['ap']:.4f} AUC tut {o['rauc'] - o['auc']:.4f} | kc cung ngan sach {gb:+.4f} | kc phan vi 2 ve {gq:+.4f} (nn FNq {o['rFNq']})")
    print(" ".join(line))
    print(f"     ... {time.time() - T0:.0f}s", file=sys.stderr)
for e in ERAS:
    A = np.array(rows[e], float)
    print(f"  tb 6 hat, kiem {e}: nn FN05 {A[:, 0].mean():.1f} FP05 {A[:, 1].mean():.1f} than FN {A[:, 2].mean():.1f} | kc05 {A[:, 3].mean():+.4f} | kc_than {A[:, 4].mean():+.4f} "
          f"| phan cho cat tb {100 * np.nanmean(A[:, 5]):.1f}% | AP tut {A[:, 6].mean():.4f} | AUC tut {A[:, 7].mean():.4f} | kc ngan sach {A[:, 8].mean():+.4f} | kc phan vi 2 ve {A[:, 9].mean():+.4f}")

print("\n" + "=" * 20, "4. C5: ti le lay tu GIAM SAT co sai so lay mau (mo hinh mac dinh, thoi ky cu)")
print("   Moi thuoc: ti le dua vao = Binomial(m, ti le that)/m, m la co mau giam sat doc lap; goi khang round(n * ti le) diem cao nhat. 2.000 lan.")
g = np.random.default_rng(2026)
R = sum(int(c_def[(d, "cu")]["y"].sum()) for d in DR)
for m in (100, 200, 454, 1000, 5000):
    out = []
    for _ in range(2000):
        fn = fp = 0
        for d in DR:
            t = c_def[(d, "cu")]["y"]; n = len(t)
            rate = g.binomial(m, t.mean()) / m
            a, b, _, _ = M.topk_calls(t, c_def[(d, "cu")]["p"], int(round(n * rate)))
            fn += a; fp += b
        out.append((fn, fp))
    out = np.array(out, float)
    print(f"  m = {m:5d}: FN tb {out[:, 0].mean():.1f} ({out[:, 0].mean() / R:.4f}), 5%..95% {np.quantile(out[:, 0], .05):.0f}..{np.quantile(out[:, 0], .95):.0f} "
          f"| FP tb {out[:, 1].mean():.1f}, 5%..95% {np.quantile(out[:, 1], .05):.0f}..{np.quantile(out[:, 1], .95):.0f} "
          f"| ti le lan bo sot > 0,1477 (moc ngau nhien): {float((out[:, 0] / R > 0.1477).mean()):.2f}")
print(f"\nxong, {time.time() - T0:.0f}s")
