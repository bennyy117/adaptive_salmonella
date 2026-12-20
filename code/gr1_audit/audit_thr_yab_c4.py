"""Kiem toan thr_yab, C4 (dot Z): L1 hon L2 ngay ca khi L2 duoc trao cho cat tot nhat; AP cao hon 0,063.

Duong doc lap: bo nap tho rieng, AP/AUC/nguong than tu viet (co gop diem hoa, quan trong voi L1 vi
mo hinh thua cho rat nhieu diem trung nhau). Them: bao nham tai cho cat cua L2, so o cung ngan sach
goi khang, 10 hat cua liblinear, bootstrap theo bo gen.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c4.py > results/gr1_audit_20261208/thr_yab_c4_console.txt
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
D = L.load_raw()
old = D["old"]; Y = D["Y"]
Xm = D["X"][:, D["band"]]
DR = L.DRUGS7
ERAS = ("cu", "moi")

c2 = F.cross_preds(Xm, Y, old, "L2", max_iter=5000)                    # part_z dung max_iter=5000 cho ca hai
c1 = F.cross_preds(Xm, Y, old, "L1", random_state=0, keep_model=True)


def table(c):
    out = {}
    for e in ERAS:
        rows = []
        for d in DR:
            t = c[(d, e)]["y"]; p = c[(d, e)]["p"]
            fn, fp = M.counts_at(t, p, 0.5); o = M.oracle_f1(t, p); _, fn_naive, fp_naive = M.oracle_f1_naive(t, p)
            rows.append(dict(thuoc=d, R=int(t.sum()), n=len(t), FN05=fn, FP05=fp, FNo=o["FN_first"], FPo=o["FP_first"],
                             FNo_min=o["FN_min"], FNo_naive=fn_naive, FPo_naive=fp_naive, thr=o["thr_first"],
                             ap=M.ap_own(t, p), auc=M.auc_own(t, p), distinct=int(len(np.unique(p)))))
        out[e] = rows
    return out


T2 = table(c2); T1 = table(c1)


def pooled(rows):
    R = sum(r["R"] for r in rows)
    g = {k: sum(r[k] for r in rows) for k in ("FN05", "FP05", "FNo", "FPo", "FNo_min", "FNo_naive", "FPo_naive")}
    g["R"] = R; g["ap"] = float(np.mean([r["ap"] for r in rows])); g["auc"] = float(np.mean([r["auc"] for r in rows]))
    g["apw"] = float(sum(r["ap"] * r["R"] for r in rows) / R)
    return g


def f1(R, FN, FP):
    TP = R - FN
    return 2 * TP / (2 * TP + FN + FP)


print("\n" + "=" * 20, "1. bang theo thuoc (nhanh khac thoi ky)")
for e in ERAS:
    print(f"--- kiem tren {e}")
    print("thuoc  R | L2: FN05 FP05 FNthan FPthan thr    AP     AUC   so_diem_khac | L1: FN05 FP05 FNthan FPthan thr    AP     AUC   so_diem_khac | AP L1-L2  AUC L1-L2")
    for r2, r1 in zip(T2[e], T1[e]):
        print(f"{r2['thuoc']:4s} {r2['R']:3d} | {r2['FN05']:4d} {r2['FP05']:4d} {r2['FNo']:5d} {r2['FPo']:5d}  {r2['thr']:.3f} {r2['ap']:.4f} {r2['auc']:.4f} {r2['distinct']:5d}"
              f"       | {r1['FN05']:4d} {r1['FP05']:4d} {r1['FNo']:5d} {r1['FPo']:5d}  {r1['thr']:.3f} {r1['ap']:.4f} {r1['auc']:.4f} {r1['distinct']:5d}"
              f"       | {r1['ap'] - r2['ap']:+.4f}  {r1['auc'] - r2['auc']:+.4f}")
    g2 = pooled(T2[e]); g1 = pooled(T1[e]); R = g2["R"]
    print(f"gop L2: bo sot 0,5 {g2['FN05']}/{R} = {g2['FN05'] / R:.4f} (FP {g2['FP05']}) | nguong than FN {g2['FNo']} = {g2['FNo'] / R:.4f} (FP {g2['FPo']}) "
          f"| ban goc khong gop hoa FN {g2['FNo_naive']} FP {g2['FPo_naive']} | AP {g2['ap']:.4f} AUC {g2['auc']:.4f}")
    print(f"gop L1: bo sot 0,5 {g1['FN05']}/{R} = {g1['FN05'] / R:.4f} (FP {g1['FP05']}) | nguong than FN {g1['FNo']} = {g1['FNo'] / R:.4f} (FP {g1['FPo']}) "
          f"| ban goc khong gop hoa FN {g1['FNo_naive']} FP {g1['FPo_naive']} | AP {g1['ap']:.4f} AUC {g1['auc']:.4f}")
    print(f"  C4: L1 o 0,5 = {g1['FN05'] / R:.4f} (FN {g1['FN05']}, FP {g1['FP05']}, F1 {f1(R, g1['FN05'], g1['FP05']):.4f}) "
          f"so voi L2 o nguong than = {g2['FNo'] / R:.4f} (FN {g2['FNo']}, FP {g2['FPo']}, F1 {f1(R, g2['FNo'], g2['FPo']):.4f})")
    print(f"  C4: AP L1 tru L2 (tb theo thuoc) {g1['ap'] - g2['ap']:+.4f} | trong so theo o khang {g1['apw'] - g2['apw']:+.4f} | AUC L1 tru L2 {g1['auc'] - g2['auc']:+.4f}"
          f" | so thuoc AP L1 > L2: {sum(1 for a, b in zip(T1[e], T2[e]) if a['ap'] > b['ap'])}/7 | so thuoc AUC L1 > L2: {sum(1 for a, b in zip(T1[e], T2[e]) if a['auc'] > b['auc'])}/7")
    # L2 duoc trao dung ngan sach goi khang cua L1 o 0,5 (so sanh thuan xep hang)
    fnb = fpb = split = 0
    for d, r1 in zip(DR, T1[e]):
        t = c2[(d, e)]["y"]; calls = (r1["R"] - r1["FN05"]) + r1["FP05"]
        a, b, _, s_ = M.topk_calls(t, c2[(d, e)]["p"], calls); fnb += a; fpb += b; split += s_
    print(f"  L2 cat o DUNG ngan sach goi khang cua L1 (theo thuoc): FN {fnb} = {fnb / R:.4f}, FP {fpb} (diem hoa bi tach {split}) so voi L1 FN {g1['FN05']} FP {g1['FP05']}")
    # L2 cat sao cho bao nham bang L1
    flo = fhi = plo = phi = 0
    for d, r1 in zip(DR, T1[e]):
        a, b, c_, d_ = M.match_fp(c2[(d, e)]["y"], c2[(d, e)]["p"], r1["FP05"]); flo += a; plo += b; fhi += c_; phi += d_
    print(f"  L2 cat sao cho so bao nham khop L1: FN {flo}..{fhi} (FP {plo}..{phi})")

print("\n" + "=" * 20, "2. so cot khac 0 cua L1 va so diem phan biet")
for e in ERAS:
    nz = [int((c1[(d, e)]["model"].coef_ != 0).sum()) for d in DR]
    print(f"  kiem tren {e}: cot khac 0 theo thuoc {nz} | tb {np.mean(nz):.1f}")

print("\n" + "=" * 20, "3. 10 hat cua liblinear (random_state) va dung sai chat hon")
for rs in range(10):
    c = F.cross_preds(Xm, Y, old, "L1", random_state=rs)
    line = []
    for e in ERAS:
        fn = sum(M.counts_at(c[(d, e)]["y"], c[(d, e)]["p"], 0.5)[0] for d in DR)
        fp = sum(M.counts_at(c[(d, e)]["y"], c[(d, e)]["p"], 0.5)[1] for d in DR)
        ap = np.mean([M.ap_own(c[(d, e)]["y"], c[(d, e)]["p"]) for d in DR])
        line.append(f"{e}: FN05 {fn} FP05 {fp} AP {ap:.4f}")
    print(f"  random_state {rs}: " + " | ".join(line))
for lab, kw in (("tol 1e-6", dict(tol=1e-6, max_iter=50000)), ("intercept_scaling 10", dict(intercept_scaling=10.0)),
                ("intercept_scaling 100", dict(intercept_scaling=100.0))):
    c = F.cross_preds(Xm, Y, old, "L1", random_state=0, **kw)
    line = []
    for e in ERAS:
        fn = sum(M.counts_at(c[(d, e)]["y"], c[(d, e)]["p"], 0.5)[0] for d in DR)
        fp = sum(M.counts_at(c[(d, e)]["y"], c[(d, e)]["p"], 0.5)[1] for d in DR)
        ap = np.mean([M.ap_own(c[(d, e)]["y"], c[(d, e)]["p"]) for d in DR])
        fo = sum(M.oracle_f1(c[(d, e)]["y"], c[(d, e)]["p"])["FN_first"] for d in DR)
        line.append(f"{e}: FN05 {fn} FP05 {fp} FNthan {fo} AP {ap:.4f}")
    print(f"  L1 {lab:22s}: " + " | ".join(line))

print("\n" + "=" * 20, "4. bootstrap theo BO GEN (2.000 lan, mo hinh co dinh)")
rngb = np.random.default_rng(31337)
for e, m_ in (("cu", old), ("moi", ~old)):
    ii = np.where(m_)[0]
    lut = {}
    for d in DR:
        z = np.full(len(old), -1); z[c2[(d, e)]["te"]] = np.arange(len(c2[(d, e)]["te"])); lut[d] = z
    out = []
    for b in range(2000):
        samp = rngb.choice(ii, size=len(ii), replace=True)
        R = fn1 = fn2o = fp1 = fp2o = 0; a1 = []; a2 = []; u1 = []; u2 = []
        for d in DR:
            k = lut[d][samp]; k = k[k >= 0]
            t = c2[(d, e)]["y"][k]
            if t.sum() == 0 or t.sum() == len(t):
                continue
            p2 = c2[(d, e)]["p"][k]; p1 = c1[(d, e)]["p"][k]
            R += int(t.sum())
            x, y_ = M.counts_at(t, p1, 0.5); fn1 += x; fp1 += y_
            o = M.oracle_f1(t, p2); fn2o += o["FN_first"]; fp2o += o["FP_first"]
            a1.append(M.ap_own(t, p1)); a2.append(M.ap_own(t, p2)); u1.append(M.auc_own(t, p1)); u2.append(M.auc_own(t, p2))
        out.append(((fn1 - fn2o) / R, np.mean(a1) - np.mean(a2), np.mean(u1) - np.mean(u2), fp1 - fp2o))
    out = np.array(out)
    print(f"--- kiem tren {e}")
    for k, nm in enumerate(("bo sot L1@0,5 tru L2@nguong than", "AP L1 tru L2 (tb thuoc)", "AUC L1 tru L2 (tb thuoc)", "bao nham L1@0,5 tru L2@nguong than (o)")):
        v = out[:, k]
        print(f"  {nm:40s}: trung vi {np.median(v):+.4f} | 2,5%..97,5% {np.quantile(v, .025):+.4f}..{np.quantile(v, .975):+.4f} | ti le lan > 0: {float((v > 0).mean()):.3f}")
print(f"\nxong, {time.time() - T0:.0f}s")
