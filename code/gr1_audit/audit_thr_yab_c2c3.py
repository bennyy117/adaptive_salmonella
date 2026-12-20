"""Kiem toan thr_yab, C2 va C3 (dot Y): nguong hay xep hang.

Duong doc lap: bo nap tho rieng; AP, AUC, nguong than (co gop diem hoa) tu viet; lap lai dung hat
20261208 cua ban goc roi quet them 100 hat chia phan khac; them cac tieu chi cat khac nguong than F1
(khop ngan sach goi khang, khop so bao nham, cat o phan vi ti le that o CA HAI nhanh); bootstrap theo
bo gen cho ti le "75 phan tram".

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c2c3.py > results/gr1_audit_20261208/thr_yab_c2c3_console.txt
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
ERAS = (("cu", old), ("moi", ~old))


def summarize(cross, Prand, verbose=False):
    """Tinh moi dai luong cua dot Y cho mot bo diem nhanh ngau nhien. Tra ve dict theo thoi ky."""
    S = {}
    for e, m_ in ERAS:
        acc = dict(R=0, n=0, FN05_c=0, FP05_c=0, FN05_r=0, FP05_r=0, FNo_c=0, FPo_c=0, FNo_r=0, FPo_r=0,
                   FNo_c_min=0, FNo_r_min=0, FNo_c_naive=0, FNo_r_naive=0,
                   FNb_c=0, FPb_c=0, FNq_c=0, FPq_c=0, FNq_r=0, FPq_r=0,
                   FNfp_lo=0, FNfp_hi=0, FPfp_lo=0, FPfp_hi=0, split_b=0, split_q=0)
        per = []
        for j, d in enumerate(DR):
            c = cross[(d, e)]
            t = c["y"]; pc = c["p"]; pr = Prand[c["te"], j]
            assert not np.isnan(pr).any()
            R = int(t.sum()); n = len(t)
            fn_c, fp_c = M.counts_at(t, pc, 0.5); fn_r, fp_r = M.counts_at(t, pr, 0.5)
            oc = M.oracle_f1(t, pc); orr = M.oracle_f1(t, pr)
            _, fn_c_naive, _ = M.oracle_f1_naive(t, pc); _, fn_r_naive, _ = M.oracle_f1_naive(t, pr)
            calls_r = (R - fn_r) + fp_r                        # ngan sach goi khang cua nhanh ngau nhien o 0,5
            fnb, fpb, _, sb = M.topk_calls(t, pc, calls_r)      # nhanh khac thoi ky, cung ngan sach
            fnq_c, fpq_c, thr_q, sq = M.topk_calls(t, pc, R)    # cat o phan vi ti le that (goi dung R bo gen)
            fnq_r, fpq_r, _, _ = M.topk_calls(t, pr, R)
            flo, plo, fhi, phi = M.match_fp(t, pc, fp_r)        # khop so bao nham cua nhanh ngau nhien o 0,5
            ap_c = M.ap_own(t, pc); ap_r = M.ap_own(t, pr); au_c = M.auc_own(t, pc); au_r = M.auc_own(t, pr)
            per.append(dict(thuoc=d, n=n, R=R, FN05_c=fn_c, FP05_c=fp_c, FN05_r=fn_r, FP05_r=fp_r,
                            FNo_c=oc["FN_first"], FPo_c=oc["FP_first"], FNo_r=orr["FN_first"], FPo_r=orr["FP_first"],
                            thr_o_c=oc["thr_first"], thr_o_r=orr["thr_first"],
                            ap_c=ap_c, ap_r=ap_r, auc_c=au_c, auc_r=au_r,
                            goi_c=float((pc >= 0.5).mean()), goi_r=float((pr >= 0.5).mean()), that=float(t.mean()),
                            pi_train=c["pi_train"], FNb_c=fnb, FPb_c=fpb, FNq_c=fnq_c, FNq_r=fnq_r, thr_q=thr_q,
                            hoa_c=int(len(pc) - len(np.unique(pc))), hoa_r=int(len(pr) - len(np.unique(pr)))))
            acc["R"] += R; acc["n"] += n
            acc["FN05_c"] += fn_c; acc["FP05_c"] += fp_c; acc["FN05_r"] += fn_r; acc["FP05_r"] += fp_r
            acc["FNo_c"] += oc["FN_first"]; acc["FPo_c"] += oc["FP_first"]
            acc["FNo_r"] += orr["FN_first"]; acc["FPo_r"] += orr["FP_first"]
            acc["FNo_c_min"] += oc["FN_min"]; acc["FNo_r_min"] += orr["FN_min"]
            acc["FNo_c_naive"] += fn_c_naive; acc["FNo_r_naive"] += fn_r_naive
            acc["FNb_c"] += fnb; acc["FPb_c"] += fpb; acc["split_b"] += sb; acc["split_q"] += sq
            acc["FNq_c"] += fnq_c; acc["FPq_c"] += fpq_c; acc["FNq_r"] += fnq_r; acc["FPq_r"] += fpq_r
            acc["FNfp_lo"] += flo; acc["FNfp_hi"] += fhi; acc["FPfp_lo"] += plo; acc["FPfp_hi"] += phi
        R = acc["R"]
        acc["per"] = per
        acc["gap05"] = (acc["FN05_c"] - acc["FN05_r"]) / R
        acc["gapo"] = (acc["FNo_c"] - acc["FNo_r"]) / R
        acc["gapb"] = (acc["FNb_c"] - acc["FN05_r"]) / R
        acc["gapq"] = (acc["FNq_c"] - acc["FNq_r"]) / R
        acc["gapfp_lo"] = (acc["FNfp_lo"] - acc["FN05_r"]) / R
        acc["gapfp_hi"] = (acc["FNfp_hi"] - acc["FN05_r"]) / R
        for k in ("ap_c", "ap_r", "auc_c", "auc_r", "goi_c", "goi_r", "that", "pi_train"):
            acc[k] = float(np.mean([p_[k] for p_ in per]))
        # trung binh theo thuoc cua ti le bo sot (macro)
        acc["macro05_c"] = float(np.mean([p_["FN05_c"] / p_["R"] for p_ in per]))
        acc["macro05_r"] = float(np.mean([p_["FN05_r"] / p_["R"] for p_ in per]))
        acc["macroo_c"] = float(np.mean([p_["FNo_c"] / p_["R"] for p_ in per]))
        acc["macroo_r"] = float(np.mean([p_["FNo_r"] / p_["R"] for p_ in per]))
        # AP trong so theo so o khang
        acc["apw_c"] = float(np.sum([p_["ap_c"] * p_["R"] for p_ in per]) / R)
        acc["apw_r"] = float(np.sum([p_["ap_r"] * p_["R"] for p_ in per]) / R)
        S[e] = acc
    return S


print("\n" + "=" * 20, "1. lap lai dung hat 20261208 cua part_y.py")
cross = F.cross_preds(Xm, Y, old, "L2")
P0, _ = F.rand_preds(Xm, Y, 20261208)
S0 = summarize(cross, P0)
for e, _ in ERAS:
    a = S0[e]
    print(f"\n--- kiem tren thoi ky {e}: R {a['R']} | so o co nhan {a['n']}")
    print("thuoc    n   R | FN05_kt FP05_kt | FN05_nn FP05_nn | FNthan_kt FPthan_kt thr | FNthan_nn FPthan_nn thr | AP_nn  AP_kt  AUC_nn AUC_kt | goi_kt  that   pi_train goi_nn | hoa_kt hoa_nn")
    for p_ in a["per"]:
        print(f"{p_['thuoc']:4s} {p_['n']:4d} {p_['R']:3d} | {p_['FN05_c']:4d} {p_['FP05_c']:4d}    | {p_['FN05_r']:4d} {p_['FP05_r']:4d}    | "
              f"{p_['FNo_c']:4d} {p_['FPo_c']:4d} {p_['thr_o_c']:.3f}     | {p_['FNo_r']:4d} {p_['FPo_r']:4d} {p_['thr_o_r']:.3f}     | "
              f"{p_['ap_r']:.4f} {p_['ap_c']:.4f} {p_['auc_r']:.4f} {p_['auc_c']:.4f} | {p_['goi_c']:.4f} {p_['that']:.4f} {p_['pi_train']:.4f}   {p_['goi_r']:.4f} | {p_['hoa_c']:3d} {p_['hoa_r']:3d}")
    R = a["R"]
    print(f"gop: bo sot 0,5 nn {a['FN05_r']}/{R} = {a['FN05_r'] / R:.4f} | kt {a['FN05_c']}/{R} = {a['FN05_c'] / R:.4f} | khoang cach {a['gap05']:+.4f}"
          f" | bao nham 0,5 nn {a['FP05_r']} kt {a['FP05_c']}")
    print(f"     nguong than (gop hoa): nn FN {a['FNo_r']} FP {a['FPo_r']} = {a['FNo_r'] / R:.4f} | kt FN {a['FNo_c']} FP {a['FPo_c']} = {a['FNo_c'] / R:.4f}"
          f" | khoang cach {a['gapo']:+.4f} | phan do cho cat {100 * (1 - a['gapo'] / a['gap05']) if a['gap05'] else float('nan'):.1f} phan tram")
    print(f"     nguong than, ban goc (khong gop hoa): nn FN {a['FNo_r_naive']} kt FN {a['FNo_c_naive']} | FN nho nhat trong nhom dong F1: nn {a['FNo_r_min']} kt {a['FNo_c_min']}")
    print(f"     AP tb theo thuoc nn {a['ap_r']:.4f} kt {a['ap_c']:.4f} tut {a['ap_r'] - a['ap_c']:.4f} | AUC nn {a['auc_r']:.4f} kt {a['auc_c']:.4f} tut {a['auc_r'] - a['auc_c']:.4f}")
    print(f"     AP trong so theo o khang nn {a['apw_r']:.4f} kt {a['apw_c']:.4f} tut {a['apw_r'] - a['apw_c']:.4f}")
    print(f"     bo sot TB THEO THUOC (macro) 0,5: nn {a['macro05_r']:.4f} kt {a['macro05_c']:.4f} khoang cach {a['macro05_c'] - a['macro05_r']:+.4f}"
          f" | nguong than: nn {a['macroo_r']:.4f} kt {a['macroo_c']:.4f} khoang cach {a['macroo_c'] - a['macroo_r']:+.4f}"
          f" | phan do cho cat (macro) {100 * (1 - (a['macroo_c'] - a['macroo_r']) / (a['macro05_c'] - a['macro05_r'])):.1f} phan tram")
    print(f"     C3: ti le goi khang (tb theo thuoc) kt {a['goi_c']:.4f} | ti le that {a['that']:.4f} | ti le tap huan luyen {a['pi_train']:.4f} | nhanh ngau nhien goi {a['goi_r']:.4f}")
    calls_c = (R - a["FN05_c"]) + a["FP05_c"]; calls_r = (R - a["FN05_r"]) + a["FP05_r"]
    print(f"     C3 gop theo o: kt goi {calls_c}/{a['n']} = {calls_c / a['n']:.4f} | that {R}/{a['n']} = {R / a['n']:.4f} | nn goi {calls_r}/{a['n']} = {calls_r / a['n']:.4f}")
    nover = sum(1 for p_ in a["per"] if p_["goi_c"] > p_["that"]); nunder = sum(1 for p_ in a["per"] if p_["goi_c"] < p_["that"])
    print(f"     C3 so thuoc goi THUA {nover}, goi THIEU {nunder} tren 7")

print("\n" + "=" * 20, "2. cac tieu chi cat khac (hat 20261208). Moi dong: bo sot nhanh khac thoi ky, khoang cach, phan cua cho cat")
for e, _ in ERAS:
    a = S0[e]; R = a["R"]; g05 = a["gap05"]

    def share(g):
        return 100 * (1 - g / g05) if abs(g05) > 1e-12 else float("nan")
    print(f"--- kiem tren {e} (khoang cach o 0,5: {g05:+.4f} = {a['FN05_c'] - a['FN05_r']} o; nhanh ngau nhien o 0,5: FN {a['FN05_r']} FP {a['FP05_r']})")
    print(f"  (i)  nguong than F1 o ca hai nhanh [ban goc]   : kt FN {a['FNo_c']} FP {a['FPo_c']} | nn FN {a['FNo_r']} FP {a['FPo_r']} | khoang cach {a['gapo']:+.4f} | {share(a['gapo']):.1f}%")
    g = (a["FNo_c"] - a["FN05_r"]) / R
    print(f"  (ii) nguong than F1 chi cho kt, nn giu 0,5      : kt FN {a['FNo_c']} FP {a['FPo_c']} | nn FN {a['FN05_r']} FP {a['FP05_r']} | khoang cach {g:+.4f} | {share(g):.1f}%")
    print(f"  (iii) kt cung NGAN SACH goi khang voi nn o 0,5   : kt FN {a['FNb_c']} FP {a['FPb_c']} | nn FN {a['FN05_r']} FP {a['FP05_r']} | khoang cach {a['gapb']:+.4f} | {share(a['gapb']):.1f}% (diem hoa bi tach: {a['split_b']})")
    print(f"  (iv) kt khop SO BAO NHAM cua nn o 0,5           : kt FN {a['FNfp_lo']}..{a['FNfp_hi']} FP {a['FPfp_lo']}..{a['FPfp_hi']} | khoang cach {a['gapfp_lo']:+.4f}..{a['gapfp_hi']:+.4f} | {share(a['gapfp_lo']):.1f}%..{share(a['gapfp_hi']):.1f}%")
    print(f"  (v)  cat o phan vi ti le that o CA HAI nhanh     : kt FN {a['FNq_c']} FP {a['FPq_c']} | nn FN {a['FNq_r']} FP {a['FPq_r']} | khoang cach {a['gapq']:+.4f} | {share(a['gapq']):.1f}%")
    g = (a["FNq_c"] - a["FN05_r"]) / R
    print(f"  (vi) cat o phan vi chi cho kt, nn giu 0,5 [AA4]  : kt FN {a['FNq_c']} FP {a['FPq_c']} | nn FN {a['FN05_r']} FP {a['FP05_r']} | khoang cach {g:+.4f} | {share(g):.1f}%")

print("\n" + "=" * 20, "3. bootstrap theo BO GEN (2.000 lan, diem co dinh, hat 20261208): thoi ky cu")
rngb = np.random.default_rng(4242)
i_cu = np.where(old)[0]
pos_in = {}
for j, d in enumerate(DR):
    c = cross[(d, "cu")]
    lut = np.full(len(old), -1); lut[c["te"]] = np.arange(len(c["te"]))
    pos_in[d] = lut
bs = []
for b in range(2000):
    samp = rngb.choice(i_cu, size=len(i_cu), replace=True)
    R = f05c = f05r = foc = forr = fnb = 0
    apc = []; apr = []
    for j, d in enumerate(DR):
        c = cross[(d, "cu")]
        k = pos_in[d][samp]; k = k[k >= 0]
        t = c["y"][k]; pc = c["p"][k]; pr = P0[c["te"][k], j]
        if t.sum() == 0:
            continue
        R += int(t.sum())
        a1, _ = M.counts_at(t, pc, 0.5); a2, b2 = M.counts_at(t, pr, 0.5)
        f05c += a1; f05r += a2
        foc += M.oracle_f1(t, pc)["FN_first"]; forr += M.oracle_f1(t, pr)["FN_first"]
        fnb += M.topk_calls(t, pc, (int(t.sum()) - a2) + b2)[0]
        apc.append(M.ap_own(t, pc)); apr.append(M.ap_own(t, pr))
    g05 = (f05c - f05r) / R; go = (foc - forr) / R; gb = (fnb - f05r) / R
    bs.append((g05, go, 1 - go / g05 if g05 > 0 else np.nan, np.mean(apr) - np.mean(apc), gb, 1 - gb / g05 if g05 > 0 else np.nan))
bs = np.array(bs)
for k, nm in enumerate(("khoang cach 0,5", "khoang cach nguong than", "phan do cho cat (nguong than)", "AP tut (tb thuoc)",
                        "khoang cach cung ngan sach", "phan do cho cat (cung ngan sach)")):
    v = bs[:, k]; v = v[~np.isnan(v)]
    print(f"  {nm:34s}: trung vi {np.median(v):+.4f} | 2,5%..97,5% {np.quantile(v, .025):+.4f}..{np.quantile(v, .975):+.4f}")
print(f"  so lan bootstrap AP tut >= 0,05 (nguong Y1): {int((bs[:, 3] >= 0.05).sum())}/2000 | khoang cach nguong than >= 0,05 (nguong Y2): {int((bs[:, 1] >= 0.05).sum())}/2000")

print("\n" + "=" * 20, "4. quet 100 hat chia phan khac cho nhanh ngau nhien (nhanh khac thoi ky khong co hat)")
rec = {e: [] for e, _ in ERAS}
for seed in range(100):
    P, _ = F.rand_preds(Xm, Y, seed)
    S = summarize(cross, P)
    for e, _ in ERAS:
        a = S[e]
        rec[e].append((a["FN05_r"], a["FP05_r"], a["FNo_r"], a["gap05"], a["gapo"],
                       1 - a["gapo"] / a["gap05"] if a["gap05"] > 0 else np.nan,
                       a["ap_r"] - a["ap_c"], a["auc_r"] - a["auc_c"], a["gapb"],
                       1 - a["gapb"] / a["gap05"] if a["gap05"] > 0 else np.nan, a["gapq"], a["goi_r"], a["FNq_r"],
                       a["macro05_c"] - a["macro05_r"]))
    if seed % 20 == 19:
        print(f"   ... {seed + 1} hat, {time.time() - T0:.0f}s", file=sys.stderr)
names = ("FN05_nn", "FP05_nn", "FNthan_nn", "khoang_cach_05", "khoang_cach_than", "phan_cho_cat_than", "AP_tut", "AUC_tut",
         "khoang_cach_ngan_sach", "phan_cho_cat_ngan_sach", "khoang_cach_phan_vi_2nhanh", "goi_nn", "FNq_nn", "khoang_cach_05_macro")
for e, _ in ERAS:
    A = np.array(rec[e], float)
    print(f"--- kiem tren {e} (100 hat)")
    for k, nm in enumerate(names):
        v = A[:, k]; v = v[~np.isnan(v)]
        print(f"  {nm:28s}: tb {v.mean():.4f} | min {v.min():.4f} | 5% {np.quantile(v, .05):.4f} | trung vi {np.median(v):.4f} | 95% {np.quantile(v, .95):.4f} | max {v.max():.4f}")
    if e == "cu":
        print(f"  so hat co AP tut >= 0,05: {int((A[:, 6] >= 0.05).sum())}/100 | khoang cach nguong than >= 0,05: {int((A[:, 4] >= 0.05).sum())}/100")
        print(f"  so hat co phan cho cat (nguong than) < 0,65: {int((A[:, 5] < 0.65).sum())} | > 0,85: {int((A[:, 5] > 0.85).sum())}")
np.save(L.OUT / "thr_yab_c2_seed_sweep_cu.npy", np.array(rec["cu"], float))
np.save(L.OUT / "thr_yab_c2_seed_sweep_moi.npy", np.array(rec["moi"], float))

print("\n" + "=" * 20, "5. do nhay voi bo giai va voi buoc loc dai (nhanh khac thoi ky, L2)")
for lab, kw in (("lbfgs tol 1e-8, max_iter 20000", dict(tol=1e-8, max_iter=20000)),
                ("newton-cg tol 1e-8", dict(solver="newton-cg", tol=1e-8, max_iter=5000))):
    c2 = F.cross_preds(Xm, Y, old, "L2", **kw)
    for e, _ in ERAS:
        fn = sum(M.counts_at(c2[(d, e)]["y"], c2[(d, e)]["p"], 0.5)[0] for d in DR)
        fp = sum(M.counts_at(c2[(d, e)]["y"], c2[(d, e)]["p"], 0.5)[1] for d in DR)
        fo = sum(M.oracle_f1(c2[(d, e)]["y"], c2[(d, e)]["p"])["FN_first"] for d in DR)
        dmax = max(float(np.abs(c2[(d, e)]["p"] - cross[(d, e)]["p"]).max()) for d in DR)
        print(f"  {lab:32s} kiem {e}: FN05 {fn} FP05 {fp} FNthan {fo} | lech diem lon nhat so voi mac dinh {dmax:.2e}")
# dai tan suat tinh CHI tren tap huan luyen (khong nhin dac trung cua tap kiem)
for e, m_ in ERAS:
    fr = (D["X"][~m_] > 0).mean(axis=0)
    band_tr = np.where((fr >= 0.01) & (fr <= 0.99))[0]
    Xt = D["X"][:, band_tr]
    fn = fp = fo = 0
    for j, d in enumerate(DR):
        ok, y = F.labels(Y, j)
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        p = F.make("L2").fit(Xt[tr], y[tr]).predict_proba(Xt[te])[:, 1]
        a, b = M.counts_at(y[te], p, 0.5); fn += a; fp += b
        fo += M.oracle_f1(y[te], p)["FN_first"]
    print(f"  dai tinh chi tren tap huan luyen ({len(band_tr)} cot) kiem {e}: FN05 {fn} FP05 {fp} FNthan {fo}")
print(f"\nxong, {time.time() - T0:.0f}s")
