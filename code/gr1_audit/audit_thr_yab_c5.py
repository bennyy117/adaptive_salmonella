"""Kiem toan thr_yab, C5 (dot AA): EM, chinh theo ti le that, cat o phan vi.

Duong doc lap: bo nap tho rieng, EM viet lai (hoi tu toi 1e-13, thu nhieu diem khoi dau), cat o phan vi
bang cach goi dung k diem cao nhat (khong qua np.quantile) va doi chieu voi np.quantile cua ban goc.
Kiem rieng:
  (a) "khong nhin nhan tap kiem": ban goc loc bo cac o I cua TAP KIEM truoc khi chay EM; chay lai EM tren
      tat ca bo gen cua thoi ky kiem (ke ca o I) roi cham tren o co nhan.
  (b) hai ve cua phep so "muc phat bien mat" co cung cach cat khong: cat phan vi cho nhanh ngau nhien nua.
  (c) moc chia ngau nhien 0,1477 phu thuoc hat toi dau (doc tu ket qua quet 100 hat cua C2).

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c5.py > results/gr1_audit_20261208/thr_yab_c5_console.txt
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

cross = F.cross_preds(Xm, Y, old, "L2", keep_model=True)
rng = np.random.default_rng(20261208)
P_a, rng = F.rand_preds(Xm, Y, None, rng=rng)       # lan rut thu nhat cua part_aa.py (bang AA1..AA3, va cua part_y.py)
P_b, rng = F.rand_preds(Xm, Y, None, rng=rng)       # lan rut thu hai cua part_aa.py (bang AA5)

print("\n" + "=" * 20, "1. EM (AA1..AA3), chinh theo ti le that va cat o phan vi (AA4), cat phan vi theo ti le EM / huan luyen (AA5)")
tot = {e: dict(R=0, n=0, FN05=0, FP05=0, FNem=0, FPem=0, FNt=0, FPt=0, FNq=0, FPq=0, FNq_np=0, FPq_np=0,
               FNqem=0, FPqem=0, FNqtr=0, FPqtr=0, FNra=0, FPra=0, FNrb=0, FPrb=0, FNrqa=0, FPrqa=0, FNrqb=0, FPrqb=0,
               FNu=0, FPu=0, FNemI=0, FPemI=0, FNqemI=0, FPqemI=0) for e, _ in ERAS}
thr_list = {e: [] for e, _ in ERAS}
aa2 = {e: [] for e, _ in ERAS}
for e, m_ in ERAS:
    print(f"--- kiem tren {e}")
    print("thuoc    n   R | pi_train pi_that pi_em  vong | FN05 FP05 | FNem FPem | FNtile FPtile | FNq FPq thr_q  (np.quantile: FN FP thr) | q theo EM: FN FP | q theo train: FN FP | EM gom ca o I: pi  FN FP")
    for j, d in enumerate(DR):
        c = cross[(d, e)]
        t = c["y"]; p0 = c["p"]; pi0 = c["pi_train"]; n = len(t); R = int(t.sum()); pit = R / n
        fn05, fp05 = M.counts_at(t, p0, 0.5)
        pem, pi_em, it = M.em_prior_own(p0, pi0)
        # thu cac diem khoi dau khac: EM co mot diem dung duy nhat khong
        alt = [M.em_prior_own(p0, pi0, init=v)[1] for v in (0.01, 0.5, 0.99)]
        assert max(abs(a - pi_em) for a in alt) < 1e-8, (d, e, pi_em, alt)
        fnem, fpem = M.counts_at(t, pem, 0.5)
        pfix = M.rescale_prior(p0, pi0, pit)
        fnt, fpt = M.counts_at(t, pfix, 0.5)
        fnq, fpq, thr_q, split = M.topk_calls(t, p0, R)
        thr_np = float(np.quantile(p0, 1 - pit)); fnq_np, fpq_np = M.counts_at(t, p0, thr_np)
        thr_em = float(np.quantile(p0, 1 - pi_em)); fnqem, fpqem = M.counts_at(t, p0, thr_em)
        thr_tr = float(np.quantile(p0, 1 - pi0)); fnqtr, fpqtr = M.counts_at(t, p0, thr_tr)
        # (a) EM tren TAT CA bo gen cua thoi ky kiem, ke ca o I (khong dung nhan tap kiem de loc)
        all_te = np.where(m_)[0]
        p_all = c["model"].predict_proba(Xm[all_te])[:, 1]
        pem_all, pi_em_all, _ = M.em_prior_own(p_all, pi0)
        lab = ~np.isnan(Y[all_te, DR.index(d)])
        assert np.array_equal(all_te[lab], c["te"])
        fnemI, fpemI = M.counts_at(t, pem_all[lab], 0.5)
        thr_emI = float(np.quantile(p_all, 1 - pi_em_all)); fnqemI, fpqemI = M.counts_at(t, p_all[lab], thr_emI)
        # nhanh ngau nhien: o 0,5 va cat o phan vi ti le that (hai lan rut)
        pra = P_a[c["te"], j]; prb = P_b[c["te"], j]
        fnra, fpra = M.counts_at(t, pra, 0.5); fnrb, fprb = M.counts_at(t, prb, 0.5)
        fnrqa, fprqa, _, _ = M.topk_calls(t, pra, R); fnrqb, fprqb, _, _ = M.topk_calls(t, prb, R)
        print(f"{d:4s} {n:4d} {R:3d} | {pi0:.4f}  {pit:.4f}  {pi_em:.4f} {it:4d} | {fn05:3d} {fp05:3d}  | {fnem:3d} {fpem:3d}  | {fnt:3d} {fpt:3d}      | "
              f"{fnq:3d} {fpq:3d} {thr_q:.4f} ({fnq_np:3d} {fpq_np:3d} {thr_np:.4f}) | {fnqem:3d} {fpqem:3d} | {fnqtr:3d} {fpqtr:3d} | {pi_em_all:.4f} {fnemI:3d} {fpemI:3d}")
        T = tot[e]
        for k, v in (("R", R), ("n", n), ("FN05", fn05), ("FP05", fp05), ("FNem", fnem), ("FPem", fpem), ("FNt", fnt), ("FPt", fpt),
                     ("FNq", fnq), ("FPq", fpq), ("FNq_np", fnq_np), ("FPq_np", fpq_np), ("FNqem", fnqem), ("FPqem", fpqem),
                     ("FNqtr", fnqtr), ("FPqtr", fpqtr), ("FNra", fnra), ("FPra", fpra), ("FNrb", fnrb), ("FPrb", fprb),
                     ("FNrqa", fnrqa), ("FPrqa", fprqa), ("FNrqb", fnrqb), ("FPrqb", fprqb),
                     ("FNemI", fnemI), ("FPemI", fpemI), ("FNqemI", fnqemI), ("FPqemI", fpqemI)):
            T[k] += v
        thr_list[e].append(thr_np)
        aa2[e].append((abs(pi_em - pit), abs(pi0 - pit)))
        # mot nguong chung 0,093 cho moi thuoc (cach doc "nguong tuong ung la 0,093")
        a, b = M.counts_at(t, p0, 0.093); T["FNu"] += a; T["FPu"] += b
    T = tot[e]; R = T["R"]
    print(f"gop: R {R} n {T['n']}")
    print(f"  nguong 0,5                      : FN {T['FN05']} = {T['FN05'] / R:.4f} | FP {T['FP05']}")
    print(f"  sau EM                          : FN {T['FNem']} = {T['FNem'] / R:.4f} | FP {T['FPem']} | lay lai {(T['FN05'] - T['FNem']) / R:+.4f} ({T['FN05'] - T['FNem']} o)")
    print(f"  chinh thang theo ti le that     : FN {T['FNt']} = {T['FNt'] / R:.4f} | FP {T['FPt']} | lay lai {(T['FN05'] - T['FNt']) / R:+.4f} ({T['FN05'] - T['FNt']} o)")
    print(f"  cat o phan vi ti le that (top R): FN {T['FNq']} = {T['FNq'] / R:.4f} | FP {T['FPq']} | lay lai {(T['FN05'] - T['FNq']) / R:+.4f} ({T['FN05'] - T['FNq']} o), bao nham them {T['FPq'] - T['FP05']} o")
    print(f"     (cung phep do qua np.quantile nhu ban goc: FN {T['FNq_np']} FP {T['FPq_np']}) | nguong phan vi tb theo thuoc {np.mean(thr_list[e]):.4f} "
          f"(min {np.min(thr_list[e]):.4f}, max {np.max(thr_list[e]):.4f})")
    print(f"  cat o phan vi, ti le do EM uoc  : FN {T['FNqem']} = {T['FNqem'] / R:.4f} | FP {T['FPqem']}")
    print(f"  cat o phan vi, ti le huan luyen : FN {T['FNqtr']} = {T['FNqtr'] / R:.4f} | FP {T['FPqtr']}")
    print(f"  MOT nguong chung 0,093 moi thuoc: FN {T['FNu']} = {T['FNu'] / R:.4f} | FP {T['FPu']}")
    print(f"  (a) EM gom ca o I cua tap kiem  : FN {T['FNemI']} FP {T['FPemI']} | cat phan vi theo ti le EM do: FN {T['FNqemI']} FP {T['FPqemI']}")
    print(f"  nhanh ngau nhien o 0,5: lan rut 1 FN {T['FNra']} = {T['FNra'] / R:.4f} FP {T['FPra']} | lan rut 2 FN {T['FNrb']} = {T['FNrb'] / R:.4f} FP {T['FPrb']}")
    print(f"  (b) nhanh ngau nhien CUNG cat o phan vi ti le that: lan rut 1 FN {T['FNrqa']} = {T['FNrqa'] / R:.4f} FP {T['FPrqa']} | lan rut 2 FN {T['FNrqb']} = {T['FNrqb'] / R:.4f} FP {T['FPrqb']}")
    print(f"      khoang cach cat phan vi, HAI ve cung cach cat: {(T['FNq'] - T['FNrqa']) / R:+.4f} (lan rut 1) | {(T['FNq'] - T['FNrqb']) / R:+.4f} (lan rut 2)")
    print(f"      khoang cach nhu ban goc (kt cat phan vi, nn o 0,5): {(T['FNq'] - T['FNra']) / R:+.4f} (lan rut 1) | {(T['FNq'] - T['FNrb']) / R:+.4f} (lan rut 2)")
    em_d = np.mean([a for a, _ in aa2[e]]); tr_d = np.mean([b for _, b in aa2[e]])
    print(f"  AA2: |pi_em - pi_that| tb {em_d:.4f} | |pi_train - pi_that| tb {tr_d:.4f} | so thuoc EM gan hon: {sum(1 for a, b in aa2[e] if a < b)}/7")

print("\n" + "=" * 20, "2. so sanh voi cac con so da neu (thoi ky cu)")
T = tot["cu"]; R = T["R"]
print(f"  'EM lay lai 0,002 tren 0,119': lay lai {(T['FN05'] - T['FNem']) / R:.4f} | 'co the lay' = 0,5 tru cat phan vi = {(T['FN05'] - T['FNq']) / R:.4f}")
print(f"  'cho ti le that roi chinh thang lay lai 0,017': {(T['FN05'] - T['FNt']) / R:.4f}")
print(f"  'bo sot 0,1453 thay vi 0,2639 (chia ngau nhien 0,1477)': {T['FNq'] / R:.4f} | {T['FN05'] / R:.4f} | {T['FNra'] / R:.4f}")
print(f"  'nguong tuong ung 0,093': {np.mean(thr_list['cu']):.4f} | '41 o bao nham them, 49 ca bat lai': {T['FPq'] - T['FP05']} | {T['FN05'] - T['FNq']}")

print("\n" + "=" * 20, "3. (c) moc chia ngau nhien phu thuoc hat: doc ket qua quet 100 hat cua C2")
try:
    A = np.load(L.OUT / "thr_yab_c2_seed_sweep_cu.npy")
    fn_r = A[:, 0]; fp_r = A[:, 1]; fnq_r = A[:, 12]
    print(f"  nhanh ngau nhien o 0,5, thoi ky cu: FN tb {fn_r.mean():.1f} (min {fn_r.min():.0f}, max {fn_r.max():.0f}) = {fn_r.mean() / R:.4f} [{fn_r.min() / R:.4f}; {fn_r.max() / R:.4f}] | FP tb {fp_r.mean():.1f} (min {fp_r.min():.0f}, max {fp_r.max():.0f})")
    g_orig = (T["FNq"] - fn_r) / R
    print(f"  khoang cach nhu ban goc (kt cat phan vi tru nn o 0,5): tb {g_orig.mean():+.4f} | min {g_orig.min():+.4f} | max {g_orig.max():+.4f} | so hat <= 0: {int((g_orig <= 0).sum())}/100")
    g_sym = (T["FNq"] - fnq_r) / R
    print(f"  nhanh ngau nhien cat o phan vi ti le that: FN tb {fnq_r.mean():.1f} (min {fnq_r.min():.0f}, max {fnq_r.max():.0f}) = {fnq_r.mean() / R:.4f}")
    print(f"  khoang cach khi HAI ve cung cat o phan vi: tb {g_sym.mean():+.4f} | min {g_sym.min():+.4f} | max {g_sym.max():+.4f} | so hat <= 0: {int((g_sym <= 0).sum())}/100")
    print(f"  so sanh: khoang cach o 0,5 tb {(T['FN05'] - fn_r).mean() / R:+.4f} -> phan con lai sau khi cat phan vi hai ve: {100 * g_sym.mean() / ((T['FN05'] - fn_r).mean() / R):.1f} phan tram")
except FileNotFoundError:
    print("  chua co tep quet hat cua C2")

print("\n" + "=" * 20, "4. do nhay cua cat phan vi voi sai so cua ti le dua vao (thoi ky cu, nhan ti le that voi he so)")
for fac in (0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3):
    fn = fp = 0
    for j, d in enumerate(DR):
        c = cross[(d, "cu")]; t = c["y"]; k = int(round(fac * t.sum()))
        a, b, _, _ = M.topk_calls(t, c["p"], k); fn += a; fp += b
    print(f"  he so {fac:.1f}: FN {fn} = {fn / R:.4f} | FP {fp}")
print(f"\nxong, {time.time() - T0:.0f}s")
