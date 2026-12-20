"""Kiem toan ac_ad, C1 va C2 (dot AC): cham lai tu xac suat do audit_ac_ad_c1c2_run.py tinh.

  python code/gr1_audit/audit_ac_ad_c1c2_report.py > results/gr1_audit_20261208/ac_ad_c1c2_console.txt

Doc cac tep results/gr1_audit_20261208/ac_ad_probs_<L2|L1>_<a>_<b>.npz (xac suat toi tu tinh lai),
so tung dong voi results/gr1_era_20261208/ac_branches.csv, roi lam cac phep thu them cua nguoi phan bien.
"""
import os
import sys
import glob
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit_ac_ad_common as A  # noqa: E402

A.utf8()
TEN = {"L2": "L2, C=1", "L1": "L1, C=1"}
GOC = pd.read_csv(A.ERA / "ac_branches.csv")


def nap(pen):
    """Ghep cac khuc hat. Tra dict thuoc -> (y, p_vuot, P_du, P_cat), va day hat."""
    files = sorted(glob.glob(str(A.OUT / f"ac_ad_probs_{pen}_*.npz")),
                   key=lambda f: int(os.path.basename(f).split("_")[4]))
    parts = [np.load(f) for f in files if not f.endswith("_0_2.npz")]
    seeds = np.concatenate([z["seeds"] for z in parts])
    assert len(set(seeds.tolist())) == len(seeds), "hat bi lap giua cac khuc"
    o = np.argsort(seeds); D = {}
    for d in A.PRIMARY:
        y = parts[0][f"{d}|y"]; pv = parts[0][f"{d}|vuot"]; kiem = parts[0][f"{d}|kiem"]
        for z in parts[1:]:
            assert (z[f"{d}|y"] == y).all() and np.array_equal(z[f"{d}|vuot"], pv)
        D[d] = dict(y=y.astype(int), kiem=kiem, vuot=pv,
                    du=np.concatenate([z[f"{d}|du"] for z in parts])[o],
                    cat=np.concatenate([z[f"{d}|cat"] for z in parts])[o],
                    n_huan=int(parts[0][f"{d}|n_huan_vuot"][0]), n_co_nhan=int(parts[0][f"{d}|n_co_nhan"][0]))
    return D, seeds[o]


def than_nhanh(y, p):
    """Nguong than co xu ly hoa, ban cong don (dung cho bootstrap). Tra (FN, FP, nguong, TP)."""
    o = np.argsort(-p, kind="stable"); ys = y[o]; ps = p[o]
    tp = np.cumsum(ys); fp = np.cumsum(1 - ys); fn = tp[-1] - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    cuoi = np.r_[ps[1:] != ps[:-1], True]
    k = int(np.argmax(np.where(cuoi, f1, -1.0)))
    return int(fn[k]), int(fp[k]), float(ps[k]), int(tp[k])


def that_tha(y, p, g, reps=20):
    """Nguong that tha: chon tren mot nua ngau nhien, doc tren nua kia. Cong don FN, FP, R, S."""
    fn = fp = r = s_ = 0
    for _ in range(reps):
        h = g.random(len(y)) < 0.5
        if y[h].sum() < 2 or y[~h].sum() < 1:
            continue
        thr = than_nhanh(y[h], p[h])[2]
        kia_y, kia_p = y[~h], p[~h]
        fn += int(((kia_p < thr) & (kia_y == 1)).sum()); fp += int(((kia_p >= thr) & (kia_y == 0)).sum())
        r += int(kia_y.sum()); s_ += int((kia_y == 0).sum())
    return fn, fp, r, s_


def boot_than(y, p, W):
    """FN o nguong than (chon lai tren tung mau bootstrap) va R, cho ma tran so lan lay W (B, n)."""
    o = np.argsort(-p, kind="stable"); ys = y[o].astype(float); ps = p[o]; Ws = W[:, o].astype(float)
    tp = np.cumsum(Ws * ys, axis=1); fp = np.cumsum(Ws * (1 - ys), axis=1)
    R = tp[:, -1]; fn = R[:, None] - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    cuoi = np.r_[ps[1:] != ps[:-1], True]
    k = np.where(cuoi[None, :], f1, -1.0).argmax(axis=1)
    ii = np.arange(len(W))
    return fn[ii, k], R, (Ws * ys * (ps < .5)).sum(axis=1), fp[ii, k]


s, M, ids = A.nap_noi_bo()
cu = s.year.to_numpy() <= 2016
cu_idx = np.flatnonzero(cu)
print(f"{len(s)} bo gen | {M.shape[1]} cot | cu {int(cu.sum())} | moi {int((~cu).sum())}")
print("so bo gen co ho so accessory (4.073 cot) trung nhau hoan toan:",
      len(M) - len(np.unique(M, axis=0)), "tren", len(M),
      "| rieng thoi ky cu:", int(cu.sum()) - len(np.unique(M[cu], axis=0)))

KQ = {}
for pen in ("L2", "L1"):
    D, seeds = nap(pen)
    print("\n" + "#" * 110)
    print(f"# {TEN[pen]} | hat toi da tinh lai: {seeds.min()}..{seeds.max()} ({len(seeds)} hat) | "
          f"co huan luyen nhanh vuot theo thuoc: { {d: D[d]['n_huan'] for d in A.PRIMARY} }")
    print("#" * 110)

    # ---------------------------------------------------------- A. cham tung (thuoc, hat)
    rows = []; n_hoa_khac = 0; n_f1_hoa_khac = 0
    for d in A.PRIMARY:
        y, pv = D[d]["y"], D[d]["vuot"]
        tv = A.nguong_than(y, pv)
        for si, seed in enumerate(seeds):
            pd_, pc = D[d]["du"][si], D[d]["cat"][si]
            td, tc = A.nguong_than(y, pd_), A.nguong_than(y, pc)
            for p_ in (pv, pd_, pc):
                a, b = A.nguong_than(y, p_)[0], A.nguong_than_vitri(y, p_)[0]
                n_hoa_khac += int(a != b)
                assert than_nhanh(y, p_)[0] == a, "hai ban nguong than cua toi khong khop nhau"
                n_f1_hoa_khac += int(A.nguong_than(y, p_, chon="thap")[0] != a)
            rows.append(dict(thuoc=d, hat=int(seed), n=len(y), R=int(y.sum()),
                             FN_than_vuot=tv[0], FN_than_du_co=td[0], FN_than_cat_co=tc[0],
                             FP_than_vuot=tv[1], FP_than_du_co=td[1], FP_than_cat_co=tc[1],
                             FN05_vuot=int(((pv < .5) & (y == 1)).sum()),
                             FN05_du_co=int(((pd_ < .5) & (y == 1)).sum()),
                             FN05_cat_co=int(((pc < .5) & (y == 1)).sum()),
                             FP05_vuot=int(((pv >= .5) & (y == 0)).sum()),
                             FP05_du_co=int(((pd_ >= .5) & (y == 0)).sum()),
                             FP05_cat_co=int(((pc >= .5) & (y == 0)).sum()),
                             ap_vuot=A.ap_tu_viet(y, pv), ap_du_co=A.ap_tu_viet(y, pd_),
                             ap_cat_co=A.ap_tu_viet(y, pc)))
            if seed < 10:      # nguong that tha, chi 10 hat chot truoc, cung day so cua ban goc
                for ten, p_ in (("vuot", pv), ("cat_co", pc), ("du_co", pd_)):
                    f, fpp, r, ss = that_tha(y, p_, np.random.default_rng(1000 + int(seed)))
                    rows[-1][f"FN_tt_{ten}"] = f; rows[-1][f"FP_tt_{ten}"] = fpp
                    rows[-1]["R_tt"] = r; rows[-1]["S_tt"] = ss
    T = pd.DataFrame(rows)
    T.to_csv(A.OUT / f"ac_ad_c1c2_rows_{pen}.csv", index=False)

    # ---------------------------------------------------------- B. so tung dong voi ac_branches.csv
    print("\nA. SO TUNG DONG voi ac_branches.csv (so cua toi so voi so da luu)")
    for nhan, cols in (("chot truoc", ["n", "R", "FN_than_vuot", "FN_than_du_co", "FN_than_cat_co", "FN05_vuot",
                                       "FN05_du_co", "FN05_cat_co", "FN_tt_vuot", "R_tt", "FN_tt_cat_co",
                                       "FN_tt_du_co"]),
                       ("phu, khong chot truoc", ["n", "R", "FN_than_vuot", "FN_than_du_co", "FN_than_cat_co",
                                                  "FN05_vuot", "FN05_du_co", "FN05_cat_co"])):
        g = GOC[(GOC.phat == TEN[pen]) & (GOC.nhan == nhan)].set_index(["thuoc", "hat"])
        mine = T.set_index(["thuoc", "hat"])
        chung = g.index.intersection(mine.index)
        lech = int((g.loc[chung, cols].to_numpy().astype(float) != mine.loc[chung, cols].to_numpy().astype(float)).sum())
        lech_ap = float(np.abs(g.loc[chung, ["ap_vuot", "ap_du_co", "ap_cat_co"]].to_numpy()
                               - mine.loc[chung, ["ap_vuot", "ap_du_co", "ap_cat_co"]].to_numpy()).max())
        print(f"  [{nhan}] {len(chung)} dong (thuoc, hat) chung tren {len(g)} dong goc | so o dem lech: {lech} tren "
              f"{len(chung) * len(cols)} | AP lech lon nhat: {lech_ap:.5f} (tep goc lam tron 4 chu so)")
        if lech:
            dd = (g.loc[chung, cols].astype(float) - mine.loc[chung, cols].astype(float))
            print(dd[(dd != 0).any(axis=1)].to_string())
    print(f"  nguong than THEO VI TRI (cach cua part_ac.py) khac nguong than CO XU LY HOA o {n_hoa_khac} tren "
          f"{len(T) * 3} lan cham | F1 hoa (lay nguong thap nhat thay vi cao nhat) doi FN o {n_f1_hoa_khac} lan")

    # ---------------------------------------------------------- C. so gop
    def gop(sub):
        g = sub.groupby("hat").sum(numeric_only=True)
        o = pd.DataFrame(index=g.index)
        for b in ("vuot", "du_co", "cat_co"):
            o[f"than_{b}"] = g[f"FN_than_{b}"] / g.R
            o[f"b05_{b}"] = g[f"FN05_{b}"] / g.R
            o[f"fp_than_{b}"] = g[f"FP_than_{b}"]
            o[f"f1_than_{b}"] = 2 * (g.R - g[f"FN_than_{b}"]) / (2 * (g.R - g[f"FN_than_{b}"]) + g[f"FP_than_{b}"] + g[f"FN_than_{b}"])
        o["kc_cat"] = o.than_vuot - o.than_cat_co
        o["kc_du"] = o.than_vuot - o.than_du_co
        o["gia_co"] = o.than_cat_co - o.than_du_co
        o["R"] = g.R
        return o

    G10 = gop(T[T.hat < 10]); GALL = gop(T)
    print("\nB. SO GOP bay thuoc, thoi ky cu (R gop =", int(G10.R.iloc[0]), "o khang)")
    print("  10 hat chot truoc, tung hat (bo sot o nguong than):")
    print(G10[["b05_du_co", "b05_cat_co", "b05_vuot", "than_du_co", "than_cat_co", "than_vuot", "kc_cat"]].round(4).to_string())
    m = G10.mean()
    print(f"  TB 10 hat: 0,5 -> du co {m.b05_du_co:.4f} | cat co {m.b05_cat_co:.4f} | vuot {m.b05_vuot:.4f} || "
          f"than -> du co {m.than_du_co:.4f} | cat co {m.than_cat_co:.4f} | vuot {m.than_vuot:.4f}")
    for ten, c in (("gia cua co tap huan luyen (cat co - du co)", "gia_co"),
                   ("khoang cach voi nhanh DU CO (vuot - du co)", "kc_du"),
                   ("khoang cach voi nhanh CAT CO (vuot - cat co)", "kc_cat")):
        v = G10[c]
        print(f"  {ten}: {v.mean():+.4f} | phan vi 10..90 giua 10 hat [{np.percentile(v, 10):+.4f}; "
              f"{np.percentile(v, 90):+.4f}] | min..max [{v.min():+.4f}; {v.max():+.4f}] | do lech chuan giua hat "
              f"{v.std(ddof=1):.4f} | sai so chuan cua TRUNG BINH {v.std(ddof=1) / np.sqrt(len(v)):.4f} | "
              f"so hat co gia tri <= 0: {int((v <= 0).sum())}/10")
    print(f"  ti phan cua 'mot phan tu cuoi' do co tap huan luyen: {m.gia_co / m.kc_du:.1%} (10 hat)")
    print(f"  FP gop o nguong than (TB 10 hat): du co {m.fp_than_du_co:.1f} | cat co {m.fp_than_cat_co:.1f} | "
          f"vuot {m.fp_than_vuot:.1f} || F1 gop o nguong than: du co {m.f1_than_du_co:.4f} | cat co "
          f"{m.f1_than_cat_co:.4f} | vuot {m.f1_than_vuot:.4f}")
    f1c10 = G10.f1_than_cat_co - G10.f1_than_vuot
    print(f"  chenh F1 o nguong than (10 hat): cat co - vuot {f1c10.mean():+.4f} [10..90: {np.percentile(f1c10, 10):+.4f}; "
          f"{np.percentile(f1c10, 90):+.4f}], so hat <= 0: {int((f1c10 <= 0).sum())}/10 | du co - cat co "
          f"{(G10.f1_than_du_co - G10.f1_than_cat_co).mean():+.4f}")
    apm = T[T.hat < 10].groupby("hat")[["ap_du_co", "ap_cat_co", "ap_vuot"]].mean().mean()
    print(f"  AP trung binh theo thuoc (10 hat): du co {apm.ap_du_co:.4f} | cat co {apm.ap_cat_co:.4f} | vuot "
          f"{apm.ap_vuot:.4f} | tut do vuot thoi ky {apm.ap_du_co - apm.ap_vuot:.4f} | tut do cat co "
          f"{apm.ap_du_co - apm.ap_cat_co:.4f}")
    if len(seeds) > 10:
        ma = GALL.mean(); v = GALL.kc_cat; n = len(v)
        print(f"\n  {n} hat ({seeds.min()}..{seeds.max()}), toi tu tinh lai:")
        print(f"    than -> du co {ma.than_du_co:.4f} | cat co {ma.than_cat_co:.4f} | vuot {ma.than_vuot:.4f}")
        for ten, c in (("gia cua co (cat co - du co)", "gia_co"), ("vuot - du co", "kc_du"), ("vuot - cat co", "kc_cat")):
            w = GALL[c]
            print(f"    {ten}: {w.mean():+.4f} | 2,5..97,5 [{np.percentile(w, 2.5):+.4f}; {np.percentile(w, 97.5):+.4f}] | "
                  f"10..90 [{np.percentile(w, 10):+.4f}; {np.percentile(w, 90):+.4f}] | sai so chuan cua trung binh "
                  f"{w.std(ddof=1) / np.sqrt(n):.4f} | so hat <= 0: {int((w <= 0).sum())}/{n}")
        print(f"    ti phan cua 'mot phan tu cuoi' do co tap huan luyen: {ma.gia_co / ma.kc_du:.1%} ({n} hat)")
        rest = GALL[GALL.index >= 10]
        print(f"    rieng cac hat KHONG chot truoc ({len(rest)} hat): vuot - cat co {rest.kc_cat.mean():+.4f} | "
              f"cat co - du co {rest.gia_co.mean():+.4f}")
        f1c = GALL.f1_than_cat_co - GALL.f1_than_vuot; f1d = GALL.f1_than_du_co - GALL.f1_than_cat_co
        print(f"    o nguong than, {n} hat: FP gop du co {ma.fp_than_du_co:.1f} | cat co {ma.fp_than_cat_co:.1f} | vuot "
              f"{ma.fp_than_vuot:.1f} || F1 gop du co {ma.f1_than_du_co:.4f} | cat co {ma.f1_than_cat_co:.4f} | vuot "
              f"{ma.f1_than_vuot:.4f}")
        print(f"    chenh F1 o nguong than: cat co - vuot {f1c.mean():+.4f} (sai so chuan {f1c.std(ddof=1) / np.sqrt(n):.4f}, "
              f"so hat <= 0: {int((f1c <= 0).sum())}/{n}) | du co - cat co {f1d.mean():+.4f} | ti phan do co "
              f"{f1d.mean() / (f1d.mean() + f1c.mean()):.1%}")
        b5 = GALL.b05_vuot - GALL.b05_cat_co
        print(f"    o nguong 0,5, {n} hat: du co {ma.b05_du_co:.4f} | cat co {ma.b05_cat_co:.4f} | vuot {ma.b05_vuot:.4f} | "
              f"vuot - cat co {b5.mean():+.4f} | cat co - du co {(GALL.b05_cat_co - GALL.b05_du_co).mean():+.4f}")
        if pen == "L2":
            print(f"    AC2 (khoang cach voi cat co < 0,015): 10 hat chot truoc {G10.kc_cat.mean():+.4f} -> "
                  f"{'dat' if G10.kc_cat.mean() < 0.015 else 'TRUOT'} | {n} hat {v.mean():+.4f} -> "
                  f"{'dat' if v.mean() < 0.015 else 'TRUOT'} | so o tuong ung: {G10.kc_cat.mean() * 413:.1f} va {v.mean() * 413:.1f} tren 413")
            print(f"    AC1 (gia cua co >= 0,015): 10 hat {G10.gia_co.mean():+.4f} | {n} hat {GALL.gia_co.mean():+.4f} -> "
                  f"{'dat' if GALL.gia_co.mean() >= 0.015 else 'TRUOT'}")
        # trung binh cua 10 hat bat ky dao dong bao nhieu
        rr = np.random.default_rng(7)
        tb10 = np.array([v.to_numpy()[rr.choice(n, 10, replace=False)].mean() for _ in range(20000)])
        print(f"    trung binh cua 10 hat rut ngau nhien tu {n} hat: 2,5..97,5 [{np.percentile(tb10, 2.5):+.4f}; "
              f"{np.percentile(tb10, 97.5):+.4f}] | ti le lan < 0,015: {np.mean(tb10 < 0.015):.3f} | "
              f"ti le lan <= {G10.kc_cat.mean():.4f}: {np.mean(tb10 <= G10.kc_cat.mean()):.3f}")

    # ---------------------------------------------------------- D. bootstrap theo bo gen
    B = 2000
    rng = np.random.default_rng(20261208)
    W_all = rng.multinomial(len(cu_idx), np.full(len(cu_idx), 1 / len(cu_idx)), size=B)
    cot = {x: i for i, x in enumerate(cu_idx)}
    ns = len(seeds)
    Z = {b: dict(fn=np.zeros((ns, B)), fp=np.zeros((ns, B)), f5=np.zeros((ns, B))) for b in ("du", "cat")}
    Zv = dict(fn=np.zeros(B), fp=np.zeros(B), f5=np.zeros(B)); R_b = np.zeros(B)
    for d in A.PRIMARY:
        y = D[d]["y"]; W = W_all[:, [cot[x] for x in D[d]["kiem"]]]
        a, r, f5, fpk = boot_than(y, D[d]["vuot"], W)
        Zv["fn"] += a; Zv["fp"] += fpk; Zv["f5"] += f5; R_b += r
        for si in range(ns):
            for b in ("du", "cat"):
                a, _, f5, fpk = boot_than(y, D[d][b][si], W)
                Z[b]["fn"][si] += a; Z[b]["fp"][si] += fpk; Z[b]["f5"][si] += f5

    def f1_(fn, fp):
        tp = R_b - fn
        return 2 * tp / np.maximum(2 * tp + fp + fn, 1)

    print(f"\nC. BOOTSTRAP {B} lan theo BO GEN cua tap kiem (454 bo gen thoi ky cu; mo hinh giu nguyen; nguong than "
          f"chon lai tren tung mau)")
    for nh, sel in (("10 hat chot truoc", seeds < 10), (f"ca {ns} hat", seeds >= 0)):
        if sel.sum() == 0 or (nh.startswith("ca") and ns == 10):
            continue
        kc_cat = (Zv["fn"][None, :] - Z["cat"]["fn"][sel]).mean(axis=0) / R_b
        kc_du = (Zv["fn"][None, :] - Z["du"]["fn"][sel]).mean(axis=0) / R_b
        gia = (Z["cat"]["fn"][sel] - Z["du"]["fn"][sel]).mean(axis=0) / R_b
        k5 = (Zv["f5"][None, :] - Z["cat"]["f5"][sel]).mean(axis=0) / R_b
        g5 = (Z["cat"]["f5"][sel] - Z["du"]["f5"][sel]).mean(axis=0) / R_b
        f1v = f1_(Zv["fn"], Zv["fp"])
        f1c = np.mean([f1_(Z["cat"]["fn"][i], Z["cat"]["fp"][i]) for i in np.flatnonzero(sel)], axis=0)
        f1d = np.mean([f1_(Z["du"]["fn"][i], Z["du"]["fp"][i]) for i in np.flatnonzero(sel)], axis=0)
        for ten, w in (("bo sot nguong than: vuot - cat co (phan 'thoi ky')", kc_cat),
                       ("bo sot nguong than: cat co - du co (gia cua co)", gia),
                       ("bo sot nguong than: vuot - du co (cach dot Y so)", kc_du),
                       ("F1 nguong than: cat co - vuot", f1c - f1v), ("F1 nguong than: du co - cat co", f1d - f1c),
                       ("bo sot 0,5: vuot - cat co", k5), ("bo sot 0,5: cat co - du co", g5)):
            print(f"  [{nh}] {ten}: trung vi {np.median(w):+.4f} | 95% [{np.percentile(w, 2.5):+.4f}; "
                  f"{np.percentile(w, 97.5):+.4f}] | 80% [{np.percentile(w, 10):+.4f}; {np.percentile(w, 90):+.4f}] | "
                  f"ti le lan <= 0: {np.mean(w <= 0):.3f}")
        print(f"  [{nh}] ti le lan (vuot - cat co) > (cat co - du co) o nguong than: {np.mean(kc_cat > gia):.3f}")
    KQ[pen] = (D, seeds, T, G10, GALL)

    # ---------------------------------------------------------- E. nguong that tha (C2)
    print("\nD. NGUONG THAT THA (AC6): chon tren mot nua tap kiem, doc tren nua kia, 20 lan moi hat, 10 hat")
    T10 = T[T.hat < 10]
    h = T10.groupby("hat").sum(numeric_only=True)
    tt = pd.DataFrame({b: h[f"FN_tt_{b}"] / h.R_tt for b in ("vuot", "cat_co", "du_co")})
    fa = pd.DataFrame({b: h[f"FP_tt_{b}"] / h.S_tt for b in ("vuot", "cat_co", "du_co")})
    b05 = {b: float((h[f"FN05_{b}"] / h.R).mean()) for b in ("vuot", "cat_co", "du_co")}
    f05 = {b: float((h[f"FP05_{b}"] / (h.n - h.R)).mean()) for b in ("vuot", "cat_co", "du_co")}
    print(f"  bo sot o nguong that tha: vuot {tt.vuot.mean():.4f} | cat co {tt.cat_co.mean():.4f} | du co {tt.du_co.mean():.4f}")
    print(f"  bo sot o nguong 0,5      : vuot {b05['vuot']:.4f} | cat co {b05['cat_co']:.4f} | du co {b05['du_co']:.4f}")
    print(f"  bao nham o nguong that tha: vuot {fa.vuot.mean():.4f} | cat co {fa.cat_co.mean():.4f} | du co {fa.du_co.mean():.4f}")
    print(f"  bao nham o nguong 0,5      : vuot {f05['vuot']:.4f} | cat co {f05['cat_co']:.4f} | du co {f05['du_co']:.4f}")
    dv = tt.vuot - tt.cat_co
    print(f"  khoang cach vuot - cat co o nguong that tha: {dv.mean():+.4f} | tung hat {dv.round(4).tolist()} | "
          f"10..90 [{np.percentile(dv, 10):+.4f}; {np.percentile(dv, 90):+.4f}] | sai so chuan cua trung binh "
          f"{dv.std(ddof=1) / np.sqrt(10):.4f} | so hat <= 0: {int((dv <= 0).sum())}/10")
    print(f"  so nhan dung de chon nguong moi lan: khoang mot nua tap kiem, tuc "
          f"{ {d: int(len(D[d]['y']) / 2) for d in A.PRIMARY} } bo gen moi thuoc, "
          f"trong do khang khoang { {d: round(D[d]['y'].sum() / 2, 1) for d in A.PRIMARY} }")

    # ---------------------------------------------------------- F. 'vai chuc nhan'
    print("\nE. PHEP THU THEM: chon nguong tren m bo gen co nhan cua thoi ky kiem (cung m bo gen cho bay thuoc),")
    print("   doc tren phan con lai; nhanh VUOT thoi ky; 300 lan rut. Hai cach dat nguong tu diem F1 cao nhat:")
    print("   'goc' = diem cua o cuoi cung duoc goi khang (cach cua part_ac.py); 'giua' = trung diem (thang logit)")
    print("   giua o do va o ke duoi. Thuoc nao co duoi 2 o khang trong m bo gen thi giu 0,5 (ban goc bo qua).")
    print("   Cot 'chi thuoc chon duoc' bo cac thuoc phai lui ve 0,5, so voi 0,5 tren CUNG cac o.")
    vt = {x: i for i, x in enumerate(cu_idx)}

    def hai_nguong(y, p):
        o = np.argsort(-p, kind="stable"); ys = y[o]; ps = p[o]
        tp = np.cumsum(ys); fp = np.cumsum(1 - ys); fn = tp[-1] - tp
        f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
        cuoi = np.r_[ps[1:] != ps[:-1], True]
        k = int(np.argmax(np.where(cuoi, f1, -1.0)))
        duoi = ps[k + 1] if k + 1 < len(ps) else ps[k]
        lg = lambda q: np.log(np.clip(q, 1e-12, 1 - 1e-12) / (1 - np.clip(q, 1e-12, 1 - 1e-12)))  # noqa: E731
        return float(ps[k]), float(1 / (1 + np.exp(-(lg(ps[k]) + lg(duoi)) / 2)))

    for mm in (20, 30, 50, 100, 227):
        acc = {v: dict(fn=0, fp=0, r=0, s=0, fn_c=0, fp_c=0) for v in ("goc", "giua")}
        nen = dict(fn5=0, fp5=0, r=0, s=0, fn5_c=0, fp5_c=0, r_c=0, s_c=0, lui=0, tong=0)
        tl = {v: [] for v in ("goc", "giua")}
        for rep in range(300):
            g = np.random.default_rng(50000 + rep)
            chon = np.zeros(len(cu_idx), bool); chon[g.choice(len(cu_idx), mm, replace=False)] = True
            a = {v: 0 for v in ("goc", "giua")}; a5 = 0; ar = 0
            for d in A.PRIMARY:
                y = D[d]["y"]; p = D[d]["vuot"]; c = chon[[vt[x] for x in D[d]["kiem"]]]
                yy, pp = y[~c], p[~c]
                nen["tong"] += 1
                duoc = y[c].sum() >= 2
                thr = dict(zip(("goc", "giua"), hai_nguong(y[c], p[c]))) if duoc else dict(goc=0.5, giua=0.5)
                nen["lui"] += int(not duoc)
                f5 = int(((pp < .5) & (yy == 1)).sum()); p5 = int(((pp >= .5) & (yy == 0)).sum())
                nen["fn5"] += f5; nen["fp5"] += p5; nen["r"] += int(yy.sum()); nen["s"] += int((yy == 0).sum())
                a5 += f5; ar += int(yy.sum())
                if duoc:
                    nen["fn5_c"] += f5; nen["fp5_c"] += p5; nen["r_c"] += int(yy.sum()); nen["s_c"] += int((yy == 0).sum())
                for v in ("goc", "giua"):
                    f = int(((pp < thr[v]) & (yy == 1)).sum()); q = int(((pp >= thr[v]) & (yy == 0)).sum())
                    acc[v]["fn"] += f; acc[v]["fp"] += q; a[v] += f
                    if duoc:
                        acc[v]["fn_c"] += f; acc[v]["fp_c"] += q
            for v in ("goc", "giua"):
                tl[v].append((a[v] - a5) / ar)
        print(f"   m = {mm:3d} | nguong 0,5: bo sot {nen['fn5'] / nen['r']:.4f}, bao nham {nen['fp5'] / nen['s']:.4f} | "
              f"thuoc phai lui ve 0,5: {nen['lui'] / nen['tong']:.1%}")
        for v in ("goc", "giua"):
            t_ = np.array(tl[v])
            print(f"       cach '{v}': bo sot {acc[v]['fn'] / nen['r']:.4f}, bao nham {acc[v]['fp'] / nen['s']:.4f} | "
                  f"lan rut ma bo sot TE HON 0,5: {np.mean(t_ > 0):.3f}, tot hon: {np.mean(t_ < 0):.3f} || "
                  f"chi thuoc chon duoc: bo sot {acc[v]['fn_c'] / max(nen['r_c'], 1):.4f} so voi {nen['fn5_c'] / max(nen['r_c'], 1):.4f} o 0,5; "
                  f"bao nham {acc[v]['fp_c'] / max(nen['s_c'], 1):.4f} so voi {nen['fp5_c'] / max(nen['s_c'], 1):.4f}")

print("\n" + "#" * 110)
print("# TOM TAT so voi cong bo")
print("#" * 110)
for pen in ("L2", "L1"):
    D, seeds, T, G10, GALL = KQ[pen]
    print(f"  {TEN[pen]} 10 hat: vuot - cat co {G10.kc_cat.mean():+.4f} [{np.percentile(G10.kc_cat, 10):+.4f}; "
          f"{np.percentile(G10.kc_cat, 90):+.4f}] | cat co - du co {G10.gia_co.mean():+.4f} | vuot - du co "
          f"{G10.kc_du.mean():+.4f}")
print("  CONG BO: L2 +0,0099 [-0,0034; +0,0242]; L1 -0,0010; gia cua co +0,0191; phan song qua nguong than 0,0291;")
print("           nguong that tha: L2 +0,0153, L1 am; ban phu 100 hat L2 +0,0151 [-0,0061; +0,0327], L1 -0,0015.")
