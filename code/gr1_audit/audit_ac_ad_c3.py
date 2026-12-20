"""Kiem toan ac_ad, C3 (dot AD): tap gene G3 duoi cach chia theo thoi ky.

  python code/gr1_audit/audit_ac_ad_c3.py > results/gr1_audit_20261208/ac_ad_c3_console.txt

KHONG huan luyen lai mang. Moi con so cua G3 va G2 tinh tu cac tep xac suat da luu
(results/gr1_era_20261208/ad_probs_*.csv); nhan doc thang tu data/gr1_gcn/graphs.npz va tu cot
Concl cua source_samples.csv; luat tra gene dung tu unified_family_amr.csv bang ma cua toi.
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import audit_ac_ad_common as A  # noqa: E402

A.utf8()
D5 = A.GCN_DRUGS
NH = {"ngau_nhien": "chia ngau nhien, 234 bo gen giu lai",
      "train_moi_kiem_cu": "huan moi, kiem CU",
      "train_cu_kiem_moi": "huan cu, kiem MOI"}

# ------------------------------------------------------------------ nap
s, M, ids = A.nap_noi_bo()
cu = s.year.to_numpy() <= 2016
g = np.load(A.ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
gid = np.array([str(x) for x in g["genomes"]]); gdr = [str(x) for x in g["drugs"]]; Yg = g["y"]
assert (gid == ids).all(), "thu tu graphs.npz khac thu tu accessory"
assert gdr == D5 and set(np.unique(Yg)) <= {0.0, 1.0}
vt = {x: i for i, x in enumerate(ids)}
F = A.nap_ho_gene(ids)
LUAT = {d: A.luat(F, A.CAT_SUA, d) for d in D5}
LUAT_GOC = {d: A.luat(F, A.CAT_GOC, d) for d in D5}
splits = json.loads((A.ROOT / "data/gr1_gcn/splits.json").read_text())

print("=" * 100)
print("0. BANG NHAN: graphs.npz so voi cot Concl cua source_samples.csv")
for j, d in enumerate(D5):
    c = s[d + "_c"].to_numpy(); y = Yg[:, j]
    tab = {k: (int(((c == k) & (y == 1)).sum()), int(((c == k) & (y == 0)).sum())) for k in "SIR"}
    print(f"  {d}: (y=1, y=0) theo Concl -> S {tab['S']} | I {tab['I']} | R {tab['R']} | "
          f"I thoi ky cu {int(((c == 'I') & cu).sum())}, moi {int(((c == 'I') & ~cu).sum())}")
print("  -> graphs.npz gop I vao khang o AUG, CHL, FOX; AMP va AXO khong co I.")
print("  luat sua khac luat goc o nam thuoc nay tai",
      {d: int((LUAT[d] != LUAT_GOC[d]).sum()) for d in D5}, "bo gen (blaHERA o AXO)")

P = {k: pd.read_csv(A.ERA / f"ad_probs_{k}.csv") for k in NH}
print("\n1. KIEM TEP XAC SUAT: tap kiem, nhan luu trong tep, trung lap")
for k, df in P.items():
    for (th, d), sub in df.groupby(["thang", "thuoc"]):
        ix = np.array([vt[x] for x in sub.genome])
        assert not sub.genome.duplicated().any()
        assert (Yg[ix, D5.index(d)] == sub.y.to_numpy()).all(), "nhan trong tep khac graphs.npz"
        dung = {"ngau_nhien": set(splits[d]["test"]), "train_moi_kiem_cu": set(np.flatnonzero(cu)),
                "train_cu_kiem_moi": set(np.flatnonzero(~cu))}[k]
        assert set(ix.tolist()) == dung, "tap kiem khong dung"
    print(f"  {k}: {len(df)} dong, nhan khop graphs.npz, tap kiem dung, khong trung lap")
te_rand = {d: np.array(sorted(splits[d]["test"])) for d in D5}
print("  tap kiem ngau nhien co GIONG nhau giua nam thuoc khong:",
      all((te_rand[d] == te_rand["AMP"]).all() for d in D5),
      "| hop cua nam tap:", len(set(np.concatenate(list(te_rand.values())).tolist())), "bo gen")
print("  co tap huan luyen cua G3: ngau nhien", len(splits["AMP"]["train"]),
      "| huan moi (kiem cu): 642 | huan cu (kiem moi): 409  (0,9 x 713 va 0,9 x 454, doc tu console goc)")


def lay(k, thang, d):
    sub = P[k][(P[k].thang == thang) & (P[k].thuoc == d)]
    ix = np.array([vt[x] for x in sub.genome])
    return ix, sub.p.to_numpy()


# ------------------------------------------------------------------ 2. AP
print("\n" + "=" * 100)
print("2. AP (tu viet, co xu ly hoa) theo thuoc, tren tap kiem; so voi cot ap trong ad_metrics_*.csv")
MET = pd.concat([pd.read_csv(A.ERA / f"ad_metrics_{k}.csv").assign(k=k) for k in NH])
MET = MET[MET.tap == "test"]
ap_tb = {}
for thang in ("G3_wide_attn", "G2_wide"):
    for k in NH:
        aps, aucs, lech = [], [], 0.0
        for d in D5:
            ix, p = lay(k, thang, d)
            y = Yg[ix, D5.index(d)].astype(int)
            a = A.ap_tu_viet(y, p); aps.append(a); aucs.append(A.auc_tu_viet(y, p))
            luu = float(MET[(MET.k == k) & (MET.thang == thang) & (MET.thuoc == d)].ap.iloc[0])
            lech = max(lech, abs(a - luu))
        ap_tb[(thang, k)] = (float(np.mean(aps)), float(np.mean(aucs)))
        print(f"  {thang:13s} {NH[k]:36s} AP theo thuoc {np.round(aps, 4).tolist()} | TB {np.mean(aps):.4f} | "
              f"AUC TB {np.mean(aucs):.4f} | lech lon nhat voi tep luu {lech:.5f}")
for thang in ("G3_wide_attn", "G2_wide"):
    a0 = ap_tb[(thang, "ngau_nhien")][0]
    print(f"  {thang}: AP tut khi kiem CU {a0 - ap_tb[(thang, 'train_moi_kiem_cu')][0]:+.4f} | "
          f"khi kiem MOI {a0 - ap_tb[(thang, 'train_cu_kiem_moi')][0]:+.4f}")
print("  CONG BO: G3 tut 0,0278 (kiem cu) va 0,0230 (kiem moi).")

# ------------------------------------------------------------------ 3. bo sot
print("\n" + "=" * 100)
print("3. BO SOT gop nam thuoc tren bang nhan graphs.npz (I gop vao khang)")


def cham(k, thang, nhan="gop"):
    """nhan: 'gop' = graphs.npz; 'R_bo_I' = chi R la khang, o I bo; 'R_I_la_S' = I tinh la nhay."""
    out = []
    for d in D5:
        ix, p = lay(k, thang, d)
        c = s[d + "_c"].to_numpy()[ix]
        if nhan == "gop":
            giu = np.ones(len(ix), bool); y = Yg[ix, D5.index(d)].astype(int)
        elif nhan == "R_bo_I":
            giu = c != "I"; y = (c == "R").astype(int)
        else:
            giu = np.ones(len(ix), bool); y = (c == "R").astype(int)
        y, p2, r = y[giu], p[giu], LUAT[d][ix][giu]
        fn_t, fp_t, thr, _ = A.nguong_than(y, p2)
        fn_v = A.nguong_than_vitri(y, p2)[0]
        fn_lo = A.nguong_than(y, p2, chon="thap")[0]
        out.append(dict(thuoc=d, n=len(y), R=int(y.sum()), goi_05=int((p2 >= .5).sum()),
                        FN_05=int(((p2 < .5) & (y == 1)).sum()), FP_05=int(((p2 >= .5) & (y == 0)).sum()),
                        FN_than=fn_t, FP_than=fp_t, FN_than_vitri=fn_v, FN_than_thap=fn_lo, nguong=thr,
                        FN_luat=int((~r & (y == 1)).sum()), FP_luat=int((r & (y == 0)).sum()),
                        goi_luat=int(r.sum())))
    return pd.DataFrame(out)


LUU = pd.read_csv(A.ERA / "ad_pooled_by_drug.csv")
ten_goc = {"ngau_nhien": "chia ngau nhien (ban cong bo), tap kiem 234",
           "train_moi_kiem_cu": "huan thoi ky moi, kiem thoi ky cu",
           "train_cu_kiem_moi": "huan thoi ky cu, kiem thoi ky moi"}
G = {}
for thang in ("G3_wide_attn", "G2_wide"):
    for k in NH:
        t = cham(k, thang); G[(thang, k)] = t
        goc = LUU[(LUU.nhanh == ten_goc[k]) & (LUU.thang == thang)].set_index("thuoc").loc[D5]
        cot = ["n", "R", "goi_05", "FN_05", "FP_05", "FN_than", "FN_luat", "FP_luat", "goi_luat"]
        khop = bool((t.set_index("thuoc")[cot].to_numpy() == goc[cot].to_numpy()).all())
        sm = t.sum(numeric_only=True)
        print(f"  {thang:13s} {NH[k]:36s} n {int(sm.n)} R {int(sm.R)} | FN 0,5 {int(sm.FN_05)} ({sm.FN_05 / sm.R:.4f}) "
              f"FP 0,5 {int(sm.FP_05)} | FN than {int(sm.FN_than)} ({sm.FN_than / sm.R:.4f}) FP than {int(sm.FP_than)} "
              f"[vi tri {int(sm.FN_than_vitri)}, F1 hoa lay nguong thap {int(sm.FN_than_thap)}] | "
              f"luat FN {int(sm.FN_luat)} ({sm.FN_luat / sm.R:.4f}) FP {int(sm.FP_luat)} | "
              f"goi {sm.goi_05 / sm.n:.4f} so voi khang {sm.R / sm.n:.4f} | khop tep luu tung thuoc: {khop}")
print("\n  theo thuoc, G3, kiem CU:"); print(G[("G3_wide_attn", "train_moi_kiem_cu")].to_string(index=False))
print("  theo thuoc, G3, kiem MOI:"); print(G[("G3_wide_attn", "train_cu_kiem_moi")].to_string(index=False))
print("  theo thuoc, G3, ngau nhien:"); print(G[("G3_wide_attn", "ngau_nhien")].to_string(index=False))


def ti(t, c):
    return float(t[c].sum() / t.R.sum())


print("\n  phan khoang cach bo sot ma nguong than xoa (1 - khoang cach o nguong than / khoang cach o 0,5):")
for thang in ("G3_wide_attn", "G2_wide"):
    r0 = G[(thang, "ngau_nhien")]
    for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
        t = G[(thang, k)]
        kc05 = ti(t, "FN_05") - ti(r0, "FN_05"); kct = ti(t, "FN_than") - ti(r0, "FN_than")
        kc05r = round(ti(t, "FN_05"), 4) - round(ti(r0, "FN_05"), 4)
        kctr = round(ti(t, "FN_than"), 4) - round(ti(r0, "FN_than"), 4)
        print(f"    {thang:13s} {NH[k]:20s} 0,5 {kc05:+.4f} | than {kct:+.4f} | xoa {1 - kct / kc05:.1%} "
              f"(tinh tu so da lam tron 4 chu so nhu ban goc: {1 - kctr / kc05r:.1%})")
print("  CONG BO: G3 kiem cu 0,0801 con 0,0029, xoa 96,4 phan tram.")
r0 = G[("G3_wide_attn", "ngau_nhien")]; t = G[("G3_wide_attn", "train_moi_kiem_cu")]
print("  do nhay voi MOT o cua moc ngau nhien (R = 121): neu FN than cua moc la 18, 19, 20 thi phan xoa la",
      [f"{1 - (ti(t, 'FN_than') - x / 121) / (ti(t, 'FN_05') - ti(r0, 'FN_05')):.1%}" for x in (18, 19, 20)])

# ------------------------------------------------------------------ 4. luat so voi G3
print("\n" + "=" * 100)
print("4. LUAT so voi G3 o nguong 0,5, cung o, cung bang nhan (AD4)")
for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
    for nhan in ("gop", "R_bo_I", "R_I_la_S"):
        t = cham(k, "G3_wide_attn", nhan); t2 = cham(k, "G2_wide", nhan); sm = t.sum(numeric_only=True)
        print(f"  {NH[k]:18s} nhan {nhan:9s} n {int(sm.n)} R {int(sm.R)} | luat FN {int(sm.FN_luat)} FP {int(sm.FP_luat)} | "
              f"G3 FN {int(sm.FN_05)} FP {int(sm.FP_05)} | G2 FN {int(t2.FN_05.sum())} FP {int(t2.FP_05.sum())} | "
              f"G3 nguong than FN {int(sm.FN_than)} FP {int(sm.FP_than)}")
        if nhan != "gop":
            print("       theo thuoc (luat FN / G3 FN / R):",
                  {r.thuoc: f"{r.FN_luat}/{r.FN_05}/{r.R}" for r in t.itertuples()})
print("  CONG BO: 60 so voi 66 o (kiem cu), 44 so voi 71 o (kiem moi), tren bang nhan gop.")

print("\n  o I (trung gian) trong tap kiem: luat va G3 goi khang bao nhieu o")
for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
    tot = dict(n=0, luat=0, g3=0)
    for d in ("AUG", "CHL", "FOX"):
        ix, p = lay(k, "G3_wide_attn", d); c = s[d + "_c"].to_numpy()[ix]; i = c == "I"
        tot["n"] += int(i.sum()); tot["luat"] += int(LUAT[d][ix][i].sum()); tot["g3"] += int((p[i] >= .5).sum())
        print(f"    {NH[k]:18s} {d}: {int(i.sum())} o I | luat goi khang {int(LUAT[d][ix][i].sum())} | "
              f"G3 goi khang {int((p[i] >= .5).sum())}")
    print(f"    {NH[k]:18s} tong: {tot}")

# cap lech (McNemar) va bootstrap theo bo gen
print("\n  cap lech tren cac o khang (bang nhan gop) va bootstrap 4000 lan theo BO GEN:")
rng = np.random.default_rng(20261208)
for k, mask in (("train_moi_kiem_cu", cu), ("train_cu_kiem_moi", ~cu)):
    gs = np.flatnonzero(mask); n = len(gs); cot = {x: i for i, x in enumerate(gs)}
    for nhan in ("gop", "R_bo_I"):
        mr = np.zeros(n); mg = np.zeros(n); b = c_ = 0
        for d in D5:
            ix, p = lay(k, "G3_wide_attn", d); cc = s[d + "_c"].to_numpy()[ix]
            y = Yg[ix, D5.index(d)].astype(int) if nhan == "gop" else ((cc == "R").astype(int))
            r = LUAT[d][ix]; m = p >= .5
            for i, gi in enumerate(ix):
                if y[i] == 1 and not (nhan == "R_bo_I" and cc[i] == "I"):
                    mr[cot[gi]] += (not r[i]); mg[cot[gi]] += (not m[i])
                    b += int((not r[i]) and m[i]); c_ += int(r[i] and (not m[i]))
        W = rng.multinomial(n, np.full(n, 1 / n), size=4000)
        dif = W @ mg - W @ mr
        pv = binomtest(b, b + c_, 0.5).pvalue if b + c_ else np.nan
        print(f"    {NH[k]:18s} nhan {nhan:7s} luat sot {int(mr.sum())} | G3 sot {int(mg.sum())} | "
              f"luat sot ma G3 bat {b} | G3 sot ma luat bat {c_} | McNemar chinh xac hai phia p = {pv:.3g} "
              f"(coi o doc lap) | bootstrap (G3 - luat): 2,5..97,5 [{np.percentile(dif, 2.5):.0f}; "
              f"{np.percentile(dif, 97.5):.0f}], ti le lan luat sot it hon {np.mean(dif > 0):.3f}")

# cung ngan sach goi khang
print("\n  cung ngan sach goi khang (G3 goi dung so o ma luat goi, lay cac o diem cao nhat tung thuoc):")
for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
    for nhan in ("gop", "R_bo_I"):
        fn_g = fn_r = fp_g = fp_r = 0
        for d in D5:
            ix, p = lay(k, "G3_wide_attn", d); cc = s[d + "_c"].to_numpy()[ix]
            giu = np.ones(len(ix), bool) if nhan == "gop" else cc != "I"
            y = (Yg[ix, D5.index(d)].astype(int) if nhan == "gop" else (cc == "R").astype(int))[giu]
            p2 = p[giu]; r = LUAT[d][ix][giu]; kk = int(r.sum())
            top = np.zeros(len(p2), bool); top[np.argsort(-p2, kind="stable")[:kk]] = True
            fn_g += int((~top & (y == 1)).sum()); fp_g += int((top & (y == 0)).sum())
            fn_r += int((~r & (y == 1)).sum()); fp_r += int((r & (y == 0)).sum())
        print(f"    {NH[k]:18s} nhan {nhan:7s} luat FN {fn_r} FP {fp_r} | G3 cung ngan sach FN {fn_g} FP {fp_g}")

# ------------------------------------------------------------------ 5. bootstrap AD3, AD1
print("\n" + "=" * 100)
print("5. BOOTSTRAP theo bo gen (4000 lan): AP tut va phan khoang cach ma nguong than xoa, G3")


def boot_dem(y, p, W):
    """W (B, n) so lan lay. Tra FN o 0,5, FN o nguong than (chon lai tren tung mau), R, AP."""
    o = np.argsort(-p, kind="stable"); ys = y[o].astype(float); ps = p[o]; Ws = W[:, o].astype(float)
    tp = np.cumsum(Ws * ys, axis=1); fp = np.cumsum(Ws * (1 - ys), axis=1)
    R = tp[:, -1]; fn = R[:, None] - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    cuoi = np.r_[ps[1:] != ps[:-1], True]
    k = np.where(cuoi[None, :], f1, -1.0).argmax(axis=1)
    fn_than = fn[np.arange(len(W)), k]
    fn05 = (Ws * ys * (ps < .5)).sum(axis=1)
    # AP co xu ly hoa: chi cong tai cuoi moi nhom hoa
    prec = tp / np.maximum(tp + fp, 1)
    tpc = np.where(cuoi[None, :], tp, 0.0)
    idx_c = np.flatnonzero(cuoi)
    tp_c = tp[:, idx_c]; pr_c = prec[:, idx_c]
    d_rec = np.diff(np.concatenate([np.zeros((len(W), 1)), tp_c], axis=1), axis=1) / np.maximum(R[:, None], 1)
    ap = (d_rec * pr_c).sum(axis=1)
    return fn05, fn_than, R, ap


B = 4000
res = {}
for k, pool in (("ngau_nhien", np.array(sorted(set(np.concatenate(list(te_rand.values())).tolist())))),
                ("train_moi_kiem_cu", np.flatnonzero(cu)), ("train_cu_kiem_moi", np.flatnonzero(~cu))):
    n = len(pool); cot = {x: i for i, x in enumerate(pool)}
    W = rng.multinomial(n, np.full(n, 1 / n), size=B)
    f05 = np.zeros(B); fth = np.zeros(B); RR = np.zeros(B); aps = []
    for d in D5:
        ix, p = lay(k, "G3_wide_attn", d); y = Yg[ix, D5.index(d)].astype(int)
        Wd = W[:, [cot[x] for x in ix]]
        a, b_, c_, ap = boot_dem(y, p, Wd)
        f05 += a; fth += b_; RR += c_; aps.append(ap)
    res[k] = (f05 / RR, fth / RR, np.mean(aps, axis=0))
    print(f"  {NH[k]:36s} bo sot 0,5: {np.percentile(res[k][0], [2.5, 50, 97.5]).round(4).tolist()} | "
          f"than: {np.percentile(res[k][1], [2.5, 50, 97.5]).round(4).tolist()} | "
          f"AP TB: {np.percentile(res[k][2], [2.5, 50, 97.5]).round(4).tolist()}")
for k in ("train_moi_kiem_cu", "train_cu_kiem_moi"):
    kc05 = res[k][0] - res["ngau_nhien"][0]; kct = res[k][1] - res["ngau_nhien"][1]
    tut = res["ngau_nhien"][2] - res[k][2]
    xoa = 1 - kct / np.where(np.abs(kc05) < 1e-12, np.nan, kc05)
    print(f"  {NH[k]:20s} AP tut: 2,5..97,5 [{np.percentile(tut, 2.5):+.4f}; {np.percentile(tut, 97.5):+.4f}], "
          f"ti le lan tut >= 0,042: {np.mean(tut >= 0.042):.3f}, ti le lan tut <= 0: {np.mean(tut <= 0):.3f}")
    print(f"  {'':20s} khoang cach 0,5: [{np.percentile(kc05, 2.5):+.4f}; {np.percentile(kc05, 97.5):+.4f}] | "
          f"khoang cach than: [{np.percentile(kct, 2.5):+.4f}; {np.percentile(kct, 97.5):+.4f}] | "
          f"phan xoa: trung vi {np.nanmedian(xoa):.1%}, 2,5..97,5 [{np.nanpercentile(xoa, 2.5):.1%}; "
          f"{np.nanpercentile(xoa, 97.5):.1%}], ti le lan xoa >= 50%: {np.mean((kc05 > 0) & (kct <= 0.5 * kc05)):.3f}, "
          f"ti le lan khoang cach 0,5 <= 0: {np.mean(kc05 <= 0):.3f}")
print("  (hai tap kiem duoc lay mau doc lap voi nhau; mo hinh giu nguyen, chi tap kiem thay doi)")

# ------------------------------------------------------------------ 6. moc ngau nhien chi tren bo gen thoi ky cu
print("\n" + "=" * 100)
print("6. MOC NGAU NHIEN chi tinh tren cac bo gen CUNG thoi ky voi tap kiem (cung quan the)")
for ten, mask in (("thoi ky cu", cu), ("thoi ky moi", ~cu)):
    fn05 = fnt = R = n = 0
    for d in D5:
        ix, p = lay("ngau_nhien", "G3_wide_attn", d); y = Yg[ix, D5.index(d)].astype(int)
        m = mask[ix]
        fn05 += int(((p[m] < .5) & (y[m] == 1)).sum()); fnt += A.nguong_than(y[m], p[m])[0]
        R += int(y[m].sum()); n += int(m.sum())
    print(f"  G3 ban cong bo, 234 bo gen giu lai, chi {ten}: n {n} o | R {R} | bo sot 0,5 {fn05} ({fn05 / R:.4f}) | "
          f"nguong than {fnt} ({fnt / R:.4f})")
print("  (so voi: kiem CU 66/269 = 0,2454 o 0,5; kiem MOI 71/337 = 0,2107 o 0,5)")

# ------------------------------------------------------------------ 7. cung o, hai che do huan luyen
print("\n" + "=" * 100)
print("7. CUNG O: cac bo gen vua nam trong 234 bo gen giu lai cua chia ngau nhien vua thuoc thoi ky kiem.")
print("   Tren dung cac o do, so mo hinh ngau nhien (ban cong bo) voi mo hinh vuot thoi ky. Bo duoc chuyen")
print("   hai tap kiem khac quan the. Nguong than chon rieng cho tung mo hinh tren chinh cac o nay.")
rng7 = np.random.default_rng(7)
for k, mask, ten in (("train_moi_kiem_cu", cu, "thoi ky cu"), ("train_cu_kiem_moi", ~cu, "thoi ky moi")):
    tot = dict(R=0, n=0, r05=0, v05=0, rt=0, vt=0)
    per = []; gen_all = sorted(set(np.concatenate([te_rand[d][mask[te_rand[d]]] for d in D5]).tolist()))
    cotg = {x: i for i, x in enumerate(gen_all)}
    mr = np.zeros(len(gen_all)); mv = np.zeros(len(gen_all)); Rg = np.zeros(len(gen_all))
    aps_r, aps_v = [], []
    for d in D5:
        ixr, pr = lay("ngau_nhien", "G3_wide_attn", d); ixv, pv = lay(k, "G3_wide_attn", d)
        chung = np.array(sorted(set(ixr.tolist()) & set(ixv.tolist())))
        pr_ = pd.Series(pr, index=ixr).loc[chung].to_numpy(); pv_ = pd.Series(pv, index=ixv).loc[chung].to_numpy()
        y = Yg[chung, D5.index(d)].astype(int)
        a = dict(thuoc=d, n=len(y), R=int(y.sum()), FN05_ngau=int(((pr_ < .5) & (y == 1)).sum()),
                 FN05_vuot=int(((pv_ < .5) & (y == 1)).sum()), FNthan_ngau=A.nguong_than(y, pr_)[0],
                 FNthan_vuot=A.nguong_than(y, pv_)[0], AP_ngau=round(A.ap_tu_viet(y, pr_), 4),
                 AP_vuot=round(A.ap_tu_viet(y, pv_), 4))
        per.append(a); aps_r.append(A.ap_tu_viet(y, pr_)); aps_v.append(A.ap_tu_viet(y, pv_))
        for i, gi in enumerate(chung):
            if y[i] == 1:
                Rg[cotg[gi]] += 1; mr[cotg[gi]] += pr_[i] < .5; mv[cotg[gi]] += pv_[i] < .5
    t7 = pd.DataFrame(per); sm = t7.sum(numeric_only=True)
    print(f"\n  {ten}: {len(gen_all)} bo gen (hop nam thuoc), {int(sm.n)} o, R {int(sm.R)}")
    print(t7.to_string(index=False))
    kc05 = (sm.FN05_vuot - sm.FN05_ngau) / sm.R; kct = (sm.FNthan_vuot - sm.FNthan_ngau) / sm.R
    print(f"  bo sot 0,5: ngau nhien {sm.FN05_ngau / sm.R:.4f} | vuot {sm.FN05_vuot / sm.R:.4f} | khoang cach {kc05:+.4f}")
    print(f"  nguong than: ngau nhien {sm.FNthan_ngau / sm.R:.4f} | vuot {sm.FNthan_vuot / sm.R:.4f} | khoang cach {kct:+.4f}"
          + (f" | phan xoa {1 - kct / kc05:.1%}" if kc05 > 0 else " | khoang cach o 0,5 khong duong, khong co gi de xoa"))
    print(f"  AP trung binh nam thuoc: ngau nhien {np.mean(aps_r):.4f} | vuot {np.mean(aps_v):.4f} | tut {np.mean(aps_r) - np.mean(aps_v):+.4f}")
    W = rng7.multinomial(len(gen_all), np.full(len(gen_all), 1 / len(gen_all)), size=4000)
    dif = (W @ mv - W @ mr) / np.maximum(W @ Rg, 1)
    print(f"  bootstrap theo bo gen, khoang cach bo sot 0,5 (vuot - ngau nhien, cung o): 95% [{np.percentile(dif, 2.5):+.4f}; "
          f"{np.percentile(dif, 97.5):+.4f}] | ti le lan <= 0: {np.mean(dif <= 0):.3f}")

# ------------------------------------------------------------------ 8. bootstrap cho muc 7
print("\n" + "=" * 100)
print("8. BOOTSTRAP theo bo gen cho muc 7 (cung o): AP tut va khoang cach o nguong than, 4000 lan")
rng8 = np.random.default_rng(8)
gop_hai = dict(r05=0, v05=0, rt=0, vt=0, R=0)
for k, mask, ten in (("train_moi_kiem_cu", cu, "thoi ky cu"), ("train_cu_kiem_moi", ~cu, "thoi ky moi")):
    gen_all = sorted(set(np.concatenate([te_rand[d][mask[te_rand[d]]] for d in D5]).tolist()))
    cotg = {x: i for i, x in enumerate(gen_all)}
    W = rng8.multinomial(len(gen_all), np.full(len(gen_all), 1 / len(gen_all)), size=4000)
    acc = {m_: [np.zeros(4000), np.zeros(4000), np.zeros(4000), []] for m_ in ("ngau", "vuot")}
    for d in D5:
        ixr, pr = lay("ngau_nhien", "G3_wide_attn", d); ixv, pv = lay(k, "G3_wide_attn", d)
        chung = np.array(sorted(set(ixr.tolist()) & set(ixv.tolist())))
        y = Yg[chung, D5.index(d)].astype(int)
        Wd = W[:, [cotg[x] for x in chung]]
        for m_, src, ixs in (("ngau", pr, ixr), ("vuot", pv, ixv)):
            p_ = pd.Series(src, index=ixs).loc[chung].to_numpy()
            f05, fth, RR, ap = boot_dem(y, p_, Wd)
            acc[m_][0] += f05; acc[m_][1] += fth; acc[m_][2] += RR; acc[m_][3].append(ap)
            if m_ == "ngau":
                gop_hai["r05"] += int(((p_ < .5) & (y == 1)).sum()); gop_hai["rt"] += A.nguong_than(y, p_)[0]
                gop_hai["R"] += int(y.sum())
            else:
                gop_hai["v05"] += int(((p_ < .5) & (y == 1)).sum()); gop_hai["vt"] += A.nguong_than(y, p_)[0]
    R_ = acc["ngau"][2]
    kc05 = (acc["vuot"][0] - acc["ngau"][0]) / R_; kct = (acc["vuot"][1] - acc["ngau"][1]) / R_
    # AP chi tinh tren cac lan lay mau ma moi thuoc deu con o khang
    apr = np.mean(acc["ngau"][3], axis=0); apv = np.mean(acc["vuot"][3], axis=0); tut = apr - apv
    print(f"  {ten}: khoang cach 0,5 95% [{np.percentile(kc05, 2.5):+.4f}; {np.percentile(kc05, 97.5):+.4f}] | "
          f"khoang cach nguong than 95% [{np.percentile(kct, 2.5):+.4f}; {np.percentile(kct, 97.5):+.4f}], "
          f"ti le lan <= 0: {np.mean(kct <= 0):.3f} | ti le lan nguong than xoa >= 50%: "
          f"{np.mean((kc05 > 0) & (kct <= 0.5 * kc05)):.3f} | AP tut 95% [{np.percentile(tut, 2.5):+.4f}; "
          f"{np.percentile(tut, 97.5):+.4f}], ti le lan tut >= 0,042: {np.mean(tut >= 0.042):.3f}, "
          f"ti le lan tut <= 0: {np.mean(tut <= 0):.3f}")
g2 = gop_hai
print(f"  gop ca hai chieu tren 234 bo gen giu lai (moi bo gen do mo hinh KHONG huan luyen tren thoi ky cua no doan): "
      f"R {g2['R']} | bo sot 0,5: ngau nhien {g2['r05']}/{g2['R']} = {g2['r05'] / g2['R']:.4f}, vuot {g2['v05']}/{g2['R']} = "
      f"{g2['v05'] / g2['R']:.4f} | nguong than (chon theo tung thoi ky): ngau nhien {g2['rt'] / g2['R']:.4f}, vuot "
      f"{g2['vt'] / g2['R']:.4f} | phan xoa {1 - (g2['vt'] - g2['rt']) / (g2['v05'] - g2['r05']):.1%}")
