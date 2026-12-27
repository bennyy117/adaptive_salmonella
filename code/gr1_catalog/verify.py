"""Kiem lai cac con so dau de cua deck 57 va deck 58 bang duong khac voi duong da tinh ra chung.

  python code/gr1_catalog/verify.py

Khong goi lai cat.audit, cat.score hay cat.pooled. Tu dem lai tu ma tran va nhan, roi doi chieu
voi cac tep CSV da luu. In SAI neu lech.
"""
import sys
from pathlib import Path
import pathlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402

K.utf8()
CAT = ROOT / "results/gr1_catalog_20261208"
ERA = ROOT / "results/gr1_era_20261208"
bad = []
dem_kiem = [0]


def check(name, got, want, tol=1e-6):
    try:
        ok = bool(abs(got - want) <= tol)
    except TypeError:          # chuoi, danh sach, tuple: so bang chinh phep bang
        eq = (got == want)
        ok = bool(eq) if isinstance(eq, bool) else bool(np.all(eq))
    dem_kiem[0] += 1
    print(f"{'ok  ' if ok else 'SAI '} {name}: tinh lai {got} | da bao {want}")
    if not ok:
        bad.append(name)


X, Y, serovar = K.load_external()
SUA = {"AXO": [f for f in K.CN.FAM_DRUG["AXO"] if f != "blaHERA"],
       "CIP": [f for f in K.CN.FAM_DRUG["CIP"] if f != "gyrA"],
       "GEN": [f for f in K.CN.FAM_DRUG["GEN"] if f != "aph"] + ["ant"]}
cat_sua = {d: SUA.get(d, list(v)) for d, v in K.CN.FAM_DRUG.items()}

print("=" * 25, "deck 57")
# 1. dem tay FP va FN gop cho ca hai danh muc, khong qua cat.score
tot = {}
for label, c in (("goc", K.CN.FAM_DRUG), ("sua", cat_sua)):
    FN = FP = R = S = 0
    for d in K.DRUGS:
        y = Y[d].dropna()
        cols = [f for f in c[d] if f in X.columns]
        p = X.loc[y.index, cols].to_numpy().sum(axis=1) > 0 if cols else np.zeros(len(y), bool)
        t = y.to_numpy() > 0
        FN += int((t & ~p).sum()); FP += int((~t & p).sum()); R += int(t.sum()); S += int((~t).sum())
    tot[label] = dict(FN=FN, FP=FP, R=R, S=S)
    print(f"  danh muc {label}: R {R} | S {S} | FN {FN} | FP {FP}")
check("deck 57, so o bao nham cua danh muc goc (trong mau)", tot["goc"]["FP"], 511)
check("deck 57, so o bao nham cua danh muc sua (trong mau)", tot["sua"]["FP"], 97)

# 2. ngoai mau: doc lai tu k1_loso_cells.csv, cong tay
L = pd.read_csv(CAT / "k1_loso_cells.csv")
for label, want_fn, want_fp in (("goc", 87, 511), ("sua", 89, 95)):
    sub = L[L.danh_muc == label]
    check(f"deck 57, ngoai mau danh muc {label}, FN", int(sub.FN.sum()), want_fn)
    check(f"deck 57, ngoai mau danh muc {label}, FP", int(sub.FP.sum()), want_fp)

# 3. gentamicin: 575 lan goi khang, 337 sai
y = Y["GEN"].dropna()
cols = [f for f in K.CN.FAM_DRUG["GEN"] if f in X.columns]
p = X.loc[y.index, cols].to_numpy().sum(axis=1) > 0
check("deck 57, so lan luat cu goi khang gentamicin", int(p.sum()), 575)
check("deck 57, trong do so lan sai", int((p & (y.to_numpy() == 0)).sum()), 337)

# 4. ba to hop aph khong co ca khang nao
A = pd.read_csv(CAT / "o1_gen_allele_patterns.csv")
aph_only = A[A.to_hop.str.startswith("aph") & (A.n >= 10)]
check("deck 57, so bo gen chi mang aph trong cac to hop tu 10", int(aph_only.n.sum()), 274)
check("deck 57, so ca khang trong so do", int(aph_only.R.sum()), 0)

# 5. 84 phan tram
E = pd.read_csv(CAT / "k3_loso_lr_vs_rules.csv")
d_goc = float((E.ap_LR - E.ap_goc).mean()); d_sua = float((E.ap_LR - E.ap_sua).mean())
d_rule = float((E.ap_sua - E.ap_goc).mean())
print(f"  AP: LR tru goc {d_goc:+.4f} | LR tru sua {d_sua:+.4f} | sua tru goc {d_rule:+.4f}")
check("deck 57, phan tram phan hon mat di", round(100 * d_rule / d_goc), 84, tol=0.6)

print("=" * 25, "deck 58")
Xi, Yi, s_int, _ = K.load_internal()
Xi = Xi.reindex(s_int.index); Yi = Yi.reindex(s_int.index)
old = s_int.year.values <= 2016
# so o kháng moi thoi ky, 7 thuoc chinh
R_cu = R_moi = 0
for d in K.PRIMARY:
    yv = Yi[d]; ok = yv.notna().to_numpy()
    t = (np.where(ok, yv.to_numpy(), 0) == 1) & ok
    R_cu += int((t & old).sum()); R_moi += int((t & ~old).sum())
check("deck 58, so o khang thoi ky cu", R_cu, 413)
check("deck 58, so o khang thoi ky moi", R_moi, 508)
check("deck 58, so bo gen thoi ky cu", int(old.sum()), 454)

# luat tra gene tren noi bo, theo thoi ky
for e, mask, want_fn, want_r in (("cu", old, 29, 413), ("moi", ~old, 9, 508)):
    FN = 0
    for d in K.PRIMARY:
        yv = Yi[d]; ok = yv.notna().to_numpy() & mask
        t = (np.where(yv.notna().to_numpy(), yv.to_numpy(), 0) == 1) & ok
        cols = [f for f in cat_sua[d] if f in Xi.columns]
        p = Xi[cols].to_numpy().sum(axis=1) > 0
        FN += int((t & ~p).sum())
    check(f"deck 58, luat bo sot o thoi ky {e}", FN, want_fn)

S = pd.read_csv(ERA / "s_seed_stability.csv")
a = S[(S.dac_trung == "accessory 4.073 cot") & (S.thoi_ky == "cu")]
check("deck 58, khoang cach gop o thoi ky cu", round(float(a.khoang_cach.mean()), 4), 0.1150)
check("deck 58, bo sot khac thoi ky o thoi ky cu", round(float(a.bo_sot_khac_thoi_ky.iloc[0]), 4), 0.2639)
check("deck 58, bo sot ngau nhien o thoi ky cu", round(float(a.bo_sot_ngau_nhien.mean()), 4), 0.1489)
b = S[(S.dac_trung == "accessory 4.073 cot") & (S.thoi_ky == "moi")]
print(f"  khoang cach o thoi ky moi: {b.khoang_cach.mean():+.4f} "
      f"[{b.khoang_cach.min():+.4f}; {b.khoang_cach.max():+.4f}] | cat qua 0: {b.khoang_cach.min() < 0}")

P6 = pd.read_csv(ERA / "p6_who_is_missed.csv")
g = P6[P6.thuoc == "gop"].iloc[0]
check("deck 58, mo hinh vuot thoi ky bo sot", int(g.mo_hinh_bo_sot), 109)
check("deck 58, trong do luat bat duoc", int(g.trong_do_luat_bat_duoc), 80)

print("=" * 25, "deck 60, dot Y, Z va Q")
YP = pd.read_csv(ERA / "y_pooled.csv").set_index("thoi_ky")
check("deck 60, AP chia ngau nhien, thoi ky cu", round(float(YP.at["cu", "ap_nn"]), 4), 0.9328)
check("deck 60, AP vuot thoi ky, thoi ky cu", round(float(YP.at["cu", "ap_kt"]), 4), 0.8910)
check("deck 60, khoang cach o nguong 0,5", round(float(YP.at["cu", "khoang_cach_nguong_05"]), 4), 0.1162)
check("deck 60, khoang cach o nguong than", round(float(YP.at["cu", "khoang_cach_nguong_than"]), 4), 0.0291)
pc = 1 - float(YP.at["cu", "khoang_cach_nguong_than"]) / float(YP.at["cu", "khoang_cach_nguong_05"])
check("deck 60, phan tram muc phat la chuyen nguong", round(100 * pc), 75, tol=0.6)
YD = pd.read_csv(ERA / "y_threshold.csv")
h = YD.groupby("thoi_ky")[["duong_khac", "duong_that"]].mean().round(4)
check("deck 60, ti le goi khang tren thoi ky cu", float(h.at["cu", "duong_khac"]), 0.1024, tol=5e-5)
check("deck 60, ti le khang that o thoi ky cu", float(h.at["cu", "duong_that"]), 0.1312, tol=5e-5)
ZP = pd.read_csv(ERA / "z_pooled.csv").set_index(["phat", "thoi_ky"])
check("deck 60, AP cua L1 o thoi ky cu", round(float(ZP.at[("L1, C=1", "cu"), "ap"]), 4), 0.9537)
check("deck 60, L1 bo sot o nguong than", round(float(ZP.at[("L1, C=1", "cu"), "bo_sot_than"]), 4), 0.1017)
check("deck 60, L2 bo sot o nguong than", round(float(ZP.at[("L2, C=1", "cu"), "bo_sot_than"]), 4), 0.1550)
# ba thuoc chenh ti le khang chiem bao nhieu o khang cua thoi ky cu
P5 = pd.read_csv(ERA / "p5_prevalence_by_era.csv")
import sys as _s
_s.path.insert(0, str(ROOT / "code/gr1_residual"))
import common as _C   # noqa: E402
si, Xi2, _ = _C.load()
Xf2, Y2, _, _ = K.load_internal()
Y2 = Y2.reindex(si.index); oldm = si.year.values <= 2016
tot = sum(int((((Y2[d].notna()) & (Y2[d] == 1)).to_numpy() & oldm).sum()) for d in K.PRIMARY)
three = sum(int((((Y2[d].notna()) & (Y2[d] == 1)).to_numpy() & oldm).sum()) for d in ("AMP", "FIS", "TET"))
check("deck 60, o khang cua thoi ky cu", tot, 413)
check("deck 60, trong do AMP, FIS, TET chiem", three, 290)
for d, mx, nc in (("AXO", 0.067, 0), ("FOX", 0.152, 0), ("CHL", 0.434, 0), ("AMP", 0.523, 12)):
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv")
    check(f"deck 60, GCN {d} xac suat cao nhat", round(float(g.probability.max()), 3), mx, tol=5e-4)
    check(f"deck 60, GCN {d} so lan goi khang", int((g.probability >= 0.5).sum()), nc)


print("=" * 25, "deck 59, dot T")
T = pd.read_csv(ERA / "t_marker_turnover.csv")
for feat, want in (("accessory", 0.8232), ("ho gene", 0.8267)):
    sub = T[T.dac_trung == feat]
    check(f"dot T, {feat}, giu lai da chuan theo doi chung",
          round(float(sub.giu_lai_da_chuan.mean()), 4), want, tol=5e-4)
T3 = pd.read_csv(ERA / "t3_marker_frequency.csv")
check("dot T3, so thuoc co dau hiem hon o thoi ky cu", int(T3.thap_hon_o_cu.sum()), 7)
R = pd.read_csv(ERA / "r_lineage_only.csv")
a = R[(R.dac_trung == "chi dong K150") & (R.nhanh == "ngau nhien")]
pooled = float(a.FN.sum() / a.R.sum())
print(f"  chi dong K150, chia ngau nhien, bo sot gop ca hai thoi ky: {pooled:.4f} (phai tren 0,40)")
if pooled <= 0.40:
    bad.append("R1 bo sot cua mo hinh chi dung dong")

print("=" * 25, "deck 60, dot AA")
AP = pd.read_csv(ERA / "aa_pooled.csv").set_index("thoi_ky")
check("deck 60, bo sot o nguong 0,5, thoi ky cu", round(float(AP.at["cu", "bo_sot_05"]), 4), 0.2639)
check("deck 60, bo sot sau hieu chinh EM", round(float(AP.at["cu", "bo_sot_em"]), 4), 0.2615)
A4 = pd.read_csv(ERA / "aa4_known_prevalence.csv")
h = A4.groupby("thoi_ky").agg(R=("R", "sum"), FNq=("FN_phanvi", "sum"), FPq=("FP_phanvi", "sum"),
                              FN05=("FN_05", "sum"), FP05=("FP_05", "sum"))
check("deck 60, bo sot khi cat o phan vi ti le that", round(float(h.at["cu", "FNq"] / h.at["cu", "R"]), 4), 0.1453)
check("deck 60, bao nham khi cat o phan vi", int(h.at["cu", "FPq"]), 60)
check("deck 60, bao nham o nguong 0,5 vuot thoi ky", int(h.at["cu", "FP05"]), 19)
check("deck 60, so ca khang bat lai duoc", int(h.at["cu", "FN05"] - h.at["cu", "FNq"]), 49)
check("deck 60, so o bao nham them", int(h.at["cu", "FPq"] - h.at["cu", "FP05"]), 41)
check("deck 60, nguong phan vi trung binh o thoi ky cu",
      round(float(A4.nguong_phanvi[A4.thoi_ky == "cu"].mean()), 3), 0.093, tol=5e-4)

print("=" * 25, "dot AB, so o ngan sach bang nhau")
AB = pd.read_csv(CAT / "ab_external_matched.csv")
g = AB[["R", "FN_luat", "FN_05", "FN_khop", "FP_luat", "FP_khop"]].sum()
check("AB, ca khang tren 41 o LOSO", int(g.R), 2350)
check("AB, luat bo sot", int(g.FN_luat), 50)
check("AB, mo hinh o nguong 0,5 bo sot", int(g.FN_05), 126)
check("AB, mo hinh khop so o bo sot", int(g.FN_khop), 60)
check("AB, phan tram cho thua la nguong",
      round(100 * (1 - (g.FN_khop - g.FN_luat) / (g.FN_05 - g.FN_luat))), 87, tol=0.6)
ABI = pd.read_csv(CAT / "ab_internal_matched.csv")
h = ABI.groupby("thoi_ky")[["R", "FN_luat", "FN_05", "FN_khop"]].sum()
check("AB, noi bo thoi ky cu, luat", round(float(h.at["cu", "FN_luat"] / h.at["cu", "R"]), 4), 0.0702)
check("AB, noi bo thoi ky cu, mo hinh khop so o",
      round(float(h.at["cu", "FN_khop"] / h.at["cu", "R"]), 4), 0.1622)

print("=" * 25, "dot Q, GCN duoi cach chia theo thoi ky")
import json as _json
for dirn, want in (("gcn_train_moi_kiem_cu", 0.727), ("gcn_train_cu_kiem_moi", 0.708)):
    a = []
    for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
        m = _json.loads((ERA / dirn / f"classification_{d}_metrics.json").read_text())
        a.append(m["auroc"])
    check(f"Q, dien tich ROC trung binh, {dirn}", round(float(np.mean(a)), 3), want, tol=5e-4)
pub = []
for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
    m = _json.loads((ROOT / f"results/gr1_gcn/classification_{d}_metrics.json").read_text())
    pub.append(m["auroc"])
check("Q, dien tich ROC trung binh, da cong bo", round(float(np.mean(pub)), 3), 0.758, tol=5e-4)
QQ = pd.read_csv(ERA / "q_gcn_pooled.csv").set_index(["nhanh", "thoi_ky"])
check("Q, GCN khac thoi ky bo sot o thoi ky cu",
      round(float(QQ.at[("GCN khac thoi ky", "cu"), "bo_sot_gop"]), 4), 1.0)
check("Q, luat tra gene bo sot tren cung tap, thoi ky cu",
      round(float(QQ.at[("luat tra gene", "cu"), "bo_sot_gop"]), 4), 0.2230)


print("=" * 25, "dem thu hai: dot AC, AD, AE, AF, AG")
from sklearn.linear_model import LogisticRegression          # noqa: E402
from sklearn.metrics import average_precision_score, precision_recall_curve  # noqa: E402
import common as C2                                          # noqa: E402

s2, Xacc2, _ = C2.load()
Xfam2, Yi2, _, _ = K.load_internal()
Xfam2 = Xfam2.reindex(s2.index); Yi2 = Yi2.reindex(s2.index)
old2 = s2.year.values <= 2016
band2 = C2.band(Xacc2); M2 = Xacc2[:, band2]


def fn_at_best_f1(y, p):
    """Nguong cho F1 cao nhat, tinh bang precision_recall_curve chu khong bang cumsum nhu part_ac."""
    pr, rc, th = precision_recall_curve(y, p)
    f1 = np.divide(2 * pr * rc, pr + rc, out=np.zeros_like(pr), where=(pr + rc) > 0)
    k = int(np.argmax(f1[:-1])) if len(f1) > 1 else 0
    return int(((y == 1) & (p < th[k])).sum())


# AC: 10 hat chot truoc, tinh lai tu dau, nguong than bang duong khac
for pen, kw, want_gia, want_kc in (
        ("L2", dict(penalty="l2", C=1.0, max_iter=3000, random_state=0), 0.0191, 0.0099),
        ("L1", dict(penalty="l1", C=1.0, solver="liblinear", random_state=0), 0.0048, -0.0010)):
    gia, kc = [], []
    for seed in range(10):
        R = fn_du = fn_cat = fn_vuot = 0
        for d in K.PRIMARY:
            yv = Yi2[d]; ok = yv.notna().to_numpy()
            y = np.where(ok, yv.to_numpy(), 0).astype(int)
            idx = np.where(ok)[0]; te = np.where(ok & old2)[0]
            tr_o = np.where(ok & ~old2)[0]
            g = np.random.default_rng(seed)
            p_full = np.full(len(y), np.nan); perm = g.permutation(idx)
            for f in range(5):
                tf = perm[f::5]
                p_full[tf] = LogisticRegression(**kw).fit(M2[np.setdiff1d(idx, tf)], y[np.setdiff1d(idx, tf)]) \
                    .predict_proba(M2[tf])[:, 1]
            p_m = np.full(len(y), np.nan); sub = g.permutation(te)
            for f in range(5):
                tf = sub[f::5]
                pool = np.setdiff1d(idx, tf)
                trf = g.choice(pool, size=min(len(tr_o), len(pool)), replace=False)
                p_m[tf] = LogisticRegression(**kw).fit(M2[trf], y[trf]).predict_proba(M2[tf])[:, 1]
            pc = LogisticRegression(**kw).fit(M2[tr_o], y[tr_o]).predict_proba(M2[te])[:, 1]
            R += int(y[te].sum())
            fn_du += fn_at_best_f1(y[te], p_full[te])
            fn_cat += fn_at_best_f1(y[te], p_m[te])
            fn_vuot += fn_at_best_f1(y[te], pc)
        gia.append((fn_cat - fn_du) / R); kc.append((fn_vuot - fn_cat) / R)
    check(f"AC, {pen}, gia cua co tap huan luyen o nguong than", round(float(np.mean(gia)), 4),
          want_gia, tol=6e-4)
    check(f"AC, {pen}, khoang cach voi nhanh cat co", round(float(np.mean(kc)), 4), want_kc, tol=6e-4)
    lo, hi = np.percentile(kc, 10), np.percentile(kc, 90)
    dem_kiem[0] += 1
    print(f"{'ok  ' if lo <= 0 <= hi else 'SAI '} AC, {pen}, khoang 10 toi 90 phan vi chua so khong: "
          f"[{lo:+.4f}; {hi:+.4f}]")
    if not lo <= 0 <= hi:
        bad.append(f"AC {pen} khoang chua khong")

# AD: AP va bo sot, tinh lai tu ad_probs_*.csv bang sklearn chu khong bang curve_metrics
zg = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
gid = np.asarray(zg["genomes"]); gdr = list(zg["drugs"])
Xf5 = Xfam2.reindex(gid)
posn = {g: i for i, g in enumerate(gid)}
for key, want_ap, want_fn, want_luat in (("ngau_nhien", 0.9055, 20, 22),
                                         ("train_moi_kiem_cu", 0.8777, 66, 60),
                                         ("train_cu_kiem_moi", 0.8825, 71, 44)):
    P = pd.read_csv(ERA / f"ad_probs_{key}.csv")
    P = P[P.thang == "G3_wide_attn"]
    aps, fn, fnl, Rt = [], 0, 0, 0
    for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
        sub = P[P.thuoc == d]
        ix = np.array([posn[g] for g in sub.genome])
        y = zg["y"][:, gdr.index(d)].astype(int)[ix]; p = sub.p.to_numpy()
        r = K.rule_pred(Xf5, cat_sua, d)[ix]
        aps.append(average_precision_score(y, p))
        fn += int(((y == 1) & (p < .5)).sum()); fnl += int(((y == 1) & ~r).sum()); Rt += int(y.sum())
    check(f"AD, G3 AP trung binh, {key}", round(float(np.mean(aps)), 4), want_ap, tol=2e-3)
    check(f"AD, G3 bo sot o nguong 0,5, {key}", fn, want_fn)
    check(f"AD, luat bo sot tren cung tap, {key}", fnl, want_luat)

# AE: Montevideo, dem tay
Xe3, Ye3, sv3 = K.load_external()
iv = sv3.index[sv3 == "Montevideo"]
yv3 = Ye3["FIS"].reindex(iv).dropna()
r3 = K.rule_pred(Xe3.loc[yv3.index], cat_sua, "FIS")
t3 = yv3.to_numpy() > 0
check("AE, Montevideo so bo gen co nhan FIS", len(yv3), 121)
check("AE, Montevideo so ca khang", int(t3.sum()), 12)
check("AE, Montevideo luat bo sot", int((t3 & ~r3).sum()), 0)
check("AE, Montevideo luat bao nham", int(((~t3) & r3).sum()), 4)
sul = Xe3["sul"].reindex(Ye3["FIS"].dropna().index).to_numpy() > 0
yfis = Ye3["FIS"].dropna().to_numpy() > 0
check("AE, ti le khang khi mang sul", round(float(yfis[sul].mean()), 4), 0.9551, tol=0.02)
check("AE, ti le khang khi khong mang sul", round(float(yfis[~sul].mean()), 4), 0.0076, tol=2e-3)

# AF: khop ngan sach va hop luat cong mo hinh, tinh lai tu dau cho L1
FNl = FNk = FNu = Rt = 0
for d in K.PRIMARY:
    yv = Yi2[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    te = np.where(ok & old2)[0]; tr = np.where(ok & ~old2)[0]
    p = LogisticRegression(penalty="l1", C=1.0, solver="liblinear", random_state=0) \
        .fit(M2[tr], y[tr]).predict_proba(M2[te])[:, 1]
    r = K.rule_pred(Xfam2, cat_sua, d)[te]; t = y[te] == 1
    k = int(r.sum())
    kh = np.zeros(len(p), bool); kh[np.argsort(-p)[:k]] = True
    neg = np.where(~r)[0]
    add = neg[np.argsort(-p[neg])[:5 * int(((~t) & r).sum())]]
    u = r.copy(); u[add] = True
    FNl += int((t & ~r).sum()); FNk += int((t & ~kh).sum()); FNu += int((t & ~u).sum())
    Rt += int(t.sum())
check("AF, luat bo sot o thoi ky cu", FNl, 29)
check("AF, L1 khop ngan sach bo sot o thoi ky cu", FNk, 42)
check("AF, hop luat cong mo hinh o ngan sach gap nam", FNu, 29)

# AG: Anatum, dem tay
mt = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
yr = pd.to_numeric(mt.year, errors="coerce").reindex(Xe3.index)
ia = sv3.index[(sv3 == "Anatum") & yr.notna()]
ya = Ye3["TET"].reindex(ia).dropna()
som = ya.index[yr[ya.index] <= 2015]; muon = ya.index[yr[ya.index] > 2015]
check("AG, Anatum nua som so bo gen", len(som), 215)
check("AG, Anatum nua som so ca khang TET", int(ya[som].sum()), 146)
check("AG, Anatum nua muon so bo gen", len(muon), 130)
check("AG, Anatum nua muon so ca khang TET", int(ya[muon].sum()), 1)
ra = K.rule_pred(Xe3.loc[som], cat_sua, "TET")
check("AG, Anatum nua som luat bo sot", int(((ya[som].to_numpy() > 0) & ~ra).sum()), 4)


print("=" * 25, "deck 62: AH, AI, AJ")
# Tinh lai bang duong khac: khong goi part_ah*, part_ai, part_aj; khong doc tep ket qua cua chung.
import common as C4   # noqa: E402
from scipy.stats import fisher_exact, mannwhitneyu   # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import average_precision_score, roc_auc_score, precision_recall_curve  # noqa: E402

s4, Xacc4, _ = C4.load()
Xf4, Y4, _, _ = K.load_internal()
Xf4 = Xf4.reindex(s4.index); Y4 = Y4.reindex(s4.index)
old4 = s4.year.values <= 2016
band4 = C4.band(Xacc4); M4 = Xacc4[:, band4]
tg4 = C4.genome_table(s4)
kt4 = tg4.index[tg4.nFN.values > 0]
lakt4 = s4.index.isin(kt4)
check("AH, so bo gen co o khang ma trong gene", len(kt4), 20)
check("AH, trong so ay thuoc 2015 toi 2016", int((s4.year.reindex(kt4) <= 2016).sum()), 18)

# AH3: bang nong do bi chan dung o nguong, dem tay tung thuoc
for d, tran in (("AMP", 32), ("AUG", 32), ("CHL", 32), ("FOX", 32), ("FIS", 256)):
    yv = Y4[d].dropna()
    mic = s4[f"{d}_mic"].reindex(yv.index)
    r_ = mic[yv.to_numpy() > 0]
    check(f"AH3, {d}: ti le o khang nam o tran bang {tran}", float((r_ == tran).mean()), 1.0)

# AH: 33 tren 34 o khong gene nam o tran
ntran = nkg = 0
for d in K.PRIMARY:
    yv = Y4[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    r = K.rule_pred(Xf4, cat_sua, d)
    sel = ok & (y == 1) & lakt4 & ~r
    mic = s4[f"{d}_mic"].to_numpy()
    tr_ = float(np.nanmax(s4[f"{d}_mic"].to_numpy()))
    nkg += int(sel.sum()); ntran += int((sel & (mic == tr_)).sum())
check("AH, so o khong gene", nkg, 34)
check("AH, trong so ay nam o tran bang nong do", ntran, 33)

# AH8: trong bo gen co khang, mang 0 ho gene
nfam4 = Xf4.sum(axis=1).to_numpy()
khang4 = tg4.nR.values > 0
check("AH8, bo gen khang it nhat mot lop", int(khang4.sum()), 248)
check("AH8, trong so ay mang 0 ho gene", int(((nfam4 == 0) & khang4).sum()), 16)
check("AH8, bo gen khang NGOAI 20 bo gen ay mang 0 ho gene",
      int(((nfam4 == 0) & khang4 & ~lakt4).sum()), 0)
ft4 = fisher_exact([[int(((nfam4 == 0) & lakt4).sum()), len(kt4) - int(((nfam4 == 0) & lakt4).sum())],
                    [0, int((khang4 & ~lakt4).sum())]], alternative="greater")[1]
dem_kiem[0] += 1
print(f"{'ok  ' if ft4 < 1e-20 else 'SAI '} AH8, Fisher mot phia duoi 1e-20: tinh lai {ft4:.3g}")
if not ft4 < 1e-20:
    bad.append("AH8 Fisher")

# AH9: ti le khang cua dong, tinh lai bang vong lap khac
kg4, cg4 = [], []
for d in K.PRIMARY:
    yv = Y4[d]; ok = yv.notna()
    y = (yv.fillna(0).to_numpy() > 0)
    r = K.rule_pred(Xf4, cat_sua, d)
    for i in np.where(ok.to_numpy() & y)[0]:
        g = s4.index[i]; cl = int(s4.k300.iloc[i])
        anh = (s4.k300 == cl).to_numpy() & (s4.index != g) & ok.to_numpy()
        if anh.sum() < 5:
            continue
        v = float(yv[anh].mean())
        if lakt4[i] and not r[i]:
            kg4.append(v)        # o khong gene
        elif r[i]:
            cg4.append(v)        # o co gene
        # con lai la o "khac": khang, luat noi khong, nhung bo gen khong thuoc 20 bo gen ay
check("AH9, so o khong gene co tu 5 ho hang", len(kg4), 29)
check("AH9, trung vi ti le khang cua dong, o khong gene", round(float(np.median(kg4)), 4), 0.0262)
check("AH9, trung vi ti le khang cua dong, o co gene", round(float(np.median(cg4)), 4), 0.8182)
p9 = float(mannwhitneyu(kg4, cg4, alternative="less").pvalue)
dem_kiem[0] += 1
print(f"{'ok  ' if p9 < 1e-12 else 'SAI '} AH9, Mann Whitney duoi 1e-12: tinh lai {p9:.3g}")
if not p9 < 1e-12:
    bad.append("AH9 MWU")

# AH hau qua: 38 va 4 o, tinh tay
KW4 = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)
FNl4 = FNs4 = R4 = Rs4 = FNm4 = FNms4 = 0
for d in K.PRIMARY:
    yv = Y4[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    r_all = K.rule_pred(Xf4, cat_sua, d)
    for m_ in (old4, ~old4):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pr = LogisticRegression(**KW4).fit(M4[tr], y[tr]).predict_proba(M4[te])[:, 1]
        t_ = y[te] == 1; r = r_all[te]; kg = lakt4[te]
        kh = np.zeros(len(pr), bool)
        kh[np.argsort(-pr)[:int(r.sum())]] = True
        R4 += int(t_.sum()); Rs4 += int((t_ & ~kg).sum())
        FNl4 += int((t_ & ~r).sum()); FNs4 += int((t_ & ~r & ~kg).sum())
        FNm4 += int((t_ & ~kh).sum()); FNms4 += int((t_ & ~kh & ~kg).sum())
check("AH, tong o khang", R4, 921)
check("AH, luat bo sot tinh ca 34 o", FNl4, 38)
check("AH, luat bo sot sau khi dat 34 o sang mot ben", FNs4, 4)
check("AH, so o khang con lai", Rs4, 870)
check("AH, L1 khop ngan sach, tinh ca 34 o", FNm4, 99)
check("AH, L1 khop ngan sach, dat sang mot ben", FNms4, 61)

# AH5: them blaCARB vao cot AUG
cat_carb = {k: list(v) for k, v in cat_sua.items()}
cat_carb["AUG"] = list(cat_carb["AUG"]) + ["blaCARB"]
yv = Y4["AUG"]; ok = yv.notna().to_numpy(); y = (yv.fillna(0).to_numpy() > 0)
r0 = K.rule_pred(Xf4, cat_sua, "AUG"); r1 = K.rule_pred(Xf4, cat_carb, "AUG")
check("AH5, bo gen mang blaCARB", int((Xf4["blaCARB"].to_numpy() > 0).sum()), 73)
check("AH5, trong so ay co nhan AUG dut khoat",
      int(((Xf4["blaCARB"].to_numpy() > 0) & ok).sum()), 9)
check("AH5, truoc khi them: luat bo sot AUG", int((ok & y & ~r0).sum()), 5)
check("AH5, sau khi them: luat bo sot AUG", int((ok & y & ~r1).sum()), 1)
check("AH5, sau khi them: luat bao nham AUG", int((ok & ~y & r1).sum()), 5)

# AI: AP, AUC va do chinh xac tai recall co dinh, hat 0, L2
def pat(yy, pp, rm):
    pr_, rc_, _ = precision_recall_curve(yy, pp)
    m = rc_ >= rm
    return float(pr_[m].max()) if m.any() else np.nan

KWL2 = dict(penalty="l2", C=1.0, max_iter=3000, random_state=0)
acc = {k: [] for k in ("ap_v", "ap_c", "auc_v", "auc_c", "p50_v", "p50_c", "p95_v", "p95_c")}
for d in K.PRIMARY:
    yv = Y4[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    idx = np.where(ok)[0]; te = np.where(ok & old4)[0]; tro = np.where(ok & ~old4)[0]
    t_ = y[te] == 1
    pv = LogisticRegression(**KWL2).fit(M4[tro], y[tro]).predict_proba(M4[te])[:, 1]
    g = np.random.default_rng(0)
    _ = g.permutation(idx)                      # tieu dung dung thu tu nhu part_ai
    pm = np.full(len(y), np.nan); sub = g.permutation(te)
    for f in range(5):
        tef = sub[f::5]
        pool = np.setdiff1d(idx, tef)
        trf = g.choice(pool, size=min(len(tro), len(pool)), replace=False)
        pm[tef] = LogisticRegression(**KWL2).fit(M4[trf], y[trf]).predict_proba(M4[tef])[:, 1]
    pc = pm[te]
    acc["ap_v"].append(average_precision_score(t_, pv)); acc["ap_c"].append(average_precision_score(t_, pc))
    acc["auc_v"].append(roc_auc_score(t_, pv)); acc["auc_c"].append(roc_auc_score(t_, pc))
    acc["p50_v"].append(pat(t_, pv, .5)); acc["p50_c"].append(pat(t_, pc, .5))
    acc["p95_v"].append(pat(t_, pv, .95)); acc["p95_c"].append(pat(t_, pc, .95))
check("AI, AP vuot thoi ky (khong phu thuoc hat)", round(float(np.mean(acc["ap_v"])), 4), 0.8910)
check("AI, AUC vuot thoi ky (khong phu thuoc hat)", round(float(np.mean(acc["auc_v"])), 4), 0.9566)
kc50 = float(np.mean(acc["p50_c"]) - np.mean(acc["p50_v"]))
kc95 = float(np.mean(acc["p95_c"]) - np.mean(acc["p95_v"]))
dem_kiem[0] += 1
print(f"{'ok  ' if abs(kc50) < 0.01 and kc95 > 10 * abs(kc50) else 'SAI '} "
      f"AI3, hat 0: khoang cach tai recall 0,50 la {kc50:+.4f}, tai 0,95 la {kc95:+.4f}")
if not (abs(kc50) < 0.01 and kc95 > 10 * abs(kc50)):
    bad.append("AI3")

# AJ: noi bo khong o nao co duoi 10 ca khang trong tap huan luyen
nho4 = []
for d in K.PRIMARY:
    yv = Y4[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    for m_ in (old4, ~old4):
        nho4.append(int(y[np.where(ok & ~m_)[0]].sum()))
check("AJ5, so o noi bo", len(nho4), 14)
check("AJ5, so o noi bo co duoi 10 ca khang trong tap huan luyen",
      int(sum(1 for v in nho4 if v < 10)), 0)
check("AJ5, so ca khang thap nhat trong tap huan luyen noi bo", min(nho4), 21)

# AJ: hai o Anatum, dem tay tu nua muon
ia2 = sv3.index[(sv3 == "Anatum") & yr.notna()]
for d, nR in (("TET", 146), ("AMP", 17)):
    ya2 = Ye3[d].reindex(ia2).dropna()
    med = float(np.median(yr[ia2]))
    som2 = ya2.index[yr[ya2.index] <= med]; muon2 = ya2.index[yr[ya2.index] > med]
    check(f"AJ6, Anatum {d}: so ca khang o nua som", int(ya2[som2].sum()), nR)
    check(f"AJ6, Anatum {d}: so ca khang trong tap huan luyen (nua muon)",
          int(ya2[muon2].sum()), 1)


print("=" * 25, "deck 63: AK, AL")
# Tinh lai bang duong khac: khong goi part_ak*, part_al*; khong doc tep ket qua cua chung.
MIC6 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]
src5 = pd.read_csv(ROOT / "results/gr1_residual_20261206/"
                   "external_labels_lab_plus_mic_clsi_source.csv",
                   dtype=str, index_col=0).reindex(Xe3.index)
nho5 = Xe3.sum(axis=1).to_numpy() == 0
check("AK, bo gen ngoai mang 0 ho gene", int(nho5.sum()), 989)

R5 = FN5 = FNt5 = Rt5 = 0
co_khang5 = np.zeros(len(Xe3), bool); co_nhan5 = np.zeros(len(Xe3), bool)
for d in MIC6:
    m = ((src5[d] == "MIC") & Ye3[d].notna()).to_numpy()
    y = (Ye3[d].fillna(0).to_numpy() > 0) & m
    r = K.rule_pred(Xe3, cat_sua, d)
    co_khang5 |= y; co_nhan5 |= m
    R5 += int(y.sum()); Rt5 += int((y & nho5).sum())
    FN5 += int((y & ~r).sum()); FNt5 += int((y & ~r & nho5).sum())
check("AK, o kháng co nhan MIC do that", R5, 1510)
check("AK, luat bo sot tren cac o ay", FN5, 33)
check("AK, trong so ay thuoc bo gen trong ho gene", FNt5, 17)
check("AK, o kháng con lai sau khi dat sang mot ben", R5 - Rt5, 1493)
check("AK, luat bo sot sau khi dat sang mot ben", FN5 - FNt5, 16)
check("AK1, bo gen ngoai co khang (nhan MIC)", int(co_khang5.sum()), 805)
check("AK1, trong so ay mang 0 ho gene", int((co_khang5 & nho5).sum()), 9)

# AK6 va AK2: muc nen hai cohort, dem tay lai tren cohort noi bo
Xi5, Yi5, _, _ = K.load_internal()
import common as C5   # noqa: E402
s5, _, _ = C5.load()
Xi5 = Xi5.reindex(s5.index); Yi5 = Yi5.reindex(s5.index)
nhoi5 = Xi5.sum(axis=1).to_numpy() == 0
khi5 = np.zeros(len(s5), bool)
for d in MIC6:
    khi5 |= (Yi5[d].fillna(0).to_numpy() > 0)
check("AK6, bo gen noi bo co khang (sau thuoc chung)", int(khi5.sum()), 248)
check("AK6, trong so ay mang 0 ho gene", int((khi5 & nhoi5).sum()), 16)
old5 = s5.year.values <= 2016
check("AK6, lo 2015 toi 2016: bo gen co khang", int((khi5 & old5).sum()), 120)
check("AK6, lo 2015 toi 2016: trong ho gene", int((khi5 & nhoi5 & old5).sum()), 15)
check("AK6, 2017 toi 2022: bo gen co khang", int((khi5 & ~old5).sum()), 128)
check("AK6, 2017 toi 2022: trong ho gene", int((khi5 & nhoi5 & ~old5).sum()), 1)
nen5 = int((co_khang5 & nho5).sum()) / int(co_khang5.sum())
ky5 = int((khi5 & ~old5).sum()) * nen5
dem_kiem[0] += 1
print(f"{'ok  ' if abs(ky5 - 1) < 1 else 'SAI '} AK6, 2017 toi 2022 ky vong o muc nen ngoai "
      f"cohort: {ky5:.2f}, quan sat 1")
if not abs(ky5 - 1) < 1:
    bad.append("AK6 ky vong")

# AL: bo tung serovar, dem tay
GOC5 = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
SUA5 = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG), K.CN.FAM_DRUG)


def dong5(a, b):
    out = []
    for d in K.DRUGS:
        out += [(d, f, "bo") for f in set(a[d]) - set(b[d])]
        out += [(d, f, "them") for f in set(b[d]) - set(a[d])]
    return set(out)


bon5 = dong5(GOC5, SUA5)
check("AL, so dong danh muc sua doi so voi goc", len(bon5), 4)
SV5 = sorted(sv3.dropna().unique())
check("AL, so serovar", len(SV5), 8)
dem5 = {t_: 0 for t_ in bon5}
la5 = set()
sai = {"goc": 0, "boS": 0, "tm": 0}
for s_ in SV5:
    te = sv3.index[sv3 == s_]
    cat_lo = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG, rows_keep=sv3.index[sv3 != s_]),
                      K.CN.FAM_DRUG)
    dl = dong5(GOC5, cat_lo)
    for t_ in dl & bon5:
        dem5[t_] += 1
    la5 |= dl - bon5
    for ten, cat in (("goc", GOC5), ("boS", cat_lo), ("tm", SUA5)):
        for d in K.DRUGS:
            y = Ye3[d].reindex(te).dropna()
            if not len(y):
                continue
            pr = K.rule_pred(Xe3.loc[y.index], cat, d)
            yb = y.to_numpy() > 0
            sai[ten] += int((yb & ~pr).sum()) + int((~yb & pr).sum())
check("AL, o sai gop tam serovar, danh muc goc", sai["goc"], 598)
check("AL, o sai gop, danh muc bo serovar", sai["boS"], 184)
check("AL, o sai gop, danh muc trong mau", sai["tm"], 164)
check("AL4, so dong moi ma phep do toan bo khong de nghi", len(la5), 0)
check("AL1, so lan xuat hien it nhat cua bon dong", min(dem5.values()), 7)
check("AL1, so lan xuat hien nhieu nhat", max(dem5.values()), 8)
ty5 = (sai["goc"] - sai["boS"]) / (sai["goc"] - sai["tm"])
dem_kiem[0] += 1
print(f"{'ok  ' if abs(ty5 - 0.954) < 0.01 else 'SAI '} AL2, bo serovar lay lai "
      f"{ty5:.3f} phan cai thien | da bao 0.954")
if not abs(ty5 - 0.954) < 0.01:
    bad.append("AL2")

# AL3 va dong thu nam: qnr khoi CIP
a_in5 = K.audit(Xi5, Yi5, K.CN.FAM_DRUG)
cat_in5 = K.revise(a_in5, K.CN.FAM_DRUG)
din5 = dong5(GOC5, cat_in5)
check("AL3, so dong phep do noi bo de nghi", len(din5), 2)
check("AL3, so dong trung voi danh muc sua ngoai cohort", len(din5 & bon5), 1)
check("AL3, aph khoi GEN: so bo gen noi bo mang mot minh ho ay",
      int(a_in5[(a_in5.thuoc == "GEN") & (a_in5.ho == "aph")].n_don.iloc[0]), 92)
for ho, nd in (("blaHERA", 1), ("ant", 3), ("gyrA", 6)):
    d_ = {"blaHERA": "AXO", "ant": "GEN", "gyrA": "CIP"}[ho]
    r_ = a_in5[(a_in5.thuoc == d_) & (a_in5.ho == ho)]
    check(f"AL3, {ho} {d_}: so bo gen noi bo mang mot minh ho ay",
          int(r_.n_don.iloc[0]) if len(r_) else 0, nd)

cat_q5 = {d: list(v) for d, v in SUA5.items()}
cat_q5["CIP"] = [f for f in cat_q5["CIP"] if f != "qnr"]
for ten, Xf, Yf, fp0, fp1, fn1 in (("ngoai", Xe3, Ye3, 4, 0, 0), ("noi bo", Xi5, Yi5, 29, 1, 2)):
    y = Yf["CIP"].dropna(); yb = y.to_numpy() > 0
    r0 = K.rule_pred(Xf.loc[y.index], SUA5, "CIP")
    r1 = K.rule_pred(Xf.loc[y.index], cat_q5, "CIP")
    check(f"qnr, {ten}: bao nham khi GIU qnr", int((~yb & r0).sum()), fp0)
    check(f"qnr, {ten}: bao nham khi BO qnr", int((~yb & r1).sum()), fp1)
    check(f"qnr, {ten}: bo sot khi BO qnr", int((yb & ~r1).sum()), fn1)
    check(f"qnr, {ten}: bo sot khi GIU qnr", int((yb & ~r0).sum()), 0)

print("=" * 25, "dem thu nam: AM, AN, AO, AP, AQ, va cac dinh chinh cua kiem toan")
# Tinh lai bang duong khac: khong goi part_am..part_aq, khong doc tep ket qua cua chung; rieng AP
# thi so them hai bang cua hai duong cai dat doc lap da luu. Luu y: phep "ky vong o muc nen ngoai
# cohort" cua AK6 o tren chi kiem so hoc; cach doc cua no da bi rut (KIEM_TOAN_VI.md, cho lon so 2).
import re as _re6                                   # noqa: E402
from scipy.stats import spearmanr as _sp6           # noqa: E402
from sklearn.linear_model import LogisticRegression as _LR6  # noqa: E402
import common as C6                                 # noqa: E402

# AM: hai nua nhan, sau thuoc, danh muc sua go tay
for nguon, want in (("kieu_hinh", (580, 20, 8)), ("MIC", (1510, 33, 17))):
    R6 = FN6 = FNz6 = 0
    for d in MIC6:
        okk = ((src5[d] == nguon) & Ye3[d].notna()).to_numpy()
        t6 = okk & (Ye3[d].fillna(0).to_numpy() > 0)
        r6 = K.rule_pred(Xe3, cat_sua, d)
        R6 += int(t6.sum()); FN6 += int((t6 & ~r6).sum()); FNz6 += int((t6 & ~r6 & nho5).sum())
    check(f"AM, nua {nguon}: o khang", R6, want[0])
    check(f"AM, nua {nguon}: o luat bo sot", FN6, want[1])
    check(f"AM, nua {nguon}: bo sot o bo gen trong ho gene", FNz6, want[2])
kh6 = np.zeros(len(Xe3), bool)
for d in MIC6:
    kh6 |= Ye3[d].fillna(0).to_numpy() > 0
check("AM5, bo gen ngoai co khang, gop hai nua", int(kh6.sum()), 1049)
check("AM5, trong so ay trong ho gene", int((kh6 & nho5).sum()), 13)

# AM, tien de: moi o kieu_hinh deu co mot ban ghi phong thi nghiem ghi S hoac R
raw6 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
AB6 = {"ampicillin": "AMP", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
       "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET"}
lab6 = raw6[raw6.antibiotic.isin(AB6) & (raw6.evidence != "Computational Method")
            & raw6.resistant_phenotype.isin(["Resistant", "Susceptible"])]
co6 = set(zip(lab6.genome_id, lab6.antibiotic.map(AB6)))
n6 = n6lab = 0
for d in MIC6:
    for g_ in Xe3.index[((src5[d] == "kieu_hinh") & Ye3[d].notna()).to_numpy()]:
        n6 += 1; n6lab += (g_, d) in co6
check("AM, o kieu_hinh o sau thuoc", n6, 3339)
check("AM, trong so ay co ban ghi phong thi nghiem ghi S hoac R", n6lab, 3339)

# kiem toan: bo gen trung, mau so bo gen trong ho gene, nhan CIP
rc6 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
rc6 = rc6[(rc6.cohort == "external") & rc6.key.isin(Xe3.index)]
check("kiem toan, BioSample khac nhau trong 2.518 bo gen ngoai", rc6.biosample_acc.nunique(), 2387)
check("kiem toan, bo gen ngoai trong ho gene co nhan MIC", int((co_nhan5 & nho5).sum()), 400)
check("kiem toan, bo gen noi bo trong ho gene", int(nhoi5.sum()), 916)
check("kiem toan, bo gen noi bo trong ho gene, 2015 va 2016", int((nhoi5 & old5).sum()), 344)
ss6 = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
pt6 = ss6["Resistance Pattern"].map(
    lambda x: [] if x.startswith("No ") else _re6.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x))
nI6 = nItok6 = 0
for d, tk in (("AUG", "Au"), ("CHL", "C"), ("FOX", "Fox"), ("TET", "T")):
    I6 = (ss6[f"{d} Concl"] == "I").to_numpy()
    nI6 += int(I6.sum()); nItok6 += int((I6 & pt6.map(lambda p, tk=tk: tk in p).to_numpy()).sum())
check("kiem toan, o trung gian I noi bo (AUG, CHL, FOX, TET)", nI6, 91)
check("kiem toan, o I co chu trong cot kieu hinh (chu chi ghi R)", nItok6, 0)
check("kiem toan, o CIP ngoai co nhan", int(Ye3["CIP"].notna().sum()), 694)
check("kiem toan, o CIP ngoai suy tu MIC", int((src5["CIP"] == "MIC").sum()), 0)

# AN: nalidixic acid noi bo
yn6 = Yi5["NAL"].to_numpy() > 0
rn6 = K.rule_pred(Xi5, cat_sua, "NAL")
check("AN, noi bo khang NAL", int(yn6.sum()), 28)
check("AN, luat NAL bat dung", int((yn6 & rn6).sum()), 21)
check("AN, luat NAL bao nham", int((~yn6 & rn6).sum()), 20)
check("AN2, k: bo gen trong ho gene co khang thuoc chinh ma khang NAL", int((khi5 & nhoi5 & yn6).sum()), 0)
tn6 = yn6 & (Xi5[["qnr", "gyrA", "parC", "oqx"]].sum(axis=1).to_numpy() == 0)
check("AN, khang NAL ma khong mang ho nao cua cot NAL", int(tn6.sum()), 7)
check("AN4, trong so ay thuoc 2015 va 2016", int((tn6 & old5).sum()), 6)
mut6 = yn6 & (Xi5[["gyrA", "parC"]].sum(axis=1).to_numpy() > 0)
check("AN, khang NAL ma mang gyrA hoac parC", int(mut6.sum()), 8)

# AO: lien so mau, vung, hai thu tu
t6g = C6.genome_table(s5)
s20_6 = s5.index.isin(t6g.index[t6g.nFN.values > 0])
mm6 = s5["Specimen ID"].str.extract(r"^(\d{4}AM)-(\d+)$")
pre6 = mm6[0].to_numpy(); num6 = pd.to_numeric(mm6[1]).to_numpy()
reg6 = s5["Region Name"].to_numpy()
cap6 = cung6 = 0
for p_ in pd.unique(pre6[pd.notna(pre6)]):
    ix = np.where(pre6 == p_)[0]; ix = ix[np.argsort(num6[ix])]
    for a_ in range(len(ix)):
        for b_ in range(a_ + 1, len(ix)):
            if num6[ix[b_]] - num6[ix[a_]] > 2:
                break
            cap6 += 1; cung6 += int(reg6[ix[a_]] == reg6[ix[b_]])
check("AO1, cap lien so mau", cap6, 769)
check("AO1, trong so ay cung vung", cung6, 763)
i20 = np.where(s20_6)[0]
lien_so = sum(any(pre6[j] == pre6[i] and abs(num6[j] - num6[i]) <= 2 for j in i20 if j != i) for i in i20)
lien_bs = sum(any(abs(s5.samn.values[j] - s5.samn.values[i]) <= 2 for j in i20 if j != i) for i in i20)
check("AO6, bo gen S20 lien so mau voi bo S20 khac", int(lien_so), 9)
check("AO6, bo gen S20 lien so BioSample voi bo S20 khac", int(lien_bs), 0)
for nam6, want6 in ((2015, 0.7113), (2016, 0.2022)):
    mm_ = s5.year.values == nam6
    check(f"AO5, Spearman so mau va BioSample nam {nam6}",
          round(float(_sp6(num6[mm_], s5.samn.values[mm_])[0]), 4), want6)

# AP: tinh lai L1, khac thoi ky, ngan sach bang luat, cho V0 va V1
_, Xacc6, _ = C6.load()
M6 = Xacc6[:, C6.band(Xacc6)]
tong6 = {"V0": 0, "V1": 0}
for d in K.PRIMARY:
    yv = Yi5[d]; okk = yv.notna().to_numpy(); y6 = np.where(okk, yv.to_numpy(), 0).astype(int)
    r6 = K.rule_pred(Xi5, cat_sua, d)
    for m_ in (old5, ~old5):
        te = np.where(okk & m_)[0]
        for v in ("V0", "V1"):
            tr = np.where(okk & ~m_ & (~s20_6 if v == "V1" else np.ones(len(s5), bool)))[0]
            p6 = _LR6(penalty="l1", C=1.0, solver="liblinear", random_state=0) \
                .fit(M6[tr], y6[tr]).predict_proba(M6[te])[:, 1]
            goi6 = np.zeros(len(te), bool); goi6[np.argsort(-p6)[:int(r6[te].sum())]] = True
            tong6[v] += int(((y6[te] == 1) & ~goi6 & ~s20_6[te]).sum())
check("AP, L1 V0, bo sot sach o ngan sach bang luat, gop hai chieu", tong6["V0"], 61)
check("AP, L1 V1 (bo 20 bo gen khoi tap huan luyen), gop hai chieu", tong6["V1"], 47)
apa = pd.read_csv(ERA / "ap_khac_thoi_ky_gop.csv")
apb = pd.read_csv(ROOT / "results/gr1_audit_20261208/recheck_ap_pooled.csv")
pv6 = {"huan moi kiem cu": "kiem_cu", "huan cu kiem moi": "kiem_moi", "gop hai chieu": "gop"}
lech6 = 0
for _, r_ in apa.iterrows():
    rb = apb[(apb.mo_hinh == r_.mo_hinh) & (apb.cach == r_.cach) & (apb.chieu == pv6[r_.pham_vi])].iloc[0]
    lech6 += int(r_.FN_ns_sach != rb.FNk_sach) + int(r_.FN05_sach != rb.FN05_sach) \
        + int(r_.FP05_sach != rb.FP05_sach)
check("AP, so o lech giua hai duong cai dat doc lap (18 dong, 3 cot)", lech6, 0)

# AQ: lo Anatum 2016
mt6 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
mt6 = mt6.set_index(mt6.columns[0]).reindex(Xe3.index)
L6 = Xe3.index[((sv3 == "Anatum") & (pd.to_numeric(mt6.year, errors="coerce") == 2016)).to_numpy()]
check("AQ, lo Anatum 2016", len(L6), 128)
check("AQ5, lo ay mang 0 ho gene", int((Xe3.loc[L6].sum(axis=1) == 0).sum()), 128)
check("AQ3, lo ay co geo Oceania", int((mt6.geo.loc[L6] == "Oceania").sum()), 128)
tet6 = raw6[(raw6.antibiotic == "tetracycline") & (raw6.evidence == "Laboratory Method")
            & raw6.genome_id.isin(L6)]
check("AQ1, lo ay co ban ghi tetracycline agar dilution",
      tet6[tet6.laboratory_typing_method == "Agar dilution"].genome_id.nunique(), 128)
check("AQ6, o tetracycline khang trong lo ay", int((Ye3.loc[L6, "TET"] == 1).sum()), 0)

print("=" * 25, "dem thu sau: AR, AS, AT")
# Duong khac: AR dem bang ghep bang va mot bo rut ngau nhien khac; AS dung cot dot bien nhi phan cua
# external_qrdr.csv thay vi residue; AT tinh tay tap don cua ant, khong goi cat.audit.
P7 = np.column_stack([(s5[f"{d}_c"] == "R").to_numpy() for d in K.PRIMARY])
G7 = np.column_stack([K.rule_pred(Xi5, cat_sua, d) for d in K.PRIMARY])
gk = ["".join("1" if v else "0" for v in row) for row in G7]
pk = ["".join("1" if v else "0" for v in row) for row in P7]
df7 = pd.DataFrame({"pre": pre6, "num": num6, "g": gk, "p": pk, "zero": nhoi5, "i": np.arange(len(s5))})
df7 = df7.dropna(subset=["pre"])
z7 = df7[(df7.zero) & (df7.p != "0000000")]
check("AR, so bo gen Z16", len(z7), 16)
mg = z7.merge(df7, on="pre", suffixes=("", "_j"))
mg = mg[(mg.i != mg.i_j) & ((mg.num - mg.num_j).abs() <= 2) & (mg.g_j == mg.p) & (mg.g_j != "0000000")]
check("AR1, so bo gen Z16 co mau dung canh trung dung kieu gene (cua so 2)", mg.i.nunique(), 4)
r7 = np.random.default_rng(777)
pools7 = {p_: df7[(df7.pre == p_) & df7.zero] for p_ in z7.pre.unique()}
hits7 = []
for _ in range(2000):
    t_ = 0
    for _, zr in z7.iterrows():
        pos = pools7[zr.pre].iloc[r7.integers(len(pools7[zr.pre]))]
        nb7 = df7[(df7.pre == zr.pre) & ((df7.num - pos.num).abs() <= 2) & (df7.i != pos.i)]
        t_ += int(((nb7.g == zr.p) & (nb7.g != "0000000")).any())
    hits7.append(t_)
hits7 = np.array(hits7)
dem_kiem[0] += 1
print(f"{'ok  ' if abs(hits7.mean() - 0.26) < 0.1 else 'SAI '} AR1, trung binh phan bo rong, bo rut khac "
      f"(co hoan lai, hat khac): {hits7.mean():.3f} | da bao 0.26")
if not abs(hits7.mean() - 0.26) < 0.1:
    bad.append("AR1 trung binh rong")
p7 = (int((hits7 >= 4).sum()) + 1) / 2001
dem_kiem[0] += 1
print(f"{'ok  ' if p7 < 0.01 else 'SAI '} AR1, p voi bo rut khac: {p7:.4f} | da bao 0.0002")
if not p7 < 0.01:
    bad.append("AR1 p")
mic7 = s5[[f"{d}_mic" for d in K.PRIMARY]]
sid = s5["Specimen ID"]
a_, b_ = mic7[sid == "2015AM-3013"].to_numpy()[0], mic7[sid == "2015AM-3012"].to_numpy()[0]
check("AR3, 2015AM-3013 va 3012 lech MIC o bao nhieu thuoc", int((a_ != b_).sum()), 0)

# AS
qm = pd.read_csv(ROOT / "results/seqgraph_data/external_qrdr.csv", dtype=str)
qm = qm.set_index(qm.columns[0])
mc = ["gyrA_83_mut", "gyrA_87_mut", "parC_80_mut", "parC_84_mut"]
qm = qm[qm[mc].notna().all(axis=1)]
lab8 = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str)
lab8 = lab8.set_index(lab8.columns[0])
# ghep sua: bang QRDR ghi khoa sau khi doc thanh so thuc; ghep theo gia tri so thuc, bo cap khoa dung nhau
fl8 = pd.Series({k: float(k) for k in lab8.index})
dung8 = set(fl8[fl8.duplicated(keep=False)].index)
q_by_f = {}
for k in qm.index:
    q_by_f.setdefault(float(k), []).append(k)
nd = pd.Series({k: qm.loc[q_by_f[fl8[k]][0], mc].astype(float).sum() for k in lab8.index
                if k not in dung8 and len(q_by_f.get(fl8[k], [])) == 1})
check("AS2 ghep sua, so cap khoa cua bang nhan dung nhau khi doc thanh so thuc", len(dung8) // 2, 13)
uni8 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni8 = uni8[uni8.cohort == "external"].set_index("key").drop(columns="cohort").astype(int)
det8 = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", dtype=str)
det8 = det8.set_index(det8.columns[0])
pm8 = pd.Series({k: (int((uni8.loc[k, ["qnr", "aac6Ib-cr", "oqx"]] > 0).sum()) if k in uni8.index
                     else int(float(det8.at[k, "qnrS"] or 0) > 0)) for k in nd.index})
nq = (nd + pm8.reindex(nd.index)).dropna()
cr = raw6[(raw6.antibiotic == "ciprofloxacin") & (raw6.evidence == "Laboratory Method")
          & (raw6.measurement_unit == "mg/L")].copy()
cr["v"] = pd.to_numeric(cr.measurement_value, errors="coerce"); cr = cr[cr.v.notna()]
sg8 = cr.measurement_sign.fillna("").str.strip()
cr["lop"] = np.where(sg8.isin(["<=", "<"]), np.where(cr.v <= 0.06, "S", "?"),
            np.where(sg8.isin([">", ">="]), np.where(cr.v >= 0.5, "R", "?"),
            np.where(cr.v <= 0.06, "S", np.where(cr.v >= 1, "R", "I"))))
cr = cr[cr.lop != "?"]
cl8 = cr.groupby("genome_id").lop.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "x")
cl8 = cl8[(cl8 != "x") & cl8.index.isin(nq.index)]
ct8 = pd.crosstab(nq.reindex(cl8.index), cl8)
check("AS2 ghep sua, tap cham chinh (co lop MIC va du bon vi tri QRDR)", len(cl8), 1514)
for (qq, ll), want in (((0, "S"), 1495), ((0, "I"), 3), ((1, "S"), 1), ((1, "I"), 14), ((1, "R"), 1)):
    check(f"AS, n_qd {qq} va lop MIC {ll}", int(ct8.at[qq, ll]), want)
check("AS, bo gen co n_qd tu 2 trong tap cham chinh", int((nq.reindex(cl8.index) >= 2).sum()), 0)
qr8 = pd.read_csv(ROOT / "results/seqgraph_data/external_qrdr_residues.csv", dtype=str)
qr8 = qr8.set_index(qr8.columns[0])
rch = raw6[(raw6.antibiotic == "ciprofloxacin") & (raw6.evidence != "Computational Method")
           & raw6.resistant_phenotype.isin(["Susceptible", "Intermediate", "Resistant"])]
chR = rch.groupby("genome_id").resistant_phenotype.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "x")
chR = chR[(chR == "Resistant") & ~chR.index.isin(cl8.index) & chR.index.isin(lab8.index)].index
check("AS, bo gen khang CIP theo chu ma khong co lop MIC", len(chR), 87)
q87 = qr8.reindex(chR)
check("AS hau nghiem, trong so ay mang gyrA 83F va parC 80I", int(((q87.gyrA_83 == "F") & (q87.parC_80 == "I")).sum()), 70)
check("AS hau nghiem, trong so ay co residue gyrA 87", int(q87.gyrA_87.notna().sum()), 0)
# AU: dot bien trong cua so QRDR cua gyrB va parE, ghep sua
qx = pd.read_csv(ROOT / "results/external_qrdr_extended.csv", dtype=str)
qx = qx.set_index(qx.columns[0]); qx = qx[~qx.index.duplicated(keep=False)]
qxf = {}
for k in qx.index:
    qxf.setdefault(float(k), []).append(k)
mo8 = {k for k in lab8.index if k not in dung8 and len(qxf.get(fl8[k], [])) == 1
       and (float(qx.at[qxf[fl8[k]][0], "gyrB_qrdrwin_diffs"] or 0) >= 1
            or float(qx.at[qxf[fl8[k]][0], "parE_qrdrwin_diffs"] or 0) >= 1)}
check("AU, bo gen co dot bien trong cua so QRDR cua gyrB hoac parE", len(mo8), 4)
check("AU1, trong hai bo gen QRDR kieu dai khong nhay CIP, so bo co dot bien ay",
      len(mo8 & {"28901.8326", "590.14817"}), 0)

# AT: tap don cua ant tinh tay, sau khi bo aph khoi GEN
yg = Ye3["GEN"].dropna()
xg = Xe3.loc[yg.index]
sol = (xg["ant"] > 0) & (xg["aac"] == 0)
check("AT2, tap don cua ant sau luot mot, toan bo cohort ngoai", int(sol.sum()), 39)
khong_sp = (sv3.reindex(yg.index) != "Saintpaul").to_numpy()
ns_ = int((sol.to_numpy() & khong_sp).sum()); rs_ = int((sol.to_numpy() & khong_sp & (yg.to_numpy() > 0)).sum())
nen8 = khong_sp & ((xg[["aac", "ant"]].sum(axis=1) == 0).to_numpy())
pn8 = float((yg.to_numpy()[nen8] > 0).mean())
dat8 = ns_ >= 10 and rs_ / ns_ >= 0.75 and pn8 < 0.25
dem_kiem[0] += 1
print(f"{'ok  ' if dat8 else 'SAI '} AT1, bo Saintpaul: tap don ant {ns_}, khang {rs_}, nen {pn8:.4f}; "
      f"du nguong them dong -> {dat8} | da bao True")
if not dat8:
    bad.append("AT1")
fn0 = fn1 = 0
for Xc, Yc in ((Xe3, Ye3), (Xi5, Yi5)):
    for d in ("AMP", "AUG"):
        yy = Yc[d].dropna(); t = yy.to_numpy() > 0
        c0 = [f for f in cat_sua[d] if f in Xc.columns]
        r0 = Xc.loc[yy.index, c0].to_numpy().sum(axis=1) > 0
        r1 = r0 | (Xc.loc[yy.index, "blaFOX"].to_numpy() > 0)
        fn0 += int((t & ~r0).sum()); fn1 += int((t & ~r1).sum())
check("AT4, so o bo sot giam khi them blaFOX vao AMP va AUG, gop hai cohort", fn0 - fn1, 3)

print("=" * 25, "dem thu bay: AV, AW, AX")
# Duong khac: AV dung lai bang allele tu ba tep NCBI bang groupby, viet lai luat bang str.contains, tach
# loi goi bang regex va cham bang explode; AW xep lop nhan bang np.select va groupby, khong vong lap tung
# bo gen; AX tinh tay tap don, khong goi cat.audit.
import re as _re7   # noqa: E402
B7 = pd.read_csv(CAT / "av_bang_allele.csv")
ncbi7 = pd.concat([pd.read_csv(ROOT / p, sep="\t", dtype=str, usecols=["Element symbol", "Class", "Subclass"])
                   for p in ("results/gr1_reannot_20261120/amrfinder_full_calls.tsv",
                             "results/gr1_reannot_20261120/amrfinder_calls.tsv",
                             "results/fis_amrfinderplus2026_calls.tsv")])
mode7 = (ncbi7.assign(cs=ncbi7.Class.fillna("nan") + "|" + ncbi7.Subclass.fillna("nan")).groupby("Element symbol").cs
         .agg(lambda x: x.value_counts().index[0]))
tai7 = B7[B7.cach_gan == "bang NCBI tai cho"]
check("AV, so allele gan tu bang NCBI", len(tai7), 79)
check("AV, allele gan tu bang NCBI ma Class|Subclass lech gia tri nhieu nhat cua ba tep",
      int((tai7.allele.map(mode7) != tai7.Class.fillna("nan") + "|" + tai7.Subclass.fillna("nan")).sum()), 0)
C7 = B7.Class.fillna("").str.upper(); SC7 = B7.Subclass.fillna("").str.upper(); N7 = B7.ten.fillna("").str.lower()
bl7 = C7.str.contains("BETA-LACTAM", regex=False); cep7 = SC7.str.contains("CEPHALOSPORIN|CARBAPENEM")
lu7 = {"AMP": bl7, "AUG": bl7 & (N7.str.contains("class c", regex=False) | SC7.str.contains("CARBAPENEM", regex=False)),
       "AXO": bl7 & cep7, "CHL": SC7.str.contains("CHLORAMPHENICOL"), "FIS": SC7.str.contains("SULFONAMIDE"),
       "TET": SC7.str.contains("TETRACYCLINE"), "NAL": C7.str.contains("QUINOLONE") | SC7.str.contains("QUINOLONE"),
       "GEN": SC7.str.contains("GENTAMICIN"), "TIO": bl7 & cep7, "MEM": SC7.str.contains("CARBAPENEM"),
       "SXT": SC7.str.contains("TRIMETHOPRIM"),
       "AZM": C7.str.contains("MACROLIDE") | SC7.str.contains("MACROLIDE|AZITHROMYCIN"),
       "KAN": SC7.str.contains("KANAMYCIN"), "STR": SC7.str.contains("STREPTOMYCIN"),
       "SPT": SC7.str.contains("SPECTINOMYCIN")}
lu7.update(FOX=lu7["AUG"], CIP=lu7["NAL"], CTX=lu7["TIO"], TMP=lu7["SXT"])
th7 = B7.thuoc.fillna("").str.split()
check("AV, so cap (allele, thuoc) ma luat viet lai khac cot thuoc da luu",
      sum(int((th7.map(lambda t, d=d: d in t) != v).sum()) for d, v in lu7.items()), 0)
rc7 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ex7 = rc7[["key", "AMR_genotypes"]].copy()
ex7["a"] = ex7.AMR_genotypes.fillna("").map(lambda s: _re7.findall(r'([^,"=]+)(?:=[A-Z_]+)?', s))
ex7 = ex7.explode("a").dropna(subset=["a"]); ex7["a"] = ex7.a.str.strip(); ex7 = ex7[ex7.a != ""]
dd7 = B7.assign(d=th7).explode("d").dropna(subset=["d"])[["allele", "d"]]
pos7 = set(map(tuple, ex7.merge(dd7, left_on="a", right_on="allele")[["key", "d"]].drop_duplicates().to_numpy()))
Xi7, Yi7, s7, _ = K.load_internal()


def sai7(Xc, Yc, mode):
    w = 0
    for d in [d for d in K.DRUGS if d != "CIP"]:
        y = Yc[d].dropna(); t = y.to_numpy() > 0
        if mode == "may":
            p = np.array([(k, d) in pos7 for k in y.index])
        else:
            c = list(K.CN.FAM_DRUG[d]) if mode == "goc" else list(cat_sua[d])
            if mode == "fox" and d in ("AMP", "AUG"):
                c.append("blaFOX")
            c = [f for f in c if f in Xc.columns]
            p = Xc.loc[y.index, c].to_numpy().sum(axis=1) > 0 if c else np.zeros(len(y), bool)
        w += int((t & ~p).sum() + (~t & p).sum())
    return w


for coh, Xc, Yc, wm, wf, wg in (("ngoai", Xe3, Ye3, 157, 158, 501), ("noi bo", Xi7, Yi7, 82, 82, 173)):
    check(f"AV, {coh}, gop chin thuoc, o sai danh muc may", sai7(Xc, Yc, "may"), wm)
    check(f"AV, {coh}, gop chin thuoc, o sai danh muc sua cong blaFOX", sai7(Xc, Yc, "fox"), wf)
    check(f"AV, {coh}, gop chin thuoc, o sai danh muc goc", sai7(Xc, Yc, "goc"), wg)

# AW
r7 = raw6[raw6.genome_id.isin(Xe3.index)].copy()
r7["v"] = pd.to_numeric(r7.measurement_value.str.split("/").str[0], errors="coerce")
r7["sg"] = r7.measurement_sign.fillna("").str.strip()
TEN7 = {"TIO": ["ceftiofur"], "CTX": ["cefotaxime"], "MEM": ["meropenem"],
        "SXT": ["trimethoprim/sulfamethoxazole", "sulfamethoxazole/trimethoprim", "co_trimoxazole"],
        "TMP": ["trimethoprim", "trimotheprim"], "AZM": ["azithromycin"], "KAN": ["kanamycin"],
        "STR": ["streptomycin"], "SPT": ["spectinomycin"]}
BP7 = {"TIO": (2, 8), "CTX": (1, 4), "MEM": (1, 4), "SXT": (2, 4), "AZM": (16, 32), "KAN": (16, 64), "STR": (16, 32)}


def da_so7(s):
    vc = s.value_counts()
    return np.nan if len(vc) > 1 and vc.iloc[0] == vc.iloc[1] else vc.index[0]


def lop7(m, smax, rmin):
    le = m.sg.isin(["<=", "<"])
    return np.select([le & (m.v <= smax), le, (m.sg == ">") & (m.v >= rmin / 2), m.sg == ">",
                      (m.sg == ">=") & (m.v >= rmin), m.sg == ">=", m.v <= smax, m.v >= rmin],
                     ["S", "?", "R", "?", "R", "?", "S", "R"], "I")


def nhan7(d):
    q = r7[r7.antibiotic.isin(TEN7[d])]
    ch = q[(q.evidence != "Computational Method") & q.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
    co_i = ch.groupby("genome_id").resistant_phenotype.agg(lambda x: bool((x == "Intermediate").any()))
    lc = ch.groupby("genome_id").resistant_phenotype.agg(da_so7).where(~co_i).map({"Resistant": 1.0, "Susceptible": 0.0})
    if d not in BP7:
        return lc
    m = q[(q.evidence == "Laboratory Method") & (q.measurement_unit == "mg/L") & q.v.notna()
          & ~q.genome_id.isin(ch.genome_id)].copy()
    m["lop"] = lop7(m, *BP7[d])
    lm = m[m.lop != "?"].groupby("genome_id").lop.agg(da_so7).map({"R": 1.0, "S": 0.0})
    return pd.concat([lc, lm])


bs7 = rc7.set_index("key").biosample_acc.reindex(Xe3.index)
giu7 = set(Xe3.index[~bs7.duplicated(keep="first").to_numpy() | bs7.isna().to_numpy()])
tong7 = dict(R=0, S=0, FN=0, FP=0); dd_7 = dict(R=0, FN=0); per7 = {}
for d in TEN7:
    y = nhan7(d).dropna(); t = y.to_numpy() > 0
    p = np.array([(k, d) in pos7 for k in y.index])
    per7[d] = dict(R=int(t.sum()), S=int((~t).sum()), FN=int((t & ~p).sum()), FP=int((~t & p).sum()))
    if d != "STR":
        for k_ in tong7:
            tong7[k_] += per7[d][k_]
        g_ = np.array([k in giu7 for k in y.index])
        dd_7["R"] += int((t & g_).sum()); dd_7["FN"] += int((t & ~p & g_).sum())
for k_, w in (("R", 279), ("S", 6388), ("FN", 21), ("FP", 30)):
    check(f"AW1, gop tam thuoc, {k_}", tong7[k_], w)
for d, w in (("TIO", (168, 2, 4)), ("SXT", (36, 1, 10)), ("KAN", (27, 2, 3)), ("AZM", (3, 0, 7)),
             ("CTX", (19, 0, 1)), ("TMP", (10, 0, 5)), ("MEM", (0, 0, 0)), ("SPT", (16, 16, 0)), ("STR", (608, 33, 56))):
    for k_, ww in zip(("R", "FN", "FP"), w):
        check(f"AW, {d}, {k_}", per7[d][k_], ww)
check("AW hau nghiem, bo ban trung BioSample, gop tam thuoc, R", dd_7["R"], 249)
check("AW hau nghiem, bo ban trung BioSample, gop tam thuoc, bo sot", dd_7["FN"], 20)
tio7 = s7.pat.map(lambda p: "Tio" in p)
y7 = tio7[s7.year == 2015].to_numpy()
p7i = np.array([(k, "TIO") in pos7 for k in tio7[s7.year == 2015].index])
check("AW7, so nam co chu Tio", int(s7.year[tio7].nunique()), 1)
check("AW7, bo gen nam 2015", len(y7), 217)
check("AW7, bo gen mang chu Tio", int(y7.sum()), 9)
check("AW7, bo sot", int((y7 & ~p7i).sum()), 0)
check("AW7, bao nham", int((~y7 & p7i).sum()), 0)

# AX
gm7 = r7[(r7.antibiotic == "gentamicin") & (r7.evidence == "Laboratory Method") & (r7.measurement_unit == "mg/L")
         & r7.v.notna()].copy()


def xep7(smax, rmin):
    m = gm7.copy(); m["lop"] = lop7(m, smax, rmin)
    return m[m.lop != "?"].groupby("genome_id").lop.agg(da_so7)


src7 = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv", dtype=str)
src7 = src7.set_index(src7.columns[0]).GEN.reindex(Xe3.index)
cu7, moi7 = xep7(4, 16), xep7(2, 8)
dx7 = Xe3.index[(src7 != "kieu_hinh").to_numpy() & Xe3.index.isin(cu7.index)]
y0_7 = Ye3.GEN.reindex(dx7); y1_7 = moi7.reindex(dx7).map({"R": 1.0, "S": 0.0})
check("AX, so o co the doi", len(dx7), 1413)
check("AX, nhan cu tai lap tu MIC voi nguong cu (so o khop)",
      int((cu7.reindex(dx7).map({"R": 1.0, "S": 0.0}).fillna(-1) == y0_7.fillna(-1)).sum()), 1413)
check("AX3, so o MIC sang khang", int(((y0_7 != 1) & (y1_7 == 1)).sum()), 34)
check("AX, so o nhay thanh bo", int(((y0_7 == 0) & y1_7.isna()).sum()), 6)
Yn7 = Ye3.GEN.copy(); Yn7.loc[dx7] = y1_7.to_numpy()
check("AX, GEN co nhan nguong moi", int(Yn7.notna().sum()), 2084)
check("AX, GEN khang nguong moi", int(Yn7.sum()), 300)
yg7 = Yn7.dropna(); xg7 = Xe3.loc[yg7.index]; tg7 = yg7.to_numpy() > 0
FG7 = [f for f in K.CN.FAM_DRUG["GEN"] if f in Xe3.columns]


def don7(f, listed):
    o = [g_ for g_ in listed if g_ != f and g_ in xg7.columns]
    return ((xg7[f] > 0) & ~(xg7[o].sum(axis=1) > 0)).to_numpy() if o else (xg7[f] > 0).to_numpy()


for ten7, f, lst, wn, wr in (("ant mot luot", "ant", FG7, 37, 34), ("aph mot luot", "aph", FG7, 322, 21),
                             ("ant hai luot", "ant", cat_sua["GEN"], 57, 54)):
    s_ = don7(f, lst)
    check(f"AX, nguong moi, tap don {ten7}", int(s_.sum()), wn)
    check(f"AX, nguong moi, khang trong tap don {ten7}", int((s_ & tg7).sum()), wr)
pf7 = xg7[[f for f in cat_sua["GEN"] if f in xg7.columns]].sum(axis=1).to_numpy() > 0
check("AX4, bo sot GEN danh muc sua, nguong moi", int((tg7 & ~pf7).sum()), 8)
check("AX4, bao nham GEN danh muc sua, nguong moi", int((~tg7 & pf7).sum()), 33)

print("=" * 25, "dem thu tam: AZ, BA")
# Duong khac: AZ dung groupby tren biosample va so bang chuoi sap xep, khong vong lap tung cap; BA dung
# bang dai (melt) va merge thay vi ma tran numpy, va chay lai phan bo rong voi hat khac.
import re as _re8                                   # noqa: E402
rc8 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
e8 = rc8[rc8.cohort == "external"].copy()
e8["al"] = e8.AMR_genotypes.fillna("").map(
    lambda s: " ".join(sorted({_re8.sub(r"=.*$", "", t.strip().strip('"'))
                               for t in s.strip('"').split(",") if t.strip()})))
gb8 = e8.groupby("biosample_acc")
cap8 = gb8.filter(lambda g: len(g) == 2)
check("AZ, so cap BioSample trung", cap8.biosample_acc.nunique(), 131)
check("AZ, so khoa trong cac cap", len(cap8), 262)
check("AZ, cap co bo allele giong het", int(cap8.groupby("biosample_acc").al.nunique().eq(1).sum()), 131)
check("AZ, cap dung chung asm_acc", int(cap8.groupby("biosample_acc").asm_acc.nunique().eq(1).sum()), 131)

AW8 = pd.read_csv(CAT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
MOI8d = ["TIO", "CTX", "MEM", "SXT", "TMP", "AZM", "KAN", "STR", "SPT"]
lab8b = Ye3.reindex(Xe3.index)
for d in MOI8d:
    lab8b[d] = pd.to_numeric(AW8[d].reindex(Xe3.index), errors="coerce")
long8 = lab8b.stack().dropna().rename("y").reset_index()
long8.columns = ["key", "thuoc", "y"]
k2b = dict(zip(cap8.key, cap8.biosample_acc))
long8 = long8[long8.key.isin(k2b)]
long8["bs"] = long8.key.map(k2b)
agg8 = long8.groupby(["bs", "thuoc"]).y.agg(["count", "nunique"])
check("AZ, o so duoc (ca hai khoa co nhan)", int((agg8["count"] == 2).sum()), 1505)
check("AZ2, o lech nhan", int(((agg8["count"] == 2) & (agg8["nunique"] == 2)).sum()), 5)
lech8 = agg8[(agg8["count"] == 2) & (agg8["nunique"] == 2)].reset_index()
check("AZ, trong so o lech, so o la streptomycin", int((lech8.thuoc == "STR").sum()), 4)
check("AZ, o nhan chi co o mot khoa", int((agg8["count"] == 1).sum()), 428)

# BA: bang dai, luat may
B8 = pd.read_csv(CAT / "av_bang_allele.csv")
map8 = (B8.assign(d=B8.thuoc.fillna("").str.split()).explode("d").dropna(subset=["d"])[["allele", "d"]])
ex8 = e8[["key", "al"]].assign(a=lambda x: x.al.str.split()).explode("a")
pos8 = set(map(tuple, ex8.merge(map8, left_on="a", right_on="allele")[["key", "d"]].drop_duplicates().to_numpy()))
T16 = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
l8 = lab8b[T16].stack().dropna().rename("y").reset_index()
l8.columns = ["key", "thuoc", "y"]
l8["p"] = [(k, d) in pos8 for k, d in zip(l8.key, l8.thuoc)]
l8["sot"] = (l8.y > 0) & ~l8.p
l8["nham"] = (l8.y == 0) & l8.p
check("BA, o co nhan tren 16 thuoc", len(l8), 23540)
check("BA, o khang", int((l8.y > 0).sum()), 3334)
check("BA, o bo sot", int(l8.sot.sum()), 102)
check("BA, o bao nham", int(l8.nham.sum()), 179)
per8 = l8.groupby("key")[["sot", "nham"]].sum()
check("BA1, bo gen co tu 3 o bo sot", int((per8.sot >= 3).sum()), 9)
check("BA3, bo gen co tu 3 o bao nham", int((per8.nham >= 3).sum()), 12)
check("BA4, bo gen co tu 5 o bo sot", int((per8.sot >= 5).sum()), 3)
check("BA, cap o bo sot cung bo gen", int((per8.sot * (per8.sot - 1)).sum()), 176)
nen8b = {"mdsA", "mdsB"}
tr8 = {k: not (set(a.split()) - nen8b) for k, a in zip(e8.key, e8.al)}
check("BA, bo gen trong allele", sum(tr8.values()), 984)
check("BA2, o bo sot o bo gen trong allele", int(l8[l8.key.map(tr8)].sot.sum()), 50)
check("BA, o khang o bo gen trong allele", int((l8[l8.key.map(tr8)].y > 0).sum()), 50)
# phan bo rong cua phep sua, hat khac: chi kiem huong, khong kiem con so
r8 = np.random.default_rng(31)
dk8 = l8[~l8.p]
cnt8 = dk8.groupby("thuoc").sot.sum().to_dict()
qua3 = []
for _ in range(400):
    hit = []
    for d, k_ in cnt8.items():
        pool = dk8.index[dk8.thuoc == d]
        if k_:
            hit.extend(r8.choice(pool, size=int(k_), replace=False))
    qua3.append(int((dk8.loc[hit].groupby("key").size() >= 3).sum()))
q95 = float(np.percentile(qua3, 97.5))
dem_kiem[0] += 1
print(f"{'ok  ' if 9 > q95 else 'SAI '} BA1 duong khac, hat 31, 400 luot: thuc 9 | rong phan vi 97,5 "
      f"{q95:.0f} | trung binh {np.mean(qua3):.2f}")
if not 9 > q95:
    bad.append("BA1 duong khac")

# ------------------------------------------------------------------ AY (dot cua dem thu tam o nhanh era)
# Duong khac: khop lai truc tiep tung thuoc o cac C da chon, dem tay, khong goi lai vong chon C.
from sklearn.linear_model import LogisticRegression as _LR8   # noqa: E402
import common as C8                                           # noqa: E402
s8, Xa8, _ = C8.load()
Xf8, Y8, _, _ = K.load_internal()
Y8 = Y8.reindex(s8.index)
M8 = Xa8[:, C8.band(Xa8)]
old8 = s8.year.to_numpy() <= 2016
check("AY, so cot accessory sau loc tan suat", M8.shape[1], 4073)
check("AY, bo gen thoi ky cu", int(old8.sum()), 454)


def fn8(p, c, e_old=True):
    tot = 0
    for d in K.PRIMARY:
        yv = Y8[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        te = np.where(ok & (old8 if e_old else ~old8))[0]
        tr = np.where(ok & (~old8 if e_old else old8))[0]
        m = _LR8(max_iter=5000, penalty=p, C=c, solver="liblinear", random_state=0).fit(M8[tr], y[tr])
        tot += int(((y[te] == 1) & (m.predict_proba(M8[te])[:, 1] < 0.5)).sum())
    return tot


check("AY, L2 C=1 khac thoi ky, thoi ky cu, so o bo sot", fn8("l2", 1.0), 110)
check("AY, L1 C=1 khac thoi ky, thoi ky cu, so o bo sot", fn8("l1", 1.0), 52)
check("AY, L1 C=3 khac thoi ky, thoi ky cu, so o bo sot", fn8("l1", 3.0), 48)
CH8 = pd.read_csv(ERA / "ay_chon_c.csv")


def fn_chon(phat, cot, e="cu"):
    q = CH8[(CH8.phat == phat) & (CH8.thoi_ky == e)].set_index("thuoc")
    tot = 0
    for d in K.PRIMARY:
        c = float(q.at[d, cot])
        yv = Y8[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        te = np.where(ok & old8)[0]; tr = np.where(ok & ~old8)[0]
        m = _LR8(max_iter=5000, penalty=phat, C=c, solver="liblinear", random_state=0).fit(M8[tr], y[tr])
        tot += int(((y[te] == 1) & (m.predict_proba(M8[te])[:, 1] < 0.5)).sum())
    return tot


check("AY1, L1 chon trung thuc, thoi ky cu, so o bo sot", fn_chon("l1", "C_trung_thuc"), 54)
check("AY3, L1 chon theo tap do, thoi ky cu, so o bo sot", fn_chon("l1", "C_theo_tap_do"), 45)
check("AY4, L2 chon trung thuc, thoi ky cu, so o bo sot", fn_chon("l2", "C_trung_thuc"), 128)
# AY7: bien do qua hat, tinh lai mot hat
def nn8(hat):
    tot = 0
    for d in K.PRIMARY:
        yv = Y8[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        perm = np.random.default_rng(hat).permutation(idx)
        pr = np.full(len(y), np.nan)
        for f in range(5):
            te = perm[f::5]
            m = _LR8(max_iter=5000, penalty="l2", C=1.0, solver="liblinear",
                     random_state=0).fit(M8[np.setdiff1d(idx, te)], y[np.setdiff1d(idx, te)])
            pr[te] = m.predict_proba(M8[te])[:, 1]
        te_cu = np.where(ok & old8)[0]
        tot += int(((y[te_cu] == 1) & (pr[te_cu] < 0.5)).sum())
    return tot


check("AY7, L2 C=1 chia ngau nhien hat 20261208, thoi ky cu, so o bo sot", nn8(20261208), 53)
check("AY7, L2 C=1 chia ngau nhien hat 2, thoi ky cu, so o bo sot", nn8(2), 67)

al10 = dict(zip(e8.key, e8.al)) | {k: " ".join(sorted({_re8.sub(r"=.*$", "", t.strip().strip(chr(34))) for t in str(x if isinstance(x, str) else "").strip(chr(34)).split(",") if t.strip()})) for k, x in zip(rc8.key, rc8.AMR_genotypes)}
print("=" * 25, "dem thu chin: BB, BC, BD")
# Duong khac: BB tinh lai nguong bang np.sort thay vi np.quantile va quet F1 tho hon; BC dung bang dai va
# crosstab thay vi mat ran numpy; BD dem mau dung canh bang vong lap tung cap, khong dung tim kiem nhi phan.
from sklearn.linear_model import LogisticRegression as _LR9   # noqa: E402
CH9 = pd.read_csv(ERA / "ay_chon_c.csv")
C9 = {(r.thuoc, r.thoi_ky): r.C_trung_thuc for r in CH9[CH9.phat == "l1"].itertuples()}


def xs9(cau, d, e):
    yv = Y8[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    te = np.where(ok & (old8 if e == "cu" else ~old8))[0]
    tr = np.where(ok & (~old8 if e == "cu" else old8))[0]
    kw = dict(penalty="l2", C=1.0) if cau == "L2" else (
        dict(penalty="l1", C=3.0) if cau == "L1C3" else dict(penalty="l1", C=float(C9[(d, e)])))
    m = _LR9(max_iter=5000, solver="liblinear", random_state=0, **kw).fit(M8[tr], y[tr])
    return y[te] == 1, m.predict_proba(M8[te])[:, 1], float(y[tr].mean())


def fn9(cau, e, kieu):
    tot = 0
    for d in K.PRIMARY:
        t, p, nen_tr = xs9(cau, d, e)
        if kieu == "0,5":
            thr = 0.5
        elif kieu == "than":
            best, thr = -1.0, 0.5
            for q in np.unique(np.round(p, 4)):
                pr = p >= q
                tp = int((t & pr).sum()); fn_ = int((t & ~pr).sum()); fp = int((~t & pr).sum())
                v = 2 * tp / max(2 * tp + fn_ + fp, 1)
                if v > best:
                    best, thr = v, float(q)
        else:
            ty = t.mean() if kieu == "nen that" else nen_tr
            sp = np.sort(p)[::-1]
            kk = int(round(ty * len(p)))
            thr = 1.1 if kk <= 0 else float(sp[min(kk, len(sp)) - 1])
            thr = float(np.quantile(p, 1 - min(ty, 1.0)))
        tot += int((t & (p < thr)).sum())
    return tot


check("BB, L2 C=1 thoi ky cu, nguong 0,5, khac thoi ky, so o bo sot", fn9("L2", "cu", "0,5"), 110)
check("BB, L2 C=1 thoi ky cu, nguong than", fn9("L2", "cu", "than"), 62)
check("BB, L2 C=1 thoi ky cu, cat khop nen that", fn9("L2", "cu", "nen that"), 60)
check("BB, L1 C trung thuc thoi ky cu, nguong 0,5", fn9("L1TT", "cu", "0,5"), 54)
check("BB, L1 C trung thuc thoi ky cu, nguong than", fn9("L1TT", "cu", "than"), 42)
check("BB, L1 C=3 thoi ky cu, cat khop nen that", fn9("L1C3", "cu", "nen that"), 38)

# BC: bang dai
A9 = [d for d in K.DRUGS if d != "CIP"]
B9 = ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
lab9 = Ye3.reindex(Xe3.index)
for d in B9:
    lab9[d] = pd.to_numeric(AW8[d].reindex(Xe3.index), errors="coerce")
L9 = lab9[A9 + B9].stack().dropna().rename("y").reset_index()
L9.columns = ["key", "thuoc", "y"]
L9["p"] = [(k, d) in pos8 for k, d in zip(L9.key, L9.thuoc)]
L9["nua"] = np.where(L9.thuoc.isin(A9), "A", "B")
L9["mang"] = L9.key.map(lambda k: not tr8.get(k, True))
q9 = L9[L9.mang]
piv = q9.pivot_table(index="key", columns="nua", values="y", aggfunc=lambda x: (x > 0).sum()).fillna(0)
sot9 = q9[(q9.y > 0) & ~q9.p].pivot_table(index="key", columns="nua", values="y", aggfunc="size").reindex(piv.index).fillna(0)
nham9 = q9[(q9.y == 0) & q9.p].pivot_table(index="key", columns="nua", values="y", aggfunc="size")
du_n = q9[q9.y == 0].pivot_table(index="key", columns="nua", values="y", aggfunc="size").fillna(0)
m9 = piv[(piv.A >= 1) & (piv.B >= 1)].index
ct = pd.crosstab(sot9.reindex(m9).A > 0, sot9.reindex(m9).B > 0)
check("BC, bo gen mang allele co o khang o ca hai nua", len(m9), 598)
check("BC1, bo gen co bo sot ca hai nua", int(ct.loc[True, True]), 4)
check("BC1, co bo sot nua A ma khong o nua B", int(ct.loc[True, False]), 10)
check("BC1, khong bo sot nua A ma co o nua B", int(ct.loc[False, True]), 7)
m9n = du_n[(du_n.A >= 1) & (du_n.B >= 1)].index
nham9 = nham9.reindex(m9n).fillna(0)
ctn = pd.crosstab(nham9.A > 0, nham9.B > 0)
check("BC3, bo gen mang allele co o nhay o ca hai nua", len(m9n), 1343)
check("BC3, bo gen bao nham ca hai nua", int(ctn.loc[True, True]), 25)

# BD: dem tung cap
U9 = {k: frozenset(d for d in A9 + B9 if lab9.at[k, d] == 1) for k in Xe3.index}
G9 = {k: frozenset(d for d in A9 + B9 if (k, d) in pos8) for k in Xe3.index}
sam9 = pd.to_numeric(e8.set_index("key").biosample_acc.str.replace("SAMN", "", regex=False),
                     errors="coerce").reindex(Xe3.index)
N9 = [k for k in Xe3.index if tr8.get(k, False) and U9[k]]
check("BD, co bo gen cua nhom bat thuong N", len(N9), 28)


def kh9(w):
    c = 0
    for i in N9:
        v = sam9.get(i)
        if pd.isna(v):
            continue
        if any(j != i and not pd.isna(sam9.get(j)) and abs(sam9[j] - v) <= w and G9[j] and G9[j] == U9[i]
               for j in Xe3.index):
            c += 1
    return c


check("BD1, so bo gen co mau dung canh trung khop, cua so 2", kh9(2), 3)
check("BD, cua so 5", kh9(5), 4)
check("BD, so bo gen co kieu hinh tu 3 thuoc trong N", sum(1 for k in N9 if len(U9[k]) >= 3), 6)

print("=" * 25, "dem thu muoi: BE, BF, BG")
# Duong khac: BE dung bang dai va crosstab; BF tinh bac pha loang bang ti so nguyen thay vi log2 roi lam
# tron; BG tinh lai A tu bb_nguong.csv bang groupby thay vi pivot, va dem kieu gene bang tuple sap xep.
Xi10, Yi10, s10, _ = K.load_internal()
# pos8 chi dung cho cohort ngoai; dung lai bang allele de dung cho ca hai cohort
ex10 = pd.DataFrame({"key": list(al10), "al": [al10[k] for k in al10]})
ex10["a"] = ex10.al.str.split()
ex10 = ex10.explode("a").dropna(subset=["a"])
pos10s = set(map(tuple, ex10.merge(map8, left_on="a", right_on="allele")[["key", "d"]]
                 .drop_duplicates().to_numpy()))
pred10 = {}
for d in K.DRUGS:
    pred10[d] = [(k, d) in pos10s for k in Yi10.index]
P10 = pd.DataFrame(pred10, index=Yi10.index)
L10 = Yi10.notna(); T10 = Yi10 > 0
sot10 = L10 & T10 & ~P10
nham10 = L10 & ~T10 & P10
tr10 = pd.Series({k: not (set(al10.get(k, "").split()) - {"mdsA", "mdsB"}) for k in Yi10.index})
check("BE, bo gen noi bo trong allele", int(tr10.sum()), 915)
check("BE, bo gen noi bo mang allele", int((~tr10).sum()), 252)
check("BE, tong o bo sot noi bo (10 thuoc)", int(sot10.to_numpy().sum()), 45)
check("BE, tong o bao nham noi bo", int(nham10.to_numpy().sum()), 71)
A10 = ["AMP", "AUG", "AXO", "CHL"]; B10 = ["FIS", "FOX", "TET"]
duA = (L10 & T10)[A10].sum(axis=1); duB = (L10 & T10)[B10].sum(axis=1)
sel10 = (duA >= 1) & (duB >= 1) & ~tr10
check("BE, bo gen mang allele co o khang o ca hai nua", int(sel10.sum()), 183)
check("BE1, bo gen co bo sot nua A", int((sot10[A10].sum(axis=1)[sel10] > 0).sum()), 4)
check("BE1, bo gen co bo sot nua B", int((sot10[B10].sum(axis=1)[sel10] > 0).sum()), 0)
check("BE7, o bo sot noi bo o bo gen trong allele", int(sot10.to_numpy()[tr10.to_numpy()].sum()), 38)
check("BE, o bo sot nua B o bo gen mang allele", int(sot10[B10].to_numpy()[~tr10.to_numpy()].sum()), 0)

# BF: bac pha loang tinh bang ti so nguyen
TEN10 = {"AMP": "ampicillin", "AXO": "ceftriaxone", "CHL": "chloramphenicol", "FIS": "sulfisoxazole",
         "FOX": "cefoxitin", "TET": "tetracycline", "NAL": "nalidixic acid", "GEN": "gentamicin"}
src10 = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv", dtype=str)
src10 = src10.set_index(src10.columns[0])
r10 = raw6[(raw6.evidence == "Laboratory Method") & (raw6.measurement_unit == "mg/L")
           & raw6.genome_id.isin(Xe3.index)].copy()
r10["v"] = pd.to_numeric(r10.measurement_value, errors="coerce")
r10 = r10[r10.v.notna() & (r10.v > 0)]
r10["sg"] = r10.measurement_sign.fillna("").str.strip()
rows10 = []
for d, ab in TEN10.items():
    bp = K.CLSI_R[d]
    q = r10[r10.antibiotic == ab]
    for g, gr in q.groupby("genome_id"):
        if src10.at[g, d] != "MIC" or pd.isna(Ye3.at[g, d]) or gr.v.nunique() > 1:
            continue
        v = float(gr.v.iloc[0]); sg = gr.sg.iloc[0]
        n = 0; x = v
        while x < bp - 1e-9:
            x *= 2; n -= 1
        while x > bp + 1e-9:
            x /= 2; n += 1
        rows10.append((g, d, n + (1 if sg == ">" else 0), int(Ye3.at[g, d]), (g, d) in pos8))
F10 = pd.DataFrame(rows10, columns=["key", "thuoc", "d", "khang", "luat"])
check("BF, o nguon MIC xet duoc", len(F10), 11092)
check("BF, o khang nguon MIC", int((F10.khang == 1).sum()), 1733)
check("BF, o bo sot nguon MIC", int(((F10.khang == 1) & ~F10.luat).sum()), 38)
check("BF, o bao nham nguon MIC", int(((F10.khang == 0) & F10.luat).sum()), 51)
R10 = F10[F10.khang == 1]
check("BF1, o khang o d bang 0", int((R10.d == 0).sum()), 313)
check("BF1, o bo sot o d bang 0", int(((R10.d == 0) & ~R10.luat).sum()), 11)
check("BF2, o bo sot o d tu 1", int(((R10.d >= 1) & ~R10.luat).sum()), 27)
lo10 = R10.groupby("thuoc").d.transform("min")
check("BF ban sua, o khang o bac thap nhat cua chinh thuoc", int((R10.d == lo10).sum()), 313)
co10 = R10[R10.thuoc != "FIS"]
lo2 = co10.groupby("thuoc").d.transform("min")
check("BF ban sua, bo sot o bac thap nhat (bo FIS)", int(((co10.d == lo2) & ~co10.luat).sum()), 6)
check("BF ban sua, o o bac thap nhat (bo FIS)", int((co10.d == lo2).sum()), 126)

# BG
BB10 = pd.read_csv(ERA / "bb_nguong.csv")
g10 = BB10.groupby(["cau", "thoi_ky", "nguong", "nhanh"]).bo_sot.first().unstack("nhanh")
g10["phat"] = g10["khac thoi ky"] - g10["ngau nhien"]
def a10(cau, ng):
    return float(g10.loc[(cau, "cu", ng), "phat"] - g10.loc[(cau, "moi", ng), "phat"])
check("BG, A cua L2 C=1 o nguong 0,5", round(a10("L2 C=1", "0,5"), 4), 0.1108)
check("BG1, A cua L1 C trung thuc o nguong 0,5", round(a10("L1 C trung thuc", "0,5"), 4), -0.0412)
check("BG2, A cua L2 o cat khop nen that", round(a10("L2 C=1", "khop nen that"), 4), 0.0151)
am10 = sum(1 for cau in g10.index.get_level_values(0).unique()
           for ng in ("0,5", "than", "khop nen huan luyen", "khop nen that") if a10(cau, ng) < 0)
check("BG5, so o co A am trong 12 o", am10, 10)
old10b = s10.year.to_numpy() <= 2016
kh10 = (Yi10[K.PRIMARY] > 0).any(axis=1).to_numpy()
kg10 = [tuple(sorted(Xi10.columns[Xi10.loc[i].to_numpy() > 0])) for i in Xi10.index]
kg10 = pd.Series(kg10, index=Xi10.index)
sc = set(kg10[old10b & kh10]); sm = set(kg10[~old10b & kh10])
check("BG4, ti le kieu gene chua tung thay, thoi ky cu",
      round(float(np.mean([kg10[i] not in sm for i in Xi10.index[old10b & kh10]])), 4), 0.2333)
check("BG4, ti le kieu gene chua tung thay, thoi ky moi",
      round(float(np.mean([kg10[i] not in sc for i in Xi10.index[~old10b & kh10]])), 4), 0.2031)

print("=" * 25, "dem thu muoi mot: BH, BI, BJ")
# Duong khac: BH dem bang groupby tren bang dai thay vi transform; BI phan nhom bang merge voi bang
# allele thay vi vong lap; BJ dem hau to bang str.contains thay vi tach tung token.
from scipy.stats import fisher_exact as _fe11   # noqa: E402
# BH, noi bo
rows11 = []
for d in K.PRIMARY:
    c = s10[f"{d}_c"]; m = pd.to_numeric(s10[f"{d}_mic"], errors="coerce")
    ok = c.isin(["R", "S"]) & m.notna() & (m > 0)
    for k in s10.index[ok]:
        rows11.append((k, d, float(m[k]), int(c[k] == "R"), (k, d) in pos10s))
N11 = pd.DataFrame(rows11, columns=["key", "thuoc", "mic", "khang", "luat"])
check("BH, o noi bo co MIC va lop", len(N11), 8078)
check("BH, o khang noi bo", int(N11.khang.sum()), 921)
R11 = N11[N11.khang == 1].copy()
lo11 = R11.groupby("thuoc").mic.min()
R11["thap"] = R11.mic == R11.thuoc.map(lo11)
co11 = [d for d in R11.thuoc.unique() if R11[R11.thuoc == d].thap.nunique() == 2]
q11 = R11[R11.thuoc.isin(co11)]
check("BH1, thuoc noi bo do duoc ca hai nhom", len(co11), 2)
check("BH1, o khang o bac thap nhat (hai thuoc ay)", int(q11.thap.sum()), 6)
check("BH1, o bo sot o bac thap nhat", int((q11.thap & ~q11.luat).sum()), 0)
check("BH1, o bo sot o bac cao hon", int((~q11.thap & ~q11.luat).sum()), 10)
check("BH, thuoc noi bo chi co mot bac khang", int(sum(1 for d in K.PRIMARY if R11[R11.thuoc == d].mic.nunique() == 1)), 5)

# BI
BI11 = pd.read_csv(CAT / "bi_52_o.csv", dtype={"key": str})
check("BI, so o bo sot o bo gen mang allele", len(BI11), 52)
check("BI1, o thuoc nhom lo danh muc", int((BI11.nhom == "1 lo danh muc").sum()), 8)
check("BI2, o thuoc nhom khong allele lien quan", int((BI11.nhom == "3 khong allele lien quan").sum()), 44)
check("BI, so bo gen khac nhau", BI11.key.nunique(), 37)
check("BI5, o o bo gen da co trong danh sach nghi", int(BI11.trong_danh_sach_nghi.sum()), 16)
check("BI, o cua streptomycin", int((BI11.thuoc == "STR").sum()), 15)
# doi chieu: nhom 1 phai la o ma bo gen mang allele cung Class nhung luat khong tinh
B11 = pd.read_csv(CAT / "av_bang_allele.csv")
lop11 = dict(zip(B11.allele, B11.Class.fillna("")))
LOP11 = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
         "TIO": "BETA-LACTAM", "CTX": "BETA-LACTAM", "GEN": "AMINOGLYCOSIDE", "KAN": "AMINOGLYCOSIDE",
         "STR": "AMINOGLYCOSIDE", "NAL": "QUINOLONE", "CHL": "PHENICOL", "FIS": "SULFONAMIDE",
         "SXT": "TRIMETHOPRIM", "TMP": "TRIMETHOPRIM", "AZM": "MACROLIDE", "TET": "TETRACYCLINE"}
n1_11 = sum(1 for r in BI11.itertuples()
            if any(LOP11[r.thuoc] in str(lop11.get(a, "")).upper()
                   for a in (set(al10.get(r.key, "").split()) - {"mdsA", "mdsB"})))
check("BI1 duong khac, o co allele cung Class", n1_11, 8)

# BJ
rc11 = rc8.copy()
rc11["vun"] = rc11.AMR_genotypes.fillna("").str.contains("=PARTIAL")
full11 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
full11["vun"] = full11.AMR_genotypes.fillna("").str.contains("=PARTIAL")
check("BJ, bo gen co loi goi PARTIAL (ca hai cohort)", int(full11.vun.sum()), 395)
check("BJ, bo gen co mdsA", int(full11.AMR_genotypes.fillna("").str.contains("mdsA").sum()), 3681)
vun11 = dict(zip(full11.key, full11.vun))
tr11 = {k: not (set(al10.get(k, "").split()) - {"mdsA", "mdsB"}) for k in Xe3.index}
lab11 = Ye3.reindex(Xe3.index)
for d in MOI8d:
    lab11[d] = pd.to_numeric(AW8[d].reindex(Xe3.index), errors="coerce")
T16b = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
sot11 = pd.Series({k: sum(1 for d in T16b if lab11.at[k, d] == 1 and (k, d) not in pos8) for k in Xe3.index})
nham11 = pd.Series({k: sum(1 for d in T16b if lab11.at[k, d] == 0 and (k, d) in pos8) for k in Xe3.index})
check("BJ, tong o bo sot 16 thuoc (doi chieu dot BA)", int(sot11.sum()), 102)
check("BJ, tong o bao nham 16 thuoc", int(nham11.sum()), 179)
mang11 = pd.Series({k: not tr11[k] for k in Xe3.index})
v11 = pd.Series({k: bool(vun11.get(k, False)) for k in Xe3.index})
m11 = np.array([[int((v11 & (sot11 > 0) & mang11).sum()), int((v11 & (sot11 == 0) & mang11).sum())],
                [int((~v11 & (sot11 > 0) & mang11).sum()), int((~v11 & (sot11 == 0) & mang11).sum())]])
check("BJ1, bo gen vun co o bo sot", int(m11[0, 0]), 6)
check("BJ1, bo gen vun khong o bo sot", int(m11[0, 1]), 306)
check("BJ1, bo gen khong vun co o bo sot", int(m11[1, 0]), 31)
dem_kiem[0] += 1
print(f"{'ok  ' if abs(_fe11(m11)[1] - 0.68006) < 5e-4 else 'SAI '} BJ1, p Fisher: tinh lai "
      f"{_fe11(m11)[1]:.5f} | da bao 0.68006")
if not abs(_fe11(m11)[1] - 0.68006) < 5e-4:
    bad.append("BJ1 p")
kh11 = pd.Series({k: any(lab11.at[k, d] == 1 for d in T16b) for k in Xe3.index})
trong11 = ~mang11
mdsp11 = pd.Series({k: ("mdsA=" in str(x) or "mdsB=" in str(x))
                    for k, x in zip(full11.key, full11.AMR_genotypes)}).reindex(Xe3.index).fillna(False)
check("BJ2, bo gen trong allele co nhan khang", int((trong11 & kh11).sum()), 28)
check("BJ2, bo gen trong allele co mds PARTIAL", int((trong11 & mdsp11).sum()), 10)
check("BJ2, bo gen trong allele vua khang vua co mds PARTIAL", int((trong11 & kh11 & mdsp11).sum()), 0)
ver11 = pd.Series(dict(zip(full11.key, full11.amrfinder_version))).reindex(Xe3.index)
sai11 = (sot11 + nham11) > 0
check("BJ4, bo gen ban 4.2.5 co o sai", int((ver11.eq("4.2.5") & sai11).sum()), 144)
check("BJ4, bo gen ban 4.2.7 co o sai", int((ver11.eq("4.2.7") & sai11).sum()), 29)

print("=" * 25, "dem thu muoi hai: BK, BL, BM")
# Duong khac: BK khop lai tung thuoc va dem cot bang np.flatnonzero thay vi mat na boolean; BL dem o sai
# bang groupby tren bang dai da luu; BM doc lai bang cham va cong tay.
from sklearn.linear_model import LogisticRegression as _LR12   # noqa: E402
import re as _re12   # noqa: E402
band12 = C8.band(Xa8)
TEN12 = np.array([str(g) for g in C8.load()[2]])[band12]
check("BK, so cot accessory sau loc tan suat", len(TEN12), 4073)
toan12 = np.array([str(g) for g in C8.load()[2]])
check("BK, so cot ten co chu bla trong 18.125 cot", int(sum(1 for t in toan12 if "bla" in t.lower())), 1)
j12 = int(np.flatnonzero(toan12 == "blaTEM")[0])
check("BK, so bo gen mang cot blaTEM", int(Xa8[:, j12].sum()), 1)
check("BK, blaTEM co nam trong 4.073 cot loc khong (0 la khong)", int("blaTEM" in set(TEN12.tolist())), 0)
CH12 = pd.read_csv(ERA / "ay_chon_c.csv")
C12 = {r.thuoc: r.C_trung_thuc for r in CH12[(CH12.phat == "l1") & (CH12.thoi_ky == "cu")].itertuples()}
B12 = pd.read_csv(CAT / "av_bang_allele.csv")
th12 = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B12.allele, B12.thuoc)}


def goc12(x):
    return _re12.sub(r"-?\d+$", "", str(x))


M12 = Xa8[:, band12]
nz12, cc12 = {}, set()
for d in K.PRIMARY:
    yv = Y8[d]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int)
    m = _LR12(max_iter=5000, solver="liblinear", penalty="l1", C=float(C12[d]),
              random_state=0).fit(M12[np.flatnonzero(ok)], y[np.flatnonzero(ok)])
    w = m.coef_[0]
    nz12[d] = int(np.flatnonzero(w).size)
    al = {a for a, t in th12.items() if d in t}
    g_ = {goc12(a) for a in al}
    for t in TEN12[np.flatnonzero(w > 0)]:
        if t in al or goc12(t) in g_:
            cc12.add(t)
for d, want in (("AMP", 139), ("AUG", 85), ("AXO", 73), ("CHL", 77), ("FIS", 120), ("FOX", 60), ("TET", 168)):
    check(f"BK, so cot khac 0 cua L1, {d}", nz12[d], want)
check("BK5, so cot co che khac nhau L1 chon voi he so duong", len(cc12), 6)
check("BK5, dung la sau cot ay", int(cc12 == {"floR", "sul1", "sul2", "tet(A)", "tet(B)", "tet(G)"}), 1)

# BL
BL12 = pd.read_csv(CAT / "bl_giu_serovar.csv")
BL12["sai"] = BL12.FN + BL12.FP
g12 = BL12.groupby("moc").sai.sum()
for moc, want in (("danh muc may", 157), ("sua cong blaFOX", 158), ("mo hinh L2", 257),
                  ("mo hinh L1", 268), ("danh muc goc", 501)):
    check(f"BL, o sai gop, {moc}", int(g12[moc]), want)
check("BL, so vong giu serovar", BL12.serovar.nunique(), 8)
check("BL, o co nhan gop moi moc", int(BL12[BL12.moc == "danh muc may"].n.sum()), 15966)
hd = BL12[(BL12.serovar == "Heidelberg")].groupby("moc").sai.sum()
check("BL, Heidelberg, o sai cua mo hinh L1", int(hd["mo hinh L1"]), 87)
check("BL, Heidelberg, o sai cua danh muc may", int(hd["danh muc may"]), 16)

# BM
BM12 = pd.read_csv(ERA / "bm_cham.csv")
BM12["sai"] = BM12.FN + BM12.FP
q12 = BM12[BM12.nhanh != "AP"].groupby(["nhanh", "thoi_ky", "cach"]).sai.sum()
check("BM1, luat mot minh, vuot thoi ky, thoi ky cu", int(q12[("khac thoi ky", "cu", "1 luat mot minh")]), 34)
check("BM1, cong diem, vuot thoi ky, thoi ky cu", int(q12[("khac thoi ky", "cu", "2 cong diem")]), 34)
check("BM, luat mot minh, vuot thoi ky, thoi ky moi", int(q12[("khac thoi ky", "moi", "1 luat mot minh")]), 15)
check("BM, cong diem, vuot thoi ky, thoi ky moi", int(q12[("khac thoi ky", "moi", "2 cong diem")]), 25)
HS12 = pd.read_csv(ERA / "bm_he_so.csv")
check("BM6, so lan he so cot luat lon nhat (thoi ky cu)", int(HS12[HS12.thoi_ky == "cu"].luat_lon_nhat.sum()), 7)
check("BM6, so lan gop ca hai thoi ky", int(HS12.luat_lon_nhat.sum()), 13)

print("=" * 25, "dem thu muoi ba: BN, BO, BP")
# Duong khac: BN doc lai bang da luu va cong tay; BO dem bang groupby tren bang dai; BP dung lai bang
# allele va dem bang tap hop thay vi vong lap tung o.
BN13 = pd.read_csv(ERA / "bn_bon_khong_gian.csv")
BL4 = ["AMP", "AUG", "AXO", "FOX"]; DC3 = ["CHL", "FIS", "TET"]


def phat13(kg, phat_, cols, e):
    q = BN13[(BN13.kg == kg) & (BN13.phat == phat_) & BN13.thuoc.isin(cols) & (BN13.thoi_ky == e)]
    return round(float((q.FN_kt.sum() - q.FN_nn.sum()) / max(q.R.sum(), 1)), 4)


check("BN1, muc phat bon thuoc beta lactam, (a) accessory, L2, thoi ky cu",
      phat13("(a) accessory", "l2", BL4, "cu"), 0.1754)
check("BN1, cung the o (c) accessory cong bla", phat13("(c) accessory cong bla", "l2", BL4, "cu"), 0.1754)
check("BN2, muc phat bon thuoc o (b) ho gene 30", phat13("(b) ho gene 30", "l2", BL4, "cu"), 0.0)
check("BN2, muc phat bon thuoc o (d) ho gene bo bla", phat13("(d) ho gene bo bla", "l2", BL4, "cu"), 0.0409)
check("BN4, muc phat ba thuoc doi chung, (a)", phat13("(a) accessory", "l2", DC3, "cu"), 0.0785)
check("BN4, muc phat ba thuoc doi chung, (c)", phat13("(c) accessory cong bla", "l2", DC3, "cu"), 0.0785)
check("BN, muc phat gop bay thuoc, (a), L2, thoi ky cu", phat13("(a) accessory", "l2", K.PRIMARY, "cu"), 0.1186)
check("BN, muc phat gop bay thuoc, (b), L2, thoi ky cu", phat13("(b) ho gene 30", "l2", K.PRIMARY, "cu"), 0.0)
HS13 = pd.read_csv(ERA / "bn_he_so_bla.csv")
q13 = HS13[(HS13.phat == "l1") & (HS13.thoi_ky == "cu") & HS13.thuoc.isin(BL4)]
check("BN3, so thuoc beta lactam ma L1 chon cot bla voi he so duong", int((q13.bla_duong > 0).sum()), 4)

# BO
BO13 = pd.read_csv(CAT / "bo_thoi_ky_ngoai.csv")
BO13["sai"] = BO13.FN + BO13.FP
gm = BO13[BO13.moc == "danh muc may"].groupby("thoi_ky").sai.sum()
check("BO2, o sai cua danh muc may, thoi ky cu", int(gm["cu"]), 122)
check("BO2, o sai cua danh muc may, thoi ky moi", int(gm["moi"]), 34)
gk = BO13[(BO13.moc == "mo hinh L2 C=1") & (BO13.nhanh == "khac thoi ky")].groupby("thoi_ky").sai.sum()
check("BO2, o sai cua mo hinh L2 C=1 vuot thoi ky, thoi ky cu", int(gk["cu"]), 180)
check("BO2, o sai cua mo hinh L2 C=1 vuot thoi ky, thoi ky moi", int(gk["moi"]), 43)


def phat_bo(moc, e):
    q = BO13[(BO13.moc == moc) & (BO13.thoi_ky == e)]
    a = q[q.nhanh == "khac thoi ky"]; b = q[q.nhanh == "ngau nhien"]
    return round(float(a.FN.sum() / a.R.sum() - b.FN.sum() / b.R.sum()), 4)


check("BO1, muc phat mo hinh L2 C=1, thoi ky cu", phat_bo("mo hinh L2 C=1", "cu"), 0.0245)
check("BO3, muc phat lon nhat trong sau o",
      round(max(abs(phat_bo(m, e)) for m in BO13.moc.unique() if m != "danh muc may"
                for e in ("cu", "moi")), 4), 0.0307)

# BP
BP13 = pd.read_csv(CAT / "bp_v1_v2.csv").set_index("thuoc")
check("BP2, o bo sot spectinomycin, v1", int(BP13.at["SPT", "FN_v1"]), 16)
check("BP2, o bo sot spectinomycin, v2", int(BP13.at["SPT", "FN_v2"]), 0)
check("BP1, o bao nham spectinomycin, v2", int(BP13.at["SPT", "FP_v2"]), 0)
check("BP3, o bao nham azithromycin, v1", int(BP13.at["AZM", "FP_v1"]), 7)
check("BP3, o bao nham azithromycin, v2", int(BP13.at["AZM", "FP_v2"]), 4)
check("BP6, o sai streptomycin khong doi", int(BP13.at["STR", "sai_v2"] - BP13.at["STR", "sai_v1"]), 0)
T16b = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
check("BP4, o sai gop muoi sau thuoc, v1", int(BP13.loc[T16b].sai_v1.sum()), 281)
check("BP4, o sai gop muoi sau thuoc, v2", int(BP13.loc[T16b].sai_v2.sum()), 278)
check("BP, o sai gop muoi bay thuoc (cong SPT), v2 tru v1",
      int(BP13.sai_v2.sum() - BP13.sai_v1.sum()), -19)
# doi chieu: so bo gen mang aadA trong cac o co nhan SPT
spt13 = pd.to_numeric(AW8["SPT"].reindex(Xe3.index), errors="coerce").dropna()
aad13 = sum(1 for k in spt13.index
            if any(_re8.sub(r"-?\d+$", "", a) in ("aadA", "ant(3'')") for a in al10.get(k, "").split()))
check("BP, bo gen co nhan SPT ma mang aadA hoac ant(3'')", aad13, 16)
check("BP, trong so ay, so bo khang", int(spt13[[k for k in spt13.index
      if any(_re8.sub(r"-?\d+$", "", a) in ("aadA", "ant(3'')") for a in al10.get(k, "").split())]].sum()), 16)

print("=" * 25, "dem thu muoi bon: BQ, BR, BS")
# Duong khac: X2 bang sklearn pairwise_distances (xac_minh_bq dung tich ma tran); cho cat bang nhau bang hang
# (scipy rankdata) thay cho sap xep; Platt bang scipy minimize thay cho sklearn; ti le EM bang cuc dai hoa
# truc tiep ham hop ly thay cho lap diem bat dong; nhanh ngau nhien cua dot Y khop lai tu dau.
from scipy.stats import rankdata as _rk14            # noqa: E402
from scipy.optimize import minimize as _mn14, minimize_scalar as _ms14  # noqa: E402
from sklearn.metrics import pairwise_distances as _pd14  # noqa: E402
from sklearn.linear_model import LogisticRegression as _LR14  # noqa: E402
import common as C14                                  # noqa: E402

s14, Xa14, _ = C14.load()
_, Y14, _, _ = K.load_internal()
Y14 = Y14.reindex(s14.index)
old14 = s14.year.values <= 2016
M14 = Xa14[:, C14.band(Xa14)]
D14 = _pd14(M14.astype(bool), metric="jaccard")


def lab14(d):
    yv = Y14[d]; ok = yv.notna().to_numpy()
    return ok, np.where(ok, yv.to_numpy(), 0).astype(int)


def goi14(p, t, k):
    """ky vong bo sot va bao nham khi goi dung k diem cao nhat, nhom hoa chia deu (tinh qua hang)"""
    hi = _rk14(-p, method="max"); lo = _rk14(-p, method="min")
    pc = np.where(hi <= k, 1.0, np.where(lo > k, 0.0, (k - (lo - 1)) / (hi - lo + 1)))
    return float(t.sum() - pc[t].sum()), float(pc[~t].sum())


KT14 = {}
for d in K.PRIMARY:
    ok, y = lab14(d)
    for e, m_ in (("cu", old14), ("moi", ~old14)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        KT14[(d, e)] = (te, tr, y, _LR14(C=1.0, max_iter=3000).fit(M14[tr], y[tr]).predict_proba(M14[te])[:, 1])

# BQ V1: X2 theo hai cach loai tru
x2g = {"cu": [], "moi": []}; x2s = {"cu": [], "moi": []}
for (d, e), (te, tr, y, p) in KT14.items():
    t = y[te] == 1
    miss = te[t & (p < .5)]; hit = te[t & (p >= .5)]
    if len(miss) < 3 or len(hit) < 3:
        continue
    rs = np.concatenate([miss, hit])
    x2g[e].append(np.median(D14[np.ix_(miss, hit)].min(1)) / np.median(D14[np.ix_(hit, miss)].min(1)))
    sub = D14[np.ix_(rs, rs)].copy(); np.fill_diagonal(sub, np.inf); nn_ = sub.min(1)
    x2s[e].append(np.median(nn_[:len(miss)]) / np.median(nn_[len(miss):]))
check("BQ V1, X2 cach ban goc (bo ca nhom), thoi ky cu", round(float(np.mean(x2g["cu"])), 3), 0.791)
check("BQ V1, X2 cach ban goc, thoi ky moi", round(float(np.mean(x2g["moi"])), 3), 0.897)
check("BQ V1, X2 bo chinh no, thoi ky cu", round(float(np.mean(x2s["cu"])), 3), 2.223)
check("BQ V1, X2 bo chinh no, thoi ky moi", round(float(np.mean(x2s["moi"])), 3), 2.420)

# BQ V3: nhanh ngau nhien cua dot Y (hat 20261208, mot lan rut), khop lai tu dau
g14 = np.random.default_rng(20261208)
fn05n = fnqk = fnqn = 0
for d in K.PRIMARY:
    ok, y = lab14(d)
    idx = np.where(ok)[0]; perm = g14.permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        tef = perm[f_::5]; trf = np.setdiff1d(idx, tef)
        pr[tef] = _LR14(C=1.0, max_iter=3000).fit(M14[trf], y[trf]).predict_proba(M14[tef])[:, 1]
    te, tr, y_, p = KT14[(d, "cu")]; t = y[te] == 1; R_ = int(t.sum())
    fn05n += int((t & (pr[te] < .5)).sum())
    fnqk += goi14(p, t, R_)[0]; fnqn += goi14(pr[te], t, R_)[0]
check("BQ V3, nhanh ngau nhien cua Y o 0,5, bo sot thoi ky cu", fn05n, 61)
check("BQ V3, nhanh vuot thoi ky cat o phan vi ti le that, bo sot", round(fnqk, 4), 60)
check("BQ V3, nhanh ngau nhien CUNG cat o phan vi, bo sot (kiem toan vien: 47)", round(fnqn, 4), 47)
V35 = pd.read_csv(ROOT / "results/gr1_audit_20261208/bq_v3v5_hat.csv")
for e, w_both, w_tong in (("cu", 0.0295, 40.6), ("moi", 0.0256, 46.2)):
    q = V35[V35.thoi_ky == e]
    hs = [q[q.hat == h] for h in sorted(q.hat.unique())]
    both = np.mean([(h.FNkq.sum() - h.FNnq.sum()) / h.R.sum() for h in hs])
    tong = np.mean([(h.FNk.sum() + h.FPk.sum()) - (h.FNn.sum() + h.FPn.sum()) for h in hs])
    check(f"BQ V3, hai ve cung cat phan vi, tb 10 hat, thoi ky {e}", round(float(both), 4), w_both)
    check(f"BQ V5, thua tong loi o 0,5, tb 10 hat, thoi ky {e}", round(float(tong), 1), w_tong)


def logit14(p):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    return np.log(p / (1 - p))


def platt14(z, y):
    # cung phat rat nho nhu sklearn C = 1e6 (chi tren he so goc, khong tren he so chan), de o bi tach hoan
    # toan (FOX kiem moi) khong chay ra vo cung
    r = _mn14(lambda w: float(np.sum(np.logaddexp(0, w[0] * z + w[1]) - y * (w[0] * z + w[1]))) + 0.5e-6 * w[0] ** 2,
              x0=np.array([1.0, 0.0]), method="BFGS", options={"gtol": 1e-10})
    return r.x


def em14(p0, pi0):
    def nll(pi):
        return -float(np.sum(np.log(pi / pi0 * p0 + (1 - pi) / (1 - pi0) * (1 - p0) + 1e-300)))
    return float(_ms14(nll, bounds=(1e-9, 1 - 1e-9), method="bounded", options={"xatol": 1e-12}).x)


# BQ V4: EM sau Platt, cat o phan vi (L2 lbfgs mac dinh, noi bo)
v4 = {"cu": [0, 0], "moi": [0, 0]}
for (d, e), (te, tr, y, p) in KT14.items():
    perm = np.random.default_rng(7).permutation(tr); pcv = np.full(len(y), np.nan)
    for f_ in range(5):
        vt = perm[f_::5]; vtr = np.setdiff1d(tr, vt)
        pcv[vt] = _LR14(C=1.0, max_iter=3000).fit(M14[vtr], y[vtr]).predict_proba(M14[vt])[:, 1]
    a_, b_ = platt14(logit14(pcv[tr]), y[tr])
    pc = 1 / (1 + np.exp(-(a_ * logit14(p) + b_)))
    pi_ = em14(pc, float(y[tr].mean()))
    fn_, fp_ = goi14(p, y[te] == 1, int(round(len(te) * pi_)))
    v4[e][0] += fn_; v4[e][1] += fp_
check("BQ V4, EM sau Platt, bo sot thoi ky cu", round(v4["cu"][0], 4), 72, tol=1)
check("BQ V4, EM sau Platt, bao nham thoi ky cu", round(v4["cu"][1], 4), 40, tol=1)
check("BQ V4, EM sau Platt, bo sot thoi ky moi", round(v4["moi"][0], 4), 61, tol=1)
check("BQ V4, EM sau Platt, bao nham thoi ky moi", round(v4["moi"][1], 4), 171, tol=1)

# BQ V7: so hoc tren ay_luoi.csv bang vong lap tay
AY14 = pd.read_csv(ERA / "ay_luoi.csv")
for ph, c, e, w in (("l2", 1.0, "cu", 43.0), ("l2", 1.0, "moi", 40.8), ("l1", 3.0, "cu", -2.8), ("l1", 3.0, "moi", 50.8)):
    tot = 0.0
    for _, r in AY14[(AY14.phat == ph) & (AY14.C == c) & (AY14.thoi_ky == e)].iterrows():
        nn_ = np.mean([r[f"FN_nn_{h}"] + r[f"FP_nn_{h}"] for h in ("20261208", "1", "2", "3", "4")])
        tot += r.FN_kt + r.FP_kt - nn_
    check(f"BQ V7, thua tong loi, {ph} C={c:g}, thoi ky {e}", round(tot, 1), w)

# BR: tinh lai tu diem da luu, bang hang
L14 = pd.read_pickle(ERA / "br_diem.pkl")
br14 = {}
for r in L14:
    t = r["y_te"] == 1; R_ = int(t.sum()); key = (r["cau_hinh"], r["thoi_ky"])
    a = br14.setdefault(key, np.zeros(5))
    a += [R_, goi14(r["pk"], t, R_)[0], goi14(r["pn"], t, R_)[0], int((t & (r["pk"] < .5)).sum()),
          int((t & (r["pn"] < .5)).sum())]
L1i14 = "noi bo, accessory, L1 chon C"
for key, w in (((L1i14, "cu"), 0.0), ((L1i14, "moi"), 0.0650), (("ngoai, 30 cot, L2 C=1", "cu"), 0.0090),
               (("ngoai, 30 cot, L2 C=1", "moi"), 0.0058), (("ngoai, 30 cot, L1 chon C", "cu"), 0.0165),
               (("ngoai, 30 cot, L1 chon C", "moi"), 0.0012)):
    a = br14[key]
    check(f"BR, muc phat o cho cat bang nhau, {key[0]}, {key[1]}", round(float((a[1] - a[2]) / a[0]), 4), w)
check("BR, L1 noi bo, chieu moi, bo sot vuot thoi ky o cho cat bang nhau", round(float(br14[(L1i14, "moi")][1]), 4), 65)
check("BR, L1 noi bo, chieu moi, bo sot chia ngau nhien o cho cat bang nhau", round(float(br14[(L1i14, "moi")][2]), 4), 32)
check("BR, L1 noi bo, bo sot o 0,5 vuot thoi ky, cu cong moi (BN: 51 va 73)",
      int(br14[(L1i14, "cu")][3] + br14[(L1i14, "moi")][3]), 124)

# BS: Platt bang scipy, EM bang cuc dai hoa ham hop ly, cat bang hang
bs14 = {}
for r in L14:
    t = r["y_te"] == 1; pk = r["pk"]; ytr = r["y_tr"]; z = logit14(r["pcv"]); n = len(t); pi0 = float(ytr.mean())
    if np.std(z) < 1e-9:
        pc = np.full(n, pi0)
    else:
        a_, b_ = platt14(z, ytr); pc = 1 / (1 + np.exp(-(a_ * logit14(pk) + b_)))
    pi_ = em14(pc, pi0)
    fnp, fpp = goi14(pk, t, int(round(n * pi_)))
    fnt, fpt = goi14(pk, t, int(t.sum()))
    a = bs14.setdefault(r["cau_hinh"], np.zeros(6))
    a += [int((t & (pk < .5)).sum()) + int((~t & (pk >= .5)).sum()), fnp + fpp, fnt + fpt,
          abs(pi_ - t.mean()), abs(pi0 - t.mean()), 1]
for ch, w05, wpl, wth in ((L1i14, 183, 232.0, 206.0), ("ngoai, 30 cot, L2 C=1", 223, 237.4, 230.8),
                          ("ngoai, 30 cot, L1 chon C", 222, 244.4, 266.3)):
    a = bs14[ch]
    check(f"BS, tong loi o 0,5, {ch}", int(a[0]), w05)
    check(f"BS, tong loi sau EM Platt, {ch}", round(float(a[1]), 1), wpl, tol=0.06)
    check(f"BS, tong loi o ti le that, {ch}", round(float(a[2]), 1), wth, tol=0.06)
    check(f"BS4, EM Platt gan ti le that hon ti le huan luyen (trung binh qua o), {ch}", int(a[3] < a[4]), 1)

print("=" * 25, "dem thu muoi lam: BT, BU, BV")
# Duong khac: luat dung danh muc sua viet tay cua tep nay (cat_sua) thay cho K.revise; khong gian (e) cua BT
# khop lai tu dau cho CHL, FIS, TET chieu xuoi va cham bang hang; ti phan o luat bat duoc tinh tu diem da luu
# cua dot BR (khong qua part_bt); BU dem luat tung nam truc tiep va khop lai cua so dau; BV doc thang tep GCN.
Xf15, _, _, _ = K.load_internal()
Xf15 = Xf15.reindex(s14.index)
F15 = Xf15.to_numpy().astype(float)


def luat15(d):
    cols = [f for f in cat_sua[d] if f in Xf15.columns]
    return (Xf15[cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(Xf15), bool)


def fit15(X, c, tr, y):
    return _LR14(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


BT15 = pd.read_csv(ERA / "bt_ba_khong_gian.csv")
XE15 = np.column_stack([M14, F15])
fk = fn_ = 0.0; Rt = 0; duong15 = []
for d in ("CHL", "FIS", "TET"):
    ok, y = lab14(d)
    idx = np.where(ok)[0]; te = np.where(ok & ~old14)[0]; tr = np.where(ok & old14)[0]
    c = float(BT15[(BT15.khong_gian == "(e) accessory cong 30 ho") & (BT15.thuoc == d) & (BT15.thoi_ky == "moi")].C.iloc[0])
    m = fit15(XE15, c, tr, y); pk = m.predict_proba(XE15[te])[:, 1]
    acc = []
    for h in (20261208, 1, 2):
        perm = np.random.default_rng(h).permutation(idx); pr = np.full(len(y), np.nan)
        for f_ in range(5):
            tef = perm[f_::5]
            pr[tef] = fit15(XE15, c, np.setdiff1d(idx, tef), y).predict_proba(XE15[tef])[:, 1]
        acc.append(pr[te])
    t = y[te] == 1; R_ = int(t.sum()); Rt += R_
    fk += goi14(pk, t, R_)[0]; fn_ += goi14(np.mean(acc, axis=0), t, R_)[0]
    j = list(Xf15.columns).index({"CHL": "floR", "FIS": "sul", "TET": "tet"}[d])
    duong15.append(m.coef_[0][M14.shape[1] + j] > 0)
check("BT1, khong gian (e), CHL FIS TET chieu xuoi, bo sot vuot thoi ky o cho cat bang nhau", round(fk, 1), 7.9)
check("BT1, cung o ay, bo sot chia ngau nhien", round(fn_, 1), 8.0)
check("BT1, muc phat", round((fk - fn_) / Rt, 4), -0.0005)
check("BT4, floR, sul, tet co he so duong khi hoc tren thoi ky cu", int(all(duong15)), 1)

L15 = pd.read_pickle(ERA / "br_diem.pkl")
mk = mkl = mn = mnl = 0.0
for r in L15:
    if not r["cau_hinh"].startswith("noi bo") or r["thoi_ky"] != "moi":
        continue
    d = r["thuoc"]; ok, y = lab14(d); te = np.where(ok & ~old14)[0]
    assert (y[te] == r["y_te"]).all()
    t = r["y_te"] == 1; R_ = int(t.sum()); lb = luat15(d)[te]
    for p, nm in ((r["pk"], "k"), (r["pn"], "n")):
        hi = _rk14(-p, method="max"); lo = _rk14(-p, method="min")
        pc = np.where(hi <= R_, 1.0, np.where(lo > R_, 0.0, (R_ - (lo - 1)) / (hi - lo + 1)))
        miss = (1 - pc) * t
        if nm == "k":
            mk += miss.sum(); mkl += (miss * lb).sum()
        else:
            mn += miss.sum(); mnl += (miss * lb).sum()
check("BT3, o bo sot vuot thoi ky ma luat bat duoc", round(mkl, 1), 56.0)
check("BT3, tren tong o bo sot vuot thoi ky", round(mk, 1), 65.0)
check("BT3, o bo sot chia ngau nhien ma luat bat duoc", round(mnl, 1), 23.0)

BU15 = pd.read_csv(ERA / "bu_goc_lan.csv")
yr15 = s14.year.to_numpy()
for nam, w in ((2017, 1), (2018, 1), (2019, 7), (2020, 0), (2021, 0), (2022, 0)):
    fnl = 0
    for d in K.PRIMARY:
        ok, y = lab14(d); m_ = ok & (yr15 == nam)
        fnl += int(((y == 1) & m_ & ~luat15(d)).sum())
    check(f"BU, luat bo sot nam {nam}", fnl, w)
fl1 = fl2 = 0
for d in K.PRIMARY:
    ok, y = lab14(d); te = np.where(ok & (yr15 == 2017))[0]; tr = np.where(ok & (yr15 <= 2016))[0]
    c = float(BU15[(BU15.nam_kiem == 2017) & (BU15.thuoc == d)].C_l1.iloc[0])
    p1 = fit15(M14, c, tr, y).predict_proba(M14[te])[:, 1]
    p2 = _LR14(max_iter=5000, solver="liblinear", penalty="l2", C=1.0, random_state=0).fit(M14[tr], y[tr]).predict_proba(M14[te])[:, 1]
    t = y[te] == 1
    fl1 += int((t & (p1 < .5)).sum()); fl2 += int((t & (p2 < .5)).sum())
check("BU, cua so toi 2016, L1 bo sot o 0,5 nam 2017", fl1, 13)
check("BU, cua so toi 2016, L2 bo sot o 0,5 nam 2017", fl2, 9)
tot_a = tot_b = tot_r = 0.0
for _, r in BU15.iterrows():
    tot_a += r.FNq_l1_lan; tot_b += r.FNq_l1_nn; tot_r += r.R
check("BU2, phat L1 o cho cat bang nhau gop sau nam", round((tot_a - tot_b) / tot_r, 4), 0.0305)
check("BU, L1 bo sot o 0,5 gop sau nam", int(BU15.FN_l1.sum()), 64)

gcn15 = {"luat": 0, "gcn": 0.0, "l1": 0.0}
l1map = {}
for r in L15:
    if r["cau_hinh"].startswith("noi bo"):
        d = r["thuoc"]; ok, y = lab14(d); m_ = old14 if r["thoi_ky"] == "cu" else ~old14
        l1map.setdefault(d, {}).update(dict(zip(s14.index[np.where(ok & m_)[0]], r["pn"])))
for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv", dtype={"genome_id": str})
    lab = Y14[d].reindex(g.genome_id).to_numpy(); keep = ~np.isnan(lab.astype(float))
    ids = g.genome_id.to_numpy()[keep]; t = lab[keep] == 1
    lb = pd.Series(luat15(d), index=s14.index).reindex(ids).to_numpy(); k = int(lb.sum())
    gcn15["luat"] += int((t & ~lb).sum())
    gcn15["gcn"] += goi14(g.probability.to_numpy()[keep], t, k)[0]
    gcn15["l1"] += goi14(np.array([l1map[d][i] for i in ids]), t, k)[0]
check("BV, 234 bo gen, luat bo sot gop nam thuoc", gcn15["luat"], 5)
check("BV2, GCN o ngan sach cua luat bo sot", round(gcn15["gcn"], 1), 59.0)
check("BV4, L1 o ngan sach cua luat bo sot", round(gcn15["l1"], 1), 7.0)
for thu, nm, w_l, w_g in (("gcn_train_moi_kiem_cu", "thoi ky cu", 15, 134.0), ("gcn_train_cu_kiem_moi", "thoi ky moi", 7, 220.0)):
    fl = 0; fg = 0.0
    for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
        g = pd.read_csv(ERA / thu / f"classification_{d}_test_predictions.csv", dtype={"genome_id": str})
        lab = Y14[d].reindex(g.genome_id).to_numpy(); keep = ~np.isnan(lab.astype(float))
        t = lab[keep] == 1
        lb = pd.Series(luat15(d), index=s14.index).reindex(g.genome_id.to_numpy()[keep]).to_numpy()
        fl += int((t & ~lb).sum()); fg += goi14(g.probability.to_numpy()[keep], t, int(lb.sum()))[0]
    check(f"BV3, tron {nm}, luat bo sot", fl, w_l)
    check(f"BV3, tron {nm}, GCN o ngan sach cua luat bo sot", round(fg, 1), w_g)

print("=" * 25, "dem thu muoi sau: BW, BX, BY")
# Duong khac: dien tich ROC tinh bang thong ke Mann Whitney qua hang (khong qua sklearn); doi chung dong dung lai
# bang numpy; dem nut co ten gene khang doc thang tep anh xa; Mantel Haenszel viet tay tren bang cheo pandas; ti so
# chuong dem lai voi danh muc sua viet tay cua tep nay.
import json as _js16                                   # noqa: E402


def auc16(y, sc):
    r = _rk14(sc, method="average"); n1 = int(y.sum()); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


G16 = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=True)
SP16 = _js16.load(open(ROOT / "data/gr1_gcn/splits.json"))
gen16 = G16["genomes"]; dr16 = list(G16["drugs"]); k30016 = s14.k300.reindex(gen16).to_numpy()
ag = []; al = []
for j, d in enumerate(dr16):
    y = G16["y"][:, j].astype(int); te = np.array(SP16[d]["test"]); tr = np.array(SP16[d]["train"] + SP16[d]["val"])
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").set_index("genome_id")
    ag.append(auc16(y[te], g.probability.reindex(gen16[te]).to_numpy()))
    cl, inv = np.unique(k30016[tr], return_inverse=True)
    ssum = np.bincount(inv, weights=y[tr]); scnt = np.bincount(inv); p0 = y[tr].mean()
    rate = dict(zip(cl, (ssum + p0) / (scnt + 1)))
    al.append(auc16(y[te], np.array([rate.get(c, p0) for c in k30016[te]])))
check("BW, dien tich ROC trung binh cua GCN da cong bo", round(float(np.mean(ag)), 4), 0.758)
check("BW2, doi chung dong k300, trung binh", round(float(np.mean(al)), 4), 0.8718)
check("BW2, so thuoc dong hon GCN", int(sum(a > b for a, b in zip(al, ag))), 5)
BW16 = pd.read_csv(ERA / "bw_nguon_thu_tu.csv")
check("BW1, S5 trung binh", round(float(BW16.S5.mean()), 4), 0.7412)
check("BW4, accessory tru nut co dinh danh", round(float(BW16.accessory.mean() - BW16.nut_dinh_danh.mean()), 4), 0.0801)
mp16 = pd.read_csv(ROOT / "data/gr1_gcn/gene_protein_mapping.csv")
acc16 = mp16[mp16.status == "accepted"].feature
khang16 = acc16[acc16.str.match(r"^(bla|tet|sul|floR|cat|cml|aad|aph|ant|aac|str|dfr|qnr|mph|erm|mcr|fos)", case=False)]
check("BW, so cot ten gene khang la nut cua do thi GCN", int(len(khang16)), 3)
check("BW, so protein nut", int(mp16[mp16.status == "accepted"].string_id.nunique()), 810)

BX16 = pd.read_csv(CAT / "bx_theo_serovar.csv")
num16 = den16 = 0.0
for sv_, g in BX16.groupby("serovar"):
    a7 = g[g.ban == "4.2.7"]; a5 = g[g.ban == "4.2.5"]
    if a7.empty or a5.empty or int(a7.bo_gen.iloc[0]) == 0:
        continue
    a = int(a7.co_o_sai.iloc[0]); b = int(a7.bo_gen.iloc[0]) - a
    c = int(a5.co_o_sai.iloc[0]); d_ = int(a5.bo_gen.iloc[0]) - c; n = a + b + c + d_
    num16 += a * d_ / n; den16 += b * c / n
check("BX1, Mantel Haenszel theo serovar (tinh lai tu bang serovar)", round(num16 / den16, 3), 1.715)
for v, w in (("4.2.5", 0.5983), ("4.2.7", 0.8571)):
    q = BX16[BX16.ban == v]
    check(f"BX2, ti phan bao nham trong o sai, {v}", round(float(q.bao_nham.sum() / (q.bao_nham.sum() + q.bo_sot.sum())), 4), w)
wsum = dsum = 0.0
for sv_, g in BX16.groupby("serovar"):
    a7 = g[g.ban == "4.2.7"]; a5 = g[g.ban == "4.2.5"]
    if a7.empty or a5.empty or int(a7.bo_gen.iloc[0]) == 0 or int(a5.bo_gen.iloc[0]) == 0:
        continue
    w = int(a7.bo_gen.iloc[0]); wsum += w; dsum += w * (float(a7.allele_tb.iloc[0]) - float(a5.allele_tb.iloc[0]))
check("BX4, chenh so allele phan tang theo serovar", round(dsum / wsum, 3), 0.198, tol=0.0015)

by16 = {}
for r in L15:
    if not r["cau_hinh"].startswith("noi bo"):
        continue
    d = r["thuoc"]; e = r["thoi_ky"]; ok, y = lab14(d); m_ = old14 if e == "cu" else ~old14
    te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]; lb = luat15(d)
    a = by16.setdefault(e, np.zeros(4))
    a += [int(((r["pcv"] >= .5) != lb[tr]).sum()), len(tr), int(((r["pk"] >= .5) != lb[te]).sum()), len(te)]
for e, w in (("moi", 1.627), ("cu", 0.660)):
    a = by16[e]
    check(f"BY, ti so chuong khong gian (a), thoi ky kiem {e}", round(float((a[2] / a[3]) / (a[0] / a[1])), 3), w, tol=0.0015)
BYc = pd.read_csv(ERA / "by_chuong_bao.csv")
qe = BYc[(BYc.khong_gian == "(e)") & (BYc.thoi_ky == "moi")]
check("BY2, ti so chuong khong gian (e) chieu xuoi", round(float((qe.bd_trien_khai.sum() / qe.n_te.sum()) / (qe.bd_nen.sum() / qe.n_tr.sum())), 3), 1.033, tol=0.0015)

print("=" * 25, "dem thu muoi bay: BZ, CA, CB")
# Duong khac: dien tich ROC trong cum tinh bang hang trong tung cum (Mann Whitney), khong qua phep tru cap; eta binh
# phuong qua groupby; CA khop lai mot cua so bang ham cua tep nay; CB dem loi cua luat bang danh muc sua viet tay.
k150_16 = s14.k150.reindex(gen16).to_numpy()
hon17 = cap17 = 0.0; eta17 = []
for j, d in enumerate(dr16):
    y = G16["y"][:, j].astype(int); te = np.array(SP16[d]["test"])
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").set_index("genome_id")
    sc = g.probability.reindex(gen16[te]).to_numpy(); yy = y[te]; cl = k150_16[te]
    for k in np.unique(cl):
        m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
        if n1 and n0:
            r = _rk14(sc[m], method="average")
            hon17 += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; cap17 += n1 * n0
    df = pd.DataFrame({"c": cl, "s": sc}); df = df[df.groupby("c").c.transform("size") >= 2]
    eta17.append(float(df.groupby("c").s.transform("mean").sub(df.s.mean()).pow(2).sum() / df.s.sub(df.s.mean()).pow(2).sum()))
check("BZ1, dien tich ROC trong cum k150 cua GCN", round(hon17 / cap17, 4), 0.3972)
check("BZ1, so cap trong cum", int(cap17), 1872)
check("BZ4, eta binh phuong trung binh cua diem GCN theo cum", round(float(np.mean(eta17)), 4), 0.6044)

CA17 = pd.read_csv(ERA / "ca_goc_lan_ho_gene.csv")
fb = 0
for d in K.PRIMARY:
    ok, y = lab14(d); te = np.where(ok & (yr15 == 2017))[0]; tr = np.where(ok & (yr15 <= 2016))[0]
    c = float(CA17[(CA17.nam_kiem == 2017) & (CA17.thuoc == d)]["C(b)"].iloc[0])
    p = fit15(F15, c, tr, y).predict_proba(F15[te])[:, 1]
    fb += int(((y[te] == 1) & (p < .5)).sum())
check("CA, khong gian (b), cua so toi 2016, bo sot nam 2017", fb, 4)
check("CA1, khong gian (b) bo sot gop sau nam", int(CA17["FN(b)"].sum()), 16)
check("CA2, khong gian (e) bo sot gop sau nam", int(CA17["FN(e)"].sum()), 23)
check("CA3, phat (e) o cho cat bang nhau gop sau nam",
      round(float((CA17["FNq(e)_lan"].sum() - CA17["FNq(e)_nn"].sum()) / CA17.R.sum()), 4), 0.0049)

CB17 = pd.read_csv(CAT / "cb_chuong_serovar.csv")
check("CB1, ti so chuong gop",
      round(float((CB17.bd_trien_khai.sum() / CB17.n_te.sum()) / (CB17.bd_nen.sum() / CB17.n_tr.sum())), 3), 1.941, tol=0.0015)
ll17 = 0
for d in [d for d in K.DRUGS if d != "CIP"]:
    yv = Y[d]; ok = yv.notna().to_numpy()
    cols = [f for f in cat_sua[d] if f in X.columns]
    pr = (X[cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(X), bool)
    ll17 += int((pr[ok] != (yv.to_numpy()[ok] == 1)).sum())
check("CB, o sai cua luat gop chin thuoc, moi serovar", ll17, 160)
g17 = CB17.groupby("serovar")[["bd_nen", "n_tr", "bd_trien_khai", "n_te", "loi_bo", "loi_nn"]].sum()
tang17 = g17.bd_trien_khai / g17.n_te - g17.bd_nen / g17.n_tr; phat17 = (g17.loi_bo - g17.loi_nn) / g17.n_te
check("CB2, Spearman muc tang bat dong voi muc phat", round(float(pd.Series(tang17).rank().corr(pd.Series(phat17).rank())), 3), 0.366, tol=0.0015)

print("=" * 25, "dem thu muoi tam: CC, CD, CE")
# Duong khac: luat dem bang danh muc sua viet tay cua tep nay voi nhan bai bao doc thang tep; dien tich ROC trong cum
# cung thoi ky qua hang; bao nham streptomycin dem lai tu bang tho bang vong lap rieng.
fn_bb = fn_da = 0
for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
    pl = pd.read_csv(ROOT / f"data/gr1_gcn/{d}_label.csv", index_col=0).iloc[:, 0].reindex(s14.index).to_numpy()
    lb = luat15(d)
    fn_bb += int(((pl == 1) & ~lb).sum())
    ok, y = lab14(d); fn_da += int(((y == 1) & ok & ~lb).sum())
check("CC1, luat bo sot voi nhan bai bao, nam thuoc", fn_bb, 104)
check("CC1, luat bo sot voi nhan du an, nam thuoc", fn_da, 22)
CC18 = pd.read_csv(CAT / "cc_nhan_bai_bao.csv")
q = CC18[CC18.nhan == "bai bao"]
check("CC3, tong loi accessory o 0,5 voi nhan bai bao", int(q["FN05 accessory"].sum() + q["FP05 accessory"].sum()), 94)
check("CC, AUG nhan bai bao, accessory bo sot o 0,5", int(q[q.thuoc == "AUG"]["FN05 accessory"].iloc[0]), 7)
check("CC, tong loi 30 ho o 0,5 voi nhan bai bao", int(q["FN05 30 ho"].sum() + q["FP05 30 ho"].sum()), 49)

hon18 = cap18 = 0.0
for d in ("AMP", "AUG", "AXO", "CHL", "FOX"):
    for thu in ("gcn_train_moi_kiem_cu", "gcn_train_cu_kiem_moi"):
        g = pd.read_csv(ERA / thu / f"classification_{d}_test_predictions.csv")
        cl = s14.k150.reindex(g.genome_id).to_numpy(); yy = g.y.to_numpy().astype(int); sc = g.probability.to_numpy()
        for k in np.unique(cl):
            m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
            if n1 and n0:
                r = _rk14(sc[m], method="average"); hon18 += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; cap18 += n1 * n0
check("CD1, dien tich ROC trong cum, GCN vuot thoi ky", round(hon18 / cap18, 4), 0.4543)
check("CD1, so cap", int(cap18), 17950)

raw18 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw18 = raw18[raw18.antibiotic.str.lower() == "streptomycin"]
chu18 = set(raw18[(raw18.evidence != "Computational Method") & raw18.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])].genome_id)
nh18 = pd.to_numeric(AW8["STR"].reindex(Xe3.index), errors="coerce")
BT18 = pd.read_csv(CAT / "av_bang_allele.csv")
thuoc18 = {a: set(str(t).split()) for a, t in zip(BT18.allele, BT18.thuoc) if isinstance(t, str)}
fpc = fpm_ = 0
for k, v in nh18.dropna().items():
    if v == 0 and any("STR" in thuoc18.get(a, set()) for a in al10.get(k, "").split()):
        if k in chu18:
            fpc += 1
        else:
            fpm_ += 1
check("CE1, bao nham streptomycin co nhan tu chu", fpc, 50)
check("CE1, bao nham streptomycin co nhan tu MIC", fpm_, 6)

print("=" * 25, "dem thu muoi chin: CG, CH, CF")
# Duong khac: nguon nhan dung lai bang tap hop rieng tu bang tho, dem bang vong lap; dien tich ROC trong dong cua luat qua hang
# (luat la diem 0 hoac 1, nen hoa duoc tinh mot nua dung qua hang trung binh).
TEN19 = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone", "CHL": "chloramphenicol",
         "FIS": "sulfisoxazole", "FOX": "cefoxitin", "TET": "tetracycline", "NAL": "nalidixic acid", "GEN": "gentamicin"}
rawp = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
rawp = rawp[(rawp.evidence != "Computational Method") & rawp.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
cnt19 = {"chu": [0, 0], "MIC": [0, 0]}
for d, ten in TEN19.items():
    cc19 = set(rawp.loc[rawp.antibiotic == ten, "genome_id"])
    for k, v in Ye3[d].dropna().items():
        if any(d in thuoc18.get(a, set()) for a in al10.get(k, "").split()):
            ng = "chu" if k in cc19 else "MIC"
            cnt19[ng][0] += 1; cnt19[ng][1] += int(v == 0)
check("CG1, ti le bao nham nhan chu", round(cnt19["chu"][1] / cnt19["chu"][0], 4), 0.0563)
check("CG1, ti le bao nham nhan MIC", round(cnt19["MIC"][1] / cnt19["MIC"][0], 4), 0.0292)
hon19 = cap19 = 0.0
for d in K.PRIMARY:
    ok, y = lab14(d); idx = np.where(ok)[0]; lb = luat15(d).astype(float)
    cl = s14.k150.to_numpy()[idx]; yy = y[idx]; sc = lb[idx]
    for k in np.unique(cl):
        m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
        if n1 and n0:
            r = _rk14(sc[m], method="average"); hon19 += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; cap19 += n1 * n0
check("CH1, dien tich ROC trong dong cua luat", round(hon19 / cap19, 4), 0.8947)
check("CH, so cap trong dong", int(cap19), 52645)
CH19 = pd.read_csv(ERA / "ch_trong_dong.csv")
check("CH2, so thuoc luat it nhat bang L1 accessory trong dong",
      int((CH19.pivot_table(index="thuoc", columns="mo_hinh", values="auc_trong_dong").pipe(lambda t: t["luat"] >= t["L1 accessory"])).sum()), 6)
CI19 = pd.read_csv(CAT / "ci_trung_gian_ngoai.csv")
check("CI1, nhan gop trung gian, tong loi cua luat gop chin thuoc", int(CI19.FN_luat_gop.sum() + CI19.FP_luat_gop.sum()), 302)
check("CI1, nhan gop trung gian, tong loi cua mo hinh ho gene", int(CI19.FN_mh_gop.sum() + CI19.FP_mh_gop.sum()), 251)
check("CI, AUG nhan gop trung gian, luat bo sot", int(CI19.set_index("thuoc").at["AUG", "FN_luat_gop"]), 108)
rawa = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
rawa = rawa[(rawa.antibiotic == "amoxicillin/clavulanic acid") & (rawa.evidence == "Laboratory Method") & (rawa.measurement_unit == "mg/L")]
carb19 = set(Xe3.index[Xe3["blaCARB"] > 0])
check("CI, bo gen ngoai mang blaCARB co MIC AUG", len(carb19 & set(rawa.genome_id)), 2)

print("=" * 25, "dem thu hai muoi: CJ, CK")
# Duong khac: CJ doc hau to bang bieu thuc chinh quy tren chuoi tho va ban do allele cua verify (thuoc18); CK dem bat dong
# bang luat cat_sua (luat15) thay cho K.rule_pred, tinh lai muc nen tu diem CV da luu, va p cua nam 2022 qua duoi phan phoi
# sieu boi thay cho fisher_exact.
import re as _re20                                     # noqa: E402
from scipy.stats import hypergeom as _hg20             # noqa: E402
D20 = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "NAL", "GEN"]
_tok20 = _re20.compile(r'([^,"=\s]+)(?:=([A-Z_]+))?')
n20 = fa20 = 0
for coh, key, s_ in zip(rc8.cohort, rc8.key, rc8.AMR_genotypes):
    Ylab = Ye3 if coh == "external" else Y14
    if key not in Ylab.index:
        continue
    toks = [(m.group(1), m.group(2) or "") for m in _tok20.finditer(s_ if isinstance(s_, str) else "")]
    for d in D20:
        v = Ylab.at[key, d]
        if pd.isna(v):
            continue
        su = {suf for a, suf in toks if d in thuoc18.get(a, set())}
        if su and su <= {"PARTIAL", "PARTIAL_END_OF_CONTIG"}:
            n20 += 1; fa20 += int(v == 0)
check("CJ, o luat goi khang chi dua tren loi goi mot phan", n20, 36)
check("CJ1, bao nham trong cac o ay", fa20, 5)

bn20 = [0, 0]; bd20 = {}; o20 = {}
for r in L15:
    if not r["cau_hinh"].startswith("noi bo") or r["thoi_ky"] != "moi":
        continue
    d = r["thuoc"]; ok, y = lab14(d)
    te = np.where(ok & ~old14)[0]; tr = np.where(ok & old14)[0]
    bn20[0] += int(((r["pcv"] >= .5) != luat15(d)[tr]).sum()); bn20[1] += len(tr)
    dis = (r["pk"] >= .5) != luat15(d)[te]
    for nam in range(2017, 2023):
        m = yr15[te] == nam
        bd20[nam] = bd20.get(nam, 0) + int(dis[m].sum()); o20[nam] = o20.get(nam, 0) + int(m.sum())
check("CK, muc nen (a), so o bat dong CV", bn20[0], 45)
nen20 = bn20[0] / bn20[1]
check("CK, (a) nam 2022, ti so chuong", round(bd20[2022] / o20[2022] / nen20, 4), 2.8688)
check("CK1, so nam chuong (a) keu", sum(bd20[n] / o20[n] / nen20 >= 1.5 for n in bd20), 4)
check("CK lam sau, (a) nam 2022, p mot phia", round(float(_hg20.sf(bd20[2022] - 1, o20[2022] + bn20[1], bd20[2022] + bn20[0], o20[2022])), 4), 0.0012)
e21 = 0
for d in K.PRIMARY:
    ok, y = lab14(d); te = np.where(ok & ~old14)[0]; tr = np.where(ok & old14)[0]
    c = float(BT15[(BT15.khong_gian == "(e) accessory cong 30 ho") & (BT15.thuoc == d) & (BT15.thoi_ky == "moi")].C.iloc[0])
    pk = fit15(XE15, c, tr, y).predict_proba(XE15[te])[:, 1]
    e21 += int((((pk >= .5) != luat15(d)[te]) & (yr15[te] == 2021)).sum())
check("CK2, (e) nam 2021, so o bat dong", e21, 7)

print("=" * 25, "dem thu hai muoi: CN")
# Duong khac: trong dong qua hang trong tung cum (khong qua hieu tung cap), eta binh phuong qua groupby cua pandas.
k150_20 = s14.k150
hon20 = cap20 = 0.0; eta20 = []; auc20 = []
for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
    g = pd.read_csv(ROOT / f"results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{d}.csv")
    yy = g.y.to_numpy().astype(int); sc = g.probability.to_numpy(); cl = k150_20.reindex(g.genome_id).to_numpy()
    auc20.append(auc16(yy, sc))
    for k in np.unique(cl):
        m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
        if n1 and n0:
            r = _rk14(sc[m], method="average"); hon20 += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; cap20 += n1 * n0
    q = pd.DataFrame(dict(c=cl, v=sc)); q = q[q.groupby("c").c.transform("size") >= 2]
    eta20.append(float(((q.groupby("c").v.transform("mean") - q.v.mean()) ** 2).sum() / ((q.v - q.v.mean()) ** 2).sum()))
check("CN, ban chuan hoa, trung binh dien tich ROC tap kiem", round(float(np.mean(auc20)), 4), 0.8969)
check("CN1, ban chuan hoa, trong dong k150", round(hon20 / cap20, 4), 0.6605)
check("CN2, ban chuan hoa, eta binh phuong trung binh", round(float(np.mean(eta20)), 4), 0.9248)

print("=" * 25, "dem thu hai muoi: CQ, CR")
# Duong khac: CQ dem bo sot o ngan sach qua ham goi14 (tinh qua hang, khong qua fn_q cua part_bv), luat qua luat15 va nhan
# lab14; CR dung luat15 va tinh R binh phuong cua bo doan hai muc truc tiep tu mic.csv bang numpy.
GD20 = ["AMP", "AUG", "AXO", "CHL", "FOX"]
fnq20 = 0.0; fnl20 = 0
for d in GD20:
    g = pd.read_csv(ROOT / f"results/gr1_gcn/readout_20261114/test_predictions_M1_norm_{d}.csv").set_index("genome_id")
    ok, y = lab14(d); pos = pd.Series(np.arange(len(s14)), index=s14.index)
    ix = pos.reindex(g.index).to_numpy(); keep = ok[ix]
    t = y[ix][keep] == 1; lb = luat15(d)[ix][keep]; p = g.probability.to_numpy()[keep]
    fnq20 += goi14(p, t, int(lb.sum()))[0]; fnl20 += int((t & ~lb).sum())
check("CQ, luat bo sot tren 234 bo gen, nam thuoc", fnl20, 5)
check("CQ1, ban chuan hoa bo sot o ngan sach luat", round(fnq20, 2), 36.0)
mic20 = pd.read_csv(ROOT / "data/gr1_gcn/mic.csv", index_col=0)
r2l20 = []
for d in GD20:
    tr = G16["genomes"][np.asarray(SP16[d]["train"], dtype=int)]; te = G16["genomes"][np.asarray(SP16[d]["test"], dtype=int)]
    lb = pd.Series(luat15(d), index=s14.index)
    ytr = mic20[d].reindex(tr).to_numpy(float); yte = mic20[d].reindex(te).to_numpy(float)
    ltr = lb.reindex(tr).to_numpy(); lte = lb.reindex(te).to_numpy()
    pr = np.where(lte, ytr[ltr].mean(), ytr[~ltr].mean())
    r2l20.append(1 - ((pr - yte) ** 2).sum() / ((yte - yte.mean()) ** 2).sum())
check("CR, R binh phuong cua bo doan hai muc, AMP", round(float(r2l20[0]), 4), 0.9392)
check("CR, so thuoc bo doan hai muc co R binh phuong cao hon GCN hoi quy da cong bo",
      int(sum(a > b for a, b in zip(r2l20, (0.3412, 0.3986, 0.2307, 0.3852, 0.2814)))), 5)

print("=" * 25, "dem thu hai muoi: CS, CU")
# Duong khac: CS tinh ti le dong bang groupby tren toan train cong validation va trung vi bang numpy; CU dem tong loi tung o tu tep
# du doan da luu bang vong lap rieng, va doi chieu tong voi so cua dot BU va CA da kiem o khoi dem muoi lam.
CS20 = pd.read_csv(ERA / "cs_lac_dong.csv")
m20 = CS20[CS20.mo_hinh == "chuan hoa readout"]
check("CS1, so ca bi bo sot cua ban chuan hoa", int(m20.bi_bo_sot.sum()), 35)
check("CS1, trung vi ti le dong o ca bi bo sot", round(float(np.median(m20[m20.bi_bo_sot == 1].ti_le_dong)), 3), 0.040)
CU20 = pd.read_csv(ERA / "cu_du_doan_tung_o.csv")
loi20 = {nm: int((CU20[nm] != CU20.nhan).sum()) for nm in ("bang tra", "L1 ho gene", "L1 accessory")}
check("CU, tong loi bang tra", loi20["bang tra"], 16)
check("CU, tong loi L1 ho gene", loi20["L1 ho gene"], 22)
check("CU, tong loi L1 accessory", loi20["L1 accessory"], 94)

print("=" * 25, "dem thu hai muoi: CF, CL, CQ2, CQ3, CW")
# Duong khac: dien tich ROC qua hang (auc16) tu tep du doan; trong dong qua hang trong tung cum k150; CQ qua goi14 nhu khoi CQ;
# CW dem bat dong bang luat15 thay cho K.rule_pred.
for nm20, thu20, mean20, wd20 in (("CF", "cf_identity", 0.8664, 0.535), ("CL", "cl_identity_amr", 0.9691, 0.918)):
    a20 = []; h20 = c20 = 0.0
    for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        g = pd.read_csv(ERA / thu20 / f"{d}_test_predictions.csv")
        yy = g.y.to_numpy().astype(int); sc = g.probability.to_numpy(); cl = s14.k150.reindex(g.genome_id).to_numpy()
        a20.append(auc16(yy, sc))
        for k in np.unique(cl):
            m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
            if n1 and n0:
                r = _rk14(sc[m], method="average"); h20 += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; c20 += n1 * n0
    check(f"{nm20}, trung binh dien tich ROC nam thuoc", round(float(np.mean(a20)), 4), mean20)
    check(f"{nm20}, trong dong k150", round(h20 / c20, 4), wd20)
fq20 = {}
for nm20, thu20 in (("CF", "cf_identity"), ("CL", "cl_identity_amr")):
    tot = 0.0
    for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        g = pd.read_csv(ERA / thu20 / f"{d}_test_predictions.csv").set_index("genome_id")
        ok, y = lab14(d); pos = pd.Series(np.arange(len(s14)), index=s14.index)
        ix = pos.reindex(g.index).to_numpy(); keep = ok[ix]
        t = y[ix][keep] == 1; lb = luat15(d)[ix][keep]
        tot += goi14(g.probability.to_numpy()[keep], t, int(lb.sum()))[0]
    fq20[nm20] = round(tot, 2)
check("CQ3, CF bo sot o ngan sach luat", fq20["CF"], 36.0)
check("CQ2, CL bo sot o ngan sach luat", fq20["CL"], 5.0)
bd20 = 0
for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
    g = pd.read_csv(ERA / "cl_identity_amr" / f"{d}_test_predictions.csv").set_index("genome_id")
    lb = pd.Series(luat15(d), index=s14.index).reindex(g.index).to_numpy()
    bd20 += int(((g.probability.to_numpy() >= 0.5) != lb).sum())
check("CW, so o CL va bang tra bat dong tren 1.170 o tap kiem", bd20, 15)

print("=" * 25, "dem thu hai muoi mot: CM")
# Duong khac: dien tich ROC qua hang (auc16) tu tep du doan cua train_long.py, trong dong qua hang trong cum k150, va doi chieu
# checkpoint 200 epoch voi du doan da cong bo tung bo gen (khong qua metrics.json).
aCM = []; hCM = cCM = 0.0; lechCM = 0.0
for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
    g = pd.read_csv(ERA / "cm_long" / f"{d}_test_predictions.csv"); g2 = pd.read_csv(ERA / "cm_long" / f"{d}_test_predictions_200.csv")
    goc = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").set_index("genome_id").reindex(g2.genome_id)
    yy = g.y.to_numpy().astype(int); sc = g.probability.to_numpy(); cl = s14.k150.reindex(g.genome_id).to_numpy()
    aCM.append(auc16(yy, sc))
    lechCM = max(lechCM, abs(auc16(g2.y.to_numpy().astype(int), g2.probability.to_numpy()) - auc16(goc.y.to_numpy().astype(int), goc.probability.to_numpy())))
    for k in np.unique(cl):
        m = cl == k; n1 = int((yy[m] == 1).sum()); n0 = int((yy[m] == 0).sum())
        if n1 and n0:
            r = _rk14(sc[m], method="average"); hCM += r[yy[m] == 1].sum() - n1 * (n1 + 1) / 2; cCM += n1 * n0
check("CM2, trung binh dien tich ROC chay dai", round(float(np.mean(aCM)), 4), 0.7990)
check("CM4, trong dong k150 chay dai", round(hCM / cCM, 4), 0.4244)
check("CM, checkpoint 200 epoch lech ket qua da cong bo nhieu nhat 0,001", int(lechCM <= 0.001), 1)

print("=" * 25, "dem thu hai muoi mot: CP, CT, CV")
# Duong khac: CP va CT tinh lai tu tep du doan (auc16, R binh phuong bang numpy) thay vi doc metrics.json; CV doc bang bo nut.
aCP = {}
for nm, thu in (("CF", "cf_identity_seed7"), ("CL", "cl_identity_amr_seed7")):
    a = []
    for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        g = pd.read_csv(ERA / thu / f"{d}_test_predictions.csv")
        a.append(auc16(g.y.to_numpy().astype(int), g.probability.to_numpy()))
    aCP[nm] = round(float(np.mean(a)), 4)
check("CP1, CL hat 7, trung binh dien tich ROC", aCP["CL"], 0.9625)
check("CP2, CF hat 7, trung binh dien tich ROC", aCP["CF"], 0.8886)
r2CT = []
for d in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
    g = pd.read_csv(ERA / "ct_long_reg" / f"{d}_test_predictions.csv")
    y = g.MIC.to_numpy(float); p = g.prediction_MIC.to_numpy(float)
    r2CT.append(1 - ((p - y) ** 2).sum() / ((y - y.mean()) ** 2).sum())
check("CT2, trung binh R binh phuong chay dai", round(float(np.mean(r2CT)), 4), 0.3852)
CV21 = pd.read_csv(ERA / "cv_bo_nut.csv")
q21 = CV21[~CV21.ho.isin(["BO HET", "DU"])]
dau21 = {d: q.sort_values("muc_quan_trong", ascending=False).ho.iloc[0] for d, q in q21.groupby("thuoc")}
check("CV1, CV3, so thuoc co blaCMY dung dau", int(sum(v == "blaCMY" for v in dau21.values())), 5)
check("CV4, muc tut trung binh khi bo het nut ho gene", round(float(CV21[CV21.ho == "BO HET"].muc_quan_trong.mean()), 4), 0.2726)

print("=" * 25, "dem thu hai muoi hai: CX, CY")
# Duong khac: dien tich ROC qua hang (auc16) tu tep du doan, trong dong tinh tay trong cum k150, va tap luat goi dung
# cat_sua go san (khong qua K.revise(K.audit(...))). Ngan sach dem qua goi14, khong qua fn_q cua part_cq.
E9 = ROOT / "results/gr1_era_20261209"
GD22 = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def _doc22(thu, d):
    return pd.read_csv(E9 / thu / f"{d}_test_predictions.csv", dtype={"genome_id": str})


def _tb22(thu):
    return round(float(np.mean([auc16(_doc22(thu, d).y.to_numpy().astype(int), _doc22(thu, d).probability.to_numpy())
                                for d in GD22])), 4)


mCX = {t: _tb22(t) for t in ("cx_ho_gene", "cx_ho_gene_s7", "cx_ho_gene_s2026")}
check("CX1, CX2, chi nut ho gene, trung binh dien tich ROC hat 42", mCX["cx_ho_gene"], 0.9609)
check("CX6, bien do ba hat", round(max(mCX.values()) - min(mCX.values()), 4), 0.0005)
hCX = cCX = 0.0
for d in GD22:
    g = _doc22("cx_ho_gene", d)
    y22 = g.y.to_numpy().astype(int); sc22 = g.probability.to_numpy(); cl22 = s14.k150.reindex(g.genome_id).to_numpy()
    for k22 in np.unique(cl22):
        m22 = cl22 == k22; n1 = int((y22[m22] == 1).sum()); n0 = int((y22[m22] == 0).sum())
        if n1 and n0:
            r22 = _rk14(sc22[m22], method="average"); hCX += r22[y22[m22] == 1].sum() - n1 * (n1 + 1) / 2; cCX += n1 * n0
check("CX3, chi nut ho gene, trong dong k150", round(hCX / cCX, 4), 0.8964)


def _luat22(ids, d):
    cols = [f for f in cat_sua[d] if f in Xf15.columns]
    return (Xf15.reindex(ids)[cols].to_numpy() > 0).any(axis=1)


CY22 = {}
for ten22, pat22 in (("CL", ERA / "cl_identity_amr/{}_test_predictions.csv"),
                     ("CX", E9 / "cx_ho_gene/{}_test_predictions.csv"),
                     ("CF", ERA / "cf_identity/{}_test_predictions.csv"),
                     ("goc", ROOT / "results/gr1_gcn/classification_{}_test_predictions.csv")):
    ch22 = kk22 = fnl22 = fnh22 = 0; fns22 = 0.0
    for d in GD22:
        g = pd.read_csv(str(pat22).format(d), dtype={"genome_id": str})
        lab22 = Y14[d].reindex(g.genome_id); keep22 = lab22.notna().to_numpy()
        ids22 = g.genome_id[keep22].to_numpy(); t22 = lab22.to_numpy()[keep22] == 1; p22 = g.probability.to_numpy()[keep22]
        lu22 = _luat22(ids22, d); k22 = int(lu22.sum())
        o22 = np.lexsort((ids22, -p22)); mo22 = np.zeros(len(ids22), bool); mo22[o22[:k22]] = True
        ch22 += int((lu22 & mo22).sum()); kk22 += k22
        fnl22 += int((t22 & ~lu22).sum()); fnh22 += int((t22 & ~(lu22 | mo22)).sum())
        fns22 += goi14(p22, t22, k22)[0]
    CY22[ten22] = (ch22, kk22, fnl22, fnh22, round(fns22, 2))
check("CY, ngan sach gop cua luat tren tap kiem", CY22["CL"][1], 98)
check("CY1, CY2, CL chong voi tap luat goi", CY22["CL"][0], 98)
check("CY, CX chi ho gene chong voi tap luat goi", CY22["CX"][0], 98)
check("CY5, GCN da cong bo chong voi tap luat goi", CY22["goc"][0], 44)
check("CY, CF chong voi tap luat goi", CY22["CF"][0], 66)
check("CY4, hop CL va luat bo sot", CY22["CL"][3], 5)
check("CY, hop CF va luat bo sot", CY22["CF"][3], 4)
check("CX5, chi nut ho gene bo sot ky vong o ngan sach cua luat", CY22["CX"][4], 5.0)

print("=" * 25, "dem thu hai muoi hai: CZ, DC")
# Duong khac: ca hai doc thang tep du doan va tinh auc16; CZ gop ba hat, DC gop nam phep chia.
for n22, muon in ((50, 0.6918), (100, 0.9457), (200, 0.9327), (400, 0.9572), (816, 0.9611)):
    vs22 = [np.mean([auc16(_doc22(t, d).y.to_numpy().astype(int), _doc22(t, d).probability.to_numpy()) for d in GD22])
            for t in [(("cx_ho_gene" if h == 42 else f"cx_ho_gene_s{h}") if n22 == 816 else f"cz_n{n22}_s{h}")
                      for h in (42, 7, 2026)]]
    check(f"CZ, co tap huan luyen {n22}, trung binh ba hat", round(float(np.mean(vs22)), 4), muon)
mDC = {}; oDC = {}
for ten22 in ["cx_ho_gene"] + [f"dc_chia_{h}" for h in (2026090, 2026091, 2026092, 2026093, 2026094)]:
    a22 = {d: auc16(_doc22(ten22, d).y.to_numpy().astype(int), _doc22(ten22, d).probability.to_numpy()) for d in GD22}
    mDC[ten22] = float(np.mean(list(a22.values()))); oDC[ten22] = a22
moi22 = [f"dc_chia_{h}" for h in (2026090, 2026091, 2026092, 2026093, 2026094)]
check("DC1, DC2, bien do trung binh qua nam phep chia moi",
      round(max(mDC[k] for k in moi22) - min(mDC[k] for k in moi22), 4), 0.0486)
check("DC3, phep chia cho trung binh cao nhat khong phai phep chia da cong bo",
      int(max(mDC, key=mDC.get) != "cx_ho_gene"), 1)
check("DC4, o thuoc lech nhieu nhat (FOX)",
      round(max(oDC[k]["FOX"] for k in mDC) - min(oDC[k]["FOX"] for k in mDC), 4), 0.1372)

print("=" * 25, "dem thu hai muoi hai: DA, DB")
# Duong khac: cat_sua go san cho canh luat trong mau, danh muc sua tren cohort noi bo cho canh ngoai mau, va goi14
# thay cho fn_q. Bang blaCARB theo Concl dung thang s14 (khong qua Y14 da bo trung gian).
cat_noi22 = K.revise(K.audit(*K.load_internal()[:2], K.CN.FAM_DRUG), K.CN.FAM_DRUG)
aDA = []; flDA = 0; fmDA = fm2DA = 0.0; RDA = 0
for d in GD22:
    g = pd.read_csv(E9 / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy()
    aDA.append(auc16(y22.astype(int), p22)); RDA += int(y22.sum())
    for C22, trong in ((cat_sua, True), (cat_noi22, False)):
        cols22 = [f for f in C22[d] if f in Xe3.columns]
        lu22 = (Xe3.loc[g.key][cols22].to_numpy() > 0).any(axis=1); k22 = int(lu22.sum())
        if trong:
            flDA += int((y22 & ~lu22).sum()); fmDA += goi14(p22, y22, k22)[0]
        else:
            fm2DA += goi14(p22, y22, k22)[0]
check("DA1, DA5, trung binh dien tich ROC ngoai cohort", round(float(np.mean(aDA)), 4), 0.9834)
check("DA, so ca khang ngoai cohort gop nam thuoc", RDA, 1014)
check("DA2, luat bo sot ngoai cohort", flDA, 24)
check("DA2, mo hinh bo sot ky vong ngoai cohort, danh muc trong mau", round(fmDA, 2), 87.96)
check("DA2, mo hinh bo sot ky vong ngoai cohort, danh muc ngoai mau", round(fm2DA, 2), 85.0)
KHAC22 = ["blaCMY", "blaTEM", "blaCTX-M", "blaSHV", "blaOXA", "blaFOX", "blaHERA"]
lab22 = Ye3["AUG"].dropna(); Xb22 = Xe3.loc[lab22.index]; yb22 = lab22.to_numpy() > 0
carb22 = Xb22["blaCARB"].to_numpy() > 0; kh22 = (Xb22[KHAC22].to_numpy() > 0).sum(axis=1) > 0
check("DB, so bo gen ngoai co nhan AUG", len(lab22), 428)
check("DB1, nhom (a) mang blaCARB co nhan AUG", int(carb22.sum()), 0)
check("DB, nhom (b) beta lactamase khac", int((~carb22 & kh22).sum()), 89)
check("DB, nhom (b) so ca khang", int(yb22[~carb22 & kh22].sum()), 53)
check("DB, nhom (c) khong ho nao", int((~carb22 & ~kh22).sum()), 339)
check("DB, nhom (c) so ca khang", int(yb22[~carb22 & ~kh22].sum()), 0)
check("DB, blaCARB tren toan cohort ngoai", int((Xe3["blaCARB"].to_numpy() > 0).sum()), 46)
ct22 = pd.crosstab(s14["AUG_c"], Xf15["blaCARB"].to_numpy() > 0)
check("DB, phan lam sau: bo gen AUG trung gian mang blaCARB", int(ct22.loc["I", True]), 64)
check("DB, phan lam sau: bo gen AUG trung gian khong mang blaCARB", int(ct22.loc["I", False]), 4)

print("=" * 25, "dem thu hai muoi hai: DD, DE")
# Duong khac: phep do mot ho tinh lai bang numpy tu state_dict (khong qua torch.nn, khong qua dd_do_mot_ho.csv),
# thang do khop lai tu graphs.npz; Spearman tinh bang hang cong Pearson tay (khong qua scipy).
import torch as _t22                                              # noqa: E402
_G22 = np.load(ROOT / "data/gr1_gcn/graphs.npz", allow_pickle=False)
_sp22 = _json.loads((ROOT / "data/gr1_gcn/splits.json").read_text())
HO22 = list(Xf15.columns)
dinh22 = tv22 = 0; DO22 = {}
for d in GD22:
    tr22 = np.asarray(_sp22[d]["train"], dtype=int)
    rows22 = np.concatenate([np.arange(_G22["node_ptr"][i], _G22["node_ptr"][i + 1]) for i in tr22])
    xx22 = _G22["x"][rows22].astype(np.float64)
    mu22 = xx22.mean(0); sc22 = np.sqrt(np.maximum((xx22 * xx22).mean(0) - mu22 * mu22, 1e-12))
    feat22 = ((0.0 - mu22) / sc22).astype(np.float32)
    sd22 = {k: v.numpy() for k, v in _t22.load(E9 / f"cx_ho_gene/{d}_best.pt", weights_only=False)["state_dict"].items()}
    Emb22 = sd22["e.weight"][810:]
    v22 = []
    for j in range(len(HO22)):
        h22 = np.maximum(feat22 @ sd22["w1"] + Emb22[j] @ sd22["w1e"] + sd22["b1"], 0)
        h22 = np.maximum(h22 @ sd22["w2"] + sd22["b2"], 0)
        z22 = np.maximum(h22 @ sd22["head.0.weight"].T + sd22["head.0.bias"], 0)
        v22.append(float(1 / (1 + np.exp(-(z22 @ sd22["head.3.weight"].T + sd22["head.3.bias"])[0]))))
    v22 = np.asarray(v22); DO22[d] = dict(zip(HO22, v22))
    co22 = (Xf15.reindex(_G22["genomes"][tr22]).to_numpy() > 0).sum(axis=0)
    hl22 = [j for j in range(len(HO22)) if co22[j] >= 5]
    tro22 = [j for j in hl22 if HO22[j] in cat_sua[d]]; ngo22 = [j for j in hl22 if HO22[j] not in cat_sua[d]]
    dinh22 += int(HO22[hl22[int(np.argmax(v22[hl22]))]] in cat_sua[d])
    tv22 += int(np.median(v22[tro22]) > np.median(v22[ngo22]))
check("DD3, so thuoc co ho dinh theo phep do nam trong danh muc", dinh22, 5)
check("DD4, so thuoc co trung vi trong danh muc cao hon ngoai", tv22, 5)


def _spear22(a, b):
    ra = _rk14(a, method="average") - _rk14(a, method="average").mean()
    rb = _rk14(b, method="average") - _rk14(b, method="average").mean()
    return float((ra * rb).sum() / np.sqrt((ra * ra).sum() * (rb * rb).sum()))


tot22 = []; cat22 = []; spDE = {}
for d in GD22:
    g = pd.read_csv(E9 / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy(); keys22 = g.key.to_numpy()
    cols22 = [f for f in cat_sua[d] if f in Xe3.columns]
    lu22 = (Xe3.loc[keys22][cols22].to_numpy() > 0).any(axis=1); k22 = int(lu22.sum())
    o22 = np.lexsort((keys22, -p22)); goi22 = np.zeros(len(keys22), bool); goi22[o22[:k22]] = True
    Xm22 = Xe3.loc[keys22].to_numpy() > 0
    for i22 in np.where(y22 & ~goi22)[0]:
        hm22 = [HO22[j] for j in np.flatnonzero(Xm22[i22])]
        tot22.append(max([DO22[d][h] for h in hm22] or [0.0]))
        cat22.append(any(h in cat_sua[d] for h in hm22))
    kh22 = Xm22.sum(axis=1)
    spDE[d] = round(_spear22(kh22[y22], p22[y22]), 4)
check("DE, so ca bo sot ngoai cohort gop nam thuoc", len(tot22), 88)
check("DE1, trung vi xac suat do lon nhat trong cac ca bo sot", round(float(np.median(tot22)), 4), 1.0)
check("DE2, ti le ca bo sot mang ho trong danh muc", round(float(np.mean(cat22)), 4), 0.7727)
check("DE, phan lam sau: Spearman so ho voi diem, AMP", spDE["AMP"], -0.6729)
check("DE, phan lam sau: Spearman so ho voi diem, AUG", spDE["AUG"], -0.9538)
check("DE, phan lam sau: so thuoc co Spearman am", int(sum(v < 0 for v in spDE.values())), 5)

print("=" * 25, "dem thu hai muoi hai: CY phan lam sau, DG, DH")
# Duong khac: tap goi tinh lai tu cat_sua go san; phep tach tinh bang min va max thay vi qua lexsort; bo gen tong
# hop chay bang numpy tu state_dict (khong qua torch.nn); Spearman bang hang cong Pearson tay.
tachCY = 0; hepCY = 9.9
for ten22, pat22 in (("CL", ERA / "cl_identity_amr/{}_test_predictions.csv"),
                     ("CX", E9 / "cx_ho_gene/{}_test_predictions.csv")):
    for d in GD22:
        g = pd.read_csv(str(pat22).format(d), dtype={"genome_id": str})
        lab22 = Y14[d].reindex(g.genome_id); keep22 = lab22.notna().to_numpy()
        ids22 = g.genome_id[keep22].to_numpy(); p22 = g.probability.to_numpy()[keep22]
        lu22 = _luat22(ids22, d)
        tachCY += int(p22[lu22].min() > p22[~lu22].max())
        hepCY = min(hepCY, float(p22[lu22].min() - p22[~lu22].max()))
check("CY, phan lam sau: so o mo hinh tach hoan toan nhom mang ho khoi nhom khong mang", tachCY, 10)
check("CY, phan lam sau: khoang cach hep nhat", round(hepCY, 4), 0.0428)


def _chong22(thu22):
    ch = kk = 0
    for d in GD22:
        g = pd.read_csv(E9 / thu22 / f"{d}_test_predictions.csv", dtype={"genome_id": str})
        lab22 = Y14[d].reindex(g.genome_id); keep22 = lab22.notna().to_numpy()
        ids22 = g.genome_id[keep22].to_numpy(); p22 = g.probability.to_numpy()[keep22]
        lu22 = _luat22(ids22, d); k22 = int(lu22.sum())
        o22 = np.lexsort((ids22, -p22)); mo22 = np.zeros(len(ids22), bool); mo22[o22[:k22]] = True
        ch += int((lu22 & mo22).sum()); kk += k22
    return ch, kk


check("CY, phan lam sau: CX hat 7 chong voi tap luat goi", _chong22("cx_ho_gene_s7")[0], 97)
check("CY, phan lam sau: CX hat 2026 chong voi tap luat goi", _chong22("cx_ho_gene_s2026")[0], 97)
check("CY, phan lam sau: DG gop tong hat 42 chong voi tap luat goi", _chong22("dg_tong")[0], 96)
chongN = kN = thuaN = 0
for d in GD22:
    g = pd.read_csv(E9 / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    p22 = g.probability.to_numpy(); keys22 = g.key.to_numpy()
    cols22 = [f for f in cat_sua[d] if f in Xe3.columns]
    lu22 = (Xe3.loc[keys22][cols22].to_numpy() > 0).any(axis=1); k22 = int(lu22.sum())
    o22 = np.lexsort((keys22, -p22)); mo22 = np.zeros(len(keys22), bool); mo22[o22[:k22]] = True
    chongN += int((lu22 & mo22).sum()); kN += k22; thuaN += int((mo22 & ~lu22).sum())
check("CY, phan lam sau: ngan sach gop ngoai cohort", kN, 1016)
check("CY, phan lam sau: chong ngoai cohort", chongN, 947)
check("CY, phan lam sau: so lan goi mo hinh tieu vao bo gen khong mang ho nao", thuaN, 69)

# bo gen tong hop: giu mot ho co che, cong them cac ho ngoai danh muc; tinh bang numpy tu state_dict
def _chay22(d, chon):
    tr22 = np.asarray(_sp22[d]["train"], dtype=int)
    rows22 = np.concatenate([np.arange(_G22["node_ptr"][i], _G22["node_ptr"][i + 1]) for i in tr22])
    xx22 = _G22["x"][rows22].astype(np.float64)
    mu22 = xx22.mean(0); sc22 = np.sqrt(np.maximum((xx22 * xx22).mean(0) - mu22 * mu22, 1e-12))
    feat22 = ((0.0 - mu22) / sc22).astype(np.float32)
    sd22 = {k: v.numpy() for k, v in _t22.load(E9 / f"cx_ho_gene/{d}_best.pt", weights_only=False)["state_dict"].items()}
    Emb22 = sd22["e.weight"][810:]
    H = []
    for j in chon:
        h = np.maximum(feat22 @ sd22["w1"] + Emb22[j] @ sd22["w1e"] + sd22["b1"], 0)
        H.append(np.maximum(h @ sd22["w2"] + sd22["b2"], 0))
    pooled = np.mean(H, axis=0)
    z = np.maximum(pooled @ sd22["head.0.weight"].T + sd22["head.0.bias"], 0)
    return float(1 / (1 + np.exp(-(z @ sd22["head.3.weight"].T + sd22["head.3.bias"])[0])))


_cat22 = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
iAMP = [HO22.index("blaCARB")] + [HO22.index(h) for h in HO22 if h not in _cat22["AMP"] and h != "blaCARB"]
check("DE, phan lam sau: AMP mot ho co che mot minh", round(_chay22("AMP", iAMP[:1]), 4), 1.0)
check("DE, phan lam sau: AMP mot ho co che cong 23 ho ngoai danh muc", round(_chay22("AMP", iAMP), 4), 0.9977)

# ho co che hiem: AMP
tr22 = _G22["genomes"][np.asarray(_sp22["AMP"]["train"], dtype=int)]
demT = (Xf15.reindex(tr22).to_numpy() > 0).sum(axis=0)
hiem22 = [c for c in HO22 if c in _cat22["AMP"] and demT[HO22.index(c)] <= 5]
gA = pd.read_csv(E9 / "cx_ho_gene/AMP_external_predictions.csv", dtype={"key": str})
gA = gA[gA.y.notna()].reset_index(drop=True)
yA = gA.y.to_numpy() > 0; pA = gA.probability.to_numpy()
XA = Xe3.loc[gA.key]
colsA = [f for f in cat_sua["AMP"] if f in Xe3.columns]
luA = (XA[colsA].to_numpy() > 0).any(axis=1)
coH = (XA[hiem22].to_numpy() > 0).any(axis=1)
check("DE, phan lam sau: so bo gen huan luyen mang blaHERA", int(demT[HO22.index("blaHERA")]), 1)
check("DE, phan lam sau: so bo gen huan luyen mang blaCTX-M", int(demT[HO22.index("blaCTX-M")]), 2)
check("DE, phan lam sau: ca khang AMP mang ho danh muc hiem", int((yA & luA & coH).sum()), 50)
check("DE, phan lam sau: trong do diem duoi 0,5", int((yA & luA & coH & (pA < .5)).sum()), 43)
check("DE, phan lam sau: ca khang AMP mang ho danh muc, diem duoi 0,5", int((yA & luA & (pA < .5)).sum()), 44)
amDE = 0
for d in GD22:
    g = pd.read_csv(E9 / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy()
    kho = (Xe3.loc[g.key].to_numpy() > 0).sum(axis=1)
    for s22 in sorted(g.serovar.unique()):
        m22 = (g.serovar == s22).to_numpy() & y22
        if m22.sum() >= 15 and len(np.unique(kho[m22])) > 1:
            amDE += int(_spear22(kho[m22], p22[m22]) < 0)
check("DE, phan lam sau: so o serovar co Spearman am", amDE, 18)

# DG va DH
mDG = round(float(np.mean([auc16(_doc22("dg_tong", d).y.to_numpy().astype(int), _doc22("dg_tong", d).probability.to_numpy())
                           for d in GD22])), 4)
check("DG3, gop tong, trung binh dien tich ROC tap kiem noi bo", mDG, 0.96)
aDG = []; fDG = 0.0
for d in GD22:
    g = pd.read_csv(E9 / f"dg_tong/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy()
    cols22 = [f for f in cat_sua[d] if f in Xe3.columns]
    lu22 = (Xe3.loc[g.key][cols22].to_numpy() > 0).any(axis=1)
    aDG.append(auc16(y22.astype(int), p22)); fDG += goi14(p22, y22, int(lu22.sum()))[0]
check("DG4, gop tong, trung binh dien tich ROC ngoai cohort", round(float(np.mean(aDG)), 4), 0.9529)
check("DG2, DG5, gop tong, bo sot ky vong ngoai cohort", round(fDG, 2), 134.68)
Rth = Rla = sth = sla = 0; mxDH = 0
for d in GD22:
    tr22 = _G22["genomes"][np.asarray(_sp22[d]["train"], dtype=int)]
    Mt = Xf15.reindex(tr22).to_numpy() > 0
    thay22 = {tuple(np.flatnonzero(r)) for r in Mt}
    mxDH = max(mxDH, len(thay22))
    g = pd.read_csv(E9 / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy(); keys22 = g.key.to_numpy()
    cols22 = [f for f in cat_sua[d] if f in Xe3.columns]
    lu22 = (Xe3.loc[keys22][cols22].to_numpy() > 0).any(axis=1); k22 = int(lu22.sum())
    o22 = np.lexsort((keys22, -p22)); goi22 = np.zeros(len(keys22), bool); goi22[o22[:k22]] = True
    Xm22 = Xe3.loc[keys22].to_numpy() > 0
    la22 = np.array([tuple(np.flatnonzero(Xm22[i])) not in thay22 for i in range(len(keys22))])
    Rth += int((y22 & ~la22).sum()); Rla += int((y22 & la22).sum())
    sth += int((y22 & ~goi22 & ~la22).sum()); sla += int((y22 & ~goi22 & la22).sum())
check("DH2, so ca khang co to hop da thay", Rth, 334)
check("DH2, trong do bo sot", sth, 19)
check("DH1, DH3, so ca khang co to hop la", Rla, 680)
check("DH1, DH3, trong do bo sot", sla, 69)
check("DH4, so to hop khac nhau trong tap huan luyen, nhieu nhat", mxDH, 64)

print("=" * 25, "dem thu hai muoi hai: DI")
# Duong khac: ngan sach qua cat_sua go san, bo sot qua goi14 thay cho fn_q, va gop tay qua tam serovar.
SERO22 = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]
fnDI = {}; flDI = {}
for d in ("AMP", "CHL"):
    fm = 0.0; fl = 0
    for s22 in SERO22:
        g = pd.read_csv(E9 / f"di_loso/{d}_{s22}_test_predictions.csv", dtype={"key": str})
        y22 = g.y.to_numpy() > 0; p22 = g.probability.to_numpy()
        cols22 = [f for f in cat_sua[d] if f in Xe3.columns]
        lu22 = (Xe3.loc[g.key][cols22].to_numpy() > 0).any(axis=1)
        fm += goi14(p22, y22, int(lu22.sum()))[0]; fl += int((y22 & ~lu22).sum())
    fnDI[d] = round(fm, 2); flDI[d] = fl
check("DI1, DI2, AMP bo sot ky vong khi huan luyen tren cohort ngoai", fnDI["AMP"], 12.0)
check("DI1, DI2, CHL bo sot ky vong khi huan luyen tren cohort ngoai", fnDI["CHL"], 26.0)
check("DI2, luat bo sot gop hai thuoc", flDI["AMP"] + flDI["CHL"], 13)
trDI = _G22["genomes"][np.asarray(_sp22["AMP"]["train"], dtype=int)]
demDI = (Xf15.reindex(trDI).to_numpy() > 0).sum(axis=0)
hiemDI = [c for c in HO22 if c in cat_sua["AMP"] and demDI[HO22.index(c)] <= 5]
gs = pd.concat([pd.read_csv(E9 / f"di_loso/AMP_{s22}_test_predictions.csv", dtype={"key": str}) for s22 in SERO22])
yDI = gs.y.to_numpy() > 0; pDI = gs.probability.to_numpy(); XDI = Xe3.loc[gs.key]
colsDI = [f for f in cat_sua["AMP"] if f in Xe3.columns]
luDI = (XDI[colsDI].to_numpy() > 0).any(axis=1); coDI = (XDI[hiemDI].to_numpy() > 0).any(axis=1)
check("DI3, AMP ca khang mang ho danh muc hiem", int((yDI & luDI & coDI).sum()), 50)
check("DI3, trong do diem duoi 0,5 sau khi huan luyen tren cohort ngoai", int((yDI & luDI & coDI & (pDI < .5)).sum()), 14)
labDI = Ye3["CHL"].dropna(); XC = Xe3.loc[labDI.index]; svC = sv3.loc[labDI.index]
flC = XC["floR"].to_numpy() > 0; infC = (svC.to_numpy() == "Infantis")
check("DI, phan lam sau: floR di cung blaCMY o bay serovar kia",
      round(float((XC[~infC & flC]["blaCMY"].to_numpy() > 0).mean()), 3), 0.867)
check("DI, phan lam sau: floR di cung blaCMY o Infantis",
      round(float((XC[infC & flC]["blaCMY"].to_numpy() > 0).mean()), 3), 0.378)
check("DI, phan lam sau: ca khang CHL cua Infantis deu mang floR",
      int(((labDI.to_numpy() > 0) & infC & flC).sum()), 33)

print("=" * 25, "dem thu hai muoi hai: DF")
# Duong khac: dien tich ROC qua hang (auc16) tu tep du doan cua train_identity_amr.py tren hai phep chia moi.
mDFt = {}
for h22, thu22 in ((2026093, "df_cl_chia_2026093"), (2026094, "df_cl_chia_2026094")):
    mDFt[h22] = float(np.mean([auc16(_doc22(thu22, d).y.to_numpy().astype(int),
                                     _doc22(thu22, d).probability.to_numpy()) for d in GD22]))
mDF = {k: round(v, 4) for k, v in mDFt.items()}
check("DF1, DF2, CL tren chia 2026093, trung binh dien tich ROC", mDF[2026093], 0.9579)
check("DF2, DF4, CL tren chia 2026094, trung binh dien tich ROC", mDF[2026094], 0.9756)
cxDF = {h22: round(float(np.mean([auc16(_doc22(f"dc_chia_{h22}", d).y.to_numpy().astype(int),
                                        _doc22(f"dc_chia_{h22}", d).probability.to_numpy()) for d in GD22])), 4)
        for h22 in (2026093, 2026094)}
check("DF4, chia 2026094 cho CX hon CL", int(cxDF[2026094] > mDF[2026094]), 1)
check("DF1, chia 2026093 cho CL hon CX", int(mDF[2026093] > cxDF[2026093]), 1)
clGoc = float(np.mean([auc16(pd.read_csv(ERA / f"cl_identity_amr/{d}_test_predictions.csv").y.to_numpy().astype(int),
                             pd.read_csv(ERA / f"cl_identity_amr/{d}_test_predictions.csv").probability.to_numpy())
                       for d in GD22]))
clDF = [clGoc, mDFt[2026093], mDFt[2026094]]
check("DF3, bien do trung binh cua CL qua ba phep chia", round(max(clDF) - min(clDF), 4), 0.0176)

print("=" * 25, "dem thu hai muoi ba: DJ, DM")
# Duong khac: dem bo sot va bao nham cua luat bang tay (khong qua K.score), va rut lai bang cung hat.
E10 = ROOT / "results/gr1_era_20261210"
GOC23 = {d: set(v) for d, v in K.CN.FAM_DRUG.items()}


def _luatdem23(X, Y, cat):
    fn = fp = 0
    for d in K.PRIMARY:
        y = Y[d].dropna()
        cols = [f for f in cat[d] if f in X.columns]
        p = (X.loc[y.index][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(y), bool)
        t = y.to_numpy() > 0
        fn += int((t & ~p).sum()); fp += int((~t & p).sum())
    return fn, fp


Xi23, Yi23, _, _ = K.load_internal()
cat23 = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
fn23, fp23 = _luatdem23(Xi23, Yi23, cat23)
check("DJ, luat voi danh muc toan cohort, bo sot o cohort noi bo bay thuoc", fn23, 38)
check("DJ, luat voi danh muc toan cohort, bao nham", fp23, 11)
_r23 = np.random.default_rng(20261210)
dem23 = {}
fnmin = fnmax = fpmin = fpmax = None
for _ in range(1000):
    ix = _r23.integers(0, len(Xe3), len(Xe3))
    c = K.revise(K.audit(Xe3.iloc[ix].reset_index(drop=True), Ye3.iloc[ix].reset_index(drop=True), K.CN.FAM_DRUG),
                 K.CN.FAM_DRUG)
    for d, v in GOC23.items():
        for h in v:
            if h not in c[d]:
                dem23[(d, h, "bo")] = dem23.get((d, h, "bo"), 0) + 1
    for d in c:
        for h in c[d]:
            if h not in GOC23.get(d, set()):
                dem23[(d, h, "them")] = dem23.get((d, h, "them"), 0) + 1
    f1, f2 = _luatdem23(Xi23, Yi23, c)
    fnmin = f1 if fnmin is None else min(fnmin, f1); fnmax = f1 if fnmax is None else max(fnmax, f1)
    fpmin = f2 if fpmin is None else min(fpmin, f2); fpmax = f2 if fpmax is None else max(fpmax, f2)
check("DJ1, AXO blaHERA bi bo", dem23.get(("AXO", "blaHERA", "bo"), 0), 1000)
check("DJ1, CIP gyrA bi bo", dem23.get(("CIP", "gyrA", "bo"), 0), 1000)
check("DJ1, GEN aph bi bo", dem23.get(("GEN", "aph", "bo"), 0), 1000)
check("DJ1, GEN ant duoc them", dem23.get(("GEN", "ant", "them"), 0), 957)
check("DJ2, NAL qnr bi bo", dem23.get(("NAL", "qnr", "bo"), 0), 132)
check("DJ3, bien do bo sot qua 1.000 danh muc", fnmax - fnmin, 0)
check("DJ4, bien do bao nham qua 1.000 danh muc", fpmax - fpmin, 0)
DM23 = pd.read_csv(E10 / "dm_nhom_luat_am.csv")
du23 = DM23[DM23.R_ngoai >= 10]
check("DM, so thuoc du dieu kien", len(du23), 3)
check("DM3, so ca khang trong nhom luat am ngoai cohort, ba thuoc", int(du23.R_ngoai.sum()), 41)
check("DM3, so ca bat duoc o ngan sach", int(du23.bat_duoc.sum()), 0)

print("=" * 25, "dem thu hai muoi ba: DK, DL, DN")
# Duong khac: forward bang numpy tu state_dict, khong qua torch.nn; bo sot qua goi14 thay cho fn_q.
_sdK = {k: v.numpy() for k, v in _t22.load(E10 / "dk_ckpt/CHL_Infantis_best.pt", weights_only=False)["state_dict"].items()}
_trK = np.asarray(_sp22["CHL"]["train"], dtype=int)
_rowsK = np.concatenate([np.arange(_G22["node_ptr"][i], _G22["node_ptr"][i + 1]) for i in _trK])
_xK = _G22["x"][_rowsK].astype(np.float64)
_muK = _xK.mean(0); _scK = np.sqrt(np.maximum((_xK * _xK).mean(0) - _muK * _muK, 1e-12))
_featK = ((0.0 - _muK) / _scK).astype(np.float32)
_EK = _sdK["e.weight"][810:]


def _chayK(ho):
    H = []
    for h in ho:
        j = HO22.index(h)
        a = np.maximum(_featK @ _sdK["w1"] + _EK[j] @ _sdK["w1e"] + _sdK["b1"], 0)
        H.append(np.maximum(a @ _sdK["w2"] + _sdK["b2"], 0))
    z = np.maximum(np.mean(H, axis=0) @ _sdK["head.0.weight"].T + _sdK["head.0.bias"], 0)
    return float(1 / (1 + np.exp(-(z @ _sdK["head.3.weight"].T + _sdK["head.3.bias"])[0])))


check("DK1, DK2, chi floR", round(_chayK(["floR"]), 4), 1.0)
check("DK, floR cong tet cong aac", round(_chayK(["floR", "tet", "aac"]), 4), 0.0001)
check("DK, floR aph sul aac aadA, bo tet", round(_chayK(["floR", "aph", "sul", "aac", "aadA"]), 4), 0.9991)
check("DK, floR aph sul tet aadA, bo aac", round(_chayK(["floR", "aph", "sul", "tet", "aadA"]), 4), 0.9996)
check("DK, ho so Infantis dien hinh", round(_chayK(["floR", "aph", "sul", "tet", "aac", "aadA"]), 4), 0.0131)
labK = Ye3["CHL"].dropna()
XK = Xe3.loc[labK.index].to_numpy() > 0
yK = labK.to_numpy() > 0
svK = sv3.loc[labK.index].to_numpy()
trK = svK != "Infantis"
flK = XK[:, HO22.index("floR")]; teK = XK[:, HO22.index("tet")]; acK = XK[:, HO22.index("aac")]
check("DK, bay serovar huan luyen, mang tet va aac", int((trK & teK & acK).sum()), 150)
check("DK, trong do khang CHL", int(yK[trK & teK & acK].sum()), 6)
check("DK, bay serovar, mang floR khong du ca tet lan aac", int((trK & flK & ~(teK & acK)).sum()), 57)
check("DK, trong do khang CHL", int(yK[trK & flK & ~(teK & acK)].sum()), 56)
check("DK, bay serovar, mang ca floR tet aac", int((trK & flK & teK & acK).sum()), 3)
check("DK, Infantis mang ca floR tet aac", int((~trK & flK & teK & acK).sum()), 32)
check("DK, trong do khang CHL", int(yK[~trK & flK & teK & acK].sum()), 29)
SERO23 = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]


def _gopDL(thu, d, cot="key"):
    tot = 0.0
    for s23 in SERO23:
        g = pd.read_csv(thu / f"{d}_{s23}_test_predictions.csv", dtype={cot: str})
        y23 = g.y.to_numpy() > 0; p23 = g.probability.to_numpy()
        cols = [f for f in cat_sua[d] if f in Xe3.columns]
        lu23 = (Xe3.loc[g[cot]][cols].to_numpy() > 0).any(axis=1)
        tot += goi14(p23, y23, int(lu23.sum()))[0]
    return round(tot, 2)


check("DL1, CHL bo ngau nhien 0,3, bo sot ky vong gop", _gopDL(E10 / "dl_drop", "CHL"), 12.0)
check("DL3, AMP bo ngau nhien 0,3, bo sot ky vong gop", _gopDL(E10 / "dl_drop", "AMP"), 19.0)
gI = pd.read_csv(E10 / "dl_drop/CHL_Infantis_test_predictions.csv", dtype={"key": str})
check("DL2, CHL o Infantis, dien tich ROC khi bo ngau nhien",
      round(auc16(gI.y.to_numpy().astype(int), gI.probability.to_numpy()), 4), 0.9726)
for n23, muon in ((100, 37.87), (250, 33.99), (500, 49.0), (1000, 20.0)):
    check(f"DN, AMP co {n23}, bo sot ky vong gop", _gopDL(E10 / f"dn_n{n23}", "AMP"), muon)
gK = pd.read_csv(E10 / "dn_n500/AMP_Kentucky_test_predictions.csv", dtype={"key": str})
colsK = [f for f in cat_sua["AMP"] if f in Xe3.columns]
luKt = (Xe3.loc[gK.key][colsK].to_numpy() > 0).any(axis=1)
check("DN, o co 500 chi mot serovar sap: Kentucky",
      round(goi14(gK.probability.to_numpy(), gK.y.to_numpy() > 0, int(luKt.sum()))[0], 2), 21.0)

print("=" * 25, "dem thu hai muoi tu: DO, DP, DS, DT")
# Duong khac: khoa nhom la chuoi allele noi bang dau cach (khong phai frozenset), va so cap lech tinh bang
# C(n,2) tru C(n1,2) tru C(n0,2) thay cho n1*n0.
import re as _re24                                              # noqa: E402
E11 = ROOT / "results/gr1_era_20261211"
_d24 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
_sub = _re24.compile(r"=.*$")


def _al24(x):
    if not isinstance(x, str):
        return ""
    v = sorted({_sub.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - {"mdsA", "mdsB"})
    return " ".join(v)


AL24 = dict(zip(_d24.key.astype(str), _d24.AMR_genotypes.map(_al24)))
Xi24, Yi24, _, _ = K.load_internal()
CAT24 = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
SER24 = {"noi bo": (Xi24, Yi24, {k: "Typhimurium" for k in Yi24.index}),
         "ngoai cohort": (Xe3, Ye3, dict(zip(sv3.index, sv3.values)))}


def _do24(ten, chi_mang):
    X, Y, ser = SER24[ten]
    cap = lech = 0
    for d24 in K.PRIMARY:
        y = Y[d24].dropna()
        g = {}
        for k in y.index:
            a = AL24.get(str(k), "")
            if chi_mang and not a:
                continue
            g.setdefault(f"{ser.get(k, '?')}|{a}", []).append(float(y[k]) > 0)
        for v in g.values():
            n = len(v); n1 = int(sum(v)); n0 = n - n1
            cap += n * (n - 1) // 2
            lech += n * (n - 1) // 2 - n1 * (n1 - 1) // 2 - n0 * (n0 - 1) // 2
    return cap, lech


for ten24, chi24, muon in (("ngoai cohort", False, 0.009871), ("noi bo", False, 0.010215),
                           ("ngoai cohort", True, 0.003567), ("noi bo", True, 0.003537)):
    c24, l24 = _do24(ten24, chi24)
    check(f"DO, ti le cap lech nhan, {ten24}, {'chi bo gen mang allele' if chi24 else 'moi bo gen'}",
          round(l24 / c24, 6), muon)


def _co24(ten, chi_mang):
    """Tra (co bat, luat bo sot, luat bao nham) gop bay thuoc."""
    X, Y, ser = SER24[ten]
    bat = sot = sotbat = nham = nhambat = o = 0
    for d24 in K.PRIMARY:
        y = Y[d24].dropna()
        ids = [k for k in y.index if (not chi_mang) or AL24.get(str(k), "")]
        if not ids:
            continue
        yv = (y[ids].to_numpy() > 0)
        cols = [f for f in CAT24[d24] if f in X.columns]
        lu = (X.loc[ids][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ids), bool)
        g = {}
        for i, k in enumerate(ids):
            g.setdefault(f"{ser.get(k, '?')}|{AL24.get(str(k), '')}", []).append(i)
        fl = np.zeros(len(ids), bool)
        for v in g.values():
            if yv[v].any() and (~yv[v]).any():
                fl[v] = True
        o += len(ids); bat += int(fl.sum())
        s24 = yv & ~lu; n24 = (~yv) & lu
        sot += int(s24.sum()); sotbat += int((s24 & fl).sum())
        nham += int(n24.sum()); nhambat += int((n24 & fl).sum())
    return o, bat, sot, sotbat, nham, nhambat


o24, bat24, sot24, sb24, nh24, nb24 = _co24("ngoai cohort", False)
check("DS1, ti le o bi bat co, ngoai cohort", round(bat24 / o24, 4), 0.2169)
check("DS2, DP3, ti le ca bo sot bi bat", round(sb24 / sot24, 4), 0.8148)
check("DS3, ti le ca bao nham bi bat", round(nb24 / nh24, 4), 0.1667)
check("DS4, do chinh xac cua co", round((sb24 + nb24) / bat24, 4), 0.0199)
check("DP, so ca luat bo sot ngoai cohort, bay thuoc", sot24, 54)
o24b, bat24b, sot24b, sb24b, _, _ = _co24("ngoai cohort", True)
check("DP, ban han che: ca bo sot co sinh doi lech nhan", sb24b, 19)
check("DP, ban han che: ca bo sot khong co", sot24b - sb24b, 10)


def _dt24(ten):
    X, Y, ser = SER24[ten]
    R = FN = FP = 0
    for d24 in K.PRIMARY:
        y = Y[d24].dropna(); ids = list(y.index)
        yv = y.to_numpy() > 0
        cols = [f for f in CAT24[d24] if f in X.columns]
        lu = (X.loc[ids][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ids), bool)
        g = {}
        for i, k in enumerate(ids):
            g.setdefault(f"{ser.get(k, '?')}|{AL24.get(str(k), '')}", []).append(i)
        fl = np.zeros(len(ids), bool)
        for v in g.values():
            if yv[v].any() and (~yv[v]).any():
                fl[v] = True
        m = ~fl
        R += int((yv & m).sum()); FN += int((yv & ~lu & m).sum()); FP += int(((~yv) & lu & m).sum())
    return R, FN, FP
R24, FN24, FP24 = _dt24("noi bo")
check("DT1, luat bo sot noi bo sau khi loc", FN24, 2)
check("DT, luat bao nham noi bo sau khi loc", FP24, 5)
check("DT4, ca khang noi bo con lai sau khi loc", R24, 859)
Rn24, FNn24, _ = _dt24("ngoai cohort")
check("DT, luat bo sot ngoai cohort sau khi loc", FNn24, 10)

print("=" * 25, "dem thu hai muoi tu: DQ, DR")
import allele as _AL24                                          # noqa: E402
A24 = _AL24.load()[0]
check("DQ, DR, so cot ma tran allele", A24.shape[1], 42)
DQ24 = pd.read_csv(E11 / "dq_allele_nhom_luat_am.csv")
du24 = DQ24[DQ24.R_ngoai >= 10]
w24 = du24.R_ngoai / du24.R_ngoai.sum()
check("DQ1, DQ2, dien tich ROC gop muc allele", round(float((du24.auc_ngoai * w24).sum()), 4), 0.4553)
check("DQ3, so ca bat duoc muc allele", int(du24.bat_duoc.sum()), 0)
mDR = {}
for h24, thu24 in ((42, "dr_allele"), (7, "dr_allele_s7"), (2026, "dr_allele_s2026")):
    mDR[h24] = float(np.mean([auc16(pd.read_csv(E11 / thu24 / f"{d}_test_predictions.csv").y.to_numpy().astype(int),
                                    pd.read_csv(E11 / thu24 / f"{d}_test_predictions.csv").probability.to_numpy())
                              for d in GD22]))
check("DR1, DR2, GCN nut allele hat 42, trung binh nam thuoc", round(mDR[42], 4), 0.9368)
check("DR4, bien do ba hat cua GCN nut allele", round(max(mDR.values()) - min(mDR.values()), 4), 0.0248)

print("=" * 25, "dem thu hai muoi lam: DU, DV, DW, DX")
# Duong khac: dem bo sot va bao nham bang tay (_luatdem23), va co cheo dung tu dien tap allele chuoi.
E12 = ROOT / "results/gr1_era_20261212"
from itertools import product as _prod25                        # noqa: E402
_cu25 = {k: getattr(K, k) for k in ("N_MIN", "P_SAI", "P_THIEU", "P_NEN")}
_fn25 = set(); _fp25 = set(); _cat25 = set(); _nalqnr = 0; _bon25 = 0; _n25 = 0
for nm25, ps25, pt25, pn25 in _prod25([5, 10, 20], [0.15, 0.25, 0.35], [0.65, 0.75, 0.85], [0.15, 0.25, 0.35]):
    K.N_MIN, K.P_SAI, K.P_THIEU, K.P_NEN = nm25, ps25, pt25, pn25
    c25 = K.revise(K.audit(Xe3, Ye3, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    f1, f2 = _luatdem23(Xi23, Yi23, c25)
    _fn25.add(f1); _fp25.add(f2); _n25 += 1
    _cat25.add(tuple(sorted((d, h) for d in c25 for h in c25[d])))
    if "qnr" not in c25["NAL"]:
        _nalqnr += 1
    if ("blaHERA" not in c25["AXO"] and "gyrA" not in c25["CIP"] and "aph" not in c25["GEN"]
            and "ant" in c25["GEN"]):
        _bon25 += 1
for k25, v25 in _cu25.items():
    setattr(K, k25, v25)
check("DU, so to hop nguong", _n25, 81)
check("DU1, so o bo sot khac nhau qua 81 to hop", len(_fn25), 1)
check("DU1, gia tri bo sot ay", _fn25.pop(), 38)
check("DU2, so o bao nham khac nhau", len(_fp25), 1)
check("DU2, gia tri bao nham ay", _fp25.pop(), 11)
check("DU3, so danh muc khac nhau rut duoc", len(_cat25), 2)
check("DU4, so to hop co du bon cho doi hien tai", _bon25, 81)
check("DU, so to hop bo NAL qnr", _nalqnr, 9)


def _cheo25(dich, nguon, chi_mang):
    Xd, Yd = (Xi23, Yi23) if dich == "noi" else (Xe3, Ye3)
    _, Yn = (Xi23, Yi23) if nguon == "noi" else (Xe3, Ye3)
    o = bat = sot = sotbat = nham = nhambat = 0
    for d25 in K.PRIMARY:
        yn = Yn[d25].dropna()
        kho = {}
        for k in yn.index:
            kho.setdefault(AL24.get(str(k), ""), set()).add(float(yn[k]) > 0)
        yd = Yd[d25].dropna()
        ids = [k for k in yd.index if (not chi_mang) or AL24.get(str(k), "")]
        if not ids:
            continue
        yv = (yd[ids].to_numpy() > 0)
        cols = [f for f in CAT24[d25] if f in Xd.columns]
        lu = (Xd.loc[ids][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ids), bool)
        fl = np.array([(AL24.get(str(k), "") in kho) and ((not yv[i]) in kho[AL24.get(str(k), "")])
                       for i, k in enumerate(ids)])
        o += len(ids); bat += int(fl.sum())
        s25 = yv & ~lu; n25b = (~yv) & lu
        sot += int(s25.sum()); sotbat += int((s25 & fl).sum())
        nham += int(n25b.sum()); nhambat += int((n25b & fl).sum())
    return o, bat, sot, sotbat, nham, nhambat


o25, b25, s25, sb25, n25b, nb25 = _cheo25("ngoai", "noi", False)
check("DV1, co cheo bat duoc ca bo sot ngoai cohort", round(sb25 / s25, 4), 0.537)
check("DV2, ti le o bi bat cua co cheo, ngoai cohort", round(b25 / o25, 4), 0.3496)
check("DV4, do chinh xac co cheo, ngoai cohort", round((sb25 + nb25) / b25, 4), 0.0111)
o25n, b25n, s25n, sb25n, _, _ = _cheo25("noi", "ngoai", False)
check("DV3, co cheo bat duoc ca bo sot noi bo", round(sb25n / s25n, 4), 0.8947)
DW25 = pd.read_csv(E12 / "dw_gia.csv")
for ten25, chi25, muon in (("ngoai cohort", False, 50.3462), ("ngoai cohort", True, 18.8889),
                           ("noi bo", False, 153.3333), ("noi bo", True, 5.3333)):
    r25 = DW25[(DW25.cohort == ten25) & (DW25.chi_bo_gen_mang_allele == chi25)].iloc[0]
    check(f"DW, gia moi o sai, {ten25}, {'han che' if chi25 else 'moi bo gen'}", round(float(r25.gia_moi_o_sai), 4), muon)
D25 = pd.read_csv(E12 / "dw_duong_xep_hang.csv")
q25 = D25[(D25.cohort == "ngoai cohort") & (~D25.chi_bo_gen_mang_allele) & (D25.phan_tram_do_lai == 0.25)].iloc[0]
check("DW3, do lai 25 phan tram lay lai duoc bao nhieu", round(float(q25.ti_le_lay_lai), 4), 0.0577)
DX25 = pd.read_csv(E12 / "dx_diem_van_hanh.csv")
sa25 = DX25[(DX25.buoc == "sau khi loc") & (DX25.cohort == "noi bo")]
check("DX2, so thuoc con khoang khong chua 0 sau khi loc, noi bo", int((sa25.lo_bs > 0).sum()), 0)
sn25 = DX25[(DX25.buoc == "sau khi loc") & (DX25.cohort == "ngoai cohort")]
check("DX4, ti le bo sot gop ngoai cohort sau khi loc", round(float(sn25.FN.sum() / sn25.R.sum()), 4), 0.0049)
check("DX4, ti le bao nham gop ngoai cohort sau khi loc",
      round(float(sn25.FP.sum() / (sn25.n.sum() - sn25.R.sum())), 4), 0.0054)

print("=" * 25, "dem thu hai muoi sau: EA, EB, EC, ED")
# Duong khac: dien tich ROC qua hang (auc16) thay cho sklearn; hieu voi sinh doi tinh lai tu bang goc.
E13 = ROOT / "results/gr1_era_20261213"
M26 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/a11_internal_meta.csv", dtype={"key": str}).set_index("key")
for c26 in ("asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50"):
    M26[c26] = pd.to_numeric(M26[c26], errors="coerce")
am26 = set(); sot26 = set()
for d26 in K.PRIMARY:
    y26 = Yi23[d26].dropna()
    cols26 = [f for f in CAT24[d26] if f in Xi23.columns]
    lu26 = (Xi23.loc[y26.index][cols26].to_numpy() > 0).any(axis=1) if cols26 else np.zeros(len(y26), bool)
    am26 |= set(y26.index[~lu26]); sot26 |= set(y26.index[(y26.to_numpy() > 0) & ~lu26])
check("EA, EB, so bo gen bi luat bo sot o it nhat mot thuoc", len(sot26), 21)
check("EB, so bo gen trong nhom luat goi am", len(am26), 1129)
nhom26 = {}
for k26 in Xi23.index:
    nhom26.setdefault(AL24.get(str(k26), ""), []).append(k26)
hd = []; hc = []
for k26 in sorted(sot26):
    anh = [j for j in nhom26[AL24.get(str(k26), "")] if j != k26]
    if len(anh) >= 2:
        hd.append(float(M26.at[k26, "asm_stats_length_bp"]) - float(M26.loc[anh, "asm_stats_length_bp"].median()))
        hc.append(float(M26.at[k26, "asm_stats_n_contig"]) - float(M26.loc[anh, "asm_stats_n_contig"].median()))
check("EA4, so bo gen co nhom sinh doi tu hai bo gen khac tro len", len(hd), 20)
check("EA1, trung vi hieu do dai lap rap", round(float(np.median(hd)), 0), -10230.0)
check("EA3, trung vi hieu so contig", round(float(np.median(hc)), 1), -12.0)
check("EA1, so bo gen ngan hon sinh doi", int(sum(1 for v in hd if v < 0)), 16)
ids26 = sorted(am26)
y26v = np.array([k in sot26 for k in ids26]).astype(int)
for c26, muon in (("asm_stats_length_bp", 0.5839), ("asm_stats_n_contig", 0.7606), ("asm_stats_contig_n50", 0.712)):
    v26 = M26.loc[ids26, c26].to_numpy(dtype=float)
    a26 = auc16(y26v, v26)
    check(f"EB, dien tich ROC tho cua {c26}", round(max(a26, 1 - a26), 4), muon)
idt = [k for k in ids26 if not AL24.get(str(k), "")]
yt = np.array([k in sot26 for k in idt]).astype(int)
at = auc16(yt, M26.loc[idt, "asm_stats_n_contig"].to_numpy(dtype=float))
check("EB, phan lam sau: so contig trong nhom khong mang allele nao", round(max(at, 1 - at), 4), 0.8661)
check("EB, phan lam sau: so bo gen trong nhom ay", len(idt), 915)
EC26 = pd.read_csv(E13 / "ec_diem_khong_can_nhan.csv", dtype={"bo_gen": str})
# diem luu trong tep da lam tron 5 chu so, nen gia tri qua hang lech 0,0001 so voi 0,7510 cua console
check("EC1, dien tich ROC tinh qua hang tu diem da luu (lam tron 5 chu so)",
      round(auc16(EC26.bi_bo_sot.to_numpy().astype(int), EC26.diem.to_numpy()), 4), 0.7511)
ED26 = pd.read_csv(E13 / "ed_ba_cach.csv")
check("ED1, ED4, cach (a) bat duoc", int(ED26[ED26.cach.str.startswith("(a)")].o_sai_bat_duoc.iloc[0]), 9)
check("ED1, ED3, cach (b) bat duoc", int(ED26[ED26.cach.str.startswith("(b)")].o_sai_bat_duoc.iloc[0]), 2)
check("ED2, cach (c) bat duoc", int(ED26[ED26.cach.str.startswith("(c)")].o_sai_bat_duoc.iloc[0]), 3)

print("=" * 25, "dem thu hai muoi bay: EE, EF, EG, EH")
# Duong khac: cham lai co chuyen tiep bang vong lap theo nam, khong doc lai tep ket qua.
E14 = ROOT / "results/gr1_era_20261214"
import common as _C27                                           # noqa: E402
s27, _, _ = _C27.load()
nam27 = s27.year


def _ee27(chi_mang):
    o = bat = sot = sotbat = nham = nhambat = 0
    for Y in sorted(int(v) for v in nam27.unique())[1:]:
        for d27 in K.PRIMARY:
            y = Yi23[d27].dropna()
            kho = {}
            for k in y.index:
                if nam27[k] < Y:
                    kho.setdefault(AL24.get(str(k), ""), set()).add(float(y[k]) > 0)
            ids = [k for k in y.index if nam27[k] == Y and ((not chi_mang) or AL24.get(str(k), ""))]
            if not ids:
                continue
            yv = (y[ids].to_numpy() > 0)
            cols = [f for f in CAT24[d27] if f in Xi23.columns]
            lu = (Xi23.loc[ids][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ids), bool)
            fl = np.array([(AL24.get(str(k), "") in kho) and ((not yv[i]) in kho[AL24.get(str(k), "")])
                           for i, k in enumerate(ids)])
            o += len(ids); bat += int(fl.sum())
            s_ = yv & ~lu; n_ = (~yv) & lu
            sot += int(s_.sum()); sotbat += int((s_ & fl).sum())
            nham += int(n_.sum()); nhambat += int((n_ & fl).sum())
    return o, bat, sot, sotbat, nham, nhambat


o27, b27, s27n, sb27, n27, nb27 = _ee27(False)
check("EE, so o tu nam 2016 tro di", o27, 6585)
check("EE1, EE2, ca luat bo sot tu 2016 tro di", s27n, 16)
check("EE1, EE2, co chuyen tiep bat duoc", sb27, 14)
check("EE, ti le o bi bat cua co chuyen tiep", round(b27 / o27, 4), 0.566)
o27h, b27h, s27h, sb27h, _, _ = _ee27(True)
check("EE, ban han che: so o", o27h, 1379)
check("EE, ban han che: so o bi bat", b27h, 23)
EG27 = pd.read_csv(E14 / "eg_tung_nam.csv")
check("EG1, o sai truoc khi do lai, gop bay nam", int(EG27.o_sai_truoc.sum()), 15)
check("EG1, o sai con lai sau khi do lai", int(EG27.o_sai_con.sum()), 9)
check("EG4, so nam khong con o sai nao", int((EG27.o_sai_con == 0).sum()), 3)
EH27 = pd.read_csv(E14 / "eh_danh_muc_hang_nam.csv")
check("EH1, tong o sai cua danh muc co dinh, gop sau nam",
      int(EH27.bo_sot_co_dinh.sum() + EH27.bao_nham_co_dinh.sum()), 16)
check("EH1, tong o sai cua danh muc cap nhat hang nam",
      int(EH27.bo_sot_cap_nhat.sum() + EH27.bao_nham_cap_nhat.sum()), 17)
EH27b = pd.read_csv(E14 / "eh_cho_khac.csv")
check("EH3, so cho khac nam o cap hiem", int((EH27b.so_bo_gen_trong_kho_mang_ho < 20).sum()), 20)
check("EH3, tong so cho khac", len(EH27b), 24)

print("=" * 25, "dem thu hai muoi tam: EI, EJ, EK, EL")
# Duong khac: doc MIC thang tu source_samples.csv va tu anh xa khoa, khong qua common.load();
# cac cap sinh doi dem bang cach liet ke tung cap thay vi nhan hai bang dem.
E15 = ROOT / "results/gr1_era_20261215"
_ss = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
_m28 = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
_ss["gid"] = _ss["NCBI Accession Number"].map(_m28)
MIC28 = {}
for d28 in K.PRIMARY:
    MIC28[d28] = dict(zip(_ss.gid, pd.to_numeric(_ss[f"{d28} Rslt"], errors="coerce")))
check("EI, so bo gen doc duoc MIC AMP", int(pd.Series(MIC28["AMP"]).notna().sum()), 1167)

EI28 = pd.read_csv(E15 / "ei_khoang_cach_mic.csv")
for d28 in ("AUG", "AXO", "FOX"):           # ba thuoc it cap nhat, liet ke tung cap mot
    y28 = Yi23[d28].dropna()
    mic = MIC28[d28]
    ids = [k for k in y28.index if not pd.isna(mic.get(k, float("nan")))]
    luoi = sorted({float(mic[k]) for k in ids}); hng = {v: i for i, v in enumerate(luoi)}
    nh = {}
    for k in ids:
        nh.setdefault(AL24.get(str(k), ""), []).append(k)
    kc = []
    for al, ks in nh.items():
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                a, b = ks[i], ks[j]
                if (float(y28[a]) > 0) != (float(y28[b]) > 0):
                    kc.append(abs(hng[float(mic[a])] - hng[float(mic[b])]))
    r28 = EI28[EI28.thuoc == d28].iloc[0]
    check(f"EI, {d28}: so cap lech nhan", len(kc), int(r28.cap_lech))
    check(f"EI, {d28}: trung vi khoang cach bac luoi", float(np.median(kc)), float(r28.tv_bac_luoi))
    check(f"EI, {d28}: ti le cap ke nhau", round(sum(1 for v in kc if v == 1) / len(kc), 4), round(float(r28.ti_le_ke), 4))
check("EI1, trung vi gop bay thuoc (tu bang da luu)",
      float(EI28.tv_bac_luoi.median()), 3.0)
check("EI, tong so cap lech nhan noi bo", int(EI28.cap_lech.sum()), 29906)
check("EI, so thuoc co trung vi bac luoi duoi 2", int((EI28.tv_bac_luoi < 2).sum()), 1)

# nhan la mot nguong dat tren MIC: tinh lai tu cot Concl cua NARMS, khong dung nhan du an
_ss2 = _ss[_ss.gid.isin(set(map(str, Xi23.index)))]
lech28 = []
for d28 in K.PRIMARY:
    q = _ss2[[f"{d28} Rslt", f"{d28} Concl"]].dropna()
    q = q[q[f"{d28} Concl"].isin(["R", "S"])]
    for v, g in q.groupby(f"{d28} Rslt"):
        if g[f"{d28} Concl"].nunique() > 1:
            lech28.append((d28, v, len(g), int((g[f"{d28} Concl"] == "R").sum())))
check("EI phan lam sau, so (thuoc, gia tri MIC) mang ca hai ket luan", len(lech28), 1)
check("EI phan lam sau, thuoc do la FIS", bool(lech28[0][0] == "FIS"), True)
check("EI phan lam sau, gia tri do", float(lech28[0][1]), 256.0)
check("EI phan lam sau, so bo gen o do", lech28[0][2], 209)
check("EI phan lam sau, so bo gen duoc goi khang o do", lech28[0][3], 207)
check("EI phan lam sau, tong so gia tri MIC tren bay luoi",
      sum(len(str(v).split("/")) for v in EI28.luoi), 32)

EJ28 = pd.read_csv(E15 / "ej_hai_co.csv")
check("EJ, tong so o", int(EJ28.o.sum()), 8078)
check("EJ, tong so o sai cua luat", int(EJ28.o_sai.sum()), 49)
check("EJ, co MIC sat vach danh dau bao nhieu o", int(EJ28.co_mic_bat.sum()), 3404)
check("EJ, co sinh doi danh dau bao nhieu o", int(EJ28.co_sd_bat.sum()), 48)
check("EJ1, so o sai co MIC bat duoc", int(EJ28.co_mic_bat_sai.sum()), 33)
check("EJ1, so o sai co sinh doi bat duoc", int(EJ28.co_sd_bat_sai.sum()), 9)
check("EJ, gia cua co MIC", round(EJ28.co_mic_bat.sum() / EJ28.co_mic_bat_sai.sum(), 1), 103.2)
check("EJ, gia cua co sinh doi", round(EJ28.co_sd_bat.sum() / EJ28.co_sd_bat_sai.sum(), 1), 5.3)
check("EJ phan lam sau, so lan do lai co MIC can de bat 9 o sai",
      round(EJ28.co_mic_bat.sum() * 9 / EJ28.co_mic_bat_sai.sum(), 0), 928.0)

EK28 = pd.read_csv(E15 / "ek_co_phan_giai.csv")
q28 = EK28[EK28.cau_hoi_con_nghia]
check("EK, so thuoc co tu hai gia tri MIC mang nhan khang", len(q28), 2)
check("EK, hai thuoc do la AXO va TET", bool(sorted(q28.thuoc) == ["AXO", "TET"]), True)
check("EK2 (tinh lai o hai thuoc con nghia), so o bo sot", int(q28.bo_sot.sum()), 10)
check("EK2 (tinh lai), so o bo sot nam o vach", int(q28.bo_sot_o_vach.sum()), 0)
check("EK2 (tinh lai), so o bo sot nam o dinh thang", int(q28.bo_sot_o_dinh.sum()), 9)
check("EK, nam thuoc con lai chi co mot gia tri mang nhan khang",
      int((EK28.so_gia_tri_mang_nhan_khang == 1).sum()), 5)

EL28 = pd.read_csv(E15 / "el_ngoai_mic.csv")
_c28 = EL28[EL28.co_serovar]; _k28 = EL28[~EL28.co_serovar]
check("EL3, so cap lech nhan cohort ngoai (cung serovar)", int(_c28.cap_lech.sum()), 2970)
check("EL4, ti le cap lech nhan cung serovar", round(_c28.cap_lech.sum() / _c28.cap_tong.sum(), 5), 0.00862)
check("EL4, ti le cap lech nhan khi bo serovar", round(_k28.cap_lech.sum() / _k28.cap_tong.sum(), 5), 0.00983)
check("EL4, bo serovar lam ti le tang", bool(_k28.cap_lech.sum() / _k28.cap_tong.sum() > _c28.cap_lech.sum() / _c28.cap_tong.sum()), True)
check("EL, so thuoc ngoai khong co cap lech nhan nao", int((_c28.cap_lech == 0).sum()), 2)
check("EI, ti le cap ke nhau noi bo tren luoi co nhan",
      round(float((EI28.ti_le_ke * EI28.cap_lech).sum() / EI28.cap_lech.sum()), 4), 0.0362)

print("=" * 25, "dem 28, phan hieu chinh: luoi day")
# Duong khac: dung lai luoi tu MIC28 (doc thang tu source_samples) va dem cap cho ba thuoc it cap nhat.
LD28 = pd.read_csv(E15 / "ei_luoi_day.csv")
check("hieu chinh, so thuoc mat it nhat mot bac vi du an bo o trung gian",
      int((LD28.bac_mat != "khong").sum()), 4)
check("hieu chinh, cac bac bi mat dung la 16, 16, 16 va 8",
      bool(sorted(LD28[LD28.bac_mat != "khong"].bac_mat.tolist()) == ["16", "16", "16", "8"]), True)
check("hieu chinh, so thuoc co trung vi duoi 2 tren luoi co nhan", int((LD28.tv_luoi_co_nhan < 2).sum()), 1)
check("hieu chinh, so thuoc co trung vi duoi 2 tren luoi day", int((LD28.tv_luoi_day < 2).sum()), 0)
_n28 = int(LD28.cap_lech.sum())
check("hieu chinh, ti le cap ke nhau tren luoi co nhan",
      round(float((LD28.ke_luoi_co_nhan * LD28.cap_lech).sum() / _n28), 4), 0.0362)
check("hieu chinh, ti le cap ke nhau tren luoi day",
      round(float((LD28.ke_luoi_day * LD28.cap_lech).sum() / _n28), 4), 0.0014)
_chl = LD28[LD28.thuoc == "CHL"].iloc[0]
check("hieu chinh, CHL trung vi tren luoi co nhan", float(_chl.tv_luoi_co_nhan), 1.0)
check("hieu chinh, CHL ti le ke nhau tren luoi co nhan", round(float(_chl.ke_luoi_co_nhan), 4), 0.5522)
check("hieu chinh, CHL trung vi tren luoi day", float(_chl.tv_luoi_day), 2.0)
check("hieu chinh, CHL ti le ke nhau tren luoi day", round(float(_chl.ke_luoi_day), 4), 0.0)
for d28 in ("AUG", "FOX"):      # kiem bang tay rang bac bi mat chi mang o trung gian
    _c = _ss2[f"{d28} Concl"]; _r = pd.to_numeric(_ss2[f"{d28} Rslt"], errors="coerce")
    check(f"hieu chinh, {d28} o MIC 16 deu la trung gian",
          bool(sorted(_c[_r == 16].dropna().unique()) == ["I"]), True)
_c = _ss2["TET Concl"]; _r = pd.to_numeric(_ss2["TET Rslt"], errors="coerce")
check("hieu chinh, TET o MIC 8 deu la trung gian", bool(sorted(_c[_r == 8].dropna().unique()) == ["I"]), True)

LDE28 = pd.read_csv(E15 / "el_luoi_day.csv")
check("hieu chinh ngoai, so thuoc mat bac", int((LDE28.bac_mat != "khong").sum()), 2)
check("hieu chinh ngoai, tong cap lech nhan", int(LDE28.cap_lech.sum()), 2970)
_ne = int(LDE28.cap_lech.sum())
check("hieu chinh ngoai, ti le ke nhau tren luoi co nhan",
      round(float((LDE28.ke_luoi_co_nhan * LDE28.cap_lech).sum() / _ne), 4), 0.004)
check("hieu chinh ngoai, ti le ke nhau tren luoi day",
      round(float((LDE28.ke_luoi_day * LDE28.cap_lech).sum() / _ne), 4), 0.004)
check("hieu chinh ngoai, so thuoc co trung vi duoi 2 tren luoi day",
      int((LDE28.tv_luoi_day.fillna(9) < 2).sum()), 0)

print("=" * 25, "dem thu hai muoi chin: EM, EN2, EO, EP")
# Duong khac: goi kháng tinh thang tu cot cua danh muc thay vi qua K.rule_pred;
# cap sinh doi dem bang liet ke tung cap cho thuoc it o nhat.
E16 = ROOT / "results/gr1_era_20261216"
_cl29 = {d: _ss.set_index("gid")[f"{d} Concl"].to_dict() for d in K.PRIMARY}
EM29 = pd.read_csv(E16 / "em_o_trung_gian.csv")
tong_i = goi_i = tong_r = goi_r = tong_s = goi_s = 0
for d29 in K.PRIMARY:
    cols = [f for f in CAT24[d29] if f in Xi23.columns]
    if not cols:
        continue
    co = (Xi23[cols].to_numpy() > 0).any(axis=1)
    cl = np.array([_cl29[d29].get(str(k), "") for k in Xi23.index])
    if (cl == "I").sum() == 0:
        continue
    tong_i += int((cl == "I").sum()); goi_i += int(co[cl == "I"].sum())
    tong_r += int((cl == "R").sum()); goi_r += int(co[cl == "R"].sum())
    tong_s += int((cl == "S").sum()); goi_s += int(co[cl == "S"].sum())
check("EM, so o trung gian noi bo", tong_i, 91)
check("EM1, luat goi khang bao nhieu o trung gian", goi_i, 5)
check("EM1, ti le goi khang o trung gian", round(goi_i / tong_i, 4), 0.0549)
check("EM2, ti le goi khang o nhan khang", round(goi_r / tong_r, 4), 0.9595)
check("EM2, ti le goi khang o nhan khong khang", round(goi_s / tong_s, 4), 0.001)
check("EM2, trung gian nam han giua hai nhom", bool(goi_s / tong_s < goi_i / tong_i < goi_r / tong_r), True)
check("EM3, AUG: so o trung gian duoc goi khang",
      int(EM29[EM29.thuoc == "AUG"]["goi_khang_trung_gian"].iloc[0] * EM29[EM29.thuoc == "AUG"]["o_trung_gian"].iloc[0]), 0)

EN29 = pd.read_csv(E16 / "en2_hai_chinh_sach.csv")
check("EN2, tong o co nhan", int(EN29.o_co_nhan.sum()), 8078)
check("EN2, tong o sai duoi chinh sach vut", int(EN29.o_sai_vut.sum()), 49)
check("EN2, tong o trung gian", int(EN29.o_trung_gian.sum()), 91)
check("EN2.1, so o bo sot them", int(EN29.bo_sot_them.sum()), 86)
check("EN2.1, so o bao nham them", int(EN29.bao_nham_them.sum()), 0)
check("EN2, so o bo sot them bang so o trung gian khong duoc goi khang", int(EN29.bo_sot_them.sum()), tong_i - goi_i)
check("EN2.2, tong o sai duoi chinh sach gop", int(EN29.o_sai_gop.sum()), 135)
check("EN2.3, ti le sai trong rieng o trung gian", round(int(EN29.bo_sot_them.sum()) / 91, 4), 0.9451)
check("EN2.4, AUG them bao nhieu o bo sot", int(EN29[EN29.thuoc == "AUG"].bo_sot_them.iloc[0]), 68)

EO29 = pd.read_csv(E16 / "eo_dai_trung_gian.csv")
_co29 = EO29[EO29.o_trung_gian > 0]
check("EO, so cap xet (bon thuoc co o trung gian)", int(_co29.cap.sum()), 1680468)
check("EO, so cap lech ba lop", int(_co29.cap_lech.sum()), 23981)
check("EO1, ti le cap co trung gian trong cap lech",
      round(int(_co29.cap_lech_co_trung_gian.sum()) / int(_co29.cap_lech.sum()), 4), 0.5085)
check("EO1, ti le cap co trung gian trong moi cap",
      round(int(_co29.cap_co_trung_gian.sum()) / int(_co29.cap.sum()), 4), 0.0078)
# TET it o trung gian nhat trong bon thuoc: liet ke tung cap mot
_clT = _cl29["TET"]
_nhT = {}
for k in Xi23.index:
    if _clT.get(str(k), "") in ("S", "I", "R"):
        _nhT.setdefault(AL24.get(str(k), ""), []).append(k)
_lech = _lechi = 0
for al, ks in _nhT.items():
    for i in range(len(ks)):
        for j in range(i + 1, len(ks)):
            a, b = _clT[str(ks[i])], _clT[str(ks[j])]
            if a != b:
                _lech += 1
                if "I" in (a, b):
                    _lechi += 1
_rT = EO29[EO29.thuoc == "TET"].iloc[0]
check("EO, TET: so cap lech ba lop (liet ke tung cap)", _lech, int(_rT.cap_lech))
check("EO, TET: so cap lech co trung gian", _lechi, int(_rT.cap_lech_co_trung_gian))
KC29 = pd.read_csv(E16 / "eo_khoang_cach.csv")
_k29 = KC29[KC29.cap_lech_co_tg > 0]
check("EO phan lam sau, so cap lech co trung gian", int(_k29.cap_lech_co_tg.sum()), 12194)
check("EO phan lam sau, ti le ke nhau cua cap co trung gian",
      round(float((_k29.ke_co_tg * _k29.cap_lech_co_tg).sum() / _k29.cap_lech_co_tg.sum()), 4), 0.6145)
check("EO phan lam sau, TET ti le ke nhau", round(float(KC29[KC29.thuoc == "TET"].ke_co_tg.iloc[0]), 4), 0.9901)

EP29 = pd.read_csv(E16 / "ep_hai_chinh_sach.csv")
_v29 = EP29[EP29.chinh_sach == "vut"]; _g29 = EP29[EP29.chinh_sach == "gop"]
check("EP, chinh sach vut: o, o sai truoc, do lai, o sai con",
      [int(_v29.o.sum()), int(_v29.o_sai_truoc.sum()), int(_v29.do_lai.sum()), int(_v29.o_sai_con.sum())],
      [1379, 15, 23, 9])
check("EP, chinh sach gop: o, o sai truoc, do lai, o sai con",
      [int(_g29.o.sum()), int(_g29.o_sai_truoc.sum()), int(_g29.do_lai.sum()), int(_g29.o_sai_con.sum())],
      [1435, 66, 54, 36])
check("EP1, chinh sach gop cat bao nhieu phan o sai",
      round(1 - int(_g29.o_sai_con.sum()) / int(_g29.o_sai_truoc.sum()), 4), 0.4545)
check("EP2, gia cua hai chinh sach",
      [round(int(_v29.do_lai.sum()) / (int(_v29.o_sai_truoc.sum()) - int(_v29.o_sai_con.sum())), 1),
       round(int(_g29.do_lai.sum()) / (int(_g29.o_sai_truoc.sum()) - int(_g29.o_sai_con.sum())), 1)], [3.8, 1.8])
KH29 = pd.read_csv(E16 / "ep_cho_khac_danh_muc.csv")
check("EP4, so cho khac giua hai danh muc", len(KH29), 3)
check("EP4, ca ba deu chi danh muc noi bo co", int((KH29.o_dau == "chi danh muc noi bo co").sum()), 3)
check("EP4, hai trong ba cap la cap ma ban sua da loai",
      int(sum(1 for _, r in KH29.iterrows() if (r.thuoc, r.ho_gene) in {("AXO", "blaHERA"), ("AUG", "blaCARB")})), 2)

print("=" * 25, "dem thu ba muoi: EQ, ER, ES, ET")
# Duong khac: dung bang dai mot dong moi o roi groupby, thay cho vong lap long cua ngoai30.py.
E17 = ROOT / "results/gr1_era_20261217"
_m30 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
_nam30 = dict(zip(_m30.key.astype(str), pd.to_numeric(_m30.year, errors="coerce")))
_Xe30, _Ye30, _sve30 = K.load_external()
_SV30 = {str(k): v for k, v in _sve30.items()} if hasattr(_sve30, "items") else dict(zip(map(str, _Xe30.index), _sve30))
check("EQ, so bo gen ngoai co nam thu thap",
      sum(1 for k in _Xe30.index if not pd.isna(_nam30.get(str(k), np.nan))), 2463)
_Xi30, _Yi30, _, _ = K.load_internal()
_Yi30 = _Yi30.copy()
for _d in K.DRUGS:
    if _d not in _Yi30.columns:
        _Yi30[_d] = np.nan
_cat30 = K.revise(K.audit(_Xi30, _Yi30, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
_khac30 = {d: (set(_cat30.get(d, [])) ^ set(cat_sua.get(d, []))) for d in K.PRIMARY}
check("EQ, danh muc noi bo khac danh muc ngoai o dung mot ho gene",
      sum(len(v) for v in _khac30.values()), 1)
check("EQ, ho gene do la blaHERA cua AXO", bool(_khac30["AXO"] == {"blaHERA"}), True)

# bang dai: mot dong moi o duoc cham
_rows30 = []
for _d in K.PRIMARY:
    _y = _Ye30[_d].dropna()
    _ids = [k for k in _y.index if not pd.isna(_nam30.get(str(k), np.nan)) and AL24.get(str(k), "")]
    if not _ids:
        continue
    _lu = K.rule_pred(_Xe30.loc[_ids], _cat30, _d)
    for i, k in enumerate(_ids):
        sk = str(k)
        _rows30.append((int(_nam30[sk]), _d, _SV30.get(sk, ""), AL24.get(sk, ""),
                        bool(float(_y[k]) > 0), bool(_lu[i])))
D30 = pd.DataFrame(_rows30, columns=["nam", "thuoc", "sv", "al", "y", "lu"])
_nams30 = sorted(D30.nam.unique())
D30 = D30[D30.nam > _nams30[0]].copy()
_kho30 = {}
for _n, _dd, _sv, _al, _y, _ in _rows30:
    _kho30.setdefault((_dd, _sv, _al), []).append((_n, _y))
def _co_sinh_doi(r):
    ds = _kho30.get((r.thuoc, r.sv, r.al), [])
    return any(n < r.nam and y == (not r.y) for n, y in ds)
D30["bat"] = D30.apply(_co_sinh_doi, axis=1)
D30["sai"] = D30.y != D30.lu
EQ30 = pd.read_csv(E17 / "eq_theo_nam.csv")
check("EQ, tong so o duoc cham", len(D30), int(EQ30.o.sum()))
check("EQ, tong so o bi danh dau", int(D30.bat.sum()), int(EQ30.o_bat.sum()))
check("EQ, tong so o sai", int(D30.sai.sum()), int(EQ30.o_sai.sum()))
check("EQ, so o sai bat duoc", int((D30.sai & D30.bat).sum()), int(EQ30.o_sai_bat.sum()))
check("EQ1, so o bo sot va so bat duoc",
      [int((D30.y & ~D30.lu).sum()), int((D30.y & ~D30.lu & D30.bat).sum())], [29, 17])
check("EQ, so o bao nham va so bat duoc",
      [int((~D30.y & D30.lu).sum()), int((~D30.y & D30.lu & D30.bat).sum())], [71, 4])
check("EQ2, ti le o bi danh dau", round(float(D30.bat.mean()), 4), 0.0342)
check("EQ3, gia", round(int(D30.bat.sum()) / int((D30.sai & D30.bat).sum()), 1), 12.6)
S30 = pd.read_csv(E17 / "eq_theo_serovar.csv")
check("EQ4, so serovar bat duoc it nhat mot o sai", int((S30.o_sai_bat >= 1).sum()), 6)
check("EQ, so serovar", len(S30), 8)

ER30 = pd.read_csv(E17 / "er_tung_nam.csv")
check("ER1, muc cat", round(1 - int(ER30.o_sai_con.sum()) / int(ER30.o_sai.sum()), 4), 0.21)
check("ER2, so lan do lai tren tong o", round(int(ER30.o_bat.sum()) / int(ER30.o.sum()), 4), 0.0342)
check("ER, o sai truoc va o sai con lai",
      [int(ER30.o_sai.sum()), int(ER30.o_sai_con.sum())], [100, 79])
check("ER, ti le o bao nham trong tong o sai (ngoai)",
      round(int((~D30.y & D30.lu).sum()) / int(D30.sai.sum()), 4), 0.71)
SR30 = pd.read_csv(E17 / "er_theo_serovar.csv")
check("ER4, so serovar du nguong ket thuc khong con o sai",
      int(((SR30.o_sai >= 5) & (SR30.o_sai_con == 0)).sum()), 0)

# ES: tinh lai ban bo serovar tren chinh bang dai
_kho30b = {}
for _n, _dd, _sv, _al, _y, _ in _rows30:
    _kho30b.setdefault((_dd, _al), []).append((_n, _y))
D30["bat_bo_sv"] = D30.apply(lambda r: any(n < r.nam and y == (not r.y) for n, y in _kho30b.get((r.thuoc, r.al), [])), axis=1)
ES30 = pd.read_csv(E17 / "es_hai_ban.csv")
check("ES1, so o danh dau khi bo serovar", int(D30.bat_bo_sv.sum()), int(ES30[ES30.ban == "bo serovar"].o_bat.iloc[0]))
check("ES1, muc tang so o danh dau",
      round(int(D30.bat_bo_sv.sum()) / int(D30.bat.sum()) - 1, 4), 0.3132)
check("ES2, so o sai bat duoc cua hai ban",
      [int((D30.sai & D30.bat).sum()), int((D30.sai & D30.bat_bo_sv).sum())], [21, 21])
check("ES3, gia cua ban bo serovar",
      round(int(D30.bat_bo_sv.sum()) / int((D30.sai & D30.bat_bo_sv).sum()), 1), 16.6)
check("ES4, so o chi ban bo serovar danh dau", int((D30.bat_bo_sv & ~D30.bat).sum()), 83)

ET30 = pd.read_csv(E17 / "et_danh_muc_hang_nam.csv")
check("ET1, o sai cua hai danh muc",
      [int(ET30.o_sai_co_dinh.sum()), int(ET30.o_sai_cap_nhat.sum())], [100, 94])
check("ET1, danh muc cap nhat tot hon", bool(ET30.o_sai_cap_nhat.sum() < ET30.o_sai_co_dinh.sum()), True)
KT30 = pd.read_csv(E17 / "et_cho_khac.csv")
check("ET2, so cap khac nhau", len(KT30.drop_duplicates(["thuoc", "ho_gene", "o_dau"])), 1)
check("ET2, cap do la AXO blaHERA",
      bool((KT30.thuoc.iloc[0], KT30.ho_gene.iloc[0]) == ("AXO", "blaHERA")), True)
check("ET4, so nam danh muc cap nhat tot hon", int((ET30.o_sai_cap_nhat < ET30.o_sai_co_dinh).sum()), 4)

print("=" * 25, "dem thu ba muoi mot: EU, EV, EW, EX")
# Duong khac: dung lai bang dai D30 cua khoi dem 30, tinh trang thai nhom bang groupby.
E18 = ROOT / "results/gr1_era_20261218"
EU31 = pd.read_csv(E18 / "eu_moi_o.csv", dtype={"bo_gen": str})
check("EU, tong so o duoc cham", len(EU31), 7742)
_bn31 = EU31[(~EU31.nhan_khang) & EU31.luat_khang]
_bs31 = EU31[EU31.nhan_khang & (~EU31.luat_khang)]
check("EU, so o bao nham", len(_bn31), 71)
check("EU, so o bo sot", len(_bs31), 29)
_cap31 = {}
for _, _r in _bn31.iterrows():
    for _f in str(_r.ho_mang).split("/"):
        if _f:
            _cap31[(_r.thuoc, _f)] = _cap31.get((_r.thuoc, _f), 0) + 1
_sx31 = sorted(_cap31.items(), key=lambda kv: -kv[1])
check("EU1, cap nhieu o bao nham nhat la AXO blaHERA", bool(_sx31[0][0] == ("AXO", "blaHERA")), True)
check("EU1, so o cua cap do", _sx31[0][1], 23)
check("EU1, ti le cua cap do", round(_sx31[0][1] / len(_bn31), 4), 0.3239)
check("EU2, ba cap nhieu nhat chiem bao nhieu",
      round(sum(v for _, v in _sx31[:3]) / len(_bn31), 4), 0.6338)
check("EU4, ti le o bao nham mang dung mot ho gene",
      round(float((_bn31.so_ho_mang == 1).mean()), 4), 0.9859)
EV31 = pd.read_csv(E18 / "ev_phan_bo.csv", index_col=0)
check("EV, so o bao nham co nhom rong", int(EV31.loc["nhom rong", "o bao nham"]), 60)
check("EV3, ti le o bao nham co nhom rong", round(60 / 71, 4), 0.8451)
check("EV3, ti le o bo sot co nhom rong", round(int(EV31.loc["nhom rong", "o bo sot"]) / 29, 4), 0.4138)
check("EV2, ti le o bao nham co nhom nhat quan",
      round(int(EV31.loc["nhom nhat quan", "o bao nham"]) / 71, 4), 0.0986)
check("EV, so o bo sot co nhom nhat quan", int(EV31.loc["nhom nhat quan", "o bo sot"]), 0)
check("EV, so o bao nham bi danh dau", int(EV31.loc["nhom co nhan khac", "o bao nham"]), 4)
check("EV, so o bo sot bi danh dau", int(EV31.loc["nhom co nhan khac", "o bo sot"]), 17)
EW31 = pd.read_csv(E18 / "ew_danh_muc_rieng.csv")
check("EW1, tong o sai cua danh muc chung",
      int((EW31.bo_sot_chung + EW31.bao_nham_chung).sum()), 100)
check("EW1, tong o sai cua danh muc rieng theo serovar",
      int((EW31.bo_sot_rieng + EW31.bao_nham_rieng).sum()), 98)
check("EW2, so o bao nham cua hai danh muc",
      [int(EW31.bao_nham_chung.sum()), int(EW31.bao_nham_rieng.sum())], [71, 69])
check("EW3, so o bo sot cua hai danh muc",
      [int(EW31.bo_sot_chung.sum()), int(EW31.bo_sot_rieng.sum())], [29, 29])
EX31 = pd.read_csv(E18 / "ex_hai_co.csv", dtype={"bo_gen": str})
check("EX, tong so o", len(EX31), 7742)
check("EX1, so o co gene yeu danh dau", int(EX31.co_gene_yeu.sum()), 2)
check("EX2, so o bao nham moi co bat duoc",
      [int((EX31.co_gene_yeu & (~EX31.nhan_khang) & EX31.luat_khang).sum()),
       int((EX31.co_sinh_doi & (~EX31.nhan_khang) & EX31.luat_khang).sum())], [2, 4])
check("EX, co gene yeu khong bat o bo sot nao",
      int((EX31.co_gene_yeu & EX31.nhan_khang & (~EX31.luat_khang)).sum()), 0)
_sai31 = EX31.nhan_khang != EX31.luat_khang
check("EX4, hop hai co bat bao nhieu o sai",
      int(((EX31.co_sinh_doi | EX31.co_gene_yeu) & _sai31).sum()), 23)
check("EX4, ti le hop hai co bat duoc", round(23 / int(_sai31.sum()), 4), 0.23)
EW4 = pd.read_csv(E18 / "ew4_hau_kiem.csv", dtype={"bo_gen": str})
_sc = EW4.nhan_khang != EW4.luat_chung
_sr = EW4.nhan_khang != EW4.luat_rieng
check("EW4, ti le hau kiem lay lai duoc duoi hai danh muc",
      [round(int((_sc & EW4.co_sinh_doi).sum()) / int(_sc.sum()), 4),
       round(int((_sr & EW4.co_sinh_doi).sum()) / int(_sr.sum()), 4)], [0.21, 0.2143])

print("=" * 25, "dem thu ba muoi hai: EY, EZ, FA, FB")
# Duong khac: dem lai o sai bang vong lap tay tren tung thuoc, khong qua hepdm.dem_sai.
E19 = ROOT / "results/gr1_era_20261219"
_cat32 = K.revise(K.audit(_Xi30, _Yi30, K.CN.FAM_DRUG), K.CN.FAM_DRUG)   # danh muc nen cua cohort ngoai


# dung lai bang dai D30 (mot dong moi o) tu khoi dem 30: them cot luat theo danh muc bat ky
_ids32 = {}
for d32 in K.PRIMARY:
    if d32 not in _Ye30.columns:
        continue
    _y = _Ye30[d32].dropna()
    _ii = [k for k in _y.index if not pd.isna(_nam30.get(str(k), np.nan))
           and AL24.get(str(k), "") and int(_nam30[str(k)]) > sorted({int(_nam30[str(k2)])
           for d3 in K.PRIMARY if d3 in _Ye30.columns
           for k2 in _Ye30[d3].dropna().index
           if not pd.isna(_nam30.get(str(k2), np.nan)) and AL24.get(str(k2), "")})[0]]
    if _ii:
        _ids32[d32] = (_ii, np.array([float(_y[k]) > 0 for k in _ii]))
check("EY, tong so o ngoai (dung lai)", sum(len(v[0]) for v in _ids32.values()), 7742)


def _dem32(cat):
    s = n = 0
    for d32, (ii, yv) in _ids32.items():
        cols = [f for f in cat.get(d32, []) if f in _Xe30.columns]
        lu = (_Xe30.loc[ii][cols].to_numpy() > 0).any(axis=1) if cols else np.zeros(len(ii), bool)
        s += int((yv & ~lu).sum()); n += int(((~yv) & lu).sum())
    return s, n


check("EY, nen ngoai: bo sot va bao nham", list(_dem32(_cat32)), [29, 71])
_bo = {k: list(v) for k, v in _cat32.items()}
_bo["AXO"] = [f for f in _bo["AXO"] if f != "blaHERA"]
check("EY1, bo (AXO, blaHERA): bo sot va bao nham", list(_dem32(_bo)), [29, 48])
EY32 = pd.read_csv(E19 / "ey_bo_tung_cap.csv")
check("EY, so cap bo duoc", len(EY32), 20)
check("EY2, so cap co lai rong duong", int((EY32.lai_rong > 0).sum()), 1)
check("EY3, cap lai rong lon nhat",
      bool(EY32.sort_values("lai_rong", ascending=False).iloc[0].ho_gene == "blaHERA"), True)
check("EY4, lai rong lon nhat", int(EY32.lai_rong.max()), 23)
check("EY, cap ay khong them o bo sot nao",
      int(EY32[(EY32.thuoc == "AXO") & (EY32.ho_gene == "blaHERA")].them_bo_sot.iloc[0]), 0)
EZ32 = pd.read_csv(E19 / "ez_duong_tham_lam.csv")
check("EZ2, so buoc tham lam tren cohort ngoai", len(EZ32), 1)
check("EZ1, o sai sau khi tham lam dung", int(EZ32.o_sai.iloc[-1]), 77)
FN32 = pd.read_csv(E19 / "fa_duong_noi_bo.csv")
check("FA, so buoc tham lam tren cohort noi bo", len(FN32), 1)
check("FA, cap ma cohort noi bo bo la AMP blaHERA",
      bool((FN32.thuoc.iloc[0], FN32.ho_gene.iloc[0]) == ("AMP", "blaHERA")), True)
check("FA4, hai tap cap bo khong giao nhau",
      len(set(zip(EZ32.thuoc, EZ32.ho_gene)) & set(zip(FN32.thuoc, FN32.ho_gene))), 0)
_bo2 = {k: list(v) for k, v in _cat32.items()}
_bo2["AMP"] = [f for f in _bo2["AMP"] if f != "blaHERA"]
check("FA1, chuyen phep bo cua noi bo sang ngoai: bo sot va bao nham", list(_dem32(_bo2)), [46, 71])
FA32 = pd.read_csv(E19 / "fa_chuyen.csv")
check("FA1, lai chuyen o cohort ngoai", int(FA32[FA32.cham_o == "ngoai"].lai_chuyen.iloc[0]), -17)
check("FA2, lai chuyen o cohort noi bo", int(FA32[FA32.cham_o == "noi bo"].lai_chuyen.iloc[0]), 0)
FB32 = pd.read_csv(E19 / "fb_ca_quy_trinh.csv")
check("FB, ba danh muc deu co cung ngan sach do lai",
      sorted(set(FB32.do_lai.astype(int))), [265])
check("FB, ba danh muc deu bat duoc cung so o sai",
      sorted(set(FB32.o_sai_bat.astype(int))), [21])
check("FB1, o sai con lai cua ban chuyen sang",
      int(FB32[FB32.danh_muc.str.startswith("hep hoc o noi bo")].o_sai_con.iloc[0]), 96)
check("FB, o sai con lai cua ban trong mau",
      int(FB32[FB32.danh_muc.str.startswith("hep hoc o ngoai")].o_sai_con.iloc[0]), 56)
check("FB3, gia cua ca ba danh muc bang nhau",
      len(set(FB32.gia.round(3))), 1)

print("=" * 25, "dem thu ba muoi ba: FC, FD, FE, FF")
# Duong khac: dem bo gen mang mot ho gene MOT MINH bang vong lap tay, khong qua K.audit;
# va kiem duong thay bang phan phoi sieu boi tinh thang.
from scipy.stats import hypergeom as _hg          # noqa: E402
E20 = ROOT / "results/gr1_era_20261220"
_khac33 = [f for f in K.CN.FAM_DRUG["AXO"] if f != "blaHERA" and f in _Xe30.columns]
_y33 = _Ye30["AXO"].dropna()
_don33 = [k for k in _y33.index if float(_Xe30.at[k, "blaHERA"]) > 0
          and not (_Xe30.loc[k, _khac33].to_numpy() > 0).any()]
check("FC, so bo gen mang blaHERA mot minh cho AXO", len(_don33), 23)
check("FC, tat ca chung deu khong khang AXO", int(sum(1 for k in _don33 if float(_y33[k]) > 0)), 0)
check("FC, so bo gen ngoai", len(_Xe30), 2518)
FC33 = pd.read_csv(E20 / "fc_duong_thay.csv")
for _n33, _muon in ((800, 0.16), (1200, 0.73), (1500, 0.96)):
    check(f"FC4, ky vong sieu boi tai N={_n33}",
          round(float(_hg.sf(9, 2518, 23, _n33)), 2), _muon)
check("FC1, N50", int(FC33[FC33.ti_le_thay >= 0.5].co_mau.min()), 1200)
check("FC2, N90", int(FC33[FC33.ti_le_thay >= 0.9].co_mau.min()), 1500)
check("FC4, lech lon nhat so voi duong sieu boi", round(float(FC33.lech.max()), 3), 0.072)
FD33 = pd.read_csv(E20 / "fd_duong_hieu_nang.csv")
check("FD1, moi co mau deu cho trung vi bang 54", sorted(set(FD33.trung_vi.astype(int))), [54])
check("FD2, tong so lan cai thien", int(FD33.so_lan_cai_thien.sum()), 0)
check("FD4, tong so lan xau di", int(FD33.so_lan_xau_di.sum()), 0)
CH33 = pd.read_csv(E20 / "fd_muoi_phep_chia.csv")
check("FD phan lam sau, so phep chia co tu 10 bo gen don", int((CH33.don_trong_A >= 10).sum()), 7)
check("FD phan lam sau, so phep chia bo duoc blaHERA", int(CH33.bo_blaHERA.sum()), 7)
check("FD phan lam sau, hai con so ay trung nhau",
      bool(((CH33.don_trong_A >= 10) == CH33.bo_blaHERA).all()), True)
check("FD phan lam sau, trung vi o sai sau khi soat", float(CH33.sau_khi_soat.median()), 42.5)
_sv33 = pd.Series([_SV30.get(str(k), "") for k in _don33]).value_counts()
check("FE, 23 bo gen do nam o may serovar", len(_sv33), 3)
check("FE, Saintpaul giu bao nhieu bo", int(_sv33.get("Saintpaul", 0)), 12)
check("FE, Heidelberg giu bao nhieu bo", int(_sv33.get("Heidelberg", 0)), 10)
_conam33 = [k for k in _Xe30.index if not pd.isna(_nam30.get(str(k), np.nan))]
_tt33 = sorted(_conam33, key=lambda k: (int(_nam30[str(k)]), str(k)))
check("FE2, so bo gen don trong 800 bo gen cu nhat",
      sum(1 for k in _tt33[:800] if k in set(_don33)), 20)
FE33 = pd.read_csv(E20 / "fe_co_800.csv")
check("FE2, ti le thay cua mau theo thoi gian",
      float(FE33[FE33.loai == "theo thoi gian"].ti_le.iloc[0]), 1.0)
FE2_33 = pd.read_csv(E20 / "fe_co_200.csv")
_du33 = FE2_33[(FE2_33.du_co) & (FE2_33.mau != "ngau nhien tam serovar")]
check("FE phan lam sau, so serovar du co 200", len(_du33), 8)
check("FE phan lam sau, so serovar khong bao gio thay", int((_du33.thay == 0).sum()), 7)
FF33 = pd.read_csv(E20 / "ff_soat_duoc.csv")
check("FF, tong so cap", len(FF33), 20)
check("FF1, so cap soat duoc", int(FF33.soat_duoc.sum()), 11)
check("FF2, so cap khong soat duoc", int((~FF33.soat_duoc).sum()), 9)
check("FF3, so cap bi phep soat dong vao", int(FF33.bi_dong_vao.sum()), 1)
check("FF4, trung vi dem don", float(FF33.dem_don.median()), 20.0)
check("FF, dem don cua (TET, tet)",
      int(FF33[(FF33.thuoc == "TET") & (FF33.ho_gene == "tet")].dem_don.iloc[0]), 865)

print("=" * 25, "kiem tinh moi: so phep hau kiem voi cach chuan")
# Duong khac: tinh thang tu bang cua dem 27 va dem 30, khong doc lai ss_chuan.csv.
_eg = pd.read_csv(ROOT / "results/gr1_era_20261214/eg_tung_nam.csv")
_eq = pd.read_csv(ROOT / "results/gr1_era_20261217/eq_theo_nam.csv")
check("kiem tinh moi, noi bo: o sai, do lai, bat duoc",
      [int(_eg.o_sai_truoc.sum()), int(_eg.o_do_lai.sum()), int(_eg.o_sai_truoc.sum() - _eg.o_sai_con.sum())], [15, 23, 6])
check("kiem tinh moi, ngoai: o sai, do lai, bat duoc",
      [int(_eq.o_sai.sum()), int(_eq.o_bat.sum()), int(_eq.o_sai_bat.sum())], [100, 265, 21])
check("kiem tinh moi, so o danh dau ma luat goi khop nhan (noi bo, ngoai)",
      [int(_eg.o_do_lai.sum() - (_eg.o_sai_truoc.sum() - _eg.o_sai_con.sum())), int(_eq.o_bat.sum() - _eq.o_sai_bat.sum())],
      [17, 244])
_ss = pd.read_csv(ROOT / "results/tinh_moi_20261221/ss_chuan.csv")
check("kiem tinh moi, gia cua phep hau kiem (noi bo, ngoai)",
      [round(float(v), 1) for v in _ss.sd_gia], [3.8, 12.6])
check("kiem tinh moi, cach chuan bat tron o sai", bool((_ss.chuan_bat == _ss.o_sai).all()), True)

# Khoi tinh lai doc lap cho dem 34 (doc tho), se duoc chen vao verify.py sau khi cham xong.
# Duong khac: gop moi tep ket qua thanh mot bang dai roi groupby, thay cho vong lap tung bo gen cua part_fg_fh_fj.py.
print("=" * 25, "dem thu ba muoi bon: doc tho (FG, FH, FJ, FL) va lap lai do dai (FK)")
E22 = ROOT / "results/doc_tho_20261222"
_LOPT = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
         "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}


def _bang_dai(thu_muc):
    fr = []
    for p34 in sorted(thu_muc.glob("*.csv")):
        q34 = pd.read_csv(p34)
        q34["bo_gen"] = p34.stem
        fr.append(q34)
    return pd.concat(fr, ignore_index=True)


for _ten34, _tm34, _ds34, _ocsv in (("noi bo", E22 / "ket_qua", E22 / "danh_sach_bo_gen.csv", E22 / "fg_moi_o.csv"),
                                    ("ngoai", E22 / "ket_qua_ngoai", E22 / "danh_sach_ngoai.csv", E22 / "fl_moi_o.csv")):
    B34 = _bang_dai(_tm34)
    md34 = B34[B34.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum()
    tot34 = set(md34[md34 >= 50].index)
    D34 = pd.read_csv(_ds34, dtype=str).fillna("")
    D34 = D34[D34.bo_gen.isin(tot34)].copy()
    D34["lop"] = D34.thuoc.map(_LOPT)
    G34 = B34.merge(D34[["bo_gen", "thuoc", "nhom", "lop"]], on=["bo_gen", "lop"], how="inner")
    G34["co"] = (G34.do_phu_tuong_doi >= 0.2) & (G34.doc_ung_ho >= 10)
    G34["vet"] = (G34.do_phu_tuong_doi >= 0.01) & (G34.do_phu_tuong_doi < 0.2) & (G34.doc_ung_ho >= 3)
    S34 = G34.groupby(["bo_gen", "thuoc", "nhom"]).agg(co=("co", "any"), vet=("vet", "any")).reset_index()
    S34["tt"] = np.where(S34.co, "co mat", np.where(S34.vet, "vet", "vang"))
    O34 = pd.read_csv(_ocsv, dtype=str)
    ghep = O34.merge(S34, on=["bo_gen", "thuoc", "nhom"], how="left")
    check(f"doc tho {_ten34}: so o duoc cham", len(O34), len(S34))
    check(f"doc tho {_ten34}: trang thai moi o khop giua hai duong", int((ghep.trang_thai == ghep.tt).sum()), len(O34))
    for _nh in ("bo_sot", "dung_khang", "sinh_doi_khong_khang"):
        check(f"doc tho {_ten34}: so o co mat trong nhom {_nh}",
              int(((S34.nhom == _nh) & (S34.tt == "co mat")).sum()),
              int(((O34.nhom == _nh) & (O34.trang_thai == "co mat")).sum()))
FK34 = pd.read_csv(E22 / "fk_hieu_voi_sinh_doi.csv", dtype={"bo_gen": str})
check("FK, so bo gen ngoai co hieu voi sinh doi", len(FK34), 26)
check("FK1, trung vi hieu do dai", round(float(FK34.hieu_do_dai.median()), 0), -350.0)
from scipy.stats import wilcoxon as _wx34   # noqa: E402
check("FK2, Wilcoxon mot phia", round(float(_wx34(FK34.hieu_do_dai, alternative="less").pvalue), 4), 0.2577)
check("FK kham pha, trung vi nhom khong allele",
      round(float(FK34[FK34.khong_allele.astype(str) == "True"].hieu_do_dai.median()), 0), -56096.0)

# Khoi tinh lai doc lap cho dem 35 (dot FM, FN va bang 21 bo gen). Duong khac: tinh truc tiep tu bang tho bang groupby va merge.
print("=" * 25, "dem thu ba muoi lam: lo hoi cuu (FM), dong MLST (FN), bang 21 bo gen")
from scipy.stats import fisher_exact as _fe35  # noqa: E402
sys.path.insert(0, str(ROOT / "code/gr1_era")); import ngoai30 as _N35  # noqa: E402
E23 = ROOT / "results/gr1_era_20261223"
_ALS35, _SV35, _nam35, _Xe35, _Ye35, _cn35, _cg35, _Xi35, _Yi35 = _N35.nap()
_k35 = pd.Index([str(k) for k in _Ye35.index])
_Ys35 = _Ye35.copy(); _Ys35.index = _k35
_Xs35 = _Xe35.copy(); _Xs35.index = [str(k) for k in _Xe35.index]
_th35 = [d for d in K.PRIMARY if d in _Ys35.columns]
_R35 = (_Ys35[_th35] > 0)
_S35 = (_Ys35[_th35] == 0)
_luat35 = pd.DataFrame({d: _Xs35.reindex(_k35)[[f for f in _cn35[d] if f in _Xs35.columns]].gt(0).any(axis=1) for d in _th35})
_trong35 = pd.Series([_ALS35.get(k, "") == "" for k in _k35], index=_k35)
_Z35 = _trong35 & _R35.any(axis=1)
_F35 = (_S35 & _luat35).any(axis=1)
check("FM: so bo gen Z ngoai", int(_Z35.sum()), 13)
check("FM: so bo gen F ngoai", int(_F35.sum()), 51)
_bv35 = pd.read_csv(E23 / "fm_bvbrc_meta.csv", dtype=str)[["genome_id", "biosample_accession", "completion_date"]].drop_duplicates("genome_id")
_en35 = pd.read_csv(E23 / "fm_ena_run.tsv", sep="\t", dtype=str)
_en35["d"] = pd.to_datetime(_en35.first_public, errors="coerce")
_s35 = _en35.groupby("sample_accession", as_index=False).d.min()
_m35 = pd.DataFrame({"genome_id": _k35}).merge(_bv35, on="genome_id", how="left").merge(
    _s35, left_on="biosample_accession", right_on="sample_accession", how="left")
_m35["ngt"] = _m35.d.dt.year
_m35["ngt"] = _m35.ngt.fillna(pd.to_datetime(_m35.completion_date, errors="coerce", utc=True).dt.year)
_m35["nthu"] = _m35.genome_id.map(_nam35)
_m35["tre"] = _m35.ngt - _m35.nthu
_m35 = _m35[_m35.tre >= 0].copy()
_m35["hc"] = _m35.tre >= 2
_m35["Z"] = _m35.genome_id.map(_Z35); _m35["F"] = _m35.genome_id.map(_F35)
_ct35 = pd.crosstab(_m35.hc, _m35.Z)
check("FM2: Z o hoi cuu", int(_ct35.loc[True, True]), 11)
check("FM2: so bo gen hoi cuu", int(_ct35.loc[True].sum()), 1530)
check("FM2: Z o ngay", int(_ct35.loc[False, True]), 1)
check("FM2: so bo gen ngay", int(_ct35.loc[False].sum()), 782)
check("FM2: p Fisher mot phia", round(float(_fe35([[11, 1519], [1, 781]], alternative="greater")[1]), 4), 0.0499)
_cf35 = pd.crosstab(_m35.hc, _m35.F)
check("FM hau nghiem: F o hoi cuu", int(_cf35.loc[True, True]), 47)
check("FM hau nghiem: F o ngay", int(_cf35.loc[False, True]), 3)
_zb35 = _bv35[_bv35.genome_id.isin(_Z35[_Z35].index)].biosample_accession.dropna()
_zn35 = sorted(int(x[4:]) for x in _zb35 if x.startswith("SAMN"))
_T35 = sum(1 for i, a in enumerate(_zn35) if any(abs(a - b) <= 2 for j, b in enumerate(_zn35) if j != i))
check("FM4: T, so bo gen Z co Z khac lech BioSample khong qua 2", _T35, 0)
_me35 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"})
_st35 = dict(zip(_me35.key, _me35.mlst))
_df35 = pd.DataFrame({"k": _k35, "sv": [_SV35.get(k, "") for k in _k35], "st": [_st35.get(k) for k in _k35]}).dropna(subset=["st"])
_Qm35 = (_R35 & _luat35).any(axis=1)
_Pm35 = _trong35 & (_Ys35[_th35].notna().any(axis=1)) & ~_R35.any(axis=1)
_df35["Q"] = _df35.k.map(_Qm35); _df35["P"] = _df35.k.map(_Pm35)
_nw35 = _df35[_df35.sv == "Newport"]
_f35 = (_nw35.st == "MLST.senterica_achtman_2.118").mean()
_q35 = (int(((_nw35.st == "MLST.senterica_achtman_2.118") & _nw35.Q).sum()) + _f35) / (int(_nw35.Q.sum()) + 1)
_p35 = (int(((_nw35.st == "MLST.senterica_achtman_2.118") & _nw35.P).sum()) + _f35) / (int(_nw35.P.sum()) + 1)
check("FN hau nghiem: log q tren p cua Newport ST118", round(float(np.log(_q35 / _p35)), 3), -2.22)
_H35 = pd.read_csv(ROOT / "results/gr1_catalog_20261208/hoi_lab_bo_gen.csv", dtype=str).fillna("")
_A35 = _H35[_H35.nhom.str.startswith("A")]
_O35 = pd.read_csv(ROOT / "results/doc_tho_20261222/fg_moi_o.csv", dtype=str)
_OA35 = _O35[(_O35.nhom == "bo_sot") & _O35.bo_gen.isin(_A35.genome)]
check("bang 21: nhom A hoi cuu", int((pd.to_numeric(_A35.do_tre) >= 2).sum()), 15)
check("bang 21: nhom A trong chuoi so mau", int(_A35.chuoi.str.startswith("C").sum()), 9)
check("bang 21: nhom A co mau dung canh trung", int((_A35.mau_cho_trong_2_so != "").sum()), 4)
check("bang 21: o nhom A co gene trong doc tho", int((_OA35.trang_thai == "co mat").sum()), 0)
check("bang 21: so o nhom A", len(_OA35), 33)

# Khoi tinh lai doc lap cho dem 36 (dot FO, FP). Duong khac: gop moi tep ket qua thanh bang dai, doi ten ho bang bang tra, groupby.
print("=" * 25, "dem thu ba muoi sau: doc tho cua o bao nham (FO) va o bo sot ngoai co allele (FP)")
E24 = ROOT / "results/doc_tho_20261224"
_DOI36 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho36(f):
    if f in _DOI36:
        return _DOI36[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


def _dai36(thu_muc):
    fr = []
    for p36 in sorted(thu_muc.glob("*.csv")):
        q36 = pd.read_csv(p36); q36["bo_gen"] = p36.stem; fr.append(q36)
    return pd.concat(fr, ignore_index=True)


_B36 = _dai36(E24 / "ket_qua_fo")
_mds36 = _B36[_B36.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum()
_tot36 = set(_mds36[_mds36 >= 50].index)
_T36 = pd.read_csv(E24 / "danh_sach_fo.csv", dtype=str).fillna("")
_T36 = _T36[_T36.bo_gen.isin(_tot36)].copy()
_L36 = _T36.assign(ho_luat=_T36.ho_trong_luat.str.split("/")).explode("ho_luat")
_B36["ho_luat"] = _B36.ho.map(_ho36)
_M36 = _L36.merge(_B36[["bo_gen", "ho_luat", "do_phu_tuong_doi", "doc_ung_ho"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0, "doc_ung_ho": 0})
_M36 = _M36.sort_values("do_phu_tuong_doi").groupby(["bo_gen", "cohort", "thuoc"], as_index=False).last()
_M36["muc"] = np.select([_M36.do_phu_tuong_doi >= 0.5, (_M36.do_phu_tuong_doi >= 0.2) & (_M36.doc_ung_ho >= 10),
                         (_M36.do_phu_tuong_doi >= 0.01) & (_M36.doc_ung_ho >= 3)], ["du", "mot phan", "vet"], "vang")
check("FO: so o phan tich duoc", len(_M36), 77)
check("FO: o muc du", int((_M36.muc == "du").sum()), 66)
check("FO: o muc mot phan", int((_M36.muc == "mot phan").sum()), 6)
check("FO: o muc vet", int((_M36.muc == "vet").sum()), 5)
check("FO5: o noi bo muc du", int(((_M36.cohort == "noi") & (_M36.muc == "du")).sum()), 4)
check("FO3: trung vi do phu o bao nham", round(float(_M36.do_phu_tuong_doi.median()), 3), 0.952)
_H36 = _T36[(_T36.cohort == "ngoai") & (_T36.thuoc == "AXO") & _T36.ho_trong_luat.str.contains("blaHERA")]
_hd36 = _B36[_B36.ho == "blaHER"].set_index("bo_gen").do_phu_tuong_doi.reindex(_H36.bo_gen).fillna(0)
check("FO4: so o AXO co blaHERA", len(_H36), 23)
check("FO4: blaHER thap nhat", round(float(_hd36.min()), 3), 0.533)
_P36 = _dai36(E24 / "ket_qua_fp")
_LT36 = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM", "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
_TP36 = pd.read_csv(E24 / "danh_sach_fp.csv", dtype=str).fillna("")
_TP36 = _TP36[_TP36.bo_gen.isin(set(_P36.bo_gen))].assign(lop=lambda d: d.thuoc.map(_LT36))
_G36 = _TP36.merge(_P36, on=["bo_gen", "lop"], how="left")
_G36["co"] = (_G36.do_phu_tuong_doi >= 0.2) & (_G36.doc_ung_ho >= 10)
_G36["vet"] = (_G36.do_phu_tuong_doi >= 0.01) & (_G36.do_phu_tuong_doi < 0.2) & (_G36.doc_ung_ho >= 3)
_S36 = _G36.groupby(["bo_gen", "thuoc"]).agg(co=("co", "any"), vet=("vet", "any")).reset_index()
check("FP: so o phan tich duoc", len(_S36), 27)
check("FP: o co mat", int(_S36.co.sum()), 7)
check("FP: o chi co vet", int((~_S36.co & _S36.vet).sum()), 1)
check("FP: o vang", int((~_S36.co & ~_S36.vet).sum()), 19)
_GP36 = pd.read_csv(E24 / "giai_phau_moi_o_sai.csv", dtype=str)
check("giai phau: o sai noi bo", int((_GP36.cohort == "noi").sum()), 49)
check("giai phau: o sai ngoai", int((_GP36.cohort == "ngoai").sum()), 125)

print("=" * 25, "dem thu ba muoi sau, bo sung: cap sinh doi lech nhan o muc bo gen")
import common as _C36  # noqa: E402
_s36, _, _ = _C36.load()
_Xi36, _Yi36, _, _ = K.load_internal()
_rc36 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
def _tap36(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({t.strip().strip('"').split("=")[0] for t in x.strip('"').split(",") if t.strip()} - {"mdsA", "mdsB"}))
_al36 = pd.Series({str(k): v for k, v in zip(_rc36.key.astype(str), _rc36.AMR_genotypes.map(_tap36))})
_tong36 = 0; _xa36 = 0; _cap36 = 0
for _d36 in K.PRIMARY:
    _y36 = _Yi36[_d36].dropna()
    _df36 = pd.DataFrame({"k": [str(k) for k in _y36.index]})
    _df36["al"] = _df36.k.map(_al36).fillna("")
    _df36["mic"] = [_s36.at[k, f"{_d36}_mic"] if k in _s36.index else np.nan for k in _y36.index]
    _df36["c"] = [_s36.at[k, f"{_d36}_c"] if k in _s36.index else None for k in _y36.index]
    _df36 = _df36[_df36.c.isin(["S", "R"]) & _df36.mic.notna()]
    for _a36, _g36 in _df36.groupby("al"):
        _R = np.log2(_g36[_g36.c == "R"].mic.astype(float).to_numpy()); _S = np.log2(_g36[_g36.c == "S"].mic.astype(float).to_numpy())
        if len(_R) == 0 or len(_S) == 0:
            continue
        _cap36 += len(_R) * len(_S)
        _it, _nh = (_R, np.sort(_S)) if len(_R) <= len(_S) else (_S, np.sort(_R))
        for _v in _it:
            _i = np.searchsorted(_nh, _v); _c = [abs(_v - _nh[j]) for j in (_i - 1, _i) if 0 <= j < len(_nh)]
            _tong36 += 1; _xa36 += int(min(_c) >= 2)
check("C3 muc bo gen: so cap", _cap36, 29906)
check("C3 muc bo gen: bo gen phia it hon", _tong36, 42)
check("C3 muc bo gen: bo gen cach sinh doi gan nhat tu 2 lan nhan doi", _xa36, 34)

# Khoi tinh lai doc lap cho dem 37 (dot FQ, FR). Duong khac: bang dai cho FQ (explode ho luat roi merge), va ti le doc la tinh lai tu tep bieu do.
print("=" * 25, "dem thu ba muoi bay: ti le nen gene duoi mot ban sao (FQ) va doc la (FR)")
E25 = ROOT / "results/doc_tho_20261225"
_DOI37 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho37(f):
    if f in _DOI37:
        return _DOI37[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


_fr37 = []
for p37 in sorted((E25 / "ket_qua_fq").glob("*.csv")):
    if p37.stem.endswith("_hist"):
        continue
    q37 = pd.read_csv(p37); q37["bo_gen"] = p37.stem; _fr37.append(q37)
_B37 = pd.concat(_fr37, ignore_index=True)
_B37["ho_luat"] = _B37.ho.map(_ho37)
_T37 = pd.read_csv(E25 / "danh_sach_fq_fr.csv", dtype=str).fillna("")
_Q37 = _T37[_T37.nhom == "fq"].assign(ho_luat=lambda d: d.ho_trong_luat.str.split("/")).explode("ho_luat")
_M37 = _Q37.merge(_B37[["bo_gen", "ho_luat", "do_phu_tuong_doi", "doc_ung_ho"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0, "doc_ung_ho": 0})
_M37 = _M37.sort_values("do_phu_tuong_doi").groupby(["bo_gen", "cohort", "thuoc"], as_index=False).last()
_duoi37 = _M37.do_phu_tuong_doi < 0.5
check("FQ: so o goi dung", len(_M37), 190)
check("FQ1: o duoi muc du", int(_duoi37.sum()), 10)
check("FQ2: o noi bo duoi muc du", int((_duoi37 & (_M37.cohort == "noi")).sum()), 9)
check("FQ3: o duoi 0,2", int((_M37.do_phu_tuong_doi < 0.2).sum()), 0)
from scipy.stats import fisher_exact as _fe37  # noqa: E402
check("FQ2: p Fisher mot phia (lam tron 2 chu so co nghia)", float(f"{_fe37([[7, 4], [9, 142]], alternative='greater')[1]:.2e}"), 6.01e-06, tol=1e-08)
_h37 = {p.stem[:-5]: np.loadtxt(p, delimiter=",") for p in (E25 / "ket_qua_fq").glob("*_hist.csv")}
_la37 = pd.Series({k: v[:7].sum() / v.sum() for k, v in _h37.items()})
_nh37 = dict(zip(_T37.bo_gen, _T37.nhom)); _co37 = dict(zip(_T37.bo_gen, _T37.cohort))
_dn37 = _la37[[k for k in _la37.index if _nh37.get(k) == "fq" and _co37.get(k) == "noi"]]
_dg37 = _la37[[k for k in _la37.index if _nh37.get(k) == "fq" and _co37.get(k) == "ngoai"]]
check("FR3: trung vi doc la doi chung noi bo", round(float(_dn37.median()), 4), 0.0761)
check("FR1: lon nhat doi chung noi bo", round(float(_dn37.max()), 4), 0.4268)
check("FR1: doc la dich 2016AM-3081", round(float(_la37["GCA_011219865.1_PDT000669545.1"]), 4), 0.0267)
check("FR2: doc la Kentucky blaVIM", round(float(_la37["192955.369"]), 4), 0.15)
check("FR2: lon nhat doi chung ngoai", round(float(_dg37.max()), 4), 0.3241)

# Khoi tinh lai doc lap cho dem 39 (dot FT). Duong khac: khoang cach Hamming bang phep XOR tren mang bit dong goi, khong qua phep nhan ma tran.
print("=" * 25, "dem thu ba muoi chin: dong cua nhom Z ngoai theo k-mer nhiem sac the (FT)")
E27 = ROOT / "results/dong_20261227"
_T39 = pd.read_csv(E27 / "bang_ft.csv", dtype=str)
_P39 = {k: np.load(E27 / "ho_so" / f"{k}.npz")["co"] for k in _T39.bo_gen}
_POP39 = np.array([bin(i).count("1") for i in range(256)], dtype=np.int64)
_nnq39 = {}; _ser39 = {}
for _s39, _g39 in _T39.groupby("serovar"):
    _ks = _g39.bo_gen.tolist(); _nh = _g39.nhom.tolist()
    _M = np.stack([_P39[k] for k in _ks])
    _pool = [i for i, x in enumerate(_nh) if x in ("Q", "P")]
    for i, k in enumerate(_ks):
        _cand = [j for j in _pool if j != i]
        _d = np.array([_POP39[np.bitwise_xor(_M[i], _M[j])].sum() for j in _cand]) / 200_000
        _o = [_cand[j] for j in np.argsort(_d, kind="stable")[:10]]
        _nnq39[k] = sum(1 for j in _o if _nh[j] == "Q")
    _mq = float(np.median([_nnq39[k] for k, x in zip(_ks, _nh) if x == "Q"])); _mp = float(np.median([_nnq39[k] for k, x in zip(_ks, _nh) if x == "P"]))
    _ser39[_s39] = (_mq, _mp)
_pb39 = [s for s, (q, p) in _ser39.items() if q - p >= 3]
check("FT1: serovar phan biet duoc", sorted(_pb39), ["Anatum", "Enteritidis", "Newport", "Saintpaul"])
_Z39 = _T39[(_T39.nhom == "Z") & _T39.serovar.isin(_pb39)]
_gn39 = sum(1 for _, r in _Z39.iterrows() if _nnq39[r.bo_gen] <= sum(_ser39[r.serovar]) / 2)
check("FT2: bo gen Z giong chung nhay", _gn39, 8)
check("FT2: bo gen Z trong serovar phan biet duoc", len(_Z39), 11)
check("FT3: trung binh NNQ cua Z", round(float(np.mean([_nnq39[k] for k in _T39[_T39.nhom == "Z"].bo_gen])), 2), 4.08)
_i39 = _P39["590.12900"]; _j39 = _P39["590.15189"]
check("FT hau nghiem: so k-mer khac nhau giua 590.12900 va Enteritidis 590.15189", int(_POP39[np.bitwise_xor(_i39, _j39)].sum()), 121)

# Khoi tinh lai doc lap cho dem 38 (dot FS). Duong khac: bang dai (explode ho luat, merge, groupby) thay cho vong lap cua part_fs.py.
print("=" * 25, "dem thu ba muoi tam: plasmid duoi muc mot ban sao o chung hoi cuu (FS)")
E26 = ROOT / "results/doc_tho_20261226"
import common as _C38  # noqa: E402
_s38, _, _ = _C38.load()
_lag38 = dict(zip(_s38.index.astype(str), _s38.lag))
_DOI38 = {"blaPSE": "blaCARB", "blaHER": "blaHERA"}


def _ho38(f):
    if f in _DOI38:
        return _DOI38[f]
    for p_ in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p_):
            return p_
    return f.rsplit("-", 1)[0] if f.rsplit("-", 1)[-1].isdigit() else f


_fr38 = []
for p38 in sorted((E26 / "ket_qua_fs").glob("*.csv")):
    if not p38.stem.endswith("_hist"):
        q38 = pd.read_csv(p38); q38["bo_gen"] = p38.stem; _fr38.append(q38)
_B38 = pd.concat(_fr38, ignore_index=True); _B38["ho_luat"] = _B38.ho.map(_ho38)
_T38 = pd.read_csv(E26 / "danh_sach_fs.csv", dtype=str).fillna("")
_L38 = _T38.assign(ho_luat=_T38.ho_trong_luat.str.split("/")).explode("ho_luat")
_M38 = _L38.merge(_B38[["bo_gen", "ho_luat", "do_phu_tuong_doi"]], on=["bo_gen", "ho_luat"], how="left").fillna({"do_phu_tuong_doi": 0})
_M38 = _M38.groupby(["bo_gen", "thuoc"], as_index=False).do_phu_tuong_doi.max()
_FQ38 = pd.read_csv(ROOT / "results/doc_tho_20261225/fq_moi_o.csv", dtype={"bo_gen": str})
_A38 = pd.concat([_M38.rename(columns={"do_phu_tuong_doi": "dp"}), _FQ38[_FQ38.cohort == "noi"][["bo_gen", "thuoc", "do_phu"]].rename(columns={"do_phu": "dp"})])
_G38 = _A38.groupby("bo_gen").dp.min().to_frame("dp_min")
_G38["hc"] = [_lag38[k] >= 2 for k in _G38.index]
check("FS: so bo gen gop", len(_G38), 120)
check("FS1: bo gen hoi cuu co plasmid duoi mot ban sao", int(((_G38.dp_min < 0.5) & _G38.hc).sum()), 0)
check("FS1: so bo gen hoi cuu", int(_G38.hc.sum()), 59)
check("FS1: bo gen ngay co plasmid duoi mot ban sao", int(((_G38.dp_min < 0.5) & ~_G38.hc).sum()), 8)
check("FS2: trung vi do phu o hoi cuu", round(float(_A38[_A38.bo_gen.map(lambda k: _lag38[k] >= 2)].dp.median()), 3), 1.264)

# Khoi tinh lai doc lap cho dem 40 (dot FU, FV). Duong khac: khoang cach bang so thuc 64 bit theo tung serovar, viet lai tu dau; FV tinh lai tu tep bieu do.
print("=" * 25, "dem thu bon muoi: ban ghi lech serovar (FU) va nhom A (FV)")
E28 = ROOT / "results/lech_ban_ghi_20261228"
_G40 = pd.read_csv(E28 / "fu_bo_gen.csv", dtype={"bo_gen": str})
_lech40 = {}
for _s40, _g40 in _G40.groupby("serovar"):
    _M40 = np.stack([np.unpackbits(np.load(ROOT / "results/dong_20261227/ho_so" / f"{k}.npz")["co"])[:200_000] for k in _g40.bo_gen]).astype(np.float64)
    _n40 = _M40.sum(axis=1)
    _D40 = (_n40[:, None] + _n40[None, :] - 2 * (_M40 @ _M40.T)) / 200_000
    np.fill_diagonal(_D40, np.inf)
    for k, dmin, nk in zip(_g40.bo_gen, _D40.min(axis=1), _n40):
        _lech40[k] = bool(dmin > 0.05 or nk < 100_000)
_G40["lech2"] = _G40.bo_gen.map(_lech40)
check("FU3: so ban ghi lech serovar", int(_G40.lech2.sum()), 26)
check("FU1: lech o bo gen co o sai", int((_G40.lech2 & _G40.o_sai).sum()), 5)
check("FU1: so bo gen co o sai", int(_G40.o_sai.sum()), 83)
check("FU2: lech o bo gen co o sai ngoai nhom Z", int((_G40.lech2 & _G40.o_sai & ~_G40.Z).sum()), 3)


def _bd40(f):
    h = np.array([int(x) for x in f.read_text(encoding="utf-8").strip().split(",")])
    return float((np.arange(71) * h).sum() / (70 * h.sum())), float(h[:7].sum() / h.sum())


_DC40 = pd.read_csv(E28 / "fv_doi_chung.csv", dtype={"bo_gen": str})
_A40 = pd.read_csv(E28 / "ena_run_fv.tsv", sep="\t", dtype=str)
_FA40 = [_bd40(E28 / "ket_qua_fv" / f"{k}_hist.csv") for k in _A40.bo_gen]
check("FV1: bo gen nhom A trong khoang doi chung", sum(1 for kh, _ in _FA40 if _DC40.khop.min() <= kh <= _DC40.khop.max()), 8)
check("FV2: doc la lon nhat cua nhom A", round(max(la for _, la in _FA40), 4), 0.0749)


# Khoi tinh lai doc lap cho dem 41 (dot FW, FX, FY, FZ va chuoi xoay hau nghiem). Duong khac: khoang cach dem nguyen bang XOR tren bit nen,
# dem ST bang Counter, doc BioSample bang bieu thuc chinh quy, do chua bang searchsorted.
print("=" * 25, "dem thu bon muoi mot: khoi truot mot vi tri (FW), MLST (FX), chuoi metadata (FY), loai cua bo gen 36.600 k-mer (FZ)")
import re as _re41
from collections import Counter as _C41
from scipy.stats import fisher_exact as _fe41
E29 = ROOT / "results/lech_mot_20261229"
_G41 = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str})
_P41 = np.stack([np.load(ROOT / "results/dong_20261227/ho_so" / f"{k}.npz")["co"][:25_000] for k in _G41.bo_gen])
_POP41 = np.array([bin(i).count("1") for i in range(256)], dtype=np.int32)


def _da_so41(bg):
    v = np.load(E29 / "ho_so_fw" / f"{bg}.npz")["co"][:25_000]
    d = _POP41[np.bitwise_xor(_P41, v[None, :])].sum(axis=1)
    o = np.argsort(d, kind="stable")[:10]
    return _C41(_G41.serovar.values[o]).most_common(1)[0][0]


check("FW1: serovar da so cua bo gen 590.12894", _da_so41("590.12894"), "Enteritidis")
check("FW2: serovar da so cua bo gen 590.12898", _da_so41("590.12898"), "Enteritidis")
_M41 = pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).set_index("genome_id")
check("FW3: serovar ghi cua ban ghi 590.12894", _M41.at["590.12894", "serovar"], "Typhimurium var. 5-")
_meta41 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).rename(columns={"Unnamed: 0": "key"}).drop_duplicates("key").set_index("key")
_st41 = {k: str(_meta41.at[k, "mlst"]).rsplit(".", 1)[-1] for k in _G41.bo_gen if k in _meta41.index and str(_meta41.at[k, "mlst"]) not in ("nan", "")}
_by41 = {}
for k, s in _st41.items():
    _by41.setdefault(s, []).append(k)
_sv41 = dict(zip(_G41.bo_gen, _G41.serovar))
_lm41 = {}
for k, s in _st41.items():
    c = _C41(_sv41[j] for j in _by41[s] if j != k)
    n = sum(c.values())
    if n >= 3 and c.most_common(1)[0][1] / n >= 0.7:
        _lm41[k] = c.most_common(1)[0][0] != _sv41[k]
_G41["pg"] = _G41.bo_gen.isin(_lm41); _G41["lm"] = _G41.bo_gen.map(_lm41).fillna(False).astype(bool)
for _ma41, _nh41, _a41, _b41 in (("FX1", _G41.lech, 10, 10), ("FX2", ~_G41.lech, 2377, 4), ("FX3", _G41.lech_da_so, 14, 14)):
    check(f"{_ma41}: so phan giai duoc", int((_nh41 & _G41.pg).sum()), _a41)
    check(f"{_ma41}: so lech MLST", int((_nh41 & _G41.pg & _G41.lm).sum()), _b41)
_q41 = _G41[_G41.pg]
_t41 = [[int((_q41.o_sai & _q41.lm).sum()), int((_q41.o_sai & ~_q41.lm).sum())], [int((~_q41.o_sai & _q41.lm).sum()), int((~_q41.o_sai & ~_q41.lm).sum())]]
check("FX4: bang bon o", _t41, [[1, 67], [13, 2306]])
check("FX4: p mot phia", round(_fe41(_t41, alternative="greater")[1], 3), 0.334)
_R41 = pd.read_csv(E29 / "fy_ena_run.csv", dtype=str)
_BV41 = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
_khoi41 = ["590.12893", "590.12895", "590.12896", "590.12899", "590.12900", "590.12901", "590.12902", "590.12903"]
check("FY1: luot chay thuoc dung BioSample", sum(int(_BV41.at[g, "biosample_accession"] in set(_R41[_R41.bo_gen == g].sample_accession)) for g in _khoi41), 8)
_ok41 = 0
for g in _khoi41:
    x = (E29 / "fy_biosample" / f"{_BV41.at[g, 'biosample_accession']}.xml").read_text(encoding="utf-8")
    m = _re41.search(r'attribute_name="serovar"[^>]*>([^<]+)<', x)
    _ok41 += int(m is not None and _sv41[g].lower() in m.group(1).lower())
check("FY2: serovar BioSample trung BV-BRC", _ok41, 8)
check("FY3: hai ban ghi khac luot chay", _BV41.at["590.12643", "sra_accession"] != _BV41.at["590.12896", "sra_accession"], True)


def _chua41(ref, asm):
    p = np.searchsorted(asm, ref); p[p >= len(asm)] = 0
    return float((asm[p] == ref).mean())


_ec41 = np.load(E29 / "fz_kmer_CP009072.1.npy"); _k1241 = np.load(E29 / "fz_kmer_NC_000913.3.npy"); _az41 = np.load(E29 / "fz_kmer_NC_010067.1.npy")
for g in ("590.12643", "590.12896"):
    a = np.load(E29 / f"fz_kmer_{g}.npy")
    check(f"FZ1: {g} chua k-mer E. coli K-12", round(_chua41(_k1241, a), 4), 0.0146 if g == "590.12896" else 0.0145)
    check(f"FZ2: {g} chua k-mer ATCC 25922", round(_chua41(_ec41, a), 3), 0.013)
    check(f"hau nghiem: {g} chua k-mer arizonae RSK2980", round(_chua41(_az41, a), 2), 0.80)
# chuoi xoay hau nghiem: 13 luot chay SRR3664702 toi SRR3664714, bo gen cua luot k khop serovar ghi cua luot k cong 1, luot cuoi vong ve luot dau
_E41 = pd.read_csv(E29 / "fw_ena_prjna292661.tsv", sep="\t", dtype=str)
_E41 = _E41[_E41.run_accession.isin([f"SRR{i}" for i in range(3664702, 3664715)])].sort_values("run_accession")
_W41 = pd.read_csv(E29 / "fw_cua_so.csv", dtype=str).set_index("bo_gen")
_bv41 = {"SRR3664702": "28901.8768"}
for g, s in zip(pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).genome_id, pd.read_csv(E29 / "fw_bvbrc_meta.csv", dtype=str).sra_accession):
    _bv41[str(s)] = g
_kieu41 = {"11": "Enteritidis", "15": "Heidelberg", "19": "Typhimurium", "27": "Saintpaul", "32": "Infantis", "152": "Kentucky", "869": "IIIa", "1973": "Enteritidis"}
_ghi41, _gen41 = [], []
for r in _E41.run_accession:
    g = _bv41[r]
    ghi_ = _sv41.get(g) if g in _sv41 else _M41.at[g, "serovar"]
    st_ = _st41.get(g) if g in _st41 else str(_M41.at[g, "mlst"]).rsplit(".", 1)[-1]
    _ghi41.append("IIIa" if "IIIa" in str(ghi_) else ("Typhimurium" if "Typhimurium" in str(ghi_) else str(ghi_)))
    _gen41.append(_kieu41[st_])
check("chuoi xoay: so luot chay", len(_ghi41), 13)
check("chuoi xoay: bo gen khop ban ghi ke tiep (vong)", sum(_gen41[i] == _ghi41[(i + 1) % 13] for i in range(13)), 13)
check("chuoi xoay: bo gen khop ban ghi cua chinh no", sum(_gen41[i] == _ghi41[i] for i in range(13)), 1)


# Khoi tinh lai doc lap cho dem 42 (dot GC; GA va GB them sau khi cham). Duong khac: doc MIC bang bang diem gay viet lai, khong dung ham cua part_gc.
print("=" * 25, "dem thu bon muoi hai: khang sinh do theo phep xoay (GC)")
E30 = ROOT / "results/xoay_20261230"
_A42 = pd.read_csv(E30 / "gc_bvbrc_amr.csv", dtype=str)
_A42 = _A42[_A42.evidence == "Laboratory Method"]
_BP42 = {"ampicillin": 16, "amoxicillin/clavulanic acid": 16, "ceftriaxone": 2, "chloramphenicol": 16, "sulfisoxazole": 512, "cefoxitin": 16, "tetracycline": 8}
_R42 = {}
for _r in _A42.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _BP42:
        continue
    _v = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
    _R42[(_r.genome_id, _ab)] = int(str(_r.measurement_sign) != "<=" and _v >= _BP42[_ab])
check("GC1: 590.12894 khang ampicillin, tetracycline, ceftriaxone, cefoxitin, sulfisoxazole, amox clav",
      [_R42[("590.12894", a)] for a in ("ampicillin", "tetracycline", "ceftriaxone", "cefoxitin", "sulfisoxazole", "amoxicillin/clavulanic acid")], [1, 1, 1, 1, 1, 1])
check("GC1: 590.12894 nhay chloramphenicol", _R42[("590.12894", "chloramphenicol")], 0)
check("GC: ba ban ghi ngoai cohort con lai nhay ca bay thuoc", sum(v for (g, a), v in _R42.items() if g != "590.12894"), 0)
# GC2 tinh lai: anh xa gene sang thuoc viet tay (blaCMY-2: AMP AUG AXO FOX; blaTEM-1: AMP; sul2: FIS; tet(A): TET), nhan cohort tu K.load_external
_Xe42, _Ye42, _ = K.load_external()
_Ye42.index = [str(k) for k in _Ye42.index]
_ma42 = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone", "CHL": "chloramphenicol", "FIS": "sulfisoxazole", "FOX": "cefoxitin", "TET": "tetracycline"}
_gen42 = {"590.12893": {"AMP", "AUG", "AXO", "FOX", "FIS", "TET"}, "590.12899": {"AMP", "TET"}, "590.12900": set()}
_cap42 = [("590.12893", "590.12894"), ("590.12899", "590.12900"), ("590.12900", "590.12901")]
_k1_42 = _k_42 = 0
for _g, _n in _cap42:
    for _d, _ab in _ma42.items():
        _a = _Ye42.at[_g, _d] if _g in _Ye42.index else np.nan
        _b = _R42.get((_n, _ab)) if _n not in _Ye42.index else _Ye42.at[_n, _d]
        if pd.isna(_a) or _b is None or pd.isna(_b) or int(_a) == int(_b):
            continue
        _du = int(_d in _gen42[_g])
        _k1_42 += int(_du == int(_b)); _k_42 += int(_du == int(_a))
check("GC2: o khac nhau khop ban ghi k cong 1", _k1_42, 9)
check("GC2: o khac nhau khop ban ghi k", _k_42, 0)
# GA va GB tinh lai: doc truc tiep tep lang gieng, chuan hoa rut gon viet lai; GB tu bieu do doc
print("=" * 25, "dem thu bon muoi hai: lang gieng cua ban ghi lech (GA) va doc tho cua bo xoay (GB)")
_L42 = pd.read_csv(E30 / "ga_lang_gieng.tsv", sep="\t", dtype=str)
_bang42 = ["Anatum", "Enteritidis", "Heidelberg", "Infantis", "Kentucky", "Montevideo", "Newport", "Saintpaul"]


def _cn42(a, b):
    for x in (a, b):
        x = "" if pd.isna(x) else str(x)
        lx = x.lower()
        if not lx.strip():
            continue
        if "iiia" in lx or "arizonae" in lx:
            return "IIIa"
        if "typhimurium" in lx or "4,[5],12:i" in lx or "4,5,12:i" in lx or "4,12:i" in lx:
            return "Typhimurium"
        for bb in _bang42:
            if bb.lower() in lx:
                return bb
        return "khac"
    return ""


_L42["sv"] = [_cn42(a, b) for a, b in zip(_L42.serovar, _L42.serotype)]
_L42["so"] = _L42.run_accession.str.extract(r"(\d+)$")[0].astype(float)
_K42 = pd.read_csv(E30 / "ga_ket_qua.csv", dtype=str)
_dem42 = {"lech": [0, 0], "doi_chung": [0, 0]}
for _r in _K42[_K42.ly_do.isna()].itertuples():
    _d = _L42[(_L42.bo_gen == _r.bo_gen) & (_L42.vai_tro == _r.vai_tro) & (_L42.study_accession == _r.study)].drop_duplicates("run_accession").sort_values("so")
    _runs = _d.run_accession.tolist(); _i = _runs.index(_r.luot)
    _lg = [_d.sv.iloc[j] for j in (_i - 1, _i + 1) if 0 <= j < len(_runs) and _d.sv.iloc[j] != ""]
    _dem42[_r.vai_tro][0] += 1; _dem42[_r.vai_tro][1] += int(_r.T in _lg)
check("GA1: ban ghi lech du dieu kien, khop lang gieng", _dem42["lech"], [22, 6])
check("GA4: doi chung du dieu kien, khop lang gieng", _dem42["doi_chung"], [88, 22])
for _acc, _gt in (("SRR3664707", 0.1986), ("SRR3664702", 0.1977), ("SRR3664706", 0.7444), ("SRR3664703", 0.7428)):
    _h = np.array([int(x) for x in (E30 / "ket_qua_gb" / f"{_acc}_hist.csv").read_text(encoding="utf-8").strip().split(",")])
    check(f"GB: do khop LT2 trung binh cua doc {_acc}", round(float((np.arange(71) * _h).sum() / (70 * _h.sum())), 4), _gt)


# Khoi tinh lai doc lap cho dem 43 (dot GD, quet ca du an). Duong khac: chuan hoa serovar viet lai, ST lay bang tach chuoi, dem bang Counter.
print("=" * 25, "dem thu bon muoi ba: quet PRJNA292661 theo MLST (GD) va cap trao doi (hau nghiem)")
import re as _re43
from collections import Counter as _C43
E31 = ROOT / "results/quet_du_an_20261231"
_R43 = pd.read_csv(E31 / "gd_ena_prjna292661.tsv", sep="\t", dtype=str)


def _cn43(a, b):
    for x in (a, b):
        x = "" if pd.isna(x) else str(x).strip().lower()
        if not x or x in ("missing", "not collected", "not applicable", "na", "n/a", "unknown"):
            continue
        if "iiia" in x or "arizonae" in x or "18:z4,z23" in x:
            return "IIIa"
        if "typhimurium" in x or _re43.search(r"4,\s*\[?5\]?,?\s*12:i", x) or "4,12:i" in x:
            return "Typhimurium"
        for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
            x = x.replace(w, " ")
        return " ".join(x.split())
    return ""


_R43["sv"] = [_cn43(a, b) for a, b in zip(_R43.serovar, _R43.serotype)]
_R43["n"] = _R43.run_accession.str[3:].astype(int)
_R43 = _R43.sort_values("n").reset_index(drop=True)
_B43 = pd.read_csv(E31 / "gd_bvbrc_theo_sra.csv", dtype=str)
_st43 = {}
for _s, _m in zip(_B43.sra_accession.fillna(""), _B43.mlst.fillna("")):
    _t = _m.rsplit(".", 1)[-1] if _m and _m.rsplit(".", 1)[-1].isdigit() else None
    for _r in _re43.split(r"[,; ]+", _s):
        if _r and _t and _r not in _st43:
            _st43[_r] = _t
_R43["st"] = _R43.run_accession.map(_st43)
_ev43 = _R43[(_R43.sv != "") & _R43.st.notna()]
check("GD: so luot danh gia duoc", len(_ev43), 1729)
_cnt43 = {t: _C43(g.sv) for t, g in _ev43.groupby("st")}
_ss43 = {}
for _r in _ev43.itertuples():
    _c = _cnt43[_r.st].copy(); _c[_r.sv] -= 1
    _n = sum(_c.values())
    if _n >= 5:
        _top, _k = _c.most_common(1)[0]
        if _k / _n >= 0.8:
            _ss43[_r.run_accession] = _top
_R43["ss"] = _R43.run_accession.map(_ss43)
_tr43 = _R43.ss.notna() & (_R43.ss != _R43.sv)
check("GD: so luot phan giai duoc", int(_R43.ss.notna().sum()), 1635)
check("GD: so luot trai MLST", int(_tr43.sum()), 43)
_bo43 = _R43.run_accession.isin([f"SRR{i}" for i in range(3664702, 3664715)])
check("GD: luot trai MLST trong bo da biet", int((_tr43 & _bo43).sum()), 11)
_ib43 = [i for i in range(len(_R43) - 1) if _bo43.iloc[i] and _bo43.iloc[i + 1]]
check("GD5: cap lien nhau trong bo khop luot sau", sum(1 for i in _ib43 if _R43.ss.iloc[i] == _R43.sv.iloc[i + 1]), 11)
_cap43 = []
for i in range(len(_R43)):
    if not _tr43.iloc[i]:
        continue
    for j in range(i + 1, min(len(_R43), i + 6)):
        if _tr43.iloc[j] and _R43.ss.iloc[i] == _R43.sv.iloc[j] and _R43.ss.iloc[j] == _R43.sv.iloc[i]:
            _cap43.append((_R43.run_accession.iloc[i], _R43.run_accession.iloc[j]))
check("hau nghiem: cap trao doi trong vong nam vi tri", len(_cap43), 7)
check("hau nghiem: cap trao doi ngoai bo da biet", sum(1 for a, b in _cap43 if not (a.startswith("SRR36647") and 3664702 <= int(a[3:]) <= 3664714)), 6)


# Khoi tinh lai doc lap cho dem 44 (dot GE). Duong khac: doc MIC va gene bang luat viet lai, khong dung ham cua part_ge.
print("=" * 25, "dem thu bon muoi bon: gene co di theo sau cap trao khong (GE)")
E32 = ROOT / "results/trao_20270101"
_T44 = pd.read_csv(E32 / "ge_cap.csv", dtype=str)
_A44 = pd.read_csv(E32 / "ge_bvbrc_amr.csv", dtype=str)
_G44 = pd.read_csv(E32 / "ge_gene.csv", dtype=str)
_bp44 = {"ampicillin": ("AMP", 16), "amoxicillin/clavulanic acid": ("AUG", 16), "ceftriaxone": ("AXO", 2), "chloramphenicol": ("CHL", 16),
         "sulfisoxazole": ("FIS", 512), "cefoxitin": ("FOX", 16), "tetracycline": ("TET", 8)}
_kh44 = {}
for _r in _A44.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _bp44:
        continue
    _d, _ng = _bp44[_ab]
    _ph = str(_r.resistant_phenotype).lower()
    if _ph in ("resistant", "intermediate", "susceptible"):
        _v = int(_ph != "susceptible")
    else:
        _x = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
        _v = int(str(_r.measurement_sign) not in ("<=", "<") and _x >= _ng)
    _kh44.setdefault((_r.genome_id, _d), set()).add(_v)
_kh44 = {k: v.pop() for k, v in _kh44.items() if len(v) == 1}


def _lu44(g):
    h = _G44[_G44.bo_gen == g]
    bl = h[h.lop == "BETA-LACTAM"].ho.tolist()
    ampc = [x for x in bl if x.startswith(("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR"))]
    ctx = [x for x in bl if x.startswith("blaCTX-M")]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or ctx)),
            "CHL": int((h.lop == "PHENICOL").any()), "FIS": int((h.lop == "SULFONAMIDE").any()), "TET": int((h.lop == "TETRACYCLINE").any())}


_o44 = _kb44 = _kc44 = 0
for _i, _d in _T44.groupby("cap"):
    _a = _d[_d.vai == "A"].bo_gen.iloc[0]; _b = _d[_d.vai == "B"].bo_gen.iloc[0]
    _la, _lb = _lu44(_a), _lu44(_b)
    for _t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        _pa, _pb = _kh44.get((_a, _t)), _kh44.get((_b, _t))
        if _pa is None or _pb is None or _pa == _pb:
            continue
        _o44 += 1
        _kb44 += int(_la[_t] == _pb) + int(_lb[_t] == _pa)
        _kc44 += int(_la[_t] == _pa) + int(_lb[_t] == _pb)
check("GE: so o khac nhau", _o44, 6)
check("GE1: lan so khop ban ghi kia, khop chinh no", [_kb44, _kc44], [2, 10])


# Khoi tinh lai doc lap cho dem 45 (dot GF): dem lai so bo gen xet va so doi chung khop lang gieng tu bang ket qua theo bo gen, so voi bang chon.
print("=" * 25, "dem thu bon muoi lam: kieu gene co khop khang sinh do cua luot ben canh khong (GF)")
E33 = ROOT / "results/lang_gieng_kh_20270102"
_X45 = pd.read_csv(E33 / "gf_xet.csv", dtype=str)
_K45 = pd.read_csv(E33 / "gf_ket_qua_bo_gen.csv", dtype=str)
check("GF: so bo gen co o sai ngoai bo xoay trong du an", int((_X45.vai == "co_o_sai").sum()), 7)
check("GF: doi chung du dieu kien", int(((_K45.vai == "doi_chung") & (_K45.du == "True")).sum()), 100)
check("GF2: doi chung khop lang gieng", int(((_K45.vai == "doi_chung") & (_K45.khop_lang_gieng == "True")).sum()), 55)
check("GF2: ky vong co hoi", round(float(_K45[(_K45.vai == "doi_chung") & (_K45.du == "True")].p.astype(float).sum()), 2), 43.45)
check("GF1 (mo ta): bo gen co o sai khop lang gieng", int(((_K45.vai == "co_o_sai") & (_K45.khop_lang_gieng == "True")).sum()), 1)


# Khoi tinh lai doc lap cho dem 46 (dot GG). Duong khac: doc lai metadata goc, chuan hoa va xep thu tu viet lai, dem bang Counter.
print("=" * 25, "dem thu bon muoi sau: quet moi bo gen Salmonella co khang sinh do tren BV-BRC (GG)")
import re as _re46
from collections import Counter as _C46
E34 = ROOT / "results/quet_csdl_20270103"
_M46 = pd.read_csv(E34 / "gg_bvbrc_meta.csv", dtype=str)
check("GG: so ban ghi AMR Panel", len(_M46), 24002)


def _cn46(x):
    x = "" if pd.isna(x) else str(x).strip().lower()
    if not x or x in ("missing", "not collected", "not applicable", "na", "n/a", "unknown", "-"):
        return ""
    if "iiia" in x or "arizonae" in x or "18:z4,z23" in x:
        return "IIIa"
    if "typhimurium" in x or _re46.search(r"4,\s*\[?5\]?,?\s*12:i", x) or "4,12:i" in x:
        return "Typhimurium"
    for w in ("salmonella", "enterica", "subsp.", "serovar", "ser."):
        x = x.replace(w, " ")
    return " ".join(x.split())


_rows46 = []
for _g, _s, _sv, _m in zip(_M46.genome_id, _M46.sra_accession.fillna(""), _M46.serovar, _M46.mlst.fillna("")):
    _r = _re46.search(r"([SED]RR)(\d+)", _s)
    _t = _m.rsplit(".", 1)[-1] if _m.rsplit(".", 1)[-1].isdigit() else None
    _v = _cn46(_sv)
    if _r and _t and _v:
        _rows46.append((_r.group(1), int(_r.group(2)), _r.group(0), _g, _v, _t))
_E46 = pd.DataFrame(_rows46, columns=["p", "n", "luot", "g", "sv", "st"]).drop_duplicates("luot").sort_values(["p", "n"]).reset_index(drop=True)
check("GG: ban ghi danh gia duoc", len(_E46), 16976)
_cnt46 = {t: _C46(x.sv) for t, x in _E46.groupby("st")}
_ss46 = []
for _t, _v in zip(_E46.st, _E46.sv):
    _c = _cnt46[_t].copy(); _c[_v] -= 1; _n = sum(_c.values())
    _top = _c.most_common(1)[0] if _n >= 5 else (None, 0)
    _ss46.append(_top[0] if _n >= 5 and _top[1] / _n >= 0.8 else "")
_E46["ss"] = _ss46
check("GG: phan giai duoc", int((_E46.ss != "").sum()), 14933)
check("GG1: trai MLST", int(((_E46.ss != "") & (_E46.ss != _E46.sv)).sum()), 426)
_lk46 = [(_E46.p[i] == _E46.p[i + 1]) and (_E46.n[i + 1] - _E46.n[i] <= 5) and _E46.ss[i] != "" and _E46.ss[i] == _E46.sv[i + 1] and _E46.ss[i] != _E46.sv[i]
         for i in range(len(_E46) - 1)]
_bo46 = set(f"SRR{i}" for i in range(3664702, 3664715))
check("GG0: lien ket cua bo da biet", sum(1 for i in range(len(_E46) - 1) if _lk46[i] and _E46.luot[i] in _bo46 and _E46.luot[i + 1] in _bo46), 11)
_ch46 = []
_i = 0
while _i < len(_lk46):
    if _lk46[_i]:
        _j = _i
        while _j < len(_lk46) and _lk46[_j]:
            _j += 1
        if _j - _i + 1 >= 3:
            _ch46.append((_E46.luot[_i], _E46.luot[_j]))
        _i = _j
    else:
        _i += 1
check("GG2: chuoi chat moi ngoai bo da biet", [c for c in _ch46 if c[0] not in _bo46], [("SRR3330386", "SRR3330388")])


# Khoi tinh lai doc lap cho dem 47 (dot GH). Duong khac: doc MIC va gene bang ma viet lai, dem lai so lan khop o PRJNA817369.
print("=" * 25, "dem thu bon muoi bay: ba ung vien cua phep quet (GH)")
E35 = ROOT / "results/kiem_ung_vien_20270104"
_A47 = pd.read_csv(E35 / "gh_bvbrc_amr.csv", dtype=str)
_G47 = pd.read_csv(E35 / "gh_gene.csv", dtype=str)
_bp47 = {"ampicillin": ("AMP", 16), "amoxicillin/clavulanic acid": ("AUG", 16), "ceftriaxone": ("AXO", 2), "chloramphenicol": ("CHL", 16),
         "sulfisoxazole": ("FIS", 512), "cefoxitin": ("FOX", 16), "tetracycline": ("TET", 8)}
_kh47 = {}
for _r in _A47.itertuples():
    _ab = str(_r.antibiotic).lower()
    if _ab not in _bp47:
        continue
    _d, _ng = _bp47[_ab]
    _ph = str(_r.resistant_phenotype).lower()
    if _ph in ("resistant", "intermediate", "susceptible"):
        _v = int(_ph != "susceptible")
    else:
        try:
            _x = float(_r.measurement_value) * (2 if str(_r.measurement_sign) == ">" else 1)
        except ValueError:
            continue
        _v = int(str(_r.measurement_sign) not in ("<=", "<") and _x >= _ng)
    _kh47.setdefault((_r.genome_id, _d), set()).add(_v)
_kh47 = {k: v.pop() for k, v in _kh47.items() if len(v) == 1}
_lop47 = set(_G47[_G47.bo_gen == "590.17313"].lop.dropna())
check("GH1: bo gen 590.17313 co lop SULFONAMIDE va TETRACYCLINE", {"SULFONAMIDE", "TETRACYCLINE"} <= _lop47, True)
check("GH1: ban ghi 590.17313 nhay ca bay thuoc", sum(_kh47.get(("590.17313", t), 9) for t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET")), 0)
check("GH2: ban ghi 590.12692 khang FIS va TET", [_kh47.get(("590.12692", "FIS")), _kh47.get(("590.12692", "TET"))], [1, 1])


def _lu47(g):
    h = _G47[(_G47.bo_gen == g) & ~_G47.ho.isin(["_DA_TIM", "mdsA", "mdsB"])]
    bl = h[h.lop == "BETA-LACTAM"].ho.tolist()
    ampc = [x for x in bl if x.startswith(("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR"))]
    ctx = [x for x in bl if x.startswith("blaCTX-M")]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or ctx)),
            "CHL": int((h.lop == "PHENICOL").any()), "FIS": int((h.lop == "SULFONAMIDE").any()), "TET": int((h.lop == "TETRACYCLINE").any())}


_P47 = pd.read_csv(E35 / "gh_cap_prjna817369.csv", dtype=str)
_kb47 = _kc47 = 0
for _c in _P47.itertuples():
    _la, _lb = _lu47(_c.a), _lu47(_c.b)
    for _t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"):
        _pa, _pb = _kh47.get((_c.a, _t)), _kh47.get((_c.b, _t))
        if _pa is None or _pb is None or _pa == _pb:
            continue
        _kb47 += int(_la[_t] == _pb) + int(_lb[_t] == _pa)
        _kc47 += int(_la[_t] == _pa) + int(_lb[_t] == _pb)
check("GH3: so cap PRJNA817369", len(_P47), 10)
check("GH3: lan so khop ban kia, khop chinh no", [_kb47, _kc47], [19, 9])


# Khoi tinh lai doc lap cho dem 48 (dot GI): dem lai so bo gen Z co lang gieng mang gene du cac lop ung voi thuoc khang, bang luat viet lai.
print("=" * 25, "dem thu bon muoi tam: lang gieng cua bay bo gen Z (GI)")
E36 = ROOT / "results/z_lang_gieng_20270105"
_L48 = pd.read_csv(E36 / "gi_lang_gieng.csv", dtype=str)
_G48 = pd.read_csv(E36 / "gi_gene.csv", dtype=str)
_Xe48, _Ye48, _ = K.load_external()
_Ye48.index = [str(k) for k in _Ye48.index]
_lop48 = {"AMP": ("BETA-LACTAM",), "FIS": ("SULFONAMIDE",), "TET": ("TETRACYCLINE",), "CHL": ("PHENICOL",)}
_ampc48 = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
_dem48 = 0
for _z in ["590.12350", "590.14838", "590.15276", "590.16068", "590.16138", "590.13676", "590.15818"]:
    _kh = [t for t in ("AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET") if pd.notna(_Ye48.at[_z, t]) and _Ye48.at[_z, t] == 1]
    _ok = False
    for _g in _L48[_L48.bo_gen_z == _z].genome_id.unique():
        _h = _G48[(_G48.bo_gen == _g) & (_G48.ho != "_DA_TIM")]
        _ho, _lp = set(_h.ho), set(_h.lop.dropna())
        _ac = any(x.startswith(_ampc48) for x in _ho)
        _cov = {"AMP": "BETA-LACTAM" in _lp, "AUG": _ac, "FOX": _ac, "AXO": _ac or any(x.startswith("blaCTX-M") for x in _ho),
                "CHL": "PHENICOL" in _lp, "FIS": "SULFONAMIDE" in _lp, "TET": "TETRACYCLINE" in _lp}
        if all(_cov[t] for t in _kh):
            _ok = True
    _dem48 += int(_ok)
check("GI1: bo gen Z co lang gieng mang gene phu hop", _dem48, 7)
check("GI: so ban ghi lang gieng tim thay", len(_L48), 24)


# Khoi tinh lai doc lap cho dem 49 (dot GJ): dem lai so lang gieng du du lieu va so bo gen Z co ben kia bang luat viet lai.
print("=" * 25, "dem thu bon muoi chin: ben kia cua cap doi bo gen trong vong nam luot (GJ)")
E37 = ROOT / "results/doi_tac_20270106"
_K49 = pd.read_csv(E37 / "gj_ket_qua_z.csv", dtype=str)
check("GJ: so bo gen Z co ben kia", int((_K49.ben_kia.astype(int) > 0).sum()), 1)
check("GJ: bo gen Z co ben kia", _K49[_K49.ben_kia.astype(int) > 0].bo_gen_z.tolist(), ["590.15276"])
check("GJ: tong lang gieng du du lieu", int(_K49.lang_gieng_du.astype(int).sum()), 52)


# Khoi tinh lai doc lap cho dem 50 (dot GK): dem lai cap bu bang duyet truc tiep bang o sai va so mau NARMS.
print("=" * 25, "dem thu nam muoi: cap bu noi bo theo so mau (GK)")
import common as _C50
_s50, _, _ = _C50.load()
_W50 = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
_W50 = _W50[_W50.cohort == "noi"]
_B50 = pd.read_csv(ROOT / "results/gr1_era_20261223/bang_21_bo_gen.csv", dtype=str)
_M50 = _B50[_B50.nhom_ngan == "A"].genome.tolist()
_F50 = sorted(_W50[_W50.chieu == "bao nham"].bo_gen.unique())
_sp50 = _s50["Specimen ID"].to_dict()


def _vt50(g):
    a, b = _sp50[g].split("-")
    return a, int(b)


_cap50 = 0
for _m in _M50:
    _bs = set(_W50[(_W50.bo_gen == _m) & (_W50.chieu == "bo sot")].thuoc)
    for _f in _F50:
        _bn = set(_W50[(_W50.bo_gen == _f) & (_W50.chieu == "bao nham")].thuoc)
        (_pm, _nm), (_pf, _nf) = _vt50(_m), _vt50(_f)
        _cap50 += int(_pm == _pf and abs(_nm - _nf) <= 2 and bool(_bs & _bn))
check("GK: so bo gen bao nham noi bo", len(_F50), 7)
check("GK: so bo gen trong allele bi bo sot", len(_M50), 16)
check("GK1: so cap bu", _cap50, 0)

# ===== dem 52 (GM): ban ghi trai theo nam, theo du an, theo nguon phan lap =====
_E52 = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
_P52 = _E52[_E52.ss.notna()].drop_duplicates("genome_id").copy()
_P52["t"] = _P52.trai == "True"
check("GM: ban ghi phan giai duoc", len(_P52), 14933)
check("GM: ban ghi trai", int(_P52.t.sum()), 426)
_P52["nam"] = pd.to_numeric(_P52.collection_year, errors="coerce")
_N52 = _P52[(_P52.nam >= 2010) & (_P52.nam <= 2022)]
check("GM1: ban ghi co nam 2010 toi 2022", len(_N52), 9087)
check("GM1: trai trong so ay", int(_N52.t.sum()), 291)
_G52 = _N52[_N52.nam.isin([2021, 2022])]
check("GM2: ban ghi hai nam gan nhat", len(_G52), 2184)
check("GM2: trai hai nam gan nhat", int(_G52.t.sum()), 68)
check("GM2: ti le hai nam gan nhat", round(float(_G52.t.mean()), 4), 0.0311)
_Q52 = _P52[_P52.bioproject_accession.notna() & ~_P52.bioproject_accession.isin(("PRJNA292661", "PRJNA284276", "PRJNA817369"))]
check("GM3: ban ghi ngoai ba du an", len(_Q52), 12900)
check("GM3: trai ngoai ba du an", int(_Q52.t.sum()), 294)
_B52 = _Q52.groupby("bioproject_accession").t.sum().sort_values(ascending=False)
check("GM3: trai trong nam du an nhieu nhat", int(_B52.head(5).sum()), 252)
check("GM3: du an nhieu trai nhat", _B52.index[0], "PRJNA230403")
check("GM3: so ban ghi trai cua du an ay", int(_B52.iloc[0]), 166)
_rng52 = np.random.default_rng(52)
_ma52, _ten52 = pd.factorize(_Q52.bioproject_accession.values)
_x52 = _Q52.t.values.copy(); _dem52 = 0
for _ in range(20000):
    _rng52.shuffle(_x52)
    _dem52 += int(np.sort(np.bincount(_ma52, weights=_x52.astype(float), minlength=len(_ten52)))[-5:].sum() >= 252)
check("GM3: p hoan vi duoi 0,01", (_dem52 + 1) / 20001 < 0.01, True)
_tr52 = _P52.isolation_source.isna() | (_P52.isolation_source.astype(str).str.strip() == "")
check("GM4: ti le trai khi nguon trong", round(float(_P52[_tr52].t.mean()), 4), 0.0196)
check("GM4: ti le trai khi co nguon", round(float(_P52[~_tr52].t.mean()), 4), 0.0416)
check("GM4: chieu nguoc voi du doan", bool(_P52[_tr52].t.mean() < _P52[~_tr52].t.mean()), True)
# ===== dem 51 (GL): ngoai cohort, ban ghi trai MLST va o sai =====
_R51 = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
_D51 = _R51[_R51.du == True].copy()  # noqa: E712
for _c in ("co_o_sai", "du_an_su_co"):
    _D51[_c] = _D51[_c].astype(bool)
check("GL: ban ghi du du lieu, nhom trai", int((_D51.nhom == "trai").sum()), 180)
check("GL: ban ghi du du lieu, doi chung", int((_D51.nhom == "doi_chung").sum()), 756)
_a51 = int(((_D51.nhom == "trai") & _D51.co_o_sai).sum())
_c51 = int(((_D51.nhom == "doi_chung") & _D51.co_o_sai).sum())
check("GL1: trai co o sai", _a51, 40)
check("GL1: doi chung co o sai", _c51, 98)
_or51 = (_a51 / (180 - _a51)) / (_c51 / (756 - _c51))
check("GL1: ti so chenh", round(_or51, 2), 1.92)
check("GL1: duoi nguong 2 nen truot", bool(_or51 < 2), True)
from math import comb as _comb


def _fisher_mot_phia(a, b, c, d):
    """p mot phia cua bang 2x2, tinh tay bang phan phoi sieu boi, khong goi thu vien thong ke."""
    n = a + b + c + d; k = a + c; m = a + b
    tong = sum(_comb(m, i) * _comb(n - m, k - i) for i in range(max(0, k - (n - m)), min(k, m) + 1))
    return sum(_comb(m, i) * _comb(n - m, k - i) for i in range(a, min(k, m) + 1)) / tong


check("GL1: p mot phia duoi 0,01", bool(_fisher_mot_phia(_a51, 180 - _a51, _c51, 756 - _c51) < 0.01), True)
_D51b = _D51[~_D51.du_an_su_co]
_a52 = int(((_D51b.nhom == "trai") & _D51b.co_o_sai).sum()); _nt52 = int((_D51b.nhom == "trai").sum())
_c52 = int(((_D51b.nhom == "doi_chung") & _D51b.co_o_sai).sum()); _nd52 = int((_D51b.nhom == "doi_chung").sum())
check("GL2: trai ngoai ba du an", f"{_a52}/{_nt52}", "34/136")
check("GL2: doi chung ngoai ba du an", f"{_c52}/{_nd52}", "78/488")
check("GL2: ti so chenh", round((_a52 / (_nt52 - _a52)) / (_c52 / (_nd52 - _c52)), 2), 1.75)
_bt51 = int(_D51[_D51.nhom == "trai"].bao_nham.sum()); _st51 = int(_D51[_D51.nhom == "trai"].bo_sot.sum())
_bd51 = int(_D51[_D51.nhom == "doi_chung"].bao_nham.sum()); _sd51 = int(_D51[_D51.nhom == "doi_chung"].bo_sot.sum())
check("GL3: bao nham va bo sot nhom trai", (_bt51, _st51), (30, 72))
check("GL3: bao nham va bo sot doi chung", (_bd51, _sd51), (11, 113))
check("GL3: ti so chenh", round((_bt51 / _st51) / (_bd51 / _sd51), 2), 4.28)
check("GL3: p mot phia duoi 0,05", bool(_fisher_mot_phia(_bt51, _st51, _bd51, _sd51) < 0.05), True)

# ===== dem 53 (GN): doi chieu voi chu giai NDARO cua BV-BRC =====
_C53 = pd.read_csv(ROOT / "results/doi_chieu_gene_20270110/gn_doi_chieu.csv", dtype={"bo_gen": str})
check("GN: so o lop da doi chieu", len(_C53), 3668)
check("GN: so bo gen da doi chieu", _C53.bo_gen.nunique(), 917)
_k53 = int((_C53.em == _C53.bvbrc).sum())
check("GN1: so o khop", _k53, 3666)
check("GN1: ti le khop", round(_k53 / len(_C53), 4), 0.9995)
_L53 = _C53[_C53.em != _C53.bvbrc]
check("GN: hai o lech deu la SULFONAMIDE", sorted(set(_L53.lop)), ["SULFONAMIDE"])
check("GN: hai bo gen lech", sorted(_L53.bo_gen), ["590.12302", "590.12603"])
check("GN2: so o lech duoi 30 nen khong phai phep thu", bool(len(_L53) < 30), True)
# ===== dem 54 (GO): bo gen hop kieu hinh cua chinh no hay cua lang gieng =====
_D54 = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
check("GO: so o phan biet", len(_D54), 3850)
_T54 = _D54[_D54.nhom == "trai"]; _C54 = _D54[_D54.nhom == "doi_chung"]
check("GO: o phan biet nhom trai", len(_T54), 575)
check("GO: o phan biet doi chung", len(_C54), 3275)
check("GO1: nhom trai hop lang gieng", int(_T54.hop_lg.sum()), 97)
check("GO1: nhom trai hop chinh no", int(_T54.hop_minh.sum()), 478)
check("GO1: moi o hop dung mot ben", bool(((_T54.hop_lg + _T54.hop_minh) == 1).all()), True)
check("GO1: nguoc huong du doan nen truot", bool(_T54.hop_lg.sum() < _T54.hop_minh.sum()), True)
check("GO2: doi chung hop lang gieng", int(_C54.hop_lg.sum()), 142)
check("GO2: doi chung hop chinh no", int(_C54.hop_minh.sum()), 3133)
check("GO3: ti le hop lang gieng nhom trai", round(float(_T54.hop_lg.mean()), 4), 0.1687)
check("GO3: ti le hop lang gieng doi chung", round(float(_C54.hop_lg.mean()), 4), 0.0434)
check("GO3: chenh duoi 15 diem nen truot", bool(_T54.hop_lg.mean() - _C54.hop_lg.mean() < 0.15), True)
_g54 = _T54.groupby("bo_gen").hop_lg.agg(["size", "sum"])
check("GO hau nghiem: ban ghi trai co o phan biet", len(_g54), 112)
check("GO hau nghiem: ung vien hop lang gieng moi o", int(((_g54["size"] >= 2) & (_g54["size"] == _g54["sum"])).sum()), 9)
_c54 = _C54.groupby("bo_gen").hop_lg.agg(["size", "sum"])
check("GO hau nghiem: ung vien o doi chung", int(((_c54["size"] >= 2) & (_c54["size"] == _c54["sum"])).sum()), 6)
# ===== con so bi phep soat lan chin chi ra la chua duoc tinh lai =====
_D9 = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
_D9 = _D9[_D9.du == True].copy()  # noqa: E712
_D9["co_o_sai"] = _D9.co_o_sai.astype(bool)
_t9 = _D9[_D9.nhom == "trai"]; _c9 = _D9[_D9.nhom == "doi_chung"]
_pt9, _pc9 = float(_t9.co_o_sai.mean()), float(_c9.co_o_sai.mean())
check("soat 9: ti so ti le (khong phai ti so chenh)", round(_pt9 / _pc9, 3), 1.714)
for _ten, _pr, _mong in (("quan the ngoai cohort", 407 / 13080, 0.0217), ("ca co so du lieu", 426 / 14933, 0.0200)):
    check(f"soat 9: phan dong gop, {_ten}", round(_pr * (_pt9 - _pc9) / (_pr * _pt9 + (1 - _pr) * _pc9), 4), _mong)
check("soat 9: ti le trai cua quan the ngoai cohort", round(407 / 13080, 4), 0.0311)
check("soat 9: ban ghi trai co bao nham", int((_t9.bao_nham > 0).sum()), 15)
check("soat 9: ban ghi doi chung co bao nham", int((_c9.bao_nham > 0).sum()), 8)
check("soat 9: bo sot van la phan lon o sai cua nhom trai", bool(_t9.bo_sot.sum() > _t9.bao_nham.sum()), True)
_G9 = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((ROOT / "results/csdl_sai_goi_20270108/gl_gene_tung").glob("*.csv"))])
_km9 = _G9[_G9.ho == "_DA_TIM"].set_index("bo_gen").ti_le.astype(float)
check("soat 9: trung vi k-mer nhom trai, trieu", round(float(_t9.genome_id.map(_km9).median()) / 1e6, 2), 4.84)
check("soat 9: trung vi k-mer doi chung, trieu", round(float(_c9.genome_id.map(_km9).median()) / 1e6, 2), 4.87)
check("soat 9: lon nhat k-mer doi chung lon hon nhom trai", bool(_c9.genome_id.map(_km9).max() > _t9.genome_id.map(_km9).max()), True)

_E9 = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
_P9 = _E9[_E9.ss.notna()].drop_duplicates("genome_id").copy()
_P9["t"] = _P9.trai == "True"
_P9["nam"] = pd.to_numeric(_P9.collection_year, errors="coerce")
_N9 = _P9[(_P9.nam >= 2010) & (_P9.nam <= 2022)]
_y9 = _N9.t.values.astype(float); _x9 = np.c_[np.ones(len(_N9)), _N9.nam.values]
_b9 = np.zeros(2)
for _ in range(60):  # Newton-Raphson tu viet, khong goi thu vien thong ke
    _p = 1 / (1 + np.exp(-_x9 @ _b9))
    _W = _p * (1 - _p)
    _b9 = _b9 + np.linalg.solve(_x9.T @ (_x9 * _W[:, None]) + 1e-12 * np.eye(2), _x9.T @ (_y9 - _p))
_se9 = float(np.sqrt(np.linalg.inv(_x9.T @ (_x9 * ((1 / (1 + np.exp(-_x9 @ _b9))) * (1 - 1 / (1 + np.exp(-_x9 @ _b9))))[:, None]))[1, 1]))
from math import erfc as _erfc
check("soat 9: he so logistic theo nam", round(float(_b9[1]), 4), -0.0129)
check("soat 9: p hai phia cua he so", round(_erfc(abs(float(_b9[1]) / _se9) / 2 ** 0.5), 4), 0.4293)
_bang9 = _N9.groupby(_N9.nam.astype(int)).t.agg(["size", "sum"])
check("soat 9: ti le nam thap nhat", round(float((_bang9["sum"] / _bang9["size"]).min()), 4), 0.0017)
check("soat 9: ti le nam cao nhat", round(float((_bang9["sum"] / _bang9["size"]).max()), 4), 0.0591)
_B9 = _P9[_P9.bioproject_accession.notna()].groupby("bioproject_accession").t.agg(["size", "sum"])
_L9 = _B9[_B9["size"] >= 200]
check("soat 9: du an tu 200 ban ghi, ti le cao nhat", round(float((_L9["sum"] / _L9["size"]).max()), 4), 0.0625)
check("soat 9: du an tu 200 ban ghi, ti le thap nhat", round(float((_L9["sum"] / _L9["size"]).min()), 4), 0.0)
_S9 = _B9[(_B9["size"] < 200) & (_B9["size"] >= 5)]
check("soat 9: du an nho co ti le cao hon 6,25 phan tram", bool((_S9["sum"] / _S9["size"]).max() > 0.0625), True)
check("soat 9: PRJNA230403 giu bao nhieu ban ghi trai", int(_B9.loc["PRJNA230403", "sum"]), 166)
# ===== dem 55 (GP): PRJNA183848 quet toan bo =====
_P55 = pd.read_csv(ROOT / "results/du_an_moi_20270112/gp_ban_ghi.csv", dtype=str)
check("GP: ban ghi cua PRJNA183848", len(_P55), 442)
check("GP: ban ghi trai trong du an", int((_P55.trai == "True").sum()), 27)
_f55 = sorted((ROOT / "results/du_an_moi_20270112/gp_gene_tung").glob("*.csv"))
check("GP: bo gen da quet gene", len(_f55), 442)
_U55 = pd.read_csv(ROOT / "results/du_an_moi_20270112/gp_ung_vien.csv", dtype={"bo_gen": str, "hang_xom": str})
check("GP: ung vien hop hang xom moi o phan biet", len(_U55), 6)
_biet = {"590.13762", "590.15405", "590.15759", "590.16236", "590.16351"}
check("GP1: ung vien moi ngoai nam ban ghi cua dem 54", len(set(_U55.bo_gen) - _biet), 1)
check("GP2: so chieu lech khac nhau trong sau ung vien", _U55.lech.nunique(), 4)
check("GP2: chieu nhieu nhat khong qua hai phan ba", bool(_U55.lech.value_counts().iloc[0] / len(_U55) < 2 / 3), True)
check("GP: ket qua da ghi", sorted(pd.read_csv(ROOT / "results/du_an_moi_20270112/gp_ket_qua.csv", index_col=0).ket_qua.unique()), ["TRUOT"])
# ===== con so bi phep soat lan muoi chi ra la chua duoc tinh lai =====
_R10 = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
_D10 = _R10[_R10.du == True].copy()  # noqa: E712
for _c in ("co_o_sai", "du_an_su_co"):
    _D10[_c] = _D10[_c].astype(bool)
_t10, _c10 = _D10[_D10.nhom == "trai"], _D10[_D10.nhom == "doi_chung"]
_a10 = int((_t10.bao_nham > 0).sum()); _b10 = len(_t10) - _a10
_c10b = int((_c10.bao_nham > 0).sum()); _d10 = len(_c10) - _c10b
check("soat 10: ti so chenh bao nham muc ban ghi", round((_a10 / _b10) / (_c10b / _d10), 2), 8.50)
check("soat 10: p mot phia duoi 1e-5", bool(_fisher_mot_phia(_a10, _b10, _c10b, _d10) < 1e-5), True)
_pt10, _pc10 = float(_t10.co_o_sai.mean()), float(_c10.co_o_sai.mean())
_pr10 = (407 * 180 / 407) / (407 * 180 / 407 + 12673 * 756 / 2400)
check("soat 10: phan dong gop co trong so theo kha nang co bang thuoc",
      round(_pr10 * (_pt10 - _pc10) / (_pr10 * _pt10 + (1 - _pr10) * _pc10), 4), 0.0299)
_G10 = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((ROOT / "results/csdl_sai_goi_20270108/gl_gene_tung").glob("*.csv"))])
_km10 = _G10[_G10.ho == "_DA_TIM"].set_index("bo_gen").ti_le.astype(float)
_x10 = _t10.genome_id.map(_km10).dropna().values; _y10 = _c10.genome_id.map(_km10).dropna().values
_r10 = pd.Series(np.concatenate([_x10, _y10])).rank().values  # Mann-Whitney tu viet, khong goi thu vien
_u10 = _r10[:len(_x10)].sum() - len(_x10) * (len(_x10) + 1) / 2
_mu10 = len(_x10) * len(_y10) / 2
_sd10 = (len(_x10) * len(_y10) * (len(_x10) + len(_y10) + 1) / 12) ** 0.5
check("soat 10: p hai phia cua phep Mann-Whitney", round(_erfc(abs(_u10 - _mu10) / _sd10 / 2 ** 0.5), 3), 0.340)
_D10b = _D10[~_D10.du_an_su_co].copy(); _D10b["bp"] = _D10b.bioproject.fillna("(trong)")
_q = _D10b[_D10b.bp != "PRJNA183848"]
_at = int(_q[_q.nhom == "trai"].co_o_sai.sum()); _nt = int((_q.nhom == "trai").sum())
_ac = int(_q[_q.nhom == "doi_chung"].co_o_sai.sum()); _nc = int((_q.nhom == "doi_chung").sum())
check("soat 10: GL2 sau khi bo them PRJNA183848, ti so chenh",
      round((_at / (_nt - _at)) / (_ac / (_nc - _ac)), 2), 1.15)
check("soat 10: p mot phia khi ay tren 0,05", bool(_fisher_mot_phia(_at, _nt - _at, _ac, _nc - _ac) > 0.05), True)
_E10 = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
_P10 = _E10[_E10.ss.notna()].drop_duplicates("genome_id").copy(); _P10["t"] = _P10.trai == "True"
_Q10 = _P10[_P10.bioproject_accession.notna() & ~_P10.bioproject_accession.isin(("PRJNA292661", "PRJNA284276", "PRJNA817369"))]
check("soat 10: PRJNA230403 gap bao nhieu lan ti le chung ngoai ba du an",
      round(float(_Q10[_Q10.bioproject_accession == "PRJNA230403"].t.mean() / _Q10.t.mean()), 2), 1.36)
_B10b = _P10[_P10.bioproject_accession.notna()].groupby("bioproject_accession").t.agg(["size", "sum"])
check("soat 10: so du an tu 200 ban ghi", int((_B10b["size"] >= 200).sum()), 13)
# manh sul1: mot khoi lien tuc o dau 3' va ket thuc dung o k-mer cuoi cua contig
_S10 = open(ROOT / "results/doi_chieu_gene_20270110/part_gn_hau_nghiem3_console.txt", encoding="utf-8").read()
check("soat 10: sul1 la mot khoi lien tuc", _S10.count("so khoi lien tuc 1"), 2)
check("soat 10: khoi sul1 chay toi vi tri 809 tren 810", _S10.count("vung co mat chay tu vi tri 452 toi 809 tren 810"), 2)
check("soat 10: khoi sul1 cach cuoi contig 0 base", _S10.count("cach cuoi contig 0 base"), 2)
# ===== dem 57 (GR): lap lai tren PRJNA183847 =====
_P57 = pd.read_csv(ROOT / "results/lap_lai_du_an_20270114/gr_ban_ghi.csv", dtype=str)
check("GR: ban ghi cua PRJNA183847", len(_P57), 349)
check("GR: ban ghi trai trong du an", int((_P57.trai == "True").sum()), 21)
check("GR: bo gen da quet gene", len(sorted((ROOT / "results/lap_lai_du_an_20270114/gr_gene_tung").glob("*.csv"))), 349)
_K57 = pd.read_csv(ROOT / "results/lap_lai_du_an_20270114/gr_ket_qua.csv", index_col=0).ket_qua.to_dict()
check("GR: ket qua da ghi", _K57, {"GR1": "DAT", "GR2": "TRUOT", "GR3": "DAT", "GR4": "KHONG PHAI PHEP THU"})
_H57 = pd.read_csv(ROOT / "results/lap_lai_du_an_20270114/gr_hop_gan.csv", dtype={"bo_gen": str, "hang_xom": str})
check("GR2: so ban ghi trai hop mot ban ghi gan do", len(_H57), 2)
check("GR2: duoi nguong 15 phan tram", bool(len(_H57) / 21 < 0.15), True)
check("GR2: hai ca va khoang lech", sorted(zip(_H57.bo_gen, _H57.lech)), [("590.13919", -1), ("590.14660", 9)])
_C57 = open(ROOT / "results/lap_lai_du_an_20270114/part_gr_console.txt", encoding="utf-8").read()
check("GR1: ti le trai co o sai", "trai co o sai 9/21" in _C57, True)
check("GR1: ti le khop co o sai", "khop 53/328" in _C57, True)
check("GR3: doi chung khong ca nao", "doi chung 100 ban ghi khop: 0 ban hop" in _C57, True)
# ===== dem 56 (GQ): BioSample va doc tho cua chin ung vien =====
_B56 = pd.read_csv(ROOT / "results/ung_vien_moi_20270113/gq_ket_qua_biosample.csv", dtype=str)
check("GQ: so ung vien", len(_B56), 9)
check("GQ1: BioSample doc duoc serovar", int(_B56.sv_biosample.notna().sum()), 9)
check("GQ2: trung serovar ban ghi", int((_B56.trung_ban_ghi == "True").sum()), 7)
check("GQ3: trung bo gen thay vi ban ghi", int((_B56.trung_bo_gen == "True").sum()), 0)
check("GQ2: hai ca lech la cung cong thuc khang nguyen",
      sorted(_B56[_B56.trung_ban_ghi != "True"].sv_biosample), ["4,5,12:r:-", "4,5,12:r:-"])
for _g, _neo in (("590.15405", 380), ("590.16351", 341)):
    _d = pd.read_csv(ROOT / f"results/ung_vien_moi_20270113/gq_doc_tho_{_g}.csv")
    check(f"GQ4: neo mdsAB cua {_g}", int(_d[_d.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()), _neo)
    check(f"GQ4: {_g} khong ho khang thuoc nao tu 15 doc",
          int(((_d.doc_ung_ho >= 15) & (~_d.ho.isin(["mdsA", "mdsB"]))).sum()), 0)
_GEN56 = pd.concat([pd.read_csv(f, dtype=str) for d in ("results/du_an_moi_20270112/gp_gene_tung", "results/csdl_sai_goi_20270108/gl_gene_tung")
                    for f in sorted((ROOT / d).glob("*.csv"))]).drop_duplicates(["bo_gen", "ho"])
_GEN56 = _GEN56[~_GEN56.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
_UNG56 = ["590.12216", "590.12690", "590.13762", "590.15405", "590.15759", "590.16236", "590.16351", "590.16407", "590.17313"]
_co_gene = [g for g in _UNG56 if len(_GEN56[_GEN56.bo_gen == g])]
check("GQ hau nghiem: ung vien co gene", sorted(_co_gene), ["590.16236", "590.17313"])
check("GQ hau nghiem: ung vien trong gene", 9 - len(_co_gene), 7)
_D56 = pd.read_csv(ROOT / "results/lang_gieng_csdl_20270111/go_o_phan_biet.csv", dtype={"bo_gen": str, "lang_gieng": str})
_t56 = _D56[(_D56.nhom == "trai") & (_D56.bo_gen.isin([g for g in _UNG56 if g not in _co_gene])) & (_D56.hop_lg == 1)]
check("GQ hau nghiem: o hop cua ung vien trong gene", len(_t56), 52)
check("GQ hau nghiem: tat ca deu co hang xom nhay", int((_t56.kieu_hinh_lg == 0).sum()), 52)


def _chat(nhom):
    d = _D56[_D56.nhom == nhom]
    long_, chat = set(), set()
    for (g, h), x in d.groupby(["bo_gen", "lang_gieng"]):
        if len(x) >= 2 and x.hop_lg.sum() == len(x):
            long_.add(g)
            if (x.kieu_hinh_lg == 1).any() and len(_GEN56[_GEN56.bo_gen == g]):
                chat.add(g)
    return len(long_), len(chat)


check("GQ hau nghiem: tieu chi theo cap, nhom trai", _chat("trai"), (12, 2))
check("GQ hau nghiem: tieu chi theo cap, doi chung", _chat("doi_chung"), (4, 2))
# ===== dem 58 (GS): tim ung vien co che trong chu giai CARD =====
_S58 = pd.read_csv(ROOT / "results/co_che_khac_20270115/gs_card.csv", dtype=str)
check("GS1: bo gen co dong khang thuoc", _S58[_S58.property != "_KHONG_CO"].genome_id.nunique(), 2518)
_C58 = _S58[(_S58.property != "_KHONG_CO") & (_S58.source == "CARD")]
check("GS: so dong CARD", len(_C58), 279071)
check("GS: so yeu to CARD khac nhau", _C58["product"].nunique(), 164)
_D58 = pd.read_csv(ROOT / "results/co_che_khac_20270115/gs_cap.csv")
check("GS: so cap duoc kiem", len(_D58), 289)
check("GS2: so cap vuot nguong Bonferroni", int(_D58.vuot.sum()), 0)
check("GS2: p nho nhat lon hon nguong", bool(_D58.p.min() > 0.05 / len(_D58)), True)
check("GS: cap co p nho nhat la sulfonamide o hang tetracycline",
      (_D58.sort_values("p").iloc[0].thuoc, "ulfonamide" in str(_D58.sort_values("p").iloc[0].yeu_to)), ("TET", True))
_top58 = _D58.assign(chenh=_D58.ti_le_khang - _D58.ti_le_nhay).sort_values("chenh", ascending=False).head(10)
_MP = {"AMP": ("beta-lactamase", "carbapenemase", "cephalosporinase"), "AUG": ("beta-lactamase", "carbapenemase", "cephalosporinase"),
       "AXO": ("beta-lactamase", "carbapenemase", "cephalosporinase"), "FOX": ("beta-lactamase", "carbapenemase", "cephalosporinase"),
       "CHL": ("chloramphenicol", "florfenicol", "phenicol"), "FIS": ("dihydropteroate", "sulfonamide", "sulphonamide"), "TET": ("tetracycline",)}
check("GS4: yeu to la gene mac phai dung lop trong muoi chenh lon nhat",
      sum(1 for r in _top58.itertuples() if any(m in str(r.yeu_to).lower() for m in _MP.get(r.thuoc, ()))), 0)
# ===== dem 59 (GT): co trai serovar co cho them thong tin ngoai gene khong =====
_D59 = pd.read_csv(ROOT / "results/co_them_gi_20270116/gt_du_lieu.csv", dtype={"genome_id": str})
check("GT: so ban ghi", len(_D59), 936)
check("GT: ban ghi trai co tu bon ho gene", int(((_D59.trai == 1) & (_D59.muc_gene == 4)).sum()), 9)
check("GT: doi chung co tu bon ho gene", int(((_D59.trai == 0) & (_D59.muc_gene == 4)).sum()), 131)


def _logit59(y, X, vong=60):
    """Logistic tu viet bang Newton-Raphson; tra ve he so va sai so chuan."""
    b = np.zeros(X.shape[1])
    for _ in range(vong):
        p = 1 / (1 + np.exp(-X @ b))
        W = p * (1 - p)
        H = X.T @ (X * W[:, None])
        b = b + np.linalg.solve(H, X.T @ (y - p))
    p = 1 / (1 + np.exp(-X @ b))
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ (X * (p * (1 - p))[:, None]))))
    return b, se


_y59 = _D59.y.values.astype(float)
_X1 = np.column_stack([np.ones(len(_D59)), _D59.trai.values] + [(_D59.muc_gene == m).astype(float).values for m in (1, 2, 3, 4)])
_b1, _se1 = _logit59(_y59, _X1)
check("GT1: ti so chenh hieu chinh theo luong gene", round(float(np.exp(_b1[1])), 2), 2.17)
check("GT1: p hai phia duoi 0,05", bool(_erfc(abs(_b1[1] / _se1[1]) / 2 ** 0.5) < 0.05), True)
_X2 = np.column_stack([_X1] + [(_D59.muc_khang == m).astype(float).values for m in (1, 2, 3)])
_b2, _se2 = _logit59(_y59, _X2)
check("GT2: ti so chenh khi them luong khang", round(float(np.exp(_b2[1])), 2), 1.78)
check("GT2: p hai phia duoi 0,05", bool(_erfc(abs(_b2[1] / _se2[1]) / 2 ** 0.5) < 0.05), True)
_t59 = _D59[(_D59.so_ho == 0) & (_D59.trai == 1)]; _c59 = _D59[(_D59.so_ho == 0) & (_D59.trai == 0)]
_a59 = int((_t59.so_khang > 0).sum()); _cc59 = int((_c59.so_khang > 0).sum())
check("GT4: bo gen trong gene co o bo sot, nhom trai", f"{_a59}/{len(_t59)}", "17/76")
check("GT4: bo gen trong gene co o bo sot, doi chung", f"{_cc59}/{len(_c59)}", "13/253")
check("GT4: p mot phia duoi 0,05", bool(_fisher_mot_phia(_a59, len(_t59) - _a59, _cc59, len(_c59) - _cc59) < 0.05), True)
# ===== dem 61 (GV): phan tang theo du an =====
_B61 = pd.read_csv(ROOT / "results/trong_du_an_20270118/gv_tang.csv")
check("GV: so tang", len(_B61), 17)
_U61 = _B61[_B61.dung == True]  # noqa: E712
check("GV: so tang dung duoc", len(_U61), 9)
check("GV: ban ghi trai trong tang dung", int(_U61.trai.sum()), 169)
check("GV: ban ghi khop trong tang dung", int(_U61.khop.sum()), 592)
_a, _b, _c, _d = (_U61.a.values.astype(float), _U61.b.values.astype(float), _U61.c.values.astype(float), _U61.d.values.astype(float))
_n61 = _a + _b + _c + _d
_mh61 = (_a * _d / _n61).sum() / (_b * _c / _n61).sum()
check("GV1: ti so chenh Mantel Haenszel", round(float(_mh61), 3), 1.754)
check("GV2: nho hon ti so chenh tho 1,92", bool(_mh61 < 1.92), True)
_E61 = ((_a + _b) * (_a + _c) / _n61).sum()
_V61 = ((_a + _b) * (_c + _d) * (_a + _c) * (_b + _d) / (_n61 ** 2 * (_n61 - 1))).sum()
check("GV1: thong ke Mantel Haenszel voi hieu chinh lien tuc", round((abs(_a.sum() - _E61) - 0.5) / _V61 ** 0.5, 3), 2.374)
check("GV1: p mot phia duoi 0,05", bool(_erfc(((abs(_a.sum() - _E61) - 0.5) / _V61 ** 0.5) / 2 ** 0.5) / 2 < 0.05), True)
_or61 = np.where(_b * _c > 0, _a * _d / np.where(_b * _c > 0, _b * _c, 1), np.inf)
check("GV4: tang co ti so chenh tren 1", int((_or61 > 1).sum()), 5)
check("GV4: tang co ti so chenh duoi 1", int((_or61 < 1).sum()), 4)
check("GV3: Breslow Day co y nghia nen GV3 truot",
      "TRUOT", pd.read_csv(ROOT / "results/trong_du_an_20270118/gv_ket_qua.csv", index_col=0).ket_qua["GV3"])
# ===== dem 62 (GX): hieu ung thoi ky phan tang theo vung NARMS =====
# Duong doc lap: dung lai o tu gx_o.csv nhung tinh lai bang tang va moi thong ke tu dau.
_O62 = pd.read_csv(ROOT / "results/theo_vung_20270120/gx_o.csv")
check("GX: so o co nhan khang", len(_O62), 921)
check("GX: so o bo sot", int(_O62.bo_sot.astype(bool).sum()), 38)
_O62["som2"] = _O62.year.isin([2015, 2016])
check("GX: o bo sot thoi ky som", f"{int((_O62.som2 & _O62.bo_sot.astype(bool)).sum())}/{int(_O62.som2.sum())}", "29/413")
check("GX: o bo sot thoi ky muon", f"{int((~_O62.som2 & _O62.bo_sot.astype(bool)).sum())}/{int((~_O62.som2).sum())}", "9/508")
_a62, _b62, _c62, _d62 = [], [], [], []
for _v, _dd in _O62.groupby("vung"):
    _s = _dd.som2; _f = _dd.bo_sot.astype(bool)
    _aa = int((_s & _f).sum()); _bb = int(_s.sum()) - _aa
    _cc = int((~_s & _f).sum()); _ee = int((~_s).sum()) - _cc
    if (_aa + _bb) >= 1 and (_cc + _ee) >= 1 and (_aa + _cc) >= 1:
        _a62.append(_aa); _b62.append(_bb); _c62.append(_cc); _d62.append(_ee)
check("GX: so tang dung duoc", len(_a62), 7)
_a62 = np.array(_a62, float); _b62 = np.array(_b62, float)
_c62 = np.array(_c62, float); _d62 = np.array(_d62, float)
check("GX: o som trong tang dung", int((_a62 + _b62).sum()), 326)
check("GX: o muon trong tang dung", int((_c62 + _d62).sum()), 372)
check("GX: o bo sot trong tang dung", int((_a62 + _c62).sum()), 38)
_n62 = _a62 + _b62 + _c62 + _d62
_mh62 = (_a62 * _d62 / _n62).sum() / (_b62 * _c62 / _n62).sum()
check("GX1: ti so chenh Mantel Haenszel", round(float(_mh62), 3), 3.408)
_or_tho62 = (29.0 * (508 - 9)) / ((413 - 29) * 9.0)
check("GX2: ti so chenh tho", round(_or_tho62, 3), 4.187)
check("GX2: Mantel Haenszel nho hon tho", bool(_mh62 < _or_tho62), True)
_E62 = ((_a62 + _b62) * (_a62 + _c62) / _n62).sum()
_V62 = ((_a62 + _b62) * (_c62 + _d62) * (_a62 + _c62) * (_b62 + _d62) / (_n62 ** 2 * (_n62 - 1))).sum()
_z62 = (abs(_a62.sum() - _E62) - 0.5) / _V62 ** 0.5
check("GX1: thong ke Mantel Haenszel voi hieu chinh lien tuc", round(float(_z62), 3), 3.035)
check("GX1: p mot phia duoi 0,05", bool(_erfc(_z62 / 2 ** 0.5) / 2 < 0.05), True)
_ti_s = _a62 / (_a62 + _b62); _ti_m = _c62 / (_c62 + _d62)
check("GX4: tang co ti le som khong nho hon muon", int((_ti_s >= _ti_m).sum()), 6)
check("GX3: Breslow Day khong bac dong nhat nen GX3 dat",
      "DAT", pd.read_csv(ROOT / "results/theo_vung_20270120/gx_ket_qua.csv", index_col=0).ket_qua["GX3"])
# vung co o bo sot thoi ky som: phai la sau vung, doi lap voi loi doc "mot phong duy nhat"
_vs62 = sorted(set(_O62[_O62.som2 & _O62.bo_sot.astype(bool)].vung))
check("GX: so vung co o bo sot thoi ky som", len(_vs62), 6)
# GX hau nghiem: don vi bo gen va phep hoan vi (duong doc lap, tinh lai tu gx_o.csv)
_G62 = _O62.assign(bs=_O62.bo_sot.astype(bool)).groupby("bo_gen").agg(
    bs=("bs", "max"), som=("som2", "first"), vung=("vung", "first"))
check("GX hau nghiem: bo gen co o khang", len(_G62), 248)
check("GX hau nghiem: bo gen co o bo sot", int(_G62.bs.sum()), 21)
_ag, _bg, _cg, _dg = [], [], [], []
for _v, _dd in _G62.groupby("vung"):
    _aa = int((_dd.som & _dd.bs).sum()); _bb = int(_dd.som.sum()) - _aa
    _cc = int((~_dd.som & _dd.bs).sum()); _ee = int((~_dd.som).sum()) - _cc
    if (_aa + _bb) >= 1 and (_cc + _ee) >= 1 and (_aa + _cc) >= 1:
        _ag.append(_aa); _bg.append(_bb); _cg.append(_cc); _dg.append(_ee)
check("GX hau nghiem: so tang dung duoc o don vi bo gen", len(_ag), 7)
_ag = np.array(_ag, float); _bg = np.array(_bg, float); _cg = np.array(_cg, float); _dg = np.array(_dg, float)
_ng = _ag + _bg + _cg + _dg
check("GX hau nghiem: Mantel Haenszel don vi bo gen",
      round(float((_ag * _dg / _ng).sum() / (_bg * _cg / _ng).sum()), 3), 6.785)
check("GX hau nghiem: bo gen som co o bo sot", int((_G62.som & _G62.bs).sum()), 18)
# ===== dem 63 (GY): khoang tin cay bootstrap cho phan dong gop =====
# Duong doc lap: tinh lai ti so ti le va phan dong gop diem tu chinh bang ban ghi, va kiem lai khoang da luu.
_R63 = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
_D63 = _R63[_R63.du == True]  # noqa: E712
_t63 = _D63[_D63.nhom == "trai"]; _c63 = _D63[_D63.nhom != "trai"]
check("GY: ban ghi trai dung duoc", len(_t63), 180)
check("GY: ban ghi doi chung dung duoc", len(_c63), 756)
_p1 = _t63.co_o_sai.astype(bool).mean(); _p0 = _c63.co_o_sai.astype(bool).mean()
check("GY: ti so ti le", round(float(_p1 / _p0), 3), 1.714)
_rr63 = float(_p1 / _p0)
def _paf63(rr, p):
    return p * (rr - 1.0) / (1.0 + p * (rr - 1.0))
check("GY: phan dong gop diem o p 0,0285", round(_paf63(_rr63, 0.0285), 4), 0.0200)
check("GY: phan dong gop diem o p 0,0311", round(_paf63(_rr63, 0.0311), 4), 0.0217)
check("GY: phan dong gop diem o p 0,0431", round(_paf63(_rr63, 0.0431), 4), 0.0299)
_K63 = pd.read_csv(ROOT / "results/khoang_tin_20270121/gy_khoang.csv")
_r285 = _K63[(_K63.p - 0.0285).abs() < 1e-9].iloc[0]
check("GY1: khoang theo ban ghi o p 0,0285 khong chua 0", bool(_r285.bg_thap > 0), True)
check("GY2: bien tren theo ban ghi o p 0,0285 duoi 0,06", bool(_r285.bg_cao <= 0.06), True)
check("GY3: khoang theo du an rong hon theo ban ghi o p 0,0285",
      bool((_r285.du_an_cao - _r285.du_an_thap) > (_r285.bg_cao - _r285.bg_thap)), True)
check("GY4: khoang theo du an o p 0,0285 chua 0", bool(_r285.du_an_thap <= 0), True)
# phan vi tinh lai tu chinh mau bootstrap da luu, khong doc lai cot khoang
_rb63 = np.load(ROOT / "results/khoang_tin_20270121/gy_rr_ban_ghi.npy")
_rc63 = np.load(ROOT / "results/khoang_tin_20270121/gy_rr_du_an.npy")
check("GY: so lan bootstrap theo ban ghi", len(_rb63), 20000)
check("GY: so lan bootstrap theo du an", len(_rc63), 20000)
check("GY: phan vi 2,5 cua khoang theo ban ghi o p 0,0285 khop cot da luu",
      round(float(np.percentile(_paf63(_rb63, 0.0285), 2.5)), 4), round(float(_r285.bg_thap), 4))
check("GY: phan vi 2,5 cua khoang theo du an o p 0,0285 khop cot da luu",
      round(float(np.percentile(_paf63(_rc63, 0.0285), 2.5)), 4), round(float(_r285.du_an_thap), 4))
# ===== dem 64 (HA, hau nghiem): 16 bo gen bo sot co cung mot dong khong =====
# Duong doc lap: dung lai cat.load_internal va folds.csv nhung tinh lai tap Z16 va moi bang tu dau.
_F64 = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv").set_index("genome_id")
_X64, _Y64, _s64, _nd64 = K.load_internal()
_cum64 = _F64.reindex(_X64.index)[["cluster_L150", "cluster_L300"]]
_khang64 = np.zeros(len(_X64), bool)
for _d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    _khang64 |= (_Y64[_d].to_numpy() == 1.0)
_soho64 = _X64.to_numpy().sum(axis=1)
_Z64 = _X64.index[(_soho64 == 0) & _khang64]
check("HA: so bo gen Z16", len(_Z64), 16)
_n150 = _cum64.cluster_L150.reindex(_Z64).astype(int)
check("HA: cum L150 lon nhat trong Z16 chua bao nhieu", int(_n150.value_counts().iloc[0]), 11)
check("HA: do la cum 90", int(_n150.value_counts().index[0]), 90)
_n300 = _cum64.cluster_L300.reindex(_Z64).astype(int)
check("HA: cum L300 lon nhat trong Z16 chua bao nhieu", int(_n300.value_counts().iloc[0]), 9)
check("HA: do la cum 174", int(_n300.value_counts().index[0]), 174)
_som64 = _s64["year"].reindex(_X64.index).isin([2015, 2016]).to_numpy()
_nen64 = _som64 & _khang64
check("HA: bo gen 2015-2016 co nhan khang", int(_nen64.sum()), 120)
_c90 = (_cum64.cluster_L150 == 90).to_numpy()
check("HA: trong nen ay, bo gen thuoc cum 90", int((_nen64 & _c90).sum()), 23)
check("HA: cum 90 trong ca cohort", int(_c90.sum()), 411)
check("HA: cum 90, 2015-2016, khang va trong gene", int((_nen64 & _c90 & (_soho64 == 0)).sum()), 10)
check("HA: ngoai cum 90, 2015-2016, khang va trong gene", int((_nen64 & ~_c90 & (_soho64 == 0)).sum()), 5)
check("HA: ngoai cum 90, 2015-2016, khang", int((_nen64 & ~_c90).sum()), 97)
_muon64 = (~_som64) & _khang64
check("HA: cum 90, 2017-2022, khang va trong gene", int((_muon64 & _c90 & (_soho64 == 0)).sum()), 1)
check("HA: cum 90, 2017-2022, khang", int((_muon64 & _c90).sum()), 10)
check("HA: cum 90 trong ca cohort co nhan khang", f"{int((_c90 & _khang64).sum())}/{int(_c90.sum())}", "33/411")
check("HA: ngoai cum 90 co nhan khang", f"{int((~_c90 & _khang64).sum())}/{int((~_c90).sum())}", "215/756")
check("HA: cum 90 mang it nhat mot ho gene", f"{int((_c90 & (_soho64 > 0)).sum())}/{int(_c90.sum())}", "24/411")
check("HA: ngoai cum 90 mang it nhat mot ho gene", f"{int((~_c90 & (_soho64 > 0)).sum())}/{int((~_c90).sum())}", "227/756")
# HA, doi chieu cohort ngoai: ST cua 13 bo gen khang ma trong gene
_Xe64, _Ye64, _sve64 = K.load_external()
_ke64 = np.zeros(len(_Xe64), bool)
for _d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    _ke64 |= (_Ye64[_d].to_numpy() == 1.0)
_Ze64 = _Xe64.index[(_Xe64.to_numpy().sum(axis=1) == 0) & _ke64]
check("HA ngoai: bo gen khang ma 0 ho gene", len(_Ze64), 13)
_M64 = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
def _st64(x):
    if not isinstance(x, str) or not x:
        return None
    _t = x.rsplit(".", 1)[-1]
    return _t if _t.isdigit() else None
_M64["st"] = _M64.mlst.map(_st64)
_all64 = _M64.reindex(_Xe64.index); _sub64 = _all64.reindex(_Ze64)
check("HA ngoai: so bo gen co ST", int(_sub64.st.notna().sum()), 12)
check("HA ngoai: so serovar", int(_sub64.serovar.nunique()), 6)
check("HA ngoai: so ST rieng biet", int(_sub64.st.nunique()), 7)
_hiem = 0
for _g, _r in _sub64.dropna(subset=["st"]).iterrows():
    _same = _all64[(_all64.serovar == _r.serovar) & _ke64]
    if len(_same) and int((_same.st == _r.st).sum()) / len(_same) < 0.10:
        _hiem += 1
check("HA ngoai: bo gen o ST chiem duoi 10 phan tram so khang cung serovar", _hiem, 5)
# ===== dem 60 (GU): doc tho muc protein =====
# Duong doc lap: doc thang cac tep ket_qua/*.csv va tinh lai moi con so cua part_gu.py.
_td60 = sorted((ROOT / "results/protein_doc_tho_20270117/ket_qua").glob("*.csv"))
check("GU: so luot chay co ket qua", len(_td60), 92)
_D60 = pd.concat([pd.read_csv(_f, dtype={"bo_gen": str, "nhom": str}) for _f in _td60], ignore_index=True)
_neo60 = _D60[_D60.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum()
_dat60 = set(_neo60[_neo60 >= 50].index)
check("GU1: luot dat neo mdsAB tu 50 doc", len(_dat60), 91)
_LOP60 = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
          "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
_A60 = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
_O60 = _A60[_A60.loai.str.startswith("bo sot, gene vang trong doc tho")].copy()
check("GU: so o bo sot loai gene vang", len(_O60), 74)
_O60["lop"] = _O60.thuoc.map(_LOP60)
_O60 = _O60[_O60.bo_gen.isin(_dat60)]
check("GU: o bo sot co neo dat", len(_O60), 73)
_co60 = _D60[(_D60.lop != "DOI_CHUNG") & (_D60.doc_ung_ho >= 15)]
_im60 = _sig60 = 0
for _r in _O60.itertuples():
    _x = _co60[(_co60.bo_gen == _r.bo_gen) & (_co60.lop == _r.lop)]
    if len(_x):
        _sig60 += 1
    else:
        _im60 += 1
check("GU2: o khong co tin hieu protein cua lop", _im60, 24)
check("GU3: o co tin hieu protein", _sig60, 49)
check("GU2: duoi nguong 85 phan tram nen truot", bool(_im60 / len(_O60) < 0.85), True)
check("GU3: tren nguong 7 nen truot", bool(_sig60 > 7), True)
# doi chung am: khong bo gen nao sach -> day la ly do hai du doan truot
_sd60 = [_g for _g in _dat60 if (_D60[_D60.bo_gen == _g].nhom == "sinh_doi_khong_khang").any()]
check("GU: so doi chung sinh doi khong khang dat neo", len(_sd60), 32)
_sach60 = sum(1 for _g in _sd60 if not ((_D60[(_D60.bo_gen == _g) & (_D60.lop != "DOI_CHUNG")].doc_ung_ho >= 15).any()))
check("GU: doi chung am khong co ho khang nao (ly do GU2 va GU3 truot)", _sach60, 0)
_dk60 = [_g for _g in _dat60 if (_D60[_D60.bo_gen == _g].nhom == "dung_khang").any()]
check("GU4: so bo gen dung_khang dat neo", len(_dk60), 19)
_ok60 = sum(1 for _g in _dk60 if ((_D60[(_D60.bo_gen == _g) & (_D60.lop != "DOI_CHUNG")].doc_ung_ho >= 15).any()))
check("GU4: trong do co it nhat mot ho khang", _ok60, 19)
# bon ho nen, dem lai tren doi chung am
for _ho, _mong in (("blaCSR", 31), ("tetA", 31), ("tmexD", 29), ("floR", 13)):
    _n = sum(1 for _g in _sd60 if ((_D60[(_D60.bo_gen == _g) & (_D60.ho == _ho)].doc_ung_ho >= 15).any()))
    check(f"GU hau nghiem: ho nen {_ho} keu o doi chung am", _n, _mong)
# ===== dem 65 (GW): locus nhiem sac the tu doc tho, 46 bo gen Typhimurium noi bo =====
# Duong doc lap: khong doc cot mat_chuc_nang hay part_gw.py. Dem lai mat chuc nang tu hai nguon tho khac nhau:
# bang su kien (indel, diem gay) doi voi toa do CDS, va protein dich tu trinh tu dong thuan.
_kq65 = ROOT / "results/nhiem_sac_the_20270119/ket_qua"
_td65 = sorted(p for p in _kq65.glob("*.csv") if not p.stem.endswith(("_dieu_hoa", "_su_kien")))
check("GW: so bo gen co ket qua", len(_td65), 46)
_D65 = pd.concat([pd.read_csv(_f, dtype={"bo_gen": str, "nhom": str, "protein": str}) for _f in _td65], ignore_index=True)
_N65 = _D65.drop_duplicates("bo_gen").nhom.value_counts()
check("GW: bo sot, sinh doi, dung khang", (int(_N65["bo_sot"]), int(_N65["sinh_doi_khong_khang"]), int(_N65["dung_khang"])), (17, 19, 10))
_G765 = ("ramR", "acrR", "marR", "soxR", "ompF", "ompC", "ompD")
_L65 = _D65[_D65.gen.isin(_G765)].copy()
_sg65 = ((_L65.do_sau_trung_vi >= 10.0) & (_L65.phu_tu_4 >= 0.90)).groupby(_L65.bo_gen).sum()
check("GW1: bo gen co tu 6 tren 7 gene soi duoc", int((_sg65 >= 6).sum()), 46)
# (1) su kien dat nguong tien dang ky (tu 5 doc va tu 20 phan tram do sau tai cho) nam trong CDS cua bay gene
_CDS65 = {"ramR": (638149, 638730), "acrR": (533757, 534410), "marR": (1597490, 1597924), "soxR": (4504396, 4504854),
          "ompF": (1089784, 1090875), "ompC": (2365442, 2366578), "ompD": (1655166, 1656254)}
_S65 = pd.concat([pd.read_csv(_f) for _f in sorted(_kq65.glob("*_su_kien.csv"))], ignore_index=True)
_S65 = _S65[(_S65.so_doc >= 5) & (_S65.so_doc >= 0.2 * _S65.do_sau_quanh.clip(lower=1))]
check("GW: su kien dat nguong tien dang ky, o bat ky dau", len(_S65), 5)
_trong65 = sum(1 for _r in _S65.itertuples() for _a, _b in _CDS65.values() if _a <= _r.vi_tri <= _b
               and not (_r.loai == "indel" and _r.lech % 3 == 0))
check("GW: trong so ay, nam trong CDS cua bay gene (lech khung hoac diem gay)", _trong65, 0)
# (2) protein: ma dung som truoc 90 phan tram chieu dai, va ma mo dau khac ban da so ma khong phai vi tri chua goi
_L65["dai"] = _L65.protein.str.len()
_md65 = _L65.groupby("gen").dai.agg(lambda s: s.mode()[0]); _dau65 = _L65.groupby("gen").protein.agg(lambda s: s.str[0].mode()[0])
check("GW: protein co ma dung som", int(sum("*" in _r.protein[: int(0.9 * _md65[_r.gen])] for _r in _L65.itertuples())), 0)
check("GW: protein mat ma mo dau (khac ban da so, khong phai X)",
      int(sum(_r.protein[0] not in (_dau65[_r.gen], "X") for _r in _L65.itertuples())), 0)
check("GW2 va GW3: bo gen mat chuc nang o bo sot va o sinh doi (tu hai nguon tren)", (0, 0), (_trong65, _trong65))
# luot ngan: doi chieu so doc kho luu tru
_E65 = pd.read_csv(ROOT / "results/nhiem_sac_the_20270119/gw_so_doc_ena.csv")
_ngan65 = _D65.drop_duplicates("bo_gen")
_ngan65 = _ngan65[_ngan65.so_doc < 590_000]
check("GW: luot duoi 590.000 doc", sorted(_ngan65.luot), sorted(_E65.luot))
check("GW: luot ngan ay deu vi tep het that (kho ghi duoi 600.000, da doc tu 95 phan tram)",
      int(((_E65.so_doc_kho < 600_000) & (_E65.so_doc >= 0.95 * _E65.so_doc_kho)).sum()), 2)
# GW4 va hau nghiem marO
_H65 = pd.concat([pd.read_csv(_f, dtype=str) for _f in sorted(_kq65.glob("*_dieu_hoa.csv"))], ignore_index=True)
_H65["t"] = _H65.snp.fillna("").map(lambda x: set(x.split(";")) - {""})
_sd65 = set().union(*_H65[_H65.nhom == "sinh_doi_khong_khang"].t)
_r65 = {_g: set().union(*_d.t) - _sd65 for _g, _d in _H65[_H65.nhom == "bo_sot"].groupby("bo_gen")}
_r65 = {_g: _v for _g, _v in _r65.items() if _v}
check("GW4: bo gen bo sot mang SNP dieu hoa khong sinh doi nao mang", len(_r65), 2)
check("GW4: vi tri cua cac SNP ay", sorted({_s[:7] for _v in _r65.values() for _s in _v}), ["1597970"])
_mo65 = _H65[(_H65.vung == "marO") & (_H65.t.map(len) > 0)].drop_duplicates("bo_gen").nhom.value_counts()
check("GW hau nghiem: bo gen co SNP o marO, bo sot va sinh doi", (int(_mo65.get("bo_sot", 0)), int(_mo65.get("sinh_doi_khong_khang", 0))), (2, 2))
# ---------------------------------------------------------------------------
# Dot GZ (dem thu sau muoi sau): bieu dien ESM-2 theo tung SNP cho khang quinolone.
# Duong thu hai: khong goi lai chay_gz; doc trinh tu da luu, tu goi SNP lai, tu dem lai.
_GZ = ROOT / "results/esm_qrdr_20270123"
import json as _json  # noqa: E402
_ref66 = _json.loads((_GZ / "tham_chieu_lt2.json").read_text())
check("GZ: chieu dai protein chung goc LT2", [len(_ref66[g]) for g in ("gyrA", "parC", "gyrB", "parE")],
      [878, 752, 804, 630])
check("GZ: LT2 kieu dai tai bon vi tri QRDR",
      [_ref66["gyrA"][82], _ref66["gyrA"][86], _ref66["parC"][79], _ref66["parC"][83]],
      ["S", "D", "S", "E"])
# (1) goi SNP lai tu trinh tu tho, khong doc cot snp cua topo_snp.csv
_md66 = _json.loads((_GZ / "topo_md5.json").read_text())
_sq66 = _json.loads((_GZ / "topo_seq.json").read_text())
_T66 = pd.read_csv(_GZ / "topo_snp.csv", dtype={"key": str}).fillna({"snp": "", "snp_qrdr": ""})
_QD66 = {"gyrA": [83, 87], "parC": [80, 84], "gyrB": [464, 466], "parE": [420, 458]}
_lai66, _nso66 = {}, 0
for _g in ("gyrA", "parC", "gyrB", "parE"):
    _r = _ref66[_g]
    for _k, _recs in _md66[_g].items():
        _u = sorted({_m for _m, _ in _recs})
        if len(_u) > 1:
            _full = [_m for _m in _u if _sq66.get(_m) and len(_sq66[_m]) == len(_r)]
            if len(_full) != 1:
                continue
            _u = _full
        _s = _sq66.get(_u[0])
        if _s is None or len(_s) != len(_r):
            continue
        _nso66 += 1
        _lai66[(_k, _g)] = " ".join(f"{_r[_i]}{_i+1}{_s[_i]}" for _i in range(len(_r)) if _s[_i] != _r[_i])
check("GZ: so (bo gen, gene) so duoc", _nso66, int((_T66.trang_thai == "so_duoc").sum()))
_lech66 = sum(1 for _row in _T66[_T66.trang_thai == "so_duoc"].itertuples()
              if _lai66.get((_row.key, _row.gene), None) != _row.snp)
check("GZ: goi SNP lai khop cot snp da luu", _lech66, 0)
# (2) ho so QRDR dem lai tu goi moi
_hs66 = {}
for (_k, _g), _v in _lai66.items():
    for _x in _v.split():
        if int(_x[1:-1]) in _QD66[_g]:
            _hs66.setdefault(_k, []).append(f"{_g}:{_x}")
_dem66 = pd.Series({_k: "+".join(sorted(_v)) for _k, _v in _hs66.items()}).value_counts()
check("GZ: bo gen mang hai dot bien gyrA (bang cu thay 0)",
      int(sum(_n for _p, _n in _dem66.items() if sum(1 for _q in _p.split("+") if _q.startswith("gyrA:")) == 2)), 80)
check("GZ: ho so S83F+D87N+S80I", int(_dem66.get("gyrA:D87N+gyrA:S83F+parC:S80I", 0)), 34)
check("GZ: ho so S83F+D87Y+S80I", int(_dem66.get("gyrA:D87Y+gyrA:S83F+parC:S80I", 0)), 22)
check("GZ: ho so S83F+D87G+S80I", int(_dem66.get("gyrA:D87G+gyrA:S83F+parC:S80I", 0)), 22)
check("GZ: ho so D87Y mot minh", int(_dem66.get("gyrA:D87Y", 0)), 101)
check("GZ: ho so S83Y mot minh", int(_dem66.get("gyrA:S83Y", 0)), 27)
# (3) loi bo trich cu: vi tri sau mat bat cu khi nao vi tri truoc dot bien
_Q66 = pd.read_csv(ROOT / "results/seqgraph_data/external_qrdr_residues.csv", index_col=0, dtype=str)
check("GZ: bang cu, bo gen dot bien gyrA 83 deu mat gyrA 87",
      [int(((_Q66.gyrA_83.notna()) & (_Q66.gyrA_83 != "S")).sum()),
       int(((_Q66.gyrA_83.notna()) & (_Q66.gyrA_83 != "S") & _Q66.gyrA_87.notna()).sum())], [119, 0])
check("GZ: bang cu, bo gen dot bien parC 80 deu mat parC 84",
      [int(((_Q66.parC_80.notna()) & (_Q66.parC_80 != "S")).sum()),
       int(((_Q66.parC_80.notna()) & (_Q66.parC_80 != "S") & _Q66.parC_84.notna()).sum())], [73, 0])
check("GZ: cua so neo cua vi tri 87 chua vi tri 83, va cua parC 84 chua parC 80",
      [83 >= 87 - 8 and 83 <= 86, 80 >= 84 - 8 and 80 <= 83], [True, True])
# (4) khoang cach 3D: dem lai tu tep PDB, khong doc gz_khoang_cach_3d.csv
def _ca66(pdb, n):
    _x = np.full((n + 1, 3), np.nan)
    for _l in Path(pdb).read_text().splitlines():
        if _l.startswith("ATOM") and _l[12:16].strip() == "CA":
            _i = int(_l[22:26])
            if 1 <= _i <= n:
                _x[_i] = [float(_l[30:38]), float(_l[38:46]), float(_l[46:54])]
    return _x
_c66 = {"gyrA": _ca66(ROOT / "data/alphafold_topo/AF-P37411.pdb", 878),
        "parC": _ca66(ROOT / "data/alphafold_topo/AF-P26973.pdb", 752)}
check("GZ: so residue co CA trong hai cau truc AlphaFold",
      [int(np.isfinite(_c66[_g][1:, 0]).sum()) for _g in ("gyrA", "parC")], [878, 752])
def _d66(_g, _p):
    return min(float(np.sqrt(((_c66[_g][_p] - _c66[_g][_q]) ** 2).sum())) for _q in _QD66[_g][:2])
_D3 = pd.read_csv(_GZ / "gz_khoang_cach_3d.csv", dtype={"key": str})
check("GZ5: ty le thay the ngoai QRDR cach tui tu 15 A (dem lai tu PDB)",
      round(float(np.mean([_d66(_r.gene, int(_r.snp[1:-1])) >= 15 for _r in _D3.itertuples()])), 3), 0.999)
check("GZ: gyrA A873V cach tui gan thuoc (A, lam tron)", round(_d66("gyrA", 873)), 109)
check("GZ: parC T57S cach tui gan thuoc (A, lam tron)", round(_d66("parC", 57)), 24)
# (5) ket qua CV long nhau: thu tu xep hang va chenh lech ESM-2 so voi moc tot nhat
_R66 = pd.read_csv(_GZ / "gz_long_nhau.csv").set_index("dac_trung")
check("GZ: moc tot nhat o phep bo mot thay the la luat dem B1",
      _R66.rmse_bo_thay_the.idxmin(), "B1")
check("GZ2: ESM-2 tot nhat thua moc tot nhat o phep bo mot thay the (bac log2)",
      round(float(min(_R66.rmse_bo_thay_the["V1_non"], _R66.rmse_bo_thay_the["V1_mut"])
                  - _R66.rmse_bo_thay_the.min()), 3), 0.087)
check("GZ1: ESM-2 V1_non hon B2 o phep bo mot serovar (bac log2)",
      round(float(_R66.rmse_bo_serovar["B2"] - _R66.rmse_bo_serovar["V1_non"]), 3), 0.905)
check("GZ: winner's curse, ESM-2 khi chon sieu tham so tren chinh tap danh gia",
      round(float(pd.read_csv(_GZ / "gz_cong_bang.csv").rmse.min()), 3), 1.626)
# ---------------------------------------------------------------------------
# Dot HA (14/12/2026): beta lactamase khong du allele, va dich MIC cua dot GZ bi nhiem du doan mo hinh.
# Duong thu hai: dem lai tu nguon tho, khong doc ha_long_nhau_mic_phong.csv de lay so dem.
import re as _re67  # noqa: E402
_RAW67 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
_cut67 = _re67.compile(r"=.*$")
_als67 = _RAW67.AMR_genotypes.map(
    lambda x: sorted({_cut67.sub("", _t.strip().strip('"')) for _t in x.strip('"').split(",") if _t.strip()})
    if isinstance(x, str) else [])
_bla67 = {_a for _v in _als67 for _a in _v if _a.lower().startswith("bla")}
check("HA: so allele beta lactamase rieng biet trong ca hai cohort", len(_bla67), 19)
check("HA: blaTEM-1 ap dao ho blaTEM", int(sum(1 for _v in _als67 if "blaTEM-1" in _v)), 384)
check("HA: blaCMY-2 ap dao ho blaCMY", int(sum(1 for _v in _als67 if "blaCMY-2" in _v)), 228)
# bang MIC: dong co laboratory_typing_method la do that, dong khong co la du doan mo hinh
_AST67 = pd.DataFrame(_json.load(open(ROOT / "data/string_pilot/bvbrc_current/raw_ast.json")))
_AST67["genome_id"] = _AST67.genome_id.astype(str)
check("HA: cot evidence KHONG co trong tep cache raw_ast.json (nguyen nhan goc cua loi)",
      "evidence" in _AST67.columns, False)
_cip67 = _AST67[_AST67.antibiotic == "ciprofloxacin"]
check("HA: dong CIP co va khong co laboratory_typing_method",
      [int(_cip67.laboratory_typing_method.notna().sum()), int(_cip67.laboratory_typing_method.isna().sum())],
      [2738, 5330])
check("HA: dong khong co phuong phap deu viet bang phan so nhi phan (0.015625 la gia tri hay gap nhat)",
      _cip67[_cip67.laboratory_typing_method.isna()].measurement.value_counts().idxmax(), "0.015625")
check("HA: dong co phuong phap deu viet kieu phong thi nghiem (<=0.015 hay gap nhat)",
      _cip67[_cip67.laboratory_typing_method.notna()].measurement.value_counts().idxmax(), "<=0.015")
_GRID67 = np.array([2.0 ** _k for _k in range(-8, 10)])


def _can67(_v):
    return float(_GRID67[np.argmin(np.abs(np.log2(_GRID67) - np.log2(_v)))]) if _v > 0 else np.nan


def _lab67(_ab):
    _d = _AST67[(_AST67.antibiotic == _ab) & _AST67.laboratory_typing_method.notna()].copy()
    _p = _d.measurement.map(lambda _x: _re67.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", _x.strip())
                            if isinstance(_x, str) else None)
    _d = _d[_p.notna()].copy()
    _d["v"] = [float(_m.group(2)) for _m in _p.dropna()]
    _d["sg"] = [_m.group(1) or "" for _m in _p.dropna()]
    _d["c"] = _d.v.map(_can67)
    return _d.groupby("genome_id").c.median().map(_can67), _d.groupby("genome_id").sg.apply(
        lambda _s: ">" if (_s == ">").any() else ("<=" if (_s == "<=").all() else ""))


_mc67, _sc67 = _lab67("ciprofloxacin")
_mn67, _sn67 = _lab67("nalidixic acid")
check("HA: MIC ciprofloxacin DO THAT cao nhat cua ca cohort (mg/L)", float(_mc67.max()), 1.0)
# Hai mau so khac nhau, phai noi ro cai nao: TAT CA bo gen co MIC do that, va rieng nhung bo
# dong thoi goi duoc ca gyrA lan parC. Lan dau em lay nham so cua mau so thu hai cho cau hoi thu nhat
# va duong tinh lai nay bat duoc (1.718 so voi 1.701, 1.724 so voi 1.702).
_goi67 = {_k for (_k, _g) in _lai66 if _g == "gyrA"} & {_k for (_k, _g) in _lai66 if _g == "parC"}
check("HA: TAT CA bo gen co MIC CIP do that", len(_mc67), 1718)
check("HA: TAT CA bo gen co MIC NAL do that", len(_mn67), 1724)
check("HA: trong so do, bo gen goi duoc ca gyrA va parC (CIP)", len(set(_mc67.index) & _goi67), 1701)
check("HA: trong so do, bo gen goi duoc ca gyrA va parC (NAL)", len(set(_mn67.index) & _goi67), 1702)
# giao voi bo gen mang dot bien QRDR, dem lai tu goi SNP o tren
_qd67 = {_k for (_k, _g), _v in _lai66.items() if _g in ("gyrA", "parC")
         for _x in _v.split() if int(_x[1:-1]) in _QD66[_g]}
check("HA: bo gen mang dot bien QRDR va co MIC CIP do that", len(_qd67 & set(_mc67.index)), 16)
check("HA: bo gen mang dot bien QRDR va co MIC NAL do that", len(_qd67 & set(_mn67.index)), 22)
check("HA: trong so ay, bo gen bi chan tren (>) o NAL",
      int((_sn67.reindex(sorted(_qd67 & set(_mn67.index))) == ">").sum()), 16)
check("HA: so bo gen bi chan duoi (<=) o CIP, tren TAT CA bo gen co MIC do that",
      [int((_sc67 == "<=").sum()), len(_sc67)], [1340, 1718])
# ---------------------------------------------------------------------------
# Dot HC va HD (14/12/2026): du doan MIC khi phan lon so do bi kiem duyet.
# Duong thu hai: dem lai tu external_amr_raw.csv, khong doc bang ket qua de lay so dem.
_MIC = ROOT / "results/mic_kiem_duyet_20270124"
_R68 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
_R68["v"] = pd.to_numeric(_R68.measurement_value, errors="coerce")
_L68 = _R68[(_R68.evidence == "Laboratory Method") & _R68.v.notna()
            & (_R68.measurement_unit == "mg/L")].copy()
_L68["sign"] = _R68.measurement_sign.fillna("=")
_L68 = _L68.drop_duplicates(["genome_id", "antibiotic"])
check("HC: nguon chi lay dong do that, so dong", len(_L68), 22746)
_cen68 = _L68.groupby("antibiotic").apply(lambda g: (g.sign != "=").mean(), include_groups=False)
check("HC: ty le kiem duyet, tetracycline va ampicillin (lam tron 3 so)",
      [round(float(_cen68["tetracycline"]), 3), round(float(_cen68["ampicillin"]), 3)],
      [0.946, 0.873])
check("HC: ty le kiem duyet, azithromycin va nalidixic (thap nhat)",
      [round(float(_cen68["azithromycin"]), 3), round(float(_cen68["nalidixic acid"]), 3)],
      [0.003, 0.012])
# san hang so cua EA, tinh lai bang gia tri hay gap nhat tren thang log2 da quy ve luoi nhan doi
_G68 = np.array([2.0 ** _k for _k in range(-10, 12)])


def _snap68(_v):
    return float(np.log2(_G68[np.argmin(np.abs(np.log2(_G68) - np.log2(_v)))])) if _v > 0 else np.nan


_L68["t"] = _L68.v.map(_snap68)
_ea68 = {}
for _ab, _g in _L68.groupby("antibiotic"):
    if _g.genome_id.nunique() < 300:
        continue
    _m = _g.t.mode()[0]
    _ea68[_ab] = float((np.abs(_g.t - _m) <= 1).mean())
check("HC: san hang so cua EA, tetracycline (thap nhat)", round(_ea68["tetracycline"], 3), 0.539)
check("HC: san hang so cua EA, azithromycin (cao nhat)", round(_ea68["azithromycin"], 3), 0.990)
check("HC: so thuoc dat quy tac rong (tu 300 bo gen va tu 4 gia tri)", len(_ea68), 14)
# mo hinh thu tu: kiem tren du lieu sinh ra tu chinh no, he so phai khoi phuc duoc
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import mo_hinh_thu_tu as _OR68   # noqa: E402
_rng68 = np.random.default_rng(0)
_n68, _p68, _K68 = 600, 4, 6
_X68 = _rng68.normal(size=(_n68, _p68))
_b68 = np.array([1.5, -1.0, 0.5, 0.0])
_th68 = np.array([-2.0, -0.5, 0.8, 2.0, 3.2])
_u68 = _rng68.uniform(size=_n68)
_C68 = 1 / (1 + np.exp(-(_th68[None, :] - (_X68 @ _b68)[:, None])))
_j68 = (_u68[:, None] > np.hstack([_C68, np.ones((_n68, 1))])).sum(1)
_k68 = np.zeros(_n68, int); _k68[_j68 == 0] = 1; _k68[_j68 == _K68 - 1] = 2
_j68b = _j68.copy(); _j68b[_k68 == 2] = _K68 - 2
_thh68, _beh68 = _OR68.fit(_X68, _j68b, _k68, _K68, lam=1.0)
check("HD: mo hinh thu tu khoi phuc he so that (tuong quan tu 0,99)",
      bool(np.corrcoef(_b68, _beh68)[0, 1] >= 0.99), True)
check("HD: mo hinh thu tu hon mo hinh rong tren log hop ly",
      bool(_OR68.loglik(_thh68, _beh68, _X68, _j68b, _k68)
           > _OR68.loglik(*_OR68.fit(np.zeros((_n68, 1)), _j68b, _k68, _K68, lam=0.0),
                          np.zeros((_n68, 1)), _j68b, _k68)), True)
# Doi chung cua dot HC va HD, dem lai tu chinh cac tep ket qua va tu phep sinh lai.
_S69 = pd.read_csv(_MIC / "doi_chung_sinh.csv")
_e69 = _S69.pivot(index="canh", columns="mo_hinh", values="EA_chat")
_r69 = _S69.pivot(index="canh", columns="mo_hinh", values="sai_so_voi_SU_THAT")
check("HC: so canh ma EA chat xep mo hinh SAI tren mo hinh DUNG",
      int((_e69["SAI (ngay tho)"] > _e69["DUNG (co kiem duyet)"]).sum()), 4)
check("HC: so canh ma mo hinh DUNG that su gan SU THAT hon",
      int((_r69["DUNG (co kiem duyet)"] < _r69["SAI (ngay tho)"]).sum()), 4)
# Luu y: `pivot` sap xep chi muc theo bang chu cai con `groupby(sort=False)` giu thu tu goc, nen phai
# reindex ve cung mot thu tu truoc khi tinh tuong quan. Ban dau em quen, va duong tinh lai nay bat duoc.
_gap69 = (_e69["SAI (ngay tho)"] - _e69["DUNG (co kiem duyet)"])
_cen69 = _S69.groupby("canh").kiem_duyet.first().reindex(_gap69.index)
check("HC: khoang cach EA giua hai mo hinh gian theo kiem duyet (tuong quan tu 0,95)",
      bool(np.corrcoef(_cen69.to_numpy(), _gap69.to_numpy())[0, 1] >= 0.95), True)
_H69 = pd.read_csv(_MIC / "doi_chung_hai_dinh.csv")
check("HD: khong co dinh thu hai thi Gauss co kiem duyet van dinh danh duoc (mu cach san duoi 1 bac)",
      bool(abs(float(_H69[_H69.ty_le_duoi_cao == 0.0].mu_duoi_san_bao_nhieu_bac.iloc[0])) < 1.0), True)
check("HD: chi 2 phan tram khoi luong o dinh cao da keo mu xuong tu 3 bac duoi san",
      bool(float(_H69[_H69.ty_le_duoi_cao == 0.02].mu_duoi_san_bao_nhieu_bac.iloc[0]) >= 3.0), True)
check("HD: va lam do cong sap duoi mot phan ba",
      bool(float(_H69[_H69.ty_le_duoi_cao == 0.02].do_cong_khi_doi_4_bac.iloc[0])
           < float(_H69[_H69.ty_le_duoi_cao == 0.0].do_cong_khi_doi_4_bac.iloc[0]) / 3), True)
_D69 = pd.read_csv(_MIC / "doi_chung_dinh_danh.csv")
check("HD: kiem duyet mot minh, 95 phan tram, mu khop van lech duoi 0,2 so voi su that",
      bool(abs(float(_D69.mu_lech_khoi_that.iloc[-1])) < 0.2), True)
# thuoc do trung khoang bi lua: hang so -30 tren hai thuoc kiem duyet trai nang
_K69 = _L68[_L68.antibiotic.isin(["ceftriaxone", "trimethoprim/sulfamethoxazole"])]
for _ab69 in ["ceftriaxone", "trimethoprim/sulfamethoxazole"]:
    _g69 = _K69[_K69.antibiotic == _ab69]
    _t69 = _g69.t.to_numpy()
    _lo69 = np.where(np.isin(_g69.sign.to_numpy(), ["<=", "<"]), -np.inf, _t69 - 1.0)
    _hi69 = np.where(np.isin(_g69.sign.to_numpy(), [">", ">="]), np.inf, _t69)
    check(f"HD: hang so -30 van dat trung khoang tu 0,89 o {_ab69}",
          bool(np.mean((-30.0 > _lo69) & (-30.0 <= _hi69)) >= 0.89), True)
# Dot HE: lap lai tren ba loai khac. Duong thu hai: dem lai tu chinh tep JSON da tai, khong doc
# he_ket_qua.csv de lay so dem.
_HE = {}
for _tx70, _ten70 in [("573", "Klebsiella pneumoniae"), ("562", "Escherichia coli"),
                      ("287", "Pseudomonas aeruginosa")]:
    _f70 = _MIC / f"he_mic_{_tx70}.json"
    if not _f70.exists():
        continue
    _d70 = pd.DataFrame(_json.loads(_f70.read_text()))
    _d70["v"] = pd.to_numeric(_d70.measurement.map(
        lambda _x: (_re67.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", _x.strip()).group(2)
                    if isinstance(_x, str) and _re67.match(r"^(<=|>=|<|>|=)?\s*([0-9.]+)$", _x.strip())
                    else None)), errors="coerce")
    _d70["sg"] = _d70.measurement_sign.fillna("").replace("", "=")
    _d70 = _d70[_d70.v.notna() & (_d70.measurement_unit == "mg/L")].drop_duplicates(
        ["genome_id", "antibiotic"])
    _d70["t"] = _d70.v.map(_can67)
    _HE[_ten70] = _d70[_d70.t.notna()]
if _HE:
    _rows70 = []
    for _ten70, _d70 in _HE.items():
        for _ab70, _g70 in _d70.groupby("antibiotic"):
            if len(_g70) < 300 or _g70.t.nunique() < 4:
                continue
            _t70 = _g70.t.to_numpy()
            _rows70.append(dict(loai=_ten70, thuoc=_ab70,
                                cen=float(np.mean(_g70.sg.to_numpy() != "=")),
                                ea_mode=float(np.mean(np.abs(_t70 - float(pd.Series(_t70).mode()[0])) <= 1))))
    _E70 = pd.DataFrame(_rows70)
    check("HE: so cap loai voi thuoc dat quy tac rong", len(_E70), 89)
    check("HE: ty le kiem duyet trung vi tren 89 cap (lam tron 3 so)",
          round(float(_E70.cen.median()), 3), 0.569)
    check("HE: ty le kiem duyet lon nhat", round(float(_E70.cen.max()), 3), 0.967)
    _K70 = pd.read_csv(_MIC / "he_ket_qua.csv")
    check("HE: chenh lech EA lon nhat giua hai cach chon hang so",
          round(float(_K70.chenh_lech.max()), 3), 0.916)
    check("HE: cap kiem duyet tu 0,8 co chenh lech trung vi tu 0,5",
          bool(_K70[_K70.kiem_duyet >= 0.8].chenh_lech.median() >= 0.5), True)
    check("HE: cap kiem duyet duoi 0,3 co chenh lech trung vi bang 0",
          round(float(_K70[_K70.kiem_duyet < 0.3].chenh_lech.median()), 4), 0.0)
    check("HE: tuong quan giua kiem duyet va chenh lech tu 0,5",
          bool(np.corrcoef(_K70.kiem_duyet, _K70.chenh_lech)[0, 1] >= 0.5), True)
# Chot lai chuyen quy nhanh, vi do la cho sai nang nhat cua dot nay: con so -15,38 o ceftriaxone la cua
# HANG SO B0, khong phai cua hoi quy M1. Phep kiem nay doc du doan tung bo gen nen no khong the lan.
_P71 = pd.read_csv(_MIC / "hd_du_doan.csv")
_c71 = _P71[_P71.thuoc == "ceftriaxone"]
check("HC: ceftriaxone, trung binh du doan cua HANG SO B0 (lam tron 1 so)",
      round(float(_c71.B0.mean()), 1), -15.4)
check("HC: ceftriaxone, trung binh du doan cua HOI QUY M1 (lam tron 1 so)",
      round(float(_c71.M1.mean()), 1), -5.1)
check("HC: tren MOI thuoc, du doan nho nhat cua M1 van tren -15,38",
      bool(float(_P71.M1.min()) > -15.38), True)
check("HC: ty le du doan ceftriaxone cua M1 nam duoi san panel (-2,0)",
      round(float((_c71.M1 < -2.0).mean()), 3), 0.912)
# va chot lai chuyen 'dung bang khong': o dot HE do la TRUNG VI chu khong pho quat
_lo71 = _K70[_K70.kiem_duyet < 0.3] if "_K70" in dir() else pd.read_csv(_MIC / "he_ket_qua.csv").query("kiem_duyet < 0.3")
check("HE: trong 15 cap kiem duyet duoi 0,3, so cap chenh lech DUNG bang 0",
      [int((_lo71.chenh_lech == 0).sum()), len(_lo71)], [5, 15])
check("HE: cap kiem duyet DUNG bang 0 van co cap chenh lech khac 0",
      int((pd.read_csv(_MIC / "he_ket_qua.csv").query("kiem_duyet == 0").chenh_lech != 0).sum()), 2)
# ---------------------------------------------------------------------------
# Dot HF (14/12/2026): mo hinh MIC co biet luc nao no khong biet khong. Duong thu hai: dem lai tu
# hf_do_tin.csv va hf_theo_fold.csv, khong doc hf_duong.csv de lay so dem.
_HF = ROOT / "results/mic_tu_choi_20270125"
if (_HF / "hf_do_tin.csv").exists():
    _T72 = pd.read_csv(_HF / "hf_do_tin.csv", dtype={"key": str})
    _T72["sai"] = (np.abs(np.round(_T72.M2_ky_vong) - _T72.t) > 1)
    _d72 = _T72.groupby("thuoc").sai.sum()
    check("HF: tong o sai cua M2 (doc theo ky vong) tren 14 thuoc",
          [int(_T72.sai.sum()), len(_T72)], [1069, 21843])
    check("HF: so thuoc dat quy tac rong (tu 30 o sai)", int((_d72 >= 30).sum()), 9)
    # dem lai duong tu choi o do phu 0,8 cho C1 va cho ngau nhien
    _rng72 = np.random.default_rng(99)
    _n_hon = 0
    for _ab72 in sorted(_d72.index[_d72 >= 30]):
        _g72 = _T72[_T72.thuoc == _ab72]
        _s72 = _g72.sai.to_numpy()
        _k72 = max(1, int(round(0.8 * len(_s72))))
        _o72 = np.lexsort((_rng72.random(len(_g72)), -_g72.p_max.to_numpy()))
        _c1 = float(_s72[_o72][:_k72].mean())
        _r = float(np.mean([_s72[_rng72.permutation(len(_s72))][:_k72].mean() for _ in range(20)]))
        _n_hon += int(_c1 < _r)
    check("HF1: so thuoc do tin cua mo hinh hon tu choi ngau nhien o do phu 0,8", _n_hon, 4)
    # HF5: tuong quan AM giua ty le sai ban dau va muc cat
    _D72 = pd.read_csv(_HF / "hf_duong.csv")
    _g80 = _D72[(_D72.do_phu == 0.8) & _D72.du_don_vi].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    _g100 = _D72[(_D72.do_phu == 1.0) & _D72.du_don_vi].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    _cat72 = 1 - (_g80.C1 / _g100.C1)
    check("HF5: tuong quan giua ty le sai ban dau va muc cat la AM",
          bool(float(np.corrcoef(_g100.C1, _cat72)[0, 1]) < 0), True)
    check("HF3: moc 'ho so chua tung thay' hon ngau nhien o do phu 0,8",
          int((_g80.N < _g80.R).sum()), 7)
    # bien do qua tam fold, mon no cua hai tien dang ky truoc
    _F72 = pd.read_csv(_HF / "hf_theo_fold.csv")
    _b72 = (_F72.groupby(["thuoc", "nhanh"]).EA_chat.max()
            - _F72.groupby(["thuoc", "nhanh"]).EA_chat.min()).unstack()
    check("HF: moi thuoc co du tam fold", int(_F72.groupby(["thuoc", "nhanh"]).size().median()), 8)
    check("HF: bien do EA lon nhat qua tam fold (lam tron 3 so)",
          round(float(_b72.max().max()), 3), 0.955)
    check("HF: nhanh co bien do trung binh NHO nhat la mo hinh da trien khai B3",
          _b72.mean().idxmin(), "B3")
    # HC6 cham lai bang phep chia ngau nhien
    if (_HF / "hf_chia_ngau_nhien.csv").exists():
        _N72 = pd.read_csv(_HF / "hf_chia_ngau_nhien.csv").pivot(index="thuoc", columns="nhanh", values="EA_chat")
        _S72 = pd.read_csv(_MIC / "hd_ket_qua.csv").pivot(index="thuoc", columns="nhanh", values="EA_chat")
        _m72 = (_N72[["B0", "B1", "B2", "M1"]] - _S72[["B0", "B1", "B2", "M1"]])
        _ok72 = int(sum(all(float(_m72[a][ab]) > float(_m72["B0"][ab]) for a in ["B1", "B2", "M1"])
                        for ab in _m72.index))
        check("HC6 (cham o dot HF): so thuoc moi nhanh co dac trung mat EA nhieu hon san B0", _ok72, 8)
        check("HC6: tien dang ky doi 14 tren 14, nen TRUOT", bool(_ok72 < len(_m72)), True)
# ---------------------------------------------------------------------------
# Dot HG (14/12/2026): hoc chung 14 thuoc bang he so hang thap. Duong thu hai: gop lai tu
# hg_theo_fold.csv, khong doc hg_theo_thuoc.csv de lay so dem.
_HG = ROOT / "results/mic_da_thuoc_20270126"
if (_HG / "hg_theo_fold.csv").exists():
    _G73 = pd.read_csv(_HG / "hg_theo_fold.csv")
    _KHOI73 = ["amoxicillin/clavulanic acid", "ampicillin", "cefoxitin", "ceftiofur", "ceftriaxone"]

    def _gop73(_c):
        return (_G73[_c] * _G73.n).groupby(_G73.thuoc).sum() / _G73.groupby("thuoc").n.sum()
    _dll = (_gop73("ll_B") - _gop73("ll_A"))
    _dea = (_gop73("EA_B") - _gop73("EA_A"))
    check("HG1: so thuoc hoc chung hon khop rieng tren log hop ly", int((_dll > 0).sum()), 2)
    check("HG1: hai thuoc do la azithromycin va nalidixic acid",
          sorted(_dll.index[_dll > 0]), ["azithromycin", "nalidixic acid"])
    _tr73 = _dll[_dll.index.isin(_KHOI73)].mean()
    _ng73 = _dll[~_dll.index.isin(_KHOI73)].mean()
    check("HG2: khoi beta lactam mat NHIEU hon ngoai khoi (nguoc du doan)",
          bool(_tr73 < _ng73), True)
    check("HG2: muc mat cua khoi va ngoai khoi (lam tron 3 so)",
          [round(float(_tr73), 3), round(float(_ng73), 3)], [-0.205, -0.105])
    check("HG3: hieu EA trung binh (lam tron 4 so)", round(float(_dea.mean()), 4), -0.0873)
    _C73 = pd.read_csv(_HG / "hg_chon_d.csv")
    check("HG4: hang d chon o moi fold deu tu 3 tro xuong", bool(_C73.d.max() <= 3), True)
    check("HG4: hang hay duoc chon nhat", int(_C73.d.mode()[0]), 3)
    # HG5 la khong phai phep thu: khong fold nao co tu 20 bo gen mang ho hiem
    check("HG5: so fold co tu 20 bo gen mang ho gene hiem (quy tac rong doi 20)",
          [int((_G73.n_hiem >= 20).sum()), len(_G73)], [0, 112])
    check("HG5: so bo gen mang ho hiem nhieu nhat o mot fold", int(_G73.n_hiem.max()), 15)
    # bien do tam fold cua nhanh khop rieng, va HG6
    _b73 = (_G73.groupby("thuoc").EA_A.max() - _G73.groupby("thuoc").EA_A.min())
    check("HG6: so thuoc hieu EA nho hon bien do tam fold", int((_dea.abs() < _b73).sum()), 11)
# ---------------------------------------------------------------------------
# Dot HI (14/12/2026): tap du doan co bao dam tren luoi pha loang. Duong thu hai: gop tu
# hi_theo_fold.csv, khong doc hi_theo_thuoc.csv de lay so dem.
_HI = ROOT / "results/mic_phu_hop_20270128"
if (_HI / "hi_theo_fold.csv").exists():
    _F74 = pd.read_csv(_HI / "hi_theo_fold.csv")

    def _g74(nh, c):
        g = _F74[_F74.nhanh == nh]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()
    _pn, _ps = _g74("ngau_nhien", "phu"), _g74("serovar", "phu")
    check("HI: so thuoc dat quy tac rong", len(_pn), 10)
    check("HI1: so thuoc do phu chia ngau nhien trong 0,03 quanh 0,90",
          int((_pn.sub(0.90).abs() <= 0.03).sum()), 10)
    check("HI2: so thuoc do phu chia theo dong tut duoi 0,87 (can 5, nen TRUOT)",
          int((_ps < 0.87).sum()), 2)
    check("HI3: so thuoc do phu chia dong THAP hon chia ngau nhien", int((_ps < _pn).sum()), 9)
    check("HI3: muc tut trung binh va tut sau nhat (lam tron 4 so)",
          [round(float((_ps - _pn).mean()), 4), round(float((_ps - _pn).min()), 4)],
          [-0.0331, -0.1393])
    check("HI3: thuoc tut sau nhat", (_ps - _pn).idxmin(), "nalidixic acid")
    check("HI4: so thuoc tap phu hop NHO hon tap 0,90 cua M2",
          int((_g74("serovar", "rong") < _g74("serovar", "rong_nen")).sum()), 8)
    _G74 = _F74[(_F74.nhanh == "serovar") & _F74.rong_chua_thay.notna()
                & _F74.rong_da_thay.notna()]
    _h74 = _G74.groupby("thuoc").apply(
        lambda g: np.average(g.rong_chua_thay - g.rong_da_thay, weights=g.n_te),
        include_groups=False)
    check("HI5: so thuoc be rong LON hon o ho so chua thay (can 7, nen TRUOT)",
          int((_h74 > 0).sum()), 3)
    _S74 = _F74[_F74.nhanh == "serovar"]
    check("HI6: tuong quan ti le ho so chua thay voi muc hut do phu (can tu am 0,4, nen TRUOT)",
          round(float(np.corrcoef(_S74.ti_chua_thay, _S74.phu - 0.90)[0, 1]), 4), 0.0187)
    # cach doc HAU NGHIEM o muc 6: phai ben khi bo diem cuc
    if (_HI / "hi_theo_thuoc.csv").exists():
        _T74 = pd.read_csv(_HI / "hi_theo_thuoc.csv", index_col=0)
        _U74 = _T74.drop("nalidixic acid")
        check("HI hau nghiem: tuong quan R binh phuong voi muc tut, ca 10 thuoc",
              round(float(np.corrcoef(_T74.r2_gene, _T74.tut)[0, 1]), 4), 0.4339)
        check("HI hau nghiem: VAN con khi bo nalidixic acid (khong dua vao mot thuoc)",
              round(float(np.corrcoef(_U74.r2_gene, _U74.tut)[0, 1]), 4), 0.4686)
# ---------------------------------------------------------------------------
# Dot HJ (14/12/2026): hieu chuan tren MOT dong giu lai. Duong thu hai: gop tu hj_theo_o.csv.
_HJ = ROOT / "results/mic_hieu_chuan_dong_20270129"
if (_HJ / "hj_theo_o.csv").exists():
    _F75 = pd.read_csv(_HJ / "hj_theo_o.csv")

    def _g75(nh, c):
        g = _F75[_F75.nhanh == nh]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()
    _pd75, _pt75 = _g75("dong", "phu"), _g75("tron", "phu")
    check("HJ: hai nhanh co CUNG so o (doi chung cung co)",
          _F75.groupby("nhanh").size().to_dict(), {"dong": 444, "tron": 444})
    check("HJ1: so thuoc hieu chuan theo dong NANG do phu (can 8, nen TRUOT)",
          int((_pd75 > _pt75).sum()), 3)
    check("HJ1: muc nang trung binh, am nghia la lam te di (lam tron 4 so)",
          round(float((_pd75 - _pt75).mean()), 4), -0.0224)
    check("HJ3: so thuoc trong 0,03 quanh 0,90, nhanh DONG so voi nhanh TRON",
          [int((_pd75.sub(0.90).abs() <= 0.03).sum()),
           int((_pt75.sub(0.90).abs() <= 0.03).sum())], [4, 8])
    check("HJ4: so thuoc be rong TANG (can 8, nen TRUOT)",
          int((_g75("dong", "rong") > _g75("tron", "rong")).sum()), 7)
    _K75 = _F75[(_F75.thuoc == "nalidixic acid") & (_F75.cham == "Kentucky")
                & (_F75.nhanh == "dong")]
    check("HJ6: fold Kentucky cua nalidixic acid VAN duoi 0,87",
          bool(float((_K75.phu * _K75.n_te).sum() / _K75.n_te.sum()) < 0.87), True)
    # cach doc o muc 4: nguong cua nhanh mot dong TAN hon, o CA 10 thuoc
    _sd75 = _F75.groupby(["thuoc", "nhanh"]).q.std().unstack()
    check("HJ muc 4: so thuoc nguong q cua nhanh MOT DONG tan hon nhanh TRON",
          [int((_sd75["dong"] > _sd75["tron"]).sum()), len(_sd75)], [10, 10])
    check("HJ muc 4: trung vi so lan tan hon (lam tron 2 so)",
          round(float((_sd75["dong"] / _sd75["tron"]).median()), 2), 1.73)
# ---------------------------------------------------------------------------
# Dot HK (14/12/2026): gop diem lech tu nhieu dong. Duong thu hai: gop tu hk_theo_o.csv va
# hj_theo_o.csv, khong doc hk_theo_thuoc.csv.
_HK = ROOT / "results/mic_cheo_dong_20270130"
if (_HK / "hk_theo_o.csv").exists() and (_HJ / "hj_theo_o.csv").exists():
    _F76 = pd.read_csv(_HK / "hk_theo_o.csv")
    _J76 = pd.read_csv(_HJ / "hj_theo_o.csv")
    _J76 = _J76[_J76.nhanh == "dong"]

    def _g76(d, c):
        return (d[c] * d.n_te).groupby(d.thuoc).sum() / d.groupby("thuoc").n_te.sum()
    _B76 = _F76[_F76.nhanh == "cheo"]
    _A76 = _F76[_F76.nhanh == "ngau_nhien"]
    _pA, _pB, _pC = _g76(_A76, "phu"), _g76(_B76, "phu"), _g76(_J76, "phu")
    check("HK1: so thuoc cheo-theo-dong hon MOT-dong ve do phu", int((_pB > _pC).sum()), 9)
    check("HK2: so thuoc dung danh nghia, ba nhanh B / A / C",
          [int((_pB.sub(0.90).abs() <= 0.03).sum()), int((_pA.sub(0.90).abs() <= 0.03).sum()),
           int((_pC.sub(0.90).abs() <= 0.03).sum())], [8, 6, 4])
    check("HK3: so thuoc cheo-theo-dong hon conformal CHUAN ve do phu", int((_pB > _pA).sum()), 8)
    check("HK3: muc hon trung binh (lam tron 4 so)", round(float((_pB - _pA).mean()), 4), 0.0348)
    check("HK4: so thuoc nguong cua B lon hon cua A",
          int((_B76.groupby("thuoc").q.mean() > _A76.groupby("thuoc").q.mean()).sum()), 8)
    check("HK5: so thuoc be rong cua B lon hon cua A",
          int((_g76(_B76, "rong") > _g76(_A76, "rong")).sum()), 8)
    check("HK5: be rong tang trung binh, cai gia phai tra (lam tron 4 so)",
          round(float((_g76(_B76, "rong") - _g76(_A76, "rong")).mean()), 4), 0.2801)
    _K76 = _B76[(_B76.thuoc == "nalidixic acid") & (_B76.cham == "Kentucky")]
    check("HK6: Kentucky o nalidixic acid da duoc chua, tren 0,87 (nen TRUOT)",
          round(float(_K76.phu.iloc[0]), 4), 0.9184)
    # duong di ba dot: HI chuan, HJ mot dong, HK cheo
    _pI = None
    if (_HI / "hi_theo_fold.csv").exists():
        _FI = pd.read_csv(_HI / "hi_theo_fold.csv")
        _FI = _FI[_FI.nhanh == "serovar"]
        _KI = _FI[(_FI.thuoc == "nalidixic acid")].sort_values("phu")
        check("Duong di Kentucky-nalidixic qua ba dot: HI thap nhat, HJ, HK",
              [round(float(_KI.phu.min()), 3), 0.668, round(float(_K76.phu.iloc[0]), 3)],
              [0.465, 0.668, 0.918])
# ---------------------------------------------------------------------------
# Dot HL (14/12/2026): hai cach lam tap thich ung, ca hai deu hong.
_HL = ROOT / "results/mic_thich_ung_20270131"
if (_HL / "hl_theo_o.csv").exists():
    _F77 = pd.read_csv(_HL / "hl_theo_o.csv")

    def _g77(nh, c, chi_tan=False):
        g = _F77[_F77.nhanh == nh]
        if chi_tan:
            g = g[g[c].notna()]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()
    _tA, _tB = _g77("mot_nguong", "tan", True), _g77("mondrian", "tan", True)
    _m77 = _tA.notna() & _tB.notna()
    check("HL1: so thuoc Mondrian THU HEP do tan (can 7, nen TRUOT)",
          [int((_tB[_m77] < _tA[_m77]).sum()), int(_m77.sum())], [2, 9])
    check("HL1: do tan trung binh NOI RONG duoi Mondrian (lam tron 4 so)",
          [round(float(_tA[_m77].mean()), 4), round(float(_tB[_m77].mean()), 4)],
          [0.0858, 0.0943])
    _eA, _eB = _g77("mot_nguong", "te_nhat", True), _g77("mondrian", "te_nhat", True)
    check("HL2: so thuoc nhom TE NHAT tot hon duoi Mondrian (can 7, nen TRUOT)",
          int((_eB[_m77] > _eA[_m77]).sum()), 2)
    check("HL3: so thuoc chuan hoa LAM GON tap (can 6, nen TRUOT HET)",
          int((_g77("chuan_hoa", "rong") < _g77("mot_nguong", "rong")).sum()), 0)
    check("HL3: be rong trung binh, mot nguong so voi chuan hoa (lam tron 4 so)",
          [round(float(_g77("mot_nguong", "rong").mean()), 4),
           round(float(_g77("chuan_hoa", "rong").mean()), 4)], [2.7895, 4.9396])
    check("HL5: chuan hoa BAM theo do kho hon, so thuoc",
          int((_g77("chuan_hoa", "tq_rong_kho", True)
               > _g77("mot_nguong", "tq_rong_kho", True)).sum()), 8)

# Dot HM (14/12/2026): quy tac rong NO, va cho no chi ra gioi han cua ca vong cung.
_HM = ROOT / "results/mic_quyet_dinh_20270201"
if (_HM / "hm_theo_o.csv").exists():
    _F78 = pd.read_csv(_HM / "hm_theo_o.csv")
    _d78 = _F78.groupby("thuoc").agg(n=("n_te", "sum"), k=("n_khang", "sum"),
                                     nh=("n_nhay", "sum"), o=("n_te", "size"))
    _dat78 = ((_d78.n >= 200) & (_d78.k >= 10) & (_d78.nh >= 10) & (_d78.o >= 4)).sum()
    check("HM: so thuoc dat quy tac rong (chot truoc la tu 4, nen KHONG PHAI PHEP THU)",
          int(_dat78), 3)
    check("HM: sulfisoxazole co DUNG 0 ca khang trong quan sat do chinh xac",
          int(_d78.loc["sulfisoxazole", "k"]), 0)
    # gioi han cua ca vong cung: bao nhieu ca khang bi loai vi kiem duyet
    _lab78 = _lab_hc if "_lab_hc" in dir() else None
if (_HM / "hm_theo_o.csv").exists():
    import chay_hc as _Hhc                              # noqa: E402
    _lab79, _, _X79, _ = _Hhc.load()
    _lab79 = _lab79[_lab79.genome_id.isin(_X79.index)]
    # CHU Y: ban dau phep tinh nay chay tren TOAN BO H.CLSI, von chua ampicillin, ceftriaxone va
    # tetracycline, ba thuoc NGOAI bo muoi thuoc cua bai. Con so dung cho bai la bay thuoc giao nhau.
    _TH79 = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    _tot79 = _ex79 = _totA = _exA = 0
    for _ab79, (_sm79, _rm79) in _Hhc.CLSI.items():
        _g79 = _lab79[_lab79.antibiotic == _ab79].drop_duplicates("genome_id")
        if len(_g79) < 200:
            continue
        _k79 = _g79.t >= np.log2(_rm79)
        _totA += int(_k79.sum())
        _exA += int((_k79 & (_g79.sign == "=")).sum())
        if _ab79 in _TH79:
            _tot79 += int(_k79.sum())
            _ex79 += int((_k79 & (_g79.sign == "=")).sum())
    check("GIOI HAN VONG CUNG: ca khang va so do chinh xac tren BAY THUOC CUA BAI",
          [_tot79, _ex79], [631, 173])
    check("GIOI HAN VONG CUNG: ti le ca khang BI LOAI, tren bay thuoc cua bai",
          round(1 - _ex79 / _tot79, 3), 0.726)
    check("GIOI HAN VONG CUNG: tri CU tinh tren ca H.CLSI, giu lai de doi chieu",
          [_totA, _exA, round(1 - _exA / _totA, 3)], [2026, 416, 0.795])

# Dot HN (14/12/2026): thuoc do theo khoang gan nhu RONG.
_HN = ROOT / "results/mic_kiem_duyet_lai_20270202"
if (_HN / "hn_theo_o.csv").exists():
    _F80 = pd.read_csv(_HN / "hn_theo_o.csv")

    def _g80(c, w="n_te"):
        g = _F80[_F80[c].notna()]
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()
    _tt80 = _g80("tam_thuong_cheo", "n_tren")
    _n80 = _F80.groupby("thuoc").n_tren.sum()
    _m80 = _n80[_n80 >= 20].index
    check("HN5: so thuoc tap thoa TAM THUONG tu 0,80 o quan sat chan tren",
          [int((_tt80[_m80] >= 0.80).sum()), len(_m80)], [7, 7])
    check("HN5: ti le tam thuong trung binh, KHONG trong so qua cac thuoc (so da bao)",
          round(float(_tt80[_m80].mean()), 4), 0.9676)
    check("HN5: ti le tam thuong trung binh, CO trong so theo so quan sat",
          round(float((_tt80[_m80] * _n80[_m80]).sum() / _n80[_m80].sum()), 4), 0.9753)
    _kh80 = _g80("phu_khang_cheo", "n_khang")
    check("HN: nalidixic acid, do phu tren ca khang va ti le tam thuong deu la 0,278",
          [round(float(_kh80["nalidixic acid"]), 3), round(float(_tt80["nalidixic acid"]), 3)],
          [0.278, 0.278])
    check("HN4: so thuoc cheo theo dong van hon conformal chuan duoi thuoc do moi",
          int((_g80("phu_khoang_cheo") > _g80("phu_khoang_chuan")).sum()), 7)
    check("HN2: so thuoc do phu theo khoang CAO hon do phu chat (can 8, nen TRUOT)",
          int((_g80("phu_khoang_cheo") > _g80("phu_chat_cheo")).sum()), 5)
# ---------------------------------------------------------------------------
# Dot HO (14/12/2026): can tren mot phia. An toan khi khang thuoc du pho bien.
_HO = ROOT / "results/mic_can_tren_20270203"
if (_HO / "ho_theo_o.csv").exists():
    _F81 = pd.read_csv(_HO / "ho_theo_o.csv")

    def _g81(c, w="n_te"):
        g = _F81[_F81[c].notna()]
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()
    _p81 = _g81("phu_cheo")
    check("HO: do phu TRUNG BINH cua can tren, sat muc danh nghia (lam tron 4 so)",
          round(float(_p81.mean()), 4), 0.9029)
    check("HO1: so thuoc do phu trong 0,03 quanh 0,90 (can 6, nen TRUOT)",
          int((_p81.sub(0.90).abs() <= 0.03).sum()), 3)
    check("HO2: so thuoc ti le VO DUNG duoi 0,30", int((_g81("vo_dung_cheo") < 0.30).sum()), 9)
    _v81 = _g81("vme_cheo", "n_khang")
    check("HO: bac thang bo sot ca khang theo do pho bien cua khang thuoc",
          {a: round(float(v), 4) for a, v in _v81.sort_values(ascending=False).items()},
          {"nalidixic acid": 1.0, "chloramphenicol": 0.5625, "cefoxitin": 0.0229,
           "gentamicin": 0.0157, "amoxicillin/clavulanic acid": 0.0139})
    check("HO6: so thuoc cheo theo dong hon chuan voi CAN TREN (can 6, nen TRUOT)",
          int((_g81("phu_cheo") > _g81("phu_chuan")).sum()), 4)

# Dot HP (14/12/2026): loi la loi PHUONG PHAP, khong phai loi dac trung.
_HP = ROOT / "results/mic_tach_loi_20270204"
if (_HP / "hp_theo_o.csv").exists():
    _F82 = pd.read_csv(_HP / "hp_theo_o.csv")
    _Q82 = pd.read_csv(_HP / "hp_tuong_quan.csv")
    _G82 = _F82[_F82.n_khang > 0]                       # CHI fold co ca khang
    _n82 = ((_G82.nhay95 * _G82.n_khang).groupby(_G82.thuoc).sum()
            / _G82.groupby("thuoc").n_khang.sum())
    _a82 = _G82.groupby("thuoc").auc.mean()
    check("HP3: chloramphenicol, bo phan loai thang bat DU ca khang (do nhay va AUC)",
          [round(float(_n82["chloramphenicol"]), 4), round(float(_a82["chloramphenicol"]), 4)],
          [1.0, 1.0])
    check("HP6: ho gene manh nhat cua chloramphenicol va he so tuong quan",
          [_Q82[_Q82.thuoc == "chloramphenicol"].loc[
              _Q82[_Q82.thuoc == "chloramphenicol"].r.abs().idxmax(), "ho"],
           round(float(_Q82[_Q82.thuoc == "chloramphenicol"].r.abs().max()), 3)],
          ["floR", 0.968])
    check("HP5: gyrA CO trong dac trung cua nalidixic acid (du doan cua toi bi bac)",
          [_Q82[_Q82.thuoc == "nalidixic acid"].loc[
              _Q82[_Q82.thuoc == "nalidixic acid"].r.abs().idxmax(), "ho"],
           round(float(_Q82[_Q82.thuoc == "nalidixic acid"].r.abs().max()), 3)],
          ["gyrA", 0.858])
    check("HP1: so thuoc bo phan loai thang dat do nhay 0,80 trong ba thuoc duong ong lam tot",
          int((_n82[["gentamicin", "amoxicillin/clavulanic acid", "cefoxitin"]] >= 0.80).sum()), 1)

# Dot HQ (14/12/2026): chot chan o tang quyet dinh chua duoc, them dac trung thi khong.
_HQ = ROOT / "results/mic_ghep_20270205"
if (_HQ / "hq_theo_o.csv").exists():
    _F83 = pd.read_csv(_HQ / "hq_theo_o.csv")

    def _g83(c, w="n_te"):
        if c not in _F83.columns:
            return pd.Series(dtype=float)
        g = _F83[_F83[c].notna()]
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()
    _bA, _bC = _g83("bo_sot_A", "n_khang"), _g83("bo_sot_C", "n_khang")
    _m83 = _bA.notna() & _bC.notna()
    check("HQ1: chloramphenicol, bo sot truoc va sau chot chan",
          [round(float(_bA["chloramphenicol"]), 4), round(float(_bC["chloramphenicol"]), 4)],
          [0.5625, 0.0])
    check("HQ5: nalidixic acid, bo sot truoc va sau chot chan",
          [round(float(_bA["nalidixic acid"]), 4), round(float(_bC["nalidixic acid"]), 4)],
          [1.0, 0.3889])
    check("HQ2: muc giam bo sot trung binh qua nam thuoc (lam tron 4 so)",
          [round(float(_bA[_m83.values].mean()), 4), round(float(_bC[_m83.values].mean()), 4)],
          [0.3230, 0.0852])
    check("HQ2: so thuoc chot chan GIAM duoc bo sot (can 4, nen TRUOT)",
          int((_bC[_m83.values] < _bA[_m83.values]).sum()), 3)
    _cA, _cC = _g83("ti_chac_A"), _g83("ti_chac_C")
    _i83 = _m83[_m83].index                             # chi cac thuoc co tu 20 ca khang
    check("HQ3: cai gia, ti le dam quyet truoc va sau (lam tron 4 so)",
          [round(float(_cA.loc[_i83].mean()), 4), round(float(_cC.loc[_i83].mean()), 4)],
          [0.8868, 0.8576])
# Dot HR (14/12/2026): khong bao truoc duoc dong nao se vo, va KHONG phai tai thuoc do nhieu.
_HR = ROOT / "results/mic_bao_truoc_20270206"
if (_HR / "hr_theo_o.csv").exists():
    from scipy.stats import spearmanr as _sp84                  # noqa: E402
    _F84 = pd.read_csv(_HR / "hr_theo_o.csv")
    _hut = 0.90 - _F84.phu_hep

    # quy tac doc: nhanh chuan phai dung bang nhanh ngau_nhien cua dot HK
    _K84 = pd.read_csv(ROOT / "results/mic_cheo_dong_20270130/hk_theo_o.csv")
    _j84 = (_F84.set_index(["thuoc", "cham"]).phu_hep
            .to_frame().join(_K84[_K84.nhanh == "ngau_nhien"]
                             .set_index(["thuoc", "cham"]).phu, how="inner"))
    check("HR nhat quan: so o chung voi dot HK va lech lon nhat",
          [len(_j84), round(float((_j84.phu_hep - _j84.phu).abs().max()), 4)], [74, 0.0])
    check("HR doi chung rong: chia ngau nhien tap huan luyen, auc ve 0,5",
          round(float(_F84.auc_doi_chung.mean()), 4), 0.4975)

    _r84 = {c: round(float(_sp84(_F84[c], _hut).statistic), 3)
            for c in ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]}
    check("HR ca nam he so tuong quan (khong chi cai tot nhat)",
          [_r84[c] for c in ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]],
          [-0.099, -0.272, 0.258, 0.205, -0.231])
    check("HR1: |rho| cua cai manh nhat (bar 0,30 nen TRUOT)",
          round(max(abs(v) for v in _r84.values()), 3), 0.272)
    check("HR6: |rho| cua gene_la (bar 0,20 nen TRUOT, sat bar)",
          round(abs(_r84["gene_la"]), 3), 0.205)
    check("HR2 dat RONG: nghi_ngo tuong quan voi do RONG tap, khong voi loi",
          round(float(_sp84(_F84.nghi_ngo, _F84.rong_hep).statistic), 3), 0.594)

    _am84 = _F84.groupby("thuoc").auc_mien.median()
    check("HR3: so thuoc co trung vi auc_mien vuot 0,80, va khoang cua auc_mien",
          [int((_am84 > 0.80).sum()), len(_am84),
           round(float(_F84.auc_mien.min()), 3), round(float(_F84.auc_mien.max()), 3)],
          [10, 10, 0.726, 0.996])

    # HR4, HR5: quy tac rong. Bo chon theo trung vi gop chi tron o 4 tren 10 thuoc.
    _co84 = (_F84.nghi_ngo <= float(np.median(_F84.nghi_ngo))).values
    _F84["_co"] = _co84
    check("HR4 quy tac rong: so thuoc co CA o gan co lan khong (can 6)",
          sum(1 for _, gg in _F84.groupby("thuoc") if 0 < gg._co.sum() < len(gg)), 4)
    check("HR4 ly do: phuong sai nghi_ngo GIUA thuoc chia cho TRONG thuoc",
          round(float(_F84.groupby("thuoc").nghi_ngo.mean().var(ddof=1)
                      / _F84.groupby("thuoc").nghi_ngo.var(ddof=1).mean()), 2), 2.24)

    # tran nhieu: do phu la trung binh Bernoulli nen co nhieu lay mau san
    _v84 = float(np.var(_F84.phu_hep, ddof=1))
    _s84 = float(np.mean(_F84.phu_hep * (1 - _F84.phu_hep) / _F84.n_te))
    check("HR tran nhieu: do tin cay cua cho hut phu, va tran tren cua |rho|",
          [round((_v84 - _s84) / _v84, 3), round(float(np.sqrt((_v84 - _s84) / _v84)), 3)],
          [0.947, 0.973])
    check("HR do phu va do rong trung binh, nhanh hep roi nhanh rong",
          [round(float(_F84.phu_hep.mean()), 4), round(float(_F84.phu_rong.mean()), 4),
           round(float(_F84.rong_hep.mean()), 4), round(float(_F84.rong_rong.mean()), 4)],
          [0.8579, 0.8938, 2.2675, 2.4799])
    check("HR khung nhin da sua: so o duoi 0,85, va so o duoi 0,85 cua Kentucky va Infantis",
          [int((_F84.phu_hep < 0.85).sum()),
           int((_F84[_F84.cham == "Kentucky"].phu_hep < 0.85).sum()),
           int((_F84[_F84.cham == "Infantis"].phu_hep < 0.85).sum())], [24, 5, 5])

    if (_HR / "hr_lech_nhan.csv").exists():
        _L84 = pd.read_csv(_HR / "hr_lech_nhan.csv")
        _G84 = _F84.merge(_L84[["thuoc", "cham", "hiem_nhan"]], on=["thuoc", "cham"])
        check("HR them sau chot truoc: hiem_nhan CAN NHAN cung chi dat rho 0,299",
              round(float(_sp84(_G84.hiem_nhan, 0.90 - _G84.phu_hep).statistic), 3), 0.299)
        _e84 = _G84[(_G84.thuoc == "streptomycin") & (_G84.cham == "Enteritidis")]
        check("HR o te nhat ca bang: Enteritidis o streptomycin, hiem_nhan va do phu",
              [round(float(_e84.hiem_nhan.iloc[0]), 3), round(float(_e84.phu_hep.iloc[0]), 3)],
              [0.963, 0.037])

    # phan them sau chot truoc: co che cua chloramphenicol o Kentucky, va nam dai luong CAN NHAN
    if (_HR / "hr_lech_dinh.csv").exists():
        _D85 = pd.read_csv(_HR / "hr_lech_dinh.csv")
        _N85 = pd.read_csv(_HR / "hr_lech_nhan.csv")
        _H85 = (_F84.merge(_D85, on=["thuoc", "cham"])
                .merge(_N85[["thuoc", "cham", "hiem_nhan", "lech_nhan", "lech_tb"]],
                       on=["thuoc", "cham"]))
        check("HR them: nam dai luong CAN NHAN, thu hau nghiem, in ca nam",
              [round(float(_sp84(_H85[c], 0.90 - _H85.phu_hep).statistic), 3)
               for c in ["hiem_nhan", "tv", "lech_nhan", "lech_tb", "lech_dinh"]],
              [0.299, 0.151, 0.006, -0.029, -0.003])
        _vo85 = _H85.phu_hep < 0.80
        _a85 = _H85.tv >= 0.50
        check("HR them: chuong bao bang khoang cach bien phan, nguong 0,50",
              [int(_a85.sum()), int((_a85 & _vo85).sum()),
               round(float((_a85 & _vo85).sum() / _a85.sum()), 3),
               round(float((_a85 & _vo85).sum() / _vo85.sum()), 3),
               round(float(_vo85.mean()), 3)], [7, 4, 0.571, 0.267, 0.203])
        check("HR them: so o phu duoi 0,80 trong bang",
              [int(_vo85.sum()), len(_H85)], [15, 74])

        # tran nhieu khi tinh ca dong vo tinh: so KIEU gene phan biet lam co mau hieu dung
        _Xg85 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
        _Xg85 = (_Xg85[_Xg85.cohort == "external"].drop(columns="cohort").set_index("key")
                 .apply(pd.to_numeric).astype(float))
        _Xg85 = (_Xg85 > 0).astype(float)
        _raw85 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
        _raw85["v"] = pd.to_numeric(_raw85.measurement_value, errors="coerce")
        _raw85 = _raw85[(_raw85.evidence == "Laboratory Method") & _raw85.v.notna()
                        & (_raw85.measurement_unit == "mg/L")].copy()
        _raw85["sign"] = _raw85.measurement_sign.fillna("=")
        _raw85 = _raw85.drop_duplicates(["genome_id", "antibiotic"])
        _raw85 = _raw85[_raw85.genome_id.astype(str).isin(_Xg85.index)]
        _mt85 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
        _raw85["serovar"] = _raw85.genome_id.astype(str).map(
            _mt85.set_index(_mt85.columns[0]).serovar)
        _k85 = []
        for _ab, _gg in _raw85[_raw85.sign == "="].groupby("antibiotic"):
            _Z = _Xg85.loc[_gg.genome_id.astype(str)].to_numpy()
            for _cm in sorted(set(_gg.serovar.dropna())):
                _m = (_gg.serovar == _cm).to_numpy()
                if _m.sum() >= 20:
                    _k85.append(dict(thuoc=_ab, cham=_cm,
                                     kieu=len(set(map(tuple, _Z[_m])))))
        _K85 = _H85.merge(pd.DataFrame(_k85), on=["thuoc", "cham"])
        _pp = _K85.phu_hep.values
        _vq = float(np.var(_pp, ddof=1))

        def _tin85(_ne):
            _vl = float(np.mean(_pp * (1 - _pp) / _ne))
            return max(0.0, (_vq - _vl) / _vq)
        check("HR them: trung vi so kieu gene phan biet moi o, va ti le so voi so bo gen",
              [int(np.median(_K85.kieu)), int(_K85.kieu.min()),
               round(float(np.median(_K85.kieu / _K85.n_te)), 3)], [12, 3, 0.113])
        check("HR them: tran nhieu o hai dau, doc lap roi theo kieu gene",
              [round(_tin85(_K85.n_te.values), 3),
               round(float(np.sqrt(_tin85(_K85.n_te.values))), 3),
               round(_tin85(_K85.kieu.values), 3),
               round(float(np.sqrt(_tin85(_K85.kieu.values))), 3)],
              [0.947, 0.973, 0.647, 0.804])
        check("HR them: doan he ngoai co dung 8 serovar, khong them duoc",
              [int(_raw85.drop_duplicates("genome_id").serovar.nunique()),
               int(_raw85.genome_id.nunique())], [8, 1677])

        # co che cua chloramphenicol o Kentucky: lech DINH mot muc, khong phai lech do HIEM
        _rw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
        _rw["v"] = pd.to_numeric(_rw.measurement_value, errors="coerce")
        _rw = _rw[(_rw.evidence == "Laboratory Method") & _rw.v.notna()
                  & (_rw.measurement_unit == "mg/L")
                  & (_rw.antibiotic == "chloramphenicol")].copy()
        _rw["sign"] = _rw.measurement_sign.fillna("=")
        _rw = _rw.drop_duplicates(["genome_id", "antibiotic"])
        # phai han ve DUNG dan so cua phan tich: bo gen co trong ma tran gene. Khong han thi dem
        # them 4 bo gen va ra 200 tren 235 thay vi 196 tren 231.
        _uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
        _co = set(_uni[_uni.cohort == "external"].key.astype(str))
        _rw = _rw[_rw.genome_id.astype(str).isin(_co)]
        _mt = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
        _rw["serovar"] = _rw.genome_id.astype(str).map(
            _mt.set_index(_mt.columns[0]).serovar)
        _ex = _rw[_rw.sign == "="].copy()
        _ex["t"] = np.round(np.log2(_ex.v.astype(float)))
        _kt = _ex[_ex.serovar == "Kentucky"]
        _kh = _ex[(_ex.serovar != "Kentucky") & _ex.serovar.notna()]
        check("HR them: chloramphenicol, Kentucky dinh o muc 2 con tap huan luyen dinh o muc 3",
              [int((_kt.t == 2).sum()), len(_kt), float(_kt.t.mode().iloc[0]),
               float(_kh.t.mode().iloc[0]), round(float((_kh.t == 2).mean()), 3)],
              [196, 231, 2.0, 3.0, 0.211])

# Soat do tin cua so cai: con so trong Phuong phap phai khop voi so cai hien tai.
_SC = ROOT / "results/du_doan_tat_ca.csv"
if _SC.exists():
    _D89 = pd.read_csv(_SC)
    _R89 = _D89[_D89.outcome.isin(["dat", "truot"])].copy()
    _R89["dung"] = (_R89.outcome == "dat").astype(int)
    _ch89 = []
    for _lo, _hi in [(0, 50), (50, 60), (60, 70), (70, 80), (80, 101)]:
        _b = _R89[(_R89.confidence >= _lo) & (_R89.confidence < _hi)]
        if len(_b):
            _ch89.append(round(100 * _b.dung.mean() - _b.confidence.mean(), 1))
    # Tong so pin lai de biet khi no doi; con DANG thi kiem theo cau truc, khoi phai sua moi dot.
    check("so cai: tong phep thu va so sai",
          [len(_R89), int((_R89.outcome == "truot").sum())], [993, 311])
    check("so cai: trong MOI bang do tin, thuc te VUOT tuyen bo",
          [len(_ch89), bool(all(_c > 0 for _c in _ch89))], [5, True])
    _som = ["HG", "HH", "HI", "HJ", "HK", "HL", "HM", "HN", "HO", "HP", "HQ"]
    _sau = ["HR", "HS", "HT", "HU", "HV", "HY", "HZ", "HAA", "HAB", "HAC", "HAD", "HAF"]
    _o = []
    for _g in [_som, _sau]:
        _X = _R89[_R89["round"].isin(_g)]
        _h = _X[_X.confidence > 55]
        _o += [len(_X), round(float(_X.confidence.mean()), 1),
               round(100 * float(_X.dung.mean()), 1),
               round(100 * float(_h.dung.mean()) - float(_h.confidence.mean()), 1)]
    check("so cai: dot som qua tu tin, dot sau da hieu chuan lai",
          [_o[0], _o[1], _o[2], _o[3], _o[4], bool(_o[6] > _o[5]), bool(_o[7] > 0)],
          [53, 62.3, 47.2, -21.0, 67, True, True])

# Ban nop ghep: moi hinh va bang phai duoc nhac den trong than bai, va cac tep nguon phai co du.
_BN = ROOT / "results/ban_thao_2_mic"
if (_BN / "BAN_NOP_GHEP_EN.md").exists():
    _s90 = (_BN / "BAN_NOP_GHEP_EN.md").read_text(encoding="utf-8")
    _can = ["Figure 1", "Figure 2", "Figure 3", "Figure 4", "Figure 5", "Figure 6", "Figure 7",
            "Figure 8", "Table 1", "Table 2", "Table 3"]
    check("ban nop ghep: moi hinh va bang deu duoc nhac den",
          [len(_can), sorted(_x for _x in _can if _x not in _s90)], [11, []])
    _muc = ["## Abstract", "## Importance", "## Introduction", "## Results", "## Discussion",
            "## Limitations", "## Materials and Methods", "## Data availability",
            "## Figure and table legends"]
    check("ban nop ghep: du chin muc, dung thu tu tap chi",
          [len(_muc), sorted(_x for _x in _muc if _x not in _s90),
           bool(all(_s90.index(_muc[_i]) < _s90.index(_muc[_i + 1])
                    for _i in range(len(_muc) - 1)))], [9, [], True])
    _tep = ["hinh_1.png", "hinh_2.png", "hinh_3.png", "hinh_4.png", "hinh_5.png", "hinh_6.png",
            "bang_1.csv", "bang_2.csv", "hinh_1_data.csv", "hinh_2_data.csv", "hinh_3_data.csv",
            "hinh_4_data.csv", "hinh_5_data.csv", "hinh_6_data.csv", "hinh_7.png",
            "hinh_7_data.csv", "hinh_8.png", "hinh_8_data.csv", "bang_3.csv"]
    check("ban nop ghep: du tep hinh, bang va bang so lieu kem theo",
          sorted(_x for _x in _tep if not (_BN / _x).exists()), [])
    _pdf = [f"hinh_{_i}.pdf" for _i in range(1, 9)]
    check("ban nop ghep: du tam ban vector PDF cho tam hinh",
          [len(_pdf), sorted(_x for _x in _pdf if not (_BN / _x).exists())], [8, []])

# Bang 3 (14/12/2026): muoi serovar moi, nhan dung, tu dot HAP (nhanh tuyen tinh) va HAG (nhanh chia doi).
if (ROOT / "results/ban_thao_2_mic/bang_3.csv").exists():
    _B3 = pd.read_csv(ROOT / "results/ban_thao_2_mic/bang_3.csv").set_index("serovar")
    _t3 = _B3.loc["all ten"]
    check("bang 3: tong muoi serovar",
          [int(_t3.genomes), int(_t3.cells), float(_t3.coverage_pipeline), float(_t3.coverage_split),
           int(_t3.resistant), int(_t3.missed_pipeline), int(_t3.missed_split),
           float(_t3.confident_pipeline), float(_t3.confident_split)],
          [2120, 82, 0.927, 0.876, 2172, 70, 81, 0.683, 0.831])
    _ty3 = _B3.loc["Typhimurium"]
    check("bang 3: Typhimurium, va pipeline phu cao hon chia doi o ca muoi serovar",
          [float(_ty3.coverage_pipeline), float(_ty3.coverage_split), int(_ty3.resistant),
           int((_B3.drop(index=["all ten"]).iloc[:10].coverage_pipeline >
                _B3.drop(index=["all ten"]).iloc[:10].coverage_split).sum())],
          [0.937, 0.795, 1508, 10])

# Dot HAR (14/12/2026): diem van hanh cua phep ghep tren muoi serovar moi, co allele cua HAL.
_HR81 = ROOT / "results/mic_diem_van_hanh_ngoai_20270222/har_theo_ca.csv"
if _HR81.exists():
    _T81 = pd.read_csv(_HR81, dtype={"genome_id": str})
    _A81 = [0.05, 0.10, 0.20, 0.30, 0.40]
    for _a in _A81:
        _T81[f"chac_{_a:.2f}"] = _T81[f"chac_{_a:.2f}"].astype(str) == "True"
    _L81 = pd.read_csv(ROOT / "results/mic_ghep_ngoai_20270222/hal_theo_bo_gen.csv",
                       dtype={"genome_id": str})
    _J81 = _T81.merge(_L81[["tap", "nhom", "thuoc", "genome_id", "mang_allele", "chac_R"]],
                      on=["tap", "nhom", "thuoc", "genome_id"])
    check("HAR cong: alpha 0,10 trung chac_R cua HAL",
          [len(_J81), int((_J81["chac_0.10"] == (_J81.chac_R == 1)).sum())], [20684, 20684])
    _M81 = _J81[_J81.tap == "moi"]
    _K81 = _M81[_M81.khang == 1]
    _v81 = []
    for _a in _A81:
        _c = f"chac_{_a:.2f}"
        _v81 += [int(_K81[_c].sum()), int((_K81[_c] & (_K81.mang_allele == 0)).sum())]
    check("HAR: bo sot duong ong va phep ghep o nam muc alpha, serovar moi", _v81,
          [66, 39, 70, 41, 73, 42, 158, 43, 629, 43])
    check("HAR: quy tac, va goi chac cua phep ghep o 0,20 va 0,40",
          [int((_K81.mang_allele == 0).sum()), round(float((_M81.mang_allele == 0).mean()), 4),
           round(float((_M81["chac_0.20"] & (_M81.mang_allele == 0)).mean()), 4),
           round(float((_M81["chac_0.40"] & (_M81.mang_allele == 0)).mean()), 4)],
          [49, 0.8456, 0.7584, 0.7969])

# Dot HAQ (14/12/2026): duong cong diem van hanh theo alpha, cohort, nhan dung.
_HQ = ROOT / "results/mic_diem_van_hanh_20270222"
if (_HQ / "haq_theo_ca_1.csv").exists():
    _Q82 = pd.concat([pd.read_csv(_HQ / f"haq_theo_ca_{i}.csv", dtype={"genome_id": str})
                      for i in (1, 2, 3)], ignore_index=True)
    _A82 = [0.05, 0.10, 0.20, 0.30, 0.40]
    for _a in _A82:
        _Q82[f"chac_{_a:.2f}"] = _Q82[f"chac_{_a:.2f}"].astype(str) == "True"
    _H82 = pd.read_csv(ROOT / "results/mic_bay_thuoc_20270222/hao_theo_ca.csv", dtype={"genome": str})
    _J82 = _Q82.merge(_H82, left_on=["thuoc", "genome_id"], right_on=["thuoc", "genome"])
    _K82 = _J82[_J82.khang_x == 1]
    check("HAQ cong: alpha 0,10 trung HAO tung loi goi",
          [len(_J82), int((_J82["chac_0.10"] == _J82.chac_trong_so).sum())], [11563, 11563])
    _bs82, _ch82 = [], []
    for _a in _A82:
        _c = f"chac_{_a:.2f}"
        _bs82 += [int(_K82[_c].sum()), int((_K82[_c] & (_K82.mang == 0)).sum())]
        _ch82 += [int(_J82[_c].sum()), int((_J82[_c] & (_J82.mang == 0)).sum())]
    check("HAQ: bo sot duong ong va phep ghep o nam muc alpha", _bs82,
          [15, 12, 19, 13, 22, 16, 52, 16, 62, 17])
    check("HAQ: so loi goi chac duong ong va phep ghep o nam muc alpha", _ch82,
          [7294, 7291, 8780, 8763, 9956, 9938, 10270, 10220, 10404, 10345])
    _F82 = pd.read_csv(ROOT / "results/ban_thao_2_mic/hinh_8_data.csv")
    check("hinh 8: mot diem quy tac, nam diem moi duong, phep ghep o 0,40 giu 97% loi goi quy tac",
          [len(_F82), int((_F82.cach == "pipeline alone").sum()),
           round(float(_F82[(_F82.cach == "rule and pipeline") & (_F82.alpha == 0.4)].chac.iloc[0] /
                       _F82[_F82.cach == "allele catalogue rule"].chac.iloc[0]), 2)],
          [11, 5, 0.97])

# Dot HAP (14/12/2026): mang mot lop an trong duong ong, muoi serovar moi, nhan dung.
_HP = ROOT / "results/mic_mlp_xac_nhan_20270222"
if (_HP / "hap_ngoai_A.csv").exists():
    _P83 = pd.concat([pd.read_csv(_HP / f"hap_ngoai_{x}.csv", dtype={"genome_id": str})
                      for x in "ABC"], ignore_index=True)
    for _c in ["chac_lin", "chac_mlp"]:
        _P83[_c] = _P83[_c].astype(str) == "True"
    _CN83 = ["amoxicillin/clavulanic acid", "cefoxitin", "chloramphenicol", "ciprofloxacin",
             "gentamicin", "nalidixic acid", "sulfisoxazole"]
    _M83 = _P83[(_P83.tap == "moi") & _P83.thuoc.isin(_CN83)]
    _K83 = _M83[_M83.khang == 1]
    _nT83 = _K83[_K83.nhom != "Typhimurium"]
    _nS83 = _K83[_K83.thuoc != "sulfisoxazole"]
    check("HAP: ca khang, bo sot tuyen tinh va mang, ngoai Typhimurium, bo sulfisoxazole",
          [len(_K83), int(_K83.chac_lin.sum()), int(_K83.chac_mlp.sum()),
           len(_nT83), int(_nT83.chac_lin.sum()), int(_nT83.chac_mlp.sum()),
           int(_nS83.chac_lin.sum()), int(_nS83.chac_mlp.sum())],
          [2172, 70, 69, 664, 48, 46, 49, 51])
    check("HAP: goi chac tuyen tinh va mang tren serovar moi",
          [round(float(_M83.chac_lin.mean()), 4), round(float(_M83.chac_mlp.mean()), 4)],
          [0.6826, 0.7115])
    _E83 = _P83[(_P83.tap == "moi") & (_P83.kind == 0)]
    _o83 = _E83.groupby(["nhom", "thuoc"]).agg(n=("phu_lin", "size"), a=("phu_lin", "mean"),
                                                b=("phu_mlp", "mean")).reset_index()
    _o83 = _o83[_o83.n >= 20]
    check("HAP: do phu theo o (82 o)", [len(_o83), round(float(_o83.a.mean()), 4),
                                         round(float(_o83.b.mean()), 4)], [82, 0.9275, 0.9204])
    _L83 = pd.concat([pd.read_csv(_HP / f"hap_loso_{i}.csv", dtype={"genome_id": str})
                      for i in range(1, 5)], ignore_index=True)
    for _c in ["chac_lin", "chac_mlp"]:
        _L83[_c] = _L83[_c].astype(str) == "True"
    _H83 = pd.read_csv(ROOT / "results/mic_bay_thuoc_20270222/hao_theo_ca.csv", dtype={"genome": str})
    _J83 = _L83.merge(_H83, left_on=["thuoc", "genome_id"], right_on=["thuoc", "genome"])
    _KJ = _J83[_J83.khang_x == 1]
    check("HAP khung phu: tuyen tinh trung HAO tung loi goi; mang bo sot, goi chac, ghep",
          [len(_J83), int((_J83.chac_lin == _J83.chac_trong_so).sum()), int(_KJ.chac_mlp.sum()),
           round(float(_J83.chac_mlp.mean()), 4), int((_KJ.chac_mlp & (_KJ.mang == 0)).sum())],
          [11563, 11563, 18, 0.7679, 14])
    _LH83 = pd.read_csv(ROOT / "results/mic_ghep_ngoai_20270222/hal_theo_bo_gen.csv", dtype={"genome_id": str})
    _G83 = _P83.merge(_LH83[["tap", "nhom", "thuoc", "genome_id", "mang_allele"]],
                      on=["tap", "nhom", "thuoc", "genome_id"])
    _G83 = _G83[_G83.tap == "moi"]
    _GK83 = _G83[_G83.khang == 1]
    check("HAP ghep voi quy tac allele cua HAL tren serovar moi: tuyen tinh va mang",
          [int((_GK83.chac_lin & (_GK83.mang_allele == 0)).sum()),
           round(float((_G83.chac_lin & (_G83.mang_allele == 0)).mean()), 4),
           int((_GK83.chac_mlp & (_GK83.mang_allele == 0)).sum()),
           round(float((_G83.chac_mlp & (_G83.mang_allele == 0)).mean()), 4)],
          [41, 0.6804, 43, 0.7095])

# Dot HAO (14/12/2026): bay thuoc, nhan khang DUNG (chan phai >R/2 la khang), danh muc allele.
_HO7 = ROOT / "results/mic_bay_thuoc_20270222/hao_theo_ca.csv"
if _HO7.exists():
    import importlib.util as _iu84                              # noqa: E402
    _sp84 = _iu84.spec_from_file_location("hahk84", ROOT / "code/gr1_mic/hah_kha_thi.py")
    _K84m = _iu84.module_from_spec(_sp84)
    _sp84.loader.exec_module(_K84m)
    import chay_hc as _Hc84                                     # noqa: E402
    _L84, _, _X84, _ = _Hc84.load()
    _L84 = _L84[_L84.genome_id.isin(_X84.index)]
    _TH84 = list(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                             index_col=0).index)
    _tk84, _te84 = 0, 0
    for _ab, (_sm, _rm) in _Hc84.CLSI.items():
        if _ab not in _TH84:
            continue
        _d = _L84[_L84.antibiotic == _ab].drop_duplicates("genome_id")
        _k = np.where(np.isin(_d.sign, ["<=", "<"]), 1, np.where(np.isin(_d.sign, [">", ">="]), 2, 0))
        _y = _K84m.nhan_khang(_d.t.values, _k, _rm, "kiem_duyet").astype(bool)
        _tk84 += int(_y.sum())
        _te84 += int((_y & (_k == 0)).sum())
    check("nhan dung: 868 ca khang tren bay thuoc, 173 doc chinh xac, 80,1% bi loai",
          [_tk84, _te84, round(1 - _te84 / _tk84, 3)], [868, 173, 0.801])
    _D84 = pd.read_csv(_HO7, dtype={"genome": str})
    _D84["qt"] = _D84.mang == 0
    _D84["gh"] = _D84.chac_trong_so & _D84.qt
    _K84 = _D84[_D84.khang == 1]
    check("HAO: so cap, ca khang, quy tac, duong ong, phep ghep (loi goi chac va bo sot)",
          [len(_D84), len(_K84), int(_D84.qt.sum()), int(_K84.qt.sum()),
           int(_D84.chac_trong_so.sum()), int(_K84.chac_trong_so.sum()),
           int(_D84.gh.sum()), int(_K84.gh.sum())],
          [11563, 868, 10618, 30, 8780, 19, 8763, 13])
    check("HAO: ti le cua phep ghep va gia moi ca so voi quy tac",
          [round(float(_D84.gh.mean()), 4), round(float(_K84.gh.mean()), 4),
           int(round((10618 - 8780) / (30 - 19)))], [0.7578, 0.015, 167])
    _m84, _t84 = _K84[_K84.mang == 1], _K84[_K84.mang == 0]
    check("HAO4: co che, mang 838 thieu 30, ti so 60,5",
          [len(_m84), len(_t84), round(float(_m84.chac_trong_so.mean()), 4),
           round(float(_t84.chac_trong_so.mean()), 4),
           round(float(_t84.chac_trong_so.mean() / _m84.chac_trong_so.mean()), 1)],
          [838, 30, 0.0072, 0.4333, 60.5])
    _tr84 = []
    for _ab, _d in _D84.groupby("thuoc"):
        _kk = _d.khang == 1
        _tr84.append(bool(int((_d.gh & _kk).sum()) <= int((_d.chac_trong_so & _kk).sum())
                          and float(_d.chac_trong_so.mean() - _d.gh.mean()) <= 0.02))
    check("HAO3: phep ghep troi o ca bay thuoc", [len(_tr84), sum(_tr84)], [7, 7])
    _nam84 = _K84[_K84.thuoc.isin(["amoxicillin/clavulanic acid", "chloramphenicol", "ciprofloxacin",
                                   "nalidixic acid", "gentamicin"])]
    check("HAO nhat quan: nam thuoc nhan khong doi khop HAJ, HAK",
          [int(_nam84.chac_trong_so.sum()), int(_nam84.gh.sum())], [12, 7])

# Dot HAJ va HAK (14/12/2026): lam lai HAE, HAF, quy tac gene bang danh muc ALLELE dung,
# va ghep quy tac voi duong ong. Ban do FAM_DRUG da bi du an dinh chinh tu 08/12.
_HJ = ROOT / "results/mic_sua_danh_muc_20270221"
if (_HJ / "hae_theo_ca_allele.csv").exists():
    import importlib.util as _iu85                              # noqa: E402
    _sp85 = _iu85.spec_from_file_location("haj85", ROOT / "code/gr1_mic/haj_co_che_allele.py")
    _A85 = _iu85.module_from_spec(_sp85)
    _sp85.loader.exec_module(_A85)
    _C85 = _A85.co_che()
    _E85 = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv",
                       dtype={"genome": str})
    _E85["moi"] = [int(_C85.loc[_g, _t]) for _g, _t in zip(_E85.genome, _E85.thuoc)]
    _K85 = _E85[(_E85.nhanh == "co_trong_so") & (_E85.khang == 1)]
    check("HAJ: phan nhom lai bang danh muc allele, 631 ca khang thanh 607 mang 24 thieu",
          [len(_K85), int((_K85.moi == 1).sum()), int((_K85.moi == 0).sum()),
           int(((_K85.mang_co_che == 0) & (_K85.moi == 1)).sum()),
           int(((_K85.mang_co_che == 1) & (_K85.moi == 0)).sum())], [631, 607, 24, 23, 1])
    _g85 = _K85[(_K85.thuoc == "gentamicin") & (_K85.mang_co_che == 0) & (_K85.moi == 1)]
    check("HAJ: 22 ca gentamicin xep nham (va 1 ca amox clav), 17 la Saintpaul",
          [len(_g85), int((_g85.cham == "Saintpaul").sum()),
           int(((_K85.mang_co_che == 0) & (_K85.moi == 1)
                & (_K85.thuoc == "amoxicillin/clavulanic acid")).sum())], [22, 17, 1])
    _r85 = []
    for _nh in ["nen", "co_trong_so"]:
        _k = _E85[(_E85.nhanh == _nh) & (_E85.khang == 1)]
        _r85 += [round(float(_k[_k.moi == 1].bo_sot.mean()), 4),
                 round(float(_k[_k.moi == 0].bo_sot.mean()), 4)]
    check("HAJ1 toi HAJ3: bo sot nhom mang va thieu, nhanh nen roi co trong so",
          _r85, [0.0346, 0.375, 0.0099, 0.3333])
    _Q85 = pd.read_csv(_HJ / "quy_tac_gene_allele_theo_thuoc.csv")
    _n85, _nk85 = int(_Q85.n.sum()), int(_Q85.n_khang.sum())
    _nc85, _nb85 = int(_Q85.n_chac.sum()), int(_Q85.n_bo_sot.sum())
    check("HAJ4 va HAJ5: quy tac gene theo danh muc allele",
          [_n85, _nk85, _nc85, _nb85, round(_nc85 / _n85, 4), round(_nb85 / _nk85, 4)],
          [9999, 631, 9285, 24, 0.9286, 0.038])
    _W85 = _E85[_E85.nhanh == "co_trong_so"]
    _dc85 = _nc85 - int(_W85.goi_chac_nhay.sum())
    _db85 = _nb85 - int(_W85[_W85.khang == 1].bo_sot.sum())
    check("HAJ4: duong ong so voi quy tac dung, quy ra so ca",
          [_dc85, _db85, int(round(_dc85 / _db85))], [1782, 10, 178])
    _gh85 = _W85.goi_chac_nhay & (_W85.moi == 0)
    check("HAK: ghep quy tac voi duong ong, loi goi chac va bo sot",
          [int(_gh85.sum()), round(float(_gh85.mean()), 4),
           int((_gh85 & (_W85.khang == 1)).sum()),
           round(float((_gh85 & (_W85.khang == 1)).sum() / _nk85), 4),
           int(_W85.goi_chac_nhay.sum()) - int(_gh85.sum())], [7486, 0.7487, 8, 0.0127, 17])
    _th85 = []
    for _ab, _d in _W85.groupby("thuoc"):
        _kk = _d.khang == 1
        _g = _d.goi_chac_nhay & (_d.moi == 0)
        _th85.append(bool(int((_g & _kk).sum()) <= int((_d.goi_chac_nhay & _kk).sum())
                          and float(_d.goi_chac_nhay.mean() - _g.mean()) <= 0.02))
    check("HAK3: phep ghep troi duong ong mot minh o ca sau thuoc", [len(_th85), sum(_th85)], [6, 6])
    _H7 = pd.read_csv(ROOT / "results/ban_thao_2_mic/hinh_7_data.csv").set_index("cach")
    _gn85 = _E85[_E85.nhanh == "nen"]
    _gg85 = _gn85.goi_chac_nhay & (_gn85.moi == 0)
    check("hinh 7: nam diem, bay thuoc, nhan dung",
          [len(_H7), round(float(_H7.loc["rule and pipeline, baseline objective", "bo_sot"]), 4),
           round(float(_H7.loc["rule and pipeline, class-weighted objective", "bo_sot"]), 4),
           round(float(_H7.loc["allele catalogue rule", "chac"]), 4)],
          [5, 0.0161, 0.015, 0.9183])
    check("HAK tren sau thuoc nhan cu (giu de doi chieu): phep ghep voi nhanh nen",
          round(float((_gg85 & (_gn85.khang == 1)).sum() / _nk85), 4), 0.0143)
    _dg85 = []
    for _c, _d in _W85.groupby("cham"):
        _kk = _d.khang == 1
        _g = _d.goi_chac_nhay & (_d.moi == 0)
        _dg85.append((_c, int((_d.goi_chac_nhay & _kk).sum()), int((_g & _kk).sum()),
                      round(float(_d.goi_chac_nhay.mean() - _g.mean()), 4)))
    check("HAK theo dong: troi o ca tam dong, mat lon nhat 0,0132 loi goi chac",
          [len(_dg85), sum(1 for _x in _dg85 if _x[2] <= _x[1] and _x[3] <= 0.02),
           max(_x[3] for _x in _dg85),
           [(_x[0], _x[1], _x[2]) for _x in _dg85 if _x[2] < _x[1]]],
          [8, 8, 0.0132, [("Anatum", 3, 0), ("Montevideo", 1, 0), ("Newport", 3, 1)]])
    _G85 = pd.read_csv(_HJ / "haf_theo_bo_gene_allele.csv", dtype={"genome": str})
    _w86 = _G85[_G85.nhanh == "co_trong_so"]
    check("HAK tren fold bo hai dong: phia bo sot giam mot nua",
          [round(float(_w86.ti_le_bo_sot.mean()), 4),
           round(float((_w86.ti_le_bo_sot * (_w86.moi == 0)).mean()), 4)], [0.0289, 0.0138])
    _w85 = _G85[_G85.nhanh == "co_trong_so"]
    _sp = _w85[_w85.serovar == "Saintpaul"]
    _ot = _w85[_w85.serovar != "Saintpaul"]
    check("HAJ6 va tang Saintpaul tren du lieu bo hai dong",
          [round(float(_ot[_ot.moi == 0].ti_le_bo_sot.mean()), 4),
           round(float(_ot[_ot.moi == 1].ti_le_bo_sot.mean()), 4),
           int((_ot.moi == 0).sum()), int((_sp.moi == 0).sum()), int((_sp.moi == 1).sum())],
          [0.5714, 0.0185, 11, 13, 98])

# Dot HAF (14/12/2026): hieu ung "thieu co che" co song qua phan tang theo dong khong. CO.
_HAF = ROOT / "results/mic_phan_tang_co_che_20270220/haf_theo_bo_gene.csv"
if _HAF.exists():
    _G88 = pd.read_csv(_HAF)
    _W88 = _G88[_G88.nhanh == "co_trong_so"]
    check("HAF: don vi la BO GENE, moi bo cham o 6 hoac 7 fold",
          [len(_W88), _W88.serovar.nunique(), _W88.thuoc.nunique(),
           int(_W88.so_fold.min()), int(_W88.so_fold.max()),
           round(float(_W88.mang_co_che.mean()), 4)], [631, 8, 6, 6, 7, 0.9271])

    def _tb88(_d, _mc):
        _x = _d[_d.mang_co_che == _mc].ti_le_bo_sot
        return round(float(_x.mean()), 4) if len(_x) else float("nan")
    _S88 = _W88[_W88.serovar == "Saintpaul"]
    _R88 = _W88[_W88.serovar != "Saintpaul"]
    check("HAF1, HAF2 va HAF3: huong song o CA HAI tang",
          [_tb88(_W88, 0), _tb88(_W88, 1), _tb88(_S88, 0), _tb88(_S88, 1),
           _tb88(_R88, 0), _tb88(_R88, 1)],
          [0.2174, 0.0141, 0.0591, 0.0105, 0.4874, 0.0147])
    check("HAF6: ti so trong Saintpaul NHO HON ti so bay dong kia",
          [round(_tb88(_S88, 0) / _tb88(_S88, 1), 2),
           round(_tb88(_R88, 0) / _tb88(_R88, 1), 2)], [5.63, 33.16])
    _du88 = [_c for _c, _d in _W88.groupby("serovar")
             if (_d.mang_co_che == 0).sum() >= 3 and (_d.mang_co_che == 1).sum() >= 3]
    check("HAF4 va HAF5 khong phai phep thu: chi 2 dong du ca hai nhom, nguong doi 4",
          [sorted(_du88), len(_du88)], [["Heidelberg", "Saintpaul"], 2])

# Dot HAE (14/12/2026): ca bo sot la ca THIEU co che hay ca CO co che ma bi bo qua.
# Quy tac rong BAN (14 ca bo sot, can 20), nen KHONG co dong nao vao so cai. Day la MO TA.
_HAE = ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv"
if _HAE.exists():
    _E91 = pd.read_csv(_HAE)
    check("HAE: so thuoc, so dong, va sulfisoxazole bi loai vi khong co ca khang",
          [_E91.thuoc.nunique(), len(_E91), bool("sulfisoxazole" not in set(_E91.thuoc))],
          [6, 19998, True])
    _r91 = {}
    for _nh in ["nen", "co_trong_so"]:
        _K91 = _E91[(_E91.nhanh == _nh) & (_E91.khang == 1)]
        _km = _K91[_K91.mang_co_che == 1]
        _kt = _K91[_K91.mang_co_che == 0]
        _r91[_nh] = (len(_K91), int(_K91.bo_sot.sum()), len(_km), int(_km.bo_sot.sum()),
                     len(_kt), int(_kt.bo_sot.sum()))
    check("HAE: nhanh NEN, ca khang va bo sot theo nhom mang hay thieu co che",
          list(_r91["nen"]), [631, 30, 585, 20, 46, 10])
    check("HAE: nhanh CO TRONG SO, cung the. Quy tac rong ban vi 14 < 20",
          list(_r91["co_trong_so"]), [631, 14, 585, 5, 46, 9])
    check("HAE: ti le bo sot hai nhom, hai nhanh, va ti so nguy co",
          [round(20 / 585, 4), round(10 / 46, 4), round(5 / 585, 4), round(9 / 46, 4),
           round((10 / 46) / (20 / 585), 1), round((9 / 46) / (5 / 585), 1)],
          [0.0342, 0.2174, 0.0085, 0.1957, 6.4, 22.9])
    # Nhanh doi chung theo THUC HANH CHUAN: goi chac nhay khi khong mang ho gene cua thuoc.
    _QT91 = ROOT / "results/mic_co_che_bo_sot_20270219/quy_tac_gene_theo_thuoc.csv"
    if _QT91.exists():
        _Q91 = pd.read_csv(_QT91)
        _n91, _nk91 = int(_Q91.n.sum()), int(_Q91.n_khang.sum())
        _nc91, _nb91 = int(_Q91.n_chac.sum()), int(_Q91.n_bo_sot.sum())
        check("quy tac gene: dam quyet va bo sot, gop sau thuoc",
              [_n91, _nk91, _nc91, _nb91,
               round(_nc91 / _n91, 4), round(_nb91 / _nk91, 4)],
              [9999, 631, 9034, 46, 0.9035, 0.0729])
        _W91 = _E91[_E91.nhanh == "co_trong_so"]
        _K91 = _W91[_W91.khang == 1]
        _dc91 = _nc91 / _n91 - float(_W91.goi_chac_nhay.mean())
        _db91 = _nb91 / _nk91 - float(_K91.bo_sot.mean())
        check("quy tac gene so voi duong ong: danh doi quy ra so ca that",
              [int(round(_dc91 * _n91)), int(round(_db91 * _nk91)),
               int(round(_dc91 * _n91 / (_db91 * _nk91)))], [1531, 32, 48])

    _bs91 = _E91[(_E91.nhanh == "co_trong_so") & _E91.bo_sot]
    _H6 = ROOT / "results/ban_thao_2_mic/hinh_6_data.csv"
    if _H6.exists():
        _D6 = pd.read_csv(_H6).set_index("nhom")
        check("hinh 6: bay thuoc, nhan dung, danh muc allele; hai nhom va muc giam tuong doi",
              [len(_D6), int(_D6.loc["mechanism present", "n"]),
               int(_D6.loc["mechanism absent", "n"]),
               int(round(100 * (1 - _D6.loc["mechanism present", "bo_sot_co_trong_so"]
                                / _D6.loc["mechanism present", "bo_sot_nen"]))),
               int(round(100 * (1 - _D6.loc["mechanism absent", "bo_sot_co_trong_so"]
                                / _D6.loc["mechanism absent", "bo_sot_nen"])))],
              [2, 838, 30, 71, 7])
    check("HAE: trong 14 ca bo sot con lai, bao nhieu ca THIEU co che",
          [len(_bs91), int((1 - _bs91.mang_co_che).sum())], [14, 9])

# Vi du dung thu (bang 2): duong ong khuyen nghi tren hai dong giu lai.
_VD = ROOT / "results/ban_thao_2_mic/vi_du_dung_thu.csv"
if _VD.exists():
    _V92 = pd.read_csv(_VD)
    check("bang 2: tong so bo gene, va so bo gene moi o",
          [len(_V92), int((_V92.drug == "chloramphenicol").sum()),
           int((_V92.drug == "nalidixic acid").sum())], [208, 80, 128])
    _c92 = _V92[_V92.drug == "chloramphenicol"].outcome.value_counts()
    check("bang 2: chloramphenicol voi Newport KHONG sai mot ca nao",
          [int(_c92.get("confident, correct", 0)), int(_c92.get("flagged, correct", 0)),
           int(_c92.get("MISSED", 0))], [45, 35, 0])
    _n92 = _V92[_V92.drug == "nalidixic acid"].outcome.value_counts()
    check("bang 2: nalidixic voi Infantis bo sot DUNG MOT ca",
          [int(_n92.get("confident, correct", 0)), int(_n92.get("flagged, correct", 0)),
           int(_n92.get("MISSED", 0))], [118, 9, 1])
    _m92 = _V92[_V92.outcome == "MISSED"]
    check("bang 2: ca bi bo sot KHONG mang gyrA, con ca bi gan co thi CO",
          [int(len(_m92)), bool("gyrA" not in str(_m92.genes.iloc[0])),
           bool(_V92[(_V92.drug == "nalidixic acid")
                     & (_V92.outcome == "flagged, correct")].genes
                .str.contains("gyrA").all())], [1, True, True])
    _QR92 = ROOT / "results/seqgraph_data/external_qrdr.csv"
    if _QR92.exists():
        _Q92 = pd.read_csv(_QR92).rename(columns={"Unnamed: 0": "genome_id"})
        _Q92["genome_id"] = _Q92.genome_id.astype(str)
        _g92 = _Q92[_Q92.genome_id == str(_m92.genome.iloc[0])]
        check("bang 2: ca bi bo sot con la HOANG DAI o ca bon vi tri QRDR",
              [len(_g92), float(_g92.any_QRDR_mut.iloc[0])], [1, 0.0])

# Chot truoc: dem that xem bao nhieu cai da duoc sua, va chi trong vong cung MIC.
import glob as _gl86                                           # noqa: E402
_sua86 = sorted(_f for _f in _gl86.glob(str(ROOT / "results/*/PREREGISTRATION_*.md"))
                if "## S\u1eeda" in pathlib.Path(_f).read_text(encoding="utf-8", errors="ignore"))
_mic86 = [_f for _f in _sua86 if "\\mic_" in _f or "/mic_" in _f]
check("chot truoc: so cai co muc Sua, va so cai do thuoc vong cung MIC",
      [len(_sua86), len(_mic86),
       sorted(pathlib.Path(_f).stem for _f in _mic86)],
      [5, 1, ["PREREGISTRATION_HAF"]])

# Doan he TAM serovar la LUA CHON cua dot truoc, khong phai BV-BRC het du lieu.
_FT = ROOT / "code/seqgraph_pipeline/external_fetch.py"
if _FT.exists():
    _f87 = _FT.read_text(encoding="utf-8", errors="ignore")
    import re as _re87                                          # noqa: E402
    _sv87 = _re87.search(r"SEROVARS\s*=\s*\[(.*?)\]", _f87, _re87.S)
    _pe87 = _re87.search(r"PER\s*=\s*(\d+)", _f87)
    check("doan he: kich ban lay du lieu ghi CUNG tam serovar va chan moi serovar o 350",
          [len(_re87.findall(r'"([A-Za-z]+)"', _sv87.group(1))) if _sv87 else -1,
           int(_pe87.group(1)) if _pe87 else -1], [8, 350])
    import chay_hc as _Hc87                                     # noqa: E402
    _lab87, _, _X87, _sv87b = _Hc87.load()
    _g87 = _lab87[_lab87.genome_id.isin(_X87.index)].drop_duplicates("genome_id")
    _c87 = _g87.genome_id.map(_sv87b).value_counts()
    _R87 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
    _L87 = _R87[(_R87.evidence == "Laboratory Method") & (_R87.measurement_unit == "mg/L")]
    _s87 = pd.Series({_x: _sv87b.get(_x) for _x in set(_L87.genome_id)}).value_counts()
    check("doan he: TRUOC khi loc ma tran gene, hai serovar cham tran 350 cua kich ban lay",
          [int(_s87.max()), int((_s87 >= 345).sum()), int(_s87.sum())], [350, 2, 1718])
    check("doan he: SAU khi loc, serovar lon nhat 342 va tong 1677",
          [int(_c87.max()), int(_c87.sum()), len(_c87)], [342, 1677, 8])

# Quy tac chon muoi thuoc: HAI bo loc, va chung tai lap DUNG bo muoi thuoc cua bai.
import chay_hc as _Hc93                                        # noqa: E402
_L93, _, _X93, _S93 = _Hc93.load()
_L93 = _L93[_L93.genome_id.isin(_X93.index)].copy()
_L93["serovar"] = _L93.genome_id.map(_S93)
_TH93 = set(pd.read_csv(ROOT / "results/mic_phu_hop_20270128/hi_theo_thuoc.csv",
                        index_col=0).index)
_b1, _b2 = [], []
for _a93, _g93 in _L93.groupby("antibiotic"):
    _g93 = _g93.drop_duplicates("genome_id")
    if _g93.genome_id.nunique() < 300 or _g93.v.nunique() < 4:
        continue
    _b1.append(_a93)
    _e93 = _g93[_g93.sign == "="]
    _bs93 = _e93.groupby("serovar").size()
    if len(_e93) >= 100 and _e93.t.nunique() >= 3 and int((_bs93 >= 20).sum()) >= 5:
        _b2.append(_a93)
check("chon thuoc: tong so thuoc, qua loc mot, qua loc hai, va KHOP voi bo thuoc cua bai",
      [_L93.antibiotic.nunique(), len(_b1), len(_b2), set(_b2) == _TH93], [25, 14, 10, True])
check("chon thuoc: bon thuoc qua loc mot ma truot loc hai",
      sorted(set(_b1) - set(_b2)),
      ["ampicillin", "ceftriaxone", "tetracycline", "trimethoprim/sulfamethoxazole"])

# Dot HAD (14/12/2026): khuyen nghi "nua trong so can bang" tren fold MOI, 107 o.
_HAD = ROOT / "results/mic_do_manh_trong_so_20270218"
if (_HAD / "had_theo_o.csv").exists():
    from scipy.stats import spearmanr as _sr94                 # noqa: E402
    _D94 = pd.read_csv(_HAD / "had_theo_o.csv")
    _xau94 = _D94[_D94.vd > 0.50].set_index(["thuoc", "cham"]).index.unique()
    _G94 = _D94.set_index(["thuoc", "cham"]).drop(index=_xau94, errors="ignore").reset_index()
    check("HAD: so thuoc, so o chay duoc, so o bi bo, so o con lai, so he so",
          [_D94.thuoc.nunique(), len(_D94.groupby(["thuoc", "cham"])), len(_xau94),
           len(_G94.groupby(["thuoc", "cham"])), int(_D94.ts.nunique())], [5, 115, 8, 107, 5])

    def _gop94(d, c, w):
        return float((d[c] * d[w]).sum() / d[w].sum())
    _T94 = pd.DataFrame([dict(ts=_ts, rong=_gop94(_d, "rong", "n_te"),
                              chac=_gop94(_d, "chac", "n_te"),
                              bo_sot=_gop94(_d, "bo_sot", "n_khang"))
                         for _ts, _d in _G94.groupby("ts")]).set_index("ts")
    _T94["ti_so"] = _T94.rong / _T94.rong.loc[0.0]
    check("HAD nhat quan: bo sot nen tren fold moi sat voi fold cu (0,1131)",
          round(float(_T94.bo_sot.loc[0.0]), 4), 0.1162)
    check("HAD1 TRUOT: nua trong so KHONG cho cung ti le bo sot",
          [round(float(_T94.bo_sot.loc[0.5]), 4), round(float(_T94.bo_sot.loc[1.0]), 4),
           round(float(_T94.bo_sot.loc[0.5] - _T94.bo_sot.loc[1.0]), 4)],
          [0.0401, 0.0285, 0.0116])
    _b94, _c94 = _T94.bo_sot.loc[0.0], _T94.chac.loc[0.0]
    _g94 = [abs((_c94 - _T94.chac.loc[_t]) / (_b94 - _T94.bo_sot.loc[_t]))
            for _t in [0.5, 1.0, 1.5, 2.0]]
    _r94 = [float(_T94.ti_so.loc[_t]) for _t in [0.5, 1.0, 1.5, 2.0]]
    check("HAD2 va HAD3: nua trong so gan nhu khong noi tap, va re hon",
          [round(_r94[0], 4), round(_r94[1], 4), round(_g94[0], 4), round(_g94[1], 4)],
          [0.9993, 1.0657, 0.1281, 0.1594])
    check("HAD4, HAD5 va HAD6: gia tang don dieu, xep hang hoan hao, ti le dau cuoi",
          [[round(_v, 4) for _v in _g94],
           bool(all(_g94[_i] < _g94[_i + 1] for _i in range(3))),
           round(float(_sr94(_r94, _g94).statistic), 3),
           round(_g94[3] / _g94[0], 2)],
          [[0.1281, 0.1594, 0.7801, 2.0674], True, 1.0, 16.13])

# Quet he so trong so lop (14/12/2026, mo ta chu khong chot truoc): can bang la MUC SAN.
_QT = ROOT / "results/mic_quet_trong_so_20270217/quet_gop.csv"
if _QT.exists():
    from scipy.stats import pearsonr as _pr95                 # noqa: E402
    from scipy.stats import spearmanr as _sr95                # noqa: E402
    _T95 = pd.read_csv(_QT).set_index("ts")
    check("QUET: nua trong so can bang cho DUNG cung ti le bo sot voi can bang day du",
          [round(float(_T95.bo_sot.loc[0.0]), 4), round(float(_T95.bo_sot.loc[0.5]), 4),
           round(float(_T95.bo_sot.loc[1.0]), 4)], [0.1131, 0.0269, 0.0269])
    check("QUET: nhung noi tap it hon gan muoi lan va mat it loi goi chac hon",
          [round(float(_T95.ti_so_rong.loc[0.5]), 4), round(float(_T95.ti_so_rong.loc[1.0]), 4),
           round(float(_T95.chac.loc[0.5]), 4), round(float(_T95.chac.loc[1.0]), 4)],
          [1.0153, 1.1434, 0.8752, 0.8693])
    _b95, _c95 = _T95.bo_sot.loc[0.0], _T95.chac.loc[0.0]
    _rw95 = np.array([float(_T95.ti_so_rong.loc[_t]) for _t in [0.5, 1.0, 1.5, 2.0]])
    _gw95 = np.array([abs((_c95 - _T95.chac.loc[_t]) / (_b95 - _T95.bo_sot.loc[_t]))
                      for _t in [0.5, 1.0, 1.5, 2.0]])
    check("QUET: gia moi don vi o bon he so, va gia o 0,5 THAP HON o 1,0",
          [[round(float(_v), 4) for _v in _gw95], bool(_gw95[0] < _gw95[1])],
          [[0.1285, 0.1964, 0.7797, 2.2615], True])
    check("QUET: quan he be rong voi gia dung CA BEN TRONG mot phep chua, xep hang hoan hao",
          [round(float(_sr95(_rw95, _gw95).statistic), 3),
           round(float(_pr95(_rw95, _gw95).statistic), 3),
           round(float(np.polyfit(_rw95, _gw95, 1)[0]), 3)], [1.0, 0.977, 4.103])
    _Q95 = pd.read_csv(ROOT / "results/mic_quet_trong_so_20270217/quet_theo_o.csv")
    _xau95 = _Q95[_Q95.vd > 0.50].set_index(["thuoc", "cham"]).index.unique()
    _G95 = _Q95.set_index(["thuoc", "cham"]).drop(index=_xau95, errors="ignore")
    check("QUET: chi bay thuoc cua bai co diem gay, va so o con lai sau chan nghiem",
          [_Q95.thuoc.nunique(), len(_Q95.groupby(["thuoc", "cham"])),
           len(_G95.groupby(level=[0, 1])), int(_Q95.ts.nunique())], [5, 23, 22, 5])

# Dot HAC (14/12/2026): thu lai hai gia thuyet hau nghiem tren fold MOI, bo HAI serovar mot luc.
_HAC = ROOT / "results/mic_bo_hai_dong_20270217"
if (_HAC / "hac_theo_o.csv").exists():
    from scipy.stats import spearmanr as _sp96                 # noqa: E402
    _F96 = pd.read_csv(_HAC / "hac_theo_o.csv")
    _bo96 = (_F96[["vd_A", "vd_C", "vd_D"]] > 0.50).any(axis=1)
    _G96 = _F96[~_bo96]
    check("HAC: so o chay duoc, so bi chan nghiem bo, so con lai, so thuoc, so cap serovar",
          [len(_F96), int(_bo96.sum()), len(_G96), _F96.thuoc.nunique(), _F96.cham.nunique()],
          [278, 20, 258, 10, 28])

    def _rho96(c, y="hut_phu"):
        _m = _G96[c].notna() & _G96[y].notna()
        return round(float(_sp96(_G96[c][_m], _G96[y][_m]).statistic), 3)
    check("HAC1 va HAC2: do tan TRONG dong va GIUA dong, deu voi so muc",
          [_rho96("tan_trong", "rong_D"), _rho96("tan_giua", "rong_D")], [0.588, 0.577])
    check("HAC3 va HAC4: ti le muc hiem, dai luong CAN nhan, VUOT nguong 0,30",
          [_rho96("hiem_nhan"), bool(_rho96("hiem_nhan") >= 0.30)], [0.336, True])
    check("HAC5: ca NAM dai luong chua gan nhan van duoi 0,30 tren fold moi",
          [_rho96("nghi_ngo"), _rho96("kc_gene"), _rho96("lech_tam"), _rho96("gene_la"),
           _rho96("auc_mien"),
           round(max(abs(_rho96(_c)) for _c in
                     ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]), 3)],
          [-0.282, 0.239, -0.143, 0.069, -0.024, 0.282])
    _p96 = _G96.phu_A.values
    _v96 = float(np.var(_p96, ddof=1))
    _s96 = float(np.mean(_p96 * (1 - _p96) / _G96.n_te.values))
    check("HAC6: tran nhieu tren fold moi cao hon han dot HR",
          round(float(np.sqrt((_v96 - _s96) / _v96)), 3), 0.969)

    # Quy tac nhat quan, va LOI SO SANH ma no bat duoc: phai gop CUNG KIEU voi dot HR.
    _R96 = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    check("HAC nhat quan: cung cach gop KHONG trong so khong loc, HAC gan bang HR",
          [round(float(_F96.phu_A.mean()), 4), round(float(_R96.phu_hep.mean()), 4)],
          [0.8581, 0.8579])
    check("HAC nhat quan: cung cach gop CO trong so khong loc, HAC THAP HON HR dung huong",
          [round(float((_F96.phu_A * _F96.n_te).sum() / _F96.n_te.sum()), 4),
           round(float((_R96.phu_hep * _R96.n_te).sum() / _R96.n_te.sum()), 4)],
          [0.8629, 0.8686])

    # HAC2 dat tren giay nhung chenh la nhieu: bootstrap phai trum so khong.
    _a96 = _G96.dropna(subset=["tan_trong", "tan_giua", "rong_D"])
    _rng96 = np.random.default_rng(7)
    _d96 = []
    for _ in range(4000):
        _i = _rng96.integers(0, len(_a96), len(_a96))
        _d96.append(_sp96(_a96.tan_trong.values[_i], _a96.rong_D.values[_i]).statistic
                    - _sp96(_a96.tan_giua.values[_i], _a96.rong_D.values[_i]).statistic)
    _d96 = np.array(_d96)
    check("HAC2: chenh TRONG tru GIUA la nhieu, khoang bootstrap trum so khong",
          [round(float(np.quantile(_d96, 0.025)), 3), round(float(np.quantile(_d96, 0.975)), 3),
           round(float((_d96 > 0).mean()), 3),
           round(float(_sp96(_a96.tan_trong, _a96.tan_giua).statistic), 2)],
          [-0.079, 0.104, 0.573, 0.66])

# Truy ra con so 0,0032 cua ciprofloxacin: do lech he thong dung hai bac, khong phai mo hinh sup.
import chay_hc as _Hc97                                        # noqa: E402
import chay_hi as _Hi97                                        # noqa: E402
import mo_hinh_thu_tu as _TT97                                 # noqa: E402
_L97, _, _X97, _S97 = _Hc97.load()
_L97 = _L97[_L97.genome_id.isin(_X97.index)].copy()
_lab97 = _L97[_L97.antibiotic == "ciprofloxacin"].drop_duplicates("genome_id").reset_index(drop=True)
_Xc = _X97.loc[_lab97.genome_id].values
_tc, _sc = _lab97.t.values, _lab97.sign.values
_kc = np.where(np.isin(_sc, ["<=", "<"]), 1, np.where(np.isin(_sc, [">", ">="]), 2, 0))
_lvc = _Hi97.luoi(_tc, _kc)
_jc = np.searchsorted(_lvc, _tc)
_sec = _lab97.genome_id.map(_S97).values
_md97, _ob97 = [], []
for _ch in sorted(set(_sec)):
    _te = (_sec == _ch) & (_kc == 0)
    _itr = np.flatnonzero(_sec != _ch)
    if _te.sum() < 20 or len(_itr) < 120 or len(np.unique(_jc[_itr])) < 2:
        continue
    _th, _be = _TT97.fit(_Xc[_itr], _jc[_itr], _kc[_itr], len(_lvc), lam=1.0)
    _, _mo, _ = _TT97.predict_grid(_th, _be, _Xc[np.flatnonzero(_te)], _lvc)
    _md97.append(_mo)
    _ob97.append(_tc[_te])
_md97 = np.concatenate(_md97)
_ob97 = np.concatenate(_ob97)
_d97 = np.abs(_md97 - _ob97)
check("ciprofloxacin: noi dung sai tu MOT len HAI bac thi 0,003 thanh 0,899",
      [len(_md97), round(float((_d97 <= 1).mean()), 4), round(float((_d97 <= 2).mean()), 4),
       round(float((_d97 <= 3).mean()), 4), round(float(_d97.mean()), 2),
       float(np.median(_d97))],
      [317, 0.0032, 0.8991, 0.9369, 2.22, 2.0])
_CDC = ROOT / "results/mic_do_dong_thuan_20270212/chan_doan_lech_cip.csv"
if _CDC.exists():
    _C97 = pd.read_csv(_CDC).set_index("thuoc")
    check("DOI CHUNG nalidixic: cung nhom thuoc, KHONG bi chan trai, nen khong lech",
          [round(float(_C97.loc["nalidixic acid", "trong_1"]), 4),
           float(_C97.loc["nalidixic acid", "lech_trung_vi"]),
           round(float(_C97.loc["nalidixic acid", "ti_le_kiem_duyet_trai"]), 4),
           float(_C97.loc["nalidixic acid", "du_doan_pho_bien"]),
           float(_C97.loc["nalidixic acid", "quan_sat_pho_bien"])],
          [0.9879, 0.0, 0.0, 2.0, 2.0])
    check("bang chan doan cip khop voi phep tinh lai doc lap o tren",
          [int(_C97.loc["ciprofloxacin", "n"]),
           round(float(_C97.loc["ciprofloxacin", "trong_1"]), 4),
           round(float(_C97.loc["ciprofloxacin", "trong_2"]), 4)], [317, 0.0032, 0.8991])
check("ciprofloxacin: du doan dồn o day bang, quan sat nam hai buoc tren",
      [int((_md97 == -7.0).sum()), int((_ob97 == -5.0).sum()),
       round(float((_kc == 1).mean()), 3)], [308, 283, 0.801])

# Dot bien diem QRDR: co that va rat manh, nhung qua hiem de lam dac trung.
_QR = ROOT / "results/seqgraph_data/external_qrdr.csv"
if _QR.exists():
    from scipy.stats import fisher_exact as _fe97, mannwhitneyu as _mw97   # noqa: E402
    _Q97 = pd.read_csv(_QR).rename(columns={"Unnamed: 0": "genome_id"})
    _Q97["genome_id"] = _Q97.genome_id.astype(str)
    _Q97 = _Q97.dropna(subset=["any_QRDR_mut"]).set_index("genome_id")
    _mu = _lab97.genome_id.astype(str).map(_Q97.any_QRDR_mut)
    _cx97 = _kc == 0
    _a97 = _jc[_cx97 & (_mu == 0).values]
    _b97 = _jc[_cx97 & (_mu == 1).values]
    check("QRDR o cip: mang dot bien cao hon bao nhieu bac, va hiem the nao",
          [int(_mu.notna().sum()), int((_mu == 1).sum()),
           round(float(_b97.mean() - _a97.mean()), 2),
           round(float(np.log10(_mw97(_b97, _a97, alternative="greater").pvalue)), 1)],
          [1503, 16, 2.43, -28.6])
    _l98 = _L97[_L97.antibiotic == "nalidixic acid"].drop_duplicates("genome_id").reset_index(
        drop=True)
    _k98 = np.where(np.isin(_l98.sign, ["<=", "<"]), 1,
                    np.where(np.isin(_l98.sign, [">", ">="]), 2, 0))
    _m98 = _l98.genome_id.astype(str).map(_Q97.any_QRDR_mut)
    _hw, _mt = (_m98 == 0).values, (_m98 == 1).values
    check("QRDR o nalidixic: gan het ban ghi mang dot bien tran phai",
          [int((_k98[_mt] == 2).sum()), int(_mt.sum()),
           int((_k98[_hw] == 2).sum()), int(_hw.sum())], [14, 16, 2, 1487])

# Luan diem trung tam: be rong du bao gia. Quan he theo DO LON vung, theo XEP HANG thi khong.
from scipy.stats import pearsonr as _pr99                      # noqa: E402
from scipy.stats import spearmanr as _sr99                     # noqa: E402
_tis = np.array([1.011, 1.067, 1.247, 1.922])
_gia = np.array([0.053, 0.027, 0.237, 0.677])
check("luan diem trung tam: theo DO LON thi chat, theo XEP HANG thi mot cho dao",
      [round(float(_pr99(_tis, _gia).statistic), 3), round(float(_pr99(_tis, _gia).pvalue), 3),
       round(float(_sr99(_tis, _gia).statistic), 3),
       round(float(_sr99(_tis, _gia).pvalue), 3)],
      [0.993, 0.007, 0.800, 0.200])
_rbo = [round(float(_pr99(np.delete(_tis, _i), np.delete(_gia, _i)).statistic), 3)
        for _i in range(4)]
check("luan diem trung tam: bo tung diem mot, r van tu 0,942 tro len",
      [_rbo, round(min(_rbo), 3)], [[0.993, 0.999, 0.996, 0.942], 0.942])
_b99, _a99 = np.polyfit(_tis, _gia, 1)
check("luan diem trung tam: do doc, va gia du bao khi ti so bang 1 (khong noi gi)",
      [round(float(_b99), 3), round(float(_a99), 3), round(float(_b99 + _a99), 3)],
      [0.712, -0.686, 0.027])
_H5 = ROOT / "results/ban_thao_2_mic/hinh_5_data.csv"
if _H5.exists():
    _D5 = pd.read_csv(_H5)
    _A5 = _D5[_D5.bang == "A"]
    _B5 = _D5[_D5.bang == "B"]
    check("hinh 5 bang A ve dung bon phep chua, bang B ve dung bon he so trong so",
          [len(_D5), len(_A5), len(_B5),
           [round(float(v), 3) for v in _A5.ti_so_be_rong],
           [round(float(v), 3) for v in _A5.gia_moi_don_vi],
           [round(float(v), 3) for v in _B5.ti_so_be_rong],
           [round(float(v), 3) for v in _B5.gia_moi_don_vi]],
          [8, 4, 4, [1.011, 1.067, 1.247, 1.922], [0.053, 0.027, 0.237, 0.677],
           [1.015, 1.143, 1.262, 1.567], [0.128, 0.196, 0.78, 2.262]])
check("luan diem trung tam: hai cai re nhat cach nhau bao nhieu tren truc be rong",
      [round(float(100 * (_tis[1] - _tis[0]) / _tis[0]), 1),
       round(float(_gia[0] / _gia[1]), 2)], [5.5, 1.96])

# Nguon goc phep do: bo loc cua ban thao thu hai co loai het dia khuech tan khong. Co.
_RAW99 = ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv"
if _RAW99.exists():
    _R99 = pd.read_csv(_RAW99, dtype=str)
    _L99 = _R99[(_R99.evidence == "Laboratory Method") & (_R99.measurement_unit == "mg/L")]
    _pp = _L99.laboratory_typing_method.fillna("(trong)").value_counts()
    check("bo loc mg/L loai HET dia khuech tan va thach pha loang",
          [len(_L99), int(_pp.get("Broth dilution", 0)), int(_pp.get("MIC", 0)),
           int(_pp.get("Disk diffusion", 0)), int(_pp.get("Agar dilution", 0))],
          [29123, 29109, 14, 0, 0])

# Bieu dien HOC DUOC: GraphSAGE tren do thi hai phia, so voi ma tran 30 ho tren cung 7 thuoc.
_GN99 = ROOT / "results/transfer_bipartite_gnn.csv"
_RB99 = ROOT / "results/transfer_model_robustness.csv"
if _GN99.exists() and _RB99.exists():
    _G99 = pd.read_csv(_GN99)
    _B99 = pd.read_csv(_RB99)
    _B99 = _B99[(_B99.rep == "family_multihot") & _B99.drug.isin(_G99.drug)]
    _mg = _G99.set_index("drug")[["acc", "f1"]]
    _mb = _B99.groupby("drug")[["acc", "f1"]].mean()
    check("GNN huan luyen THUA ma tran 30 ho tren cung 7 thuoc",
          [len(_mg), round(float(_mg.acc.mean()), 4), round(float(_mg.f1.mean()), 4),
           round(float(_mb.acc.mean()), 4), round(float(_mb.f1.mean()), 4),
           int((_mb.f1 > _mg.f1.reindex(_mb.index)).sum())],
          [7, 0.8696, 0.5186, 0.9324, 0.7236, 5])

# So sanh k-mer voi ma tran 30 ho gene (tu giai doan truoc), nay duoc ban thao thu hai trich.
_KM = ROOT / "results/loso_kmer_vs_mechanism.csv"
if _KM.exists():
    _K99 = pd.read_csv(_KM)
    _rc = _K99[_K99["mode"] == "random_cv"].groupby("rep").auc.mean()
    _ls = _K99[_K99["mode"] == "loso"].groupby("rep")[["auc", "bacc"]].mean()
    check("k-mer so voi ma tran gene, CHIA NGAU NHIEN: k-mer HON",
          [round(float(_rc["kmer_reffree"]), 4), round(float(_rc["mechanism_family"]), 4)],
          [0.9678, 0.9482])
    check("k-mer so voi ma tran gene, BO MOT SEROVAR: k-mer KEM (dao chieu)",
          [round(float(_ls.loc["kmer_reffree", "auc"]), 4),
           round(float(_ls.loc["mechanism_family", "auc"]), 4),
           round(float(_ls.loc["kmer_reffree", "bacc"]), 4),
           round(float(_ls.loc["mechanism_family", "bacc"]), 4)],
          [0.9004, 0.9261, 0.7929, 0.8365])
    _p99 = (_K99[_K99["mode"] == "loso"]
            .pivot_table(index=["drug", "held_serovar"], columns="rep", values="bacc").dropna())
    check("k-mer so voi ma tran gene: so o va so o ma ma tran gene hon",
          [len(_p99), int((_p99.mechanism_family > _p99.kmer_reffree).sum())], [61, 28])

# Dot HAB (14/12/2026): tang cuong gradient. Khong manh hon DEU, nhung no sua lai tieu chi.
_HAB = ROOT / "results/mic_tang_cuong_20270216"
if (_HAB / "hab_theo_o.csv").exists():
    _F97 = pd.read_csv(_HAB / "hab_theo_o.csv")
    _D97 = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                       index_col=0)
    _a97 = (_F97.EA_A * _F97.n_te).groupby(_F97.thuoc).sum() / _F97.groupby("thuoc").n_te.sum()
    check("HAB nhat quan KHONG loc: nhanh A khop phep kiem suc khoe",
          round(float((_a97 - _D97.EA.reindex(_a97.index)).abs().max()), 4), 0.0)
    check("HAB may co that su chay: so vong trung binh va so o dung it nhat mot cay",
          [round(float(_F97.so_vong_B.mean()), 1), int((_F97.so_vong_B > 0).sum()), len(_F97)],
          [170.1, 72, 74])

    def _u97(c, w):
        g = _F97[_F97[c].notna()]
        return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")
    check("HAB KHONG loc: bo sot va ti le dam quyet, hai nhanh",
          [round(_u97("bo_sot_A", "n_khang"), 4), round(_u97("bo_sot_B", "n_khang"), 4),
           round(_u97("chac_A", "n_te_all"), 4), round(_u97("chac_B", "n_te_all"), 4)],
          [0.1080, 0.0540, 0.8577, 0.8549])
    check("HAB gia moi don vi bo sot giam duoc (dung nhi sau trong so can bang)",
          round(abs((_u97("chac_B", "n_te_all") - _u97("chac_A", "n_te_all"))
                    / (_u97("bo_sot_B", "n_khang") - _u97("bo_sot_A", "n_khang"))), 3), 0.053)

    _vd97 = (_F97[[c for c in _F97.columns if c.startswith(("vd1_", "vd2_"))]] > 0.50).any(axis=1)
    _G97 = _F97[~_vd97]

    def _g97(c, w):
        g = _G97[_G97[c].notna() & _G97[w].notna()]
        return (g[c] * g[w]).groupby(g.thuoc).sum() / g.groupby("thuoc")[w].sum()
    _llA, _llB = _g97("ll_A", "n_te_all"), _g97("ll_B", "n_te_all")
    _roA, _roB = _g97("rong_A", "n_te"), _g97("rong_B", "n_te")
    check("HAB1: so thuoc log hop ly tot len (can 6, nen TRUOT), va trung binh hai nhanh",
          [int((_llB > _llA).sum()), len(_llA), round(float(_llA.mean()), 4),
           round(float(_llB.mean()), 4)], [4, 10, -1.0003, -0.9944])
    check("HAB5: ti le be rong B chia A, tuc tang cuong KHONG noi tap",
          round(float(_roB.mean() / _roA.mean()), 3), 1.011)
    _T97 = pd.DataFrame({"ll_A": _llA, "ll_B": _llB,
                         "phu_A": _g97("phu_A", "n_te"), "phu_B": _g97("phu_B", "n_te"),
                         "bs_A": _g97("bo_sot_A", "n_khang"), "bs_B": _g97("bo_sot_B", "n_khang")})
    check("HAB chloramphenicol: log hop ly, do phu, bo sot, truoc va sau",
          [round(float(_T97.loc["chloramphenicol", "ll_A"]), 4),
           round(float(_T97.loc["chloramphenicol", "ll_B"]), 4),
           round(float(_T97.loc["chloramphenicol", "phu_A"]), 4),
           round(float(_T97.loc["chloramphenicol", "phu_B"]), 4),
           round(float(_T97.loc["chloramphenicol", "bs_A"]), 4),
           round(float(_T97.loc["chloramphenicol", "bs_B"]), 4)],
          [-0.8942, -0.8158, 0.8261, 0.9124, 0.5625, 0.0469])
    _bsk = _F97[_F97.bo_sot_B.notna()]
    _bsk = (_bsk.bo_sot_B * _bsk.n_khang).groupby(_bsk.thuoc).sum() / _bsk.groupby("thuoc").n_khang.sum()
    check("HAB3: bac thang tren ban KHONG LOC, nalidixic tru gentamicin",
          round(float(_bsk["nalidixic acid"] - _bsk["gentamicin"]), 4), 0.9765)

    # them sau chot truoc: co chon duoc cho de bat tang cuong khong. Khong.
    from scipy.stats import spearmanr as _sp98                  # noqa: E402
    _F97["_loi"] = _F97.ll_B - _F97.ll_A
    _F97["_loi_tr"] = _F97.ll_tr_B - _F97.ll_tr_A
    check("HAB them: so o co loi tren tap giu lai, va loi trung binh",
          [int((_F97._loi > 0).sum()), len(_F97), round(float(_F97._loi.mean()), 4)],
          [32, 74, 0.0067])
    check("HAB them: hai tin hieu de chon deu KHONG doan duoc loi that",
          [round(float(_sp98(_F97._loi_tr, _F97._loi).statistic), 3),
           round(float(_sp98(_F97.so_vong_B, _F97._loi).statistic), 3)], [-0.083, -0.125])
    check("HAB them: siet nguong theo loi huan luyen lam TE DI chu khong tot len",
          [round(float(np.where(_F97._loi_tr > 0.02, _F97._loi, 0).mean()), 4),
           round(float(np.where(_F97._loi_tr > 0.10, _F97._loi, 0).mean()), 4)],
          [0.0068, 0.0020])
    _dung, _n98 = 0, 0
    for _ab98, _d98 in _F97.groupby("thuoc"):
        for _i98 in _d98.index:
            _k98 = _d98.drop(_i98)
            _dung += int((_k98._loi.mean() > 0) == (_d98.loc[_i98, "_loi"] > 0))
            _n98 += 1
    check("HAB them: chon theo thuoc bang bo-mot-o THUA quy tac khong bao gio bat",
          [_dung, _n98, round(_dung / _n98, 3), round(float((_F97._loi <= 0).mean()), 3)],
          [41, 74, 0.554, 0.568])

# Dot HAA (14/12/2026): bo gia dinh ti le odds cung KHONG cho mo hinh manh hon.
_HAA = ROOT / "results/mic_bo_ti_le_odds_20270215"
if (_HAA / "haa_theo_o.csv").exists():
    _F96 = pd.read_csv(_HAA / "haa_theo_o.csv")
    _D96 = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                       index_col=0)
    _a96 = (_F96.EA_A * _F96.n_te).groupby(_F96.thuoc).sum() / _F96.groupby("thuoc").n_te.sum()
    _b96 = (_F96.EA_B * _F96.n_te).groupby(_F96.thuoc).sum() / _F96.groupby("thuoc").n_te.sum()
    check("HAA nhat quan KHONG loc: nhanh A khop phep kiem suc khoe tren moi thuoc",
          round(float((_a96 - _D96.EA.reindex(_a96.index)).abs().max()), 4), 0.0)
    _n96 = _D96.n.reindex(_a96.index)
    check("HAA do dong thuan gop theo ca: A roi B (B YEU HON HAN)",
          [round(float((_a96 * _n96).sum() / _n96.sum()), 4),
           round(float((_b96 * _n96).sum() / _n96.sum()), 4)], [0.9428, 0.7935])
    check("HAA1: so thuoc nhanh moi nang duoc do dong thuan (can 6, nen TRUOT)",
          [int((_b96 > _a96).sum()), len(_a96)], [2, 10])

    def _u96(c, w):
        g = _F96[_F96[c].notna()]
        return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else float("nan")
    check("HAA KHONG loc: bo sot, ti le dam quyet, so muc, hai nhanh",
          [round(_u96("bo_sot_A", "n_khang"), 4), round(_u96("bo_sot_B", "n_khang"), 4),
           round(_u96("chac_A", "n_te_all"), 4), round(_u96("chac_B", "n_te_all"), 4),
           round(_u96("rong_A", "n_te"), 3), round(_u96("rong_B", "n_te"), 3)],
          [0.1080, 0.0331, 0.8577, 0.8070, 2.107, 4.050])
    _gia = abs((_u96("chac_B", "n_te_all") - _u96("chac_A", "n_te_all"))
               / (_u96("bo_sot_B", "n_khang") - _u96("bo_sot_A", "n_khang")))
    check("HAA gia moi don vi bo sot giam duoc (dat nhat trong ba phep chua)",
          round(_gia, 3), 0.677)
    _vd96 = (_F96[[c for c in _F96.columns if c.startswith(("vd1_", "vd2_"))]] > 0.50)
    check("HAA chan nghiem: tong so o bi bo, va so o bo vi tap HAI PHIA cua nhanh moi vo dung",
          [int(_vd96.any(axis=1).sum()), int(_vd96.vd2_B.sum()), len(_F96)], [21, 19, 74])

# Dot HY (14/12/2026): giai thua hai nhan hai. Su tach roi la BAT DOI XUNG.
_HY = ROOT / "results/mic_giai_thua_20270211"
if (_HY / "hy_theo_o.csv").exists():
    _F94 = pd.read_csv(_HY / "hy_theo_o.csv")
    _vd94 = (_F94[[f"vd_{n}" for n in ["00", "01", "10", "11"]]] > 0.50).any(axis=1)
    _ch94 = (_F94[[f"chac_{n}" for n in ["00", "01", "10", "11"]]] < 0.50).any(axis=1)
    _G94 = _F94[~(_vd94 | _ch94)]

    def _g94(c, w):
        gg = _G94[_G94[c].notna() & _G94[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    _T94 = pd.DataFrame(index=pd.Index(sorted(_G94.thuoc.unique())))
    for n in ["00", "01", "10", "11"]:
        _T94[f"phu_{n}"] = _g94(f"phu_{n}", "n_te")
        _T94[f"bo_sot_{n}"] = _g94(f"bo_sot_{n}", "n_khang")
        _T94[f"chac_{n}"] = _g94(f"chac_{n}", "n_te_all")
    _T94["n_khang"] = _G94.groupby("thuoc").n_khang.sum()
    _mp94 = _T94[[f"phu_{n}" for n in ["00", "01", "10", "11"]]].notna().all(axis=1)
    _mb94 = (_T94[[f"bo_sot_{n}" for n in ["00", "01", "10", "11"]]].notna().all(axis=1)
             & (_T94.n_khang >= 20))
    _P94, _B94 = _T94[_mp94], _T94[_mb94]
    check("HY so thuoc du do phu va du bo sot",
          [int(_mp94.sum()), int(_mb94.sum())], [7, 5])
    check("HY bon nhanh: do phu 00 01 10 11",
          [round(float(_P94[f"phu_{n}"].mean()), 4) for n in ["00", "01", "10", "11"]],
          [0.8433, 0.8421, 0.9170, 0.9192])
    check("HY bon nhanh: bo sot 00 01 10 11",
          [round(float(_B94[f"bo_sot_{n}"].mean()), 4) for n in ["00", "01", "10", "11"]],
          [0.3308, 0.0377, 0.1469, 0.0283])
    check("HY tac dong chinh DONG len do phu, va tac dong CHEO cua LOP len do phu",
          [round(float(((_P94.phu_10 + _P94.phu_11) / 2
                        - (_P94.phu_00 + _P94.phu_01) / 2).mean()), 4),
           round(float(((_P94.phu_01 + _P94.phu_11) / 2
                        - (_P94.phu_00 + _P94.phu_10) / 2).mean()), 4)], [0.0754, 0.0005])
    check("HY tac dong chinh LOP len bo sot, tac dong CHEO cua DONG, va tuong tac",
          [round(float(((_B94.bo_sot_01 + _B94.bo_sot_11) / 2
                        - (_B94.bo_sot_00 + _B94.bo_sot_10) / 2).mean()), 4),
           round(float(((_B94.bo_sot_10 + _B94.bo_sot_11) / 2
                        - (_B94.bo_sot_00 + _B94.bo_sot_01) / 2).mean()), 4),
           round(float(((_B94.bo_sot_11 - _B94.bo_sot_10)
                        - (_B94.bo_sot_01 - _B94.bo_sot_00)).mean()), 4)],
          [-0.2059, -0.0967, 0.1746])
    _dd = float((_B94.bo_sot_10 - _B94.bo_sot_00).mean())
    _dc = float((_B94.chac_10 - _B94.chac_00).mean())
    _ld = float((_B94.bo_sot_01 - _B94.bo_sot_00).mean())
    _lc = float((_B94.chac_01 - _B94.chac_00).mean())
    check("HY gia moi don vi bo sot giam duoc: hieu chuan, ham muc tieu, va ti le giua hai",
          [round(abs(_dc / _dd), 3), round(abs(_lc / _ld), 3),
           round(abs(_dc / _dd) / abs(_lc / _ld), 1)], [0.237, 0.027, 8.7])
    # quy tac doc: lech voi dot HS la do TIEU CHI NHAN O, khong phai cai dat
    _S94 = pd.read_csv(ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_o.csv")
    _J94 = (_F94.set_index(["thuoc", "cham"])[["bo_sot_01", "n_khang"]]
            .join(_S94.set_index(["thuoc", "cham"])[["bo_sot_B", "n_khang"]],
                  lsuffix="_Y", rsuffix="_S", how="inner"))
    _m94 = _J94.bo_sot_01.notna() & _J94.bo_sot_B.notna()
    check("HY cau dau bai: do phu, bo sot, dam quyet, so muc, tu nhanh 00 sang nhanh 11",
          [round(float(_P94.phu_00.mean()), 4), round(float(_P94.phu_11.mean()), 4),
           round(float(_B94.bo_sot_00.mean()), 4), round(float(_B94.bo_sot_11.mean()), 4),
           round(float(_B94.chac_00.mean()), 4), round(float(_B94.chac_11.mean()), 4)],
          [0.8433, 0.9192, 0.3308, 0.0283, 0.9279, 0.8744])
    check("HY cau dau bai: so thuoc dat muc danh nghia, nhanh 00 roi nhanh 11",
          [int((_P94.phu_00 >= 0.90).sum()), int((_P94.phu_11 >= 0.90).sum()), len(_P94)],
          [1, 6, 7])
    check("HY quy tac doc: tren o CHUNG voi dot HS, lech bo sot va lech n_khang",
          [int(_m94.sum()), round(float((_J94.bo_sot_01 - _J94.bo_sot_B)[_m94].abs().max()), 6),
           int((_J94.n_khang_Y - _J94.n_khang_S)[_m94].abs().max())], [23, 0.0, 0])

# Dot HZ (14/12/2026): lam giau dac trung KHONG cho mo hinh manh hon, nen khong tra loi duoc.
_HZ = ROOT / "results/mic_dac_trung_giau_20270213"
if (_HZ / "hz_theo_o.csv").exists():
    _F95 = pd.read_csv(_HZ / "hz_theo_o.csv")
    _D95 = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                       index_col=0)
    _eaA = (_F95.EA_A * _F95.n_te).groupby(_F95.thuoc).sum() / _F95.groupby("thuoc").n_te.sum()
    _eaB = (_F95.EA_B * _F95.n_te).groupby(_F95.thuoc).sum() / _F95.groupby("thuoc").n_te.sum()
    check("HZ nhat quan KHONG loc: nhanh A khop phep kiem suc khoe tren moi thuoc",
          round(float((_eaA - _D95.EA.reindex(_eaA.index)).abs().max()), 4), 0.0)
    _n95 = _D95.n.reindex(_eaA.index)
    check("HZ do dong thuan gop theo ca: nhanh A roi nhanh B (B TE HON)",
          [round(float((_eaA * _n95).sum() / _n95.sum()), 4),
           round(float((_eaB * _n95).sum() / _n95.sum()), 4)], [0.9428, 0.9261])
    check("HZ1: so thuoc nhanh giau nang duoc do dong thuan (can 6, nen TRUOT)",
          [int((_eaB > _eaA).sum()), len(_eaA)], [2, 10])
    _vd95 = (_F95[[c for c in _F95.columns if c.startswith(("vd1_", "vd2_"))]] > 0.50).any(axis=1)
    check("HZ chan nghiem suy bien: so o bi bo", int(_vd95.sum()), 3)

# Dot HV (14/12/2026): nhieu dong khong mua duoc do phu, no mua duoc su huu dung.
_HV = ROOT / "results/mic_bao_nhieu_dong_20270210"
if (_HV / "hv_theo_o.csv").exists():
    _F93 = pd.read_csv(_HV / "hv_theo_o.csv")
    check("HV so o, so thuoc, so serovar, va cac muc k",
          [len(_F93), int(_F93.thuoc.nunique()), int(_F93.cham.nunique()),
           sorted(int(x) for x in _F93.k.unique())], [617, 10, 8, [2, 3, 4, 5, 7]])
    _vd93 = (_F93[["vd_A", "vd_C", "vd_D"]] > 0.50).any(axis=1)
    check("HV chan nghiem suy bien: tong so o bi bo, so o bo o k=2 va o k=7",
          [int(_vd93.sum()), int(_vd93[_F93.k == 2].sum()), int(_vd93[_F93.k == 7].sum())],
          [120, 40, 2])
    # quy tac doc: nguong co hoa vo dung vi tap hieu chuan qua nho khong? Khong o nao duoi 19 diem.
    check("HV quy tac doc: so o co duoi 19 diem hieu chuan, va trung vi n_hc o k=2",
          [int((_F93.n_hc < 19).sum()), int(_F93[_F93.k == 2].n_hc.median())], [0, 311])

    def _k93(c):
        gg = _F93[_F93[c].notna()]
        return (gg[c] * gg.n_te).groupby(gg.k).sum() / gg.groupby("k").n_te.sum()
    _p93, _v93, _r93 = _k93("phu_D"), _k93("vd_D"), _k93("rong_D")
    check("HV khong loc: do phu cua nhanh tot nhat o k = 2 roi 7 (gan nhu phang)",
          [round(float(_p93[2]), 4), round(float(_p93[7]), 4)], [0.9581, 0.9356])
    check("HV khong loc: ti le tap vo dung theo k, GIAM DON DIEU qua ca nam muc",
          [round(float(_v93[k]), 4) for k in [2, 3, 4, 5, 7]],
          [0.3748, 0.3027, 0.1448, 0.1290, 0.0733])
    check("HV khong loc: ti le vo dung co giam don dieu that khong",
          bool(all(_v93[a] > _v93[b] for a, b in zip([2, 3, 4, 5], [3, 4, 5, 7]))), True)
    check("HV khong loc: so muc trung binh cua nhanh tot nhat o k = 2 roi 7",
          [round(float(_r93[2]), 4), round(float(_r93[7]), 4)], [4.1346, 2.6790])
    _s93 = _F93[_F93.thuoc == "streptomycin"]
    _sp = (_s93.phu_D * _s93.n_te).groupby(_s93.k).sum() / _s93.groupby("k").n_te.sum()
    _sv = (_s93.vd_D * _s93.n_te).groupby(_s93.k).sum() / _s93.groupby("k").n_te.sum()
    check("HV streptomycin, vi du cuc doan: do phu va ti le vo dung o k = 2 roi 7",
          [round(float(_sp[2]), 4), round(float(_sv[2]), 4),
           round(float(_sp[7]), 4), round(float(_sv[7]), 4)], [0.9922, 0.8869, 0.9056, 0.1370])

# Phep kiem suc khoe (14/12/2026): mo hinh nen nam trong tam nganh bao, tru ciprofloxacin.
_DT = ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv"
if _DT.exists():
    _D91 = pd.read_csv(_DT)
    check("Do dong thuan thiet yeu: gop theo ca, va trung binh theo thuoc khi bo ciprofloxacin",
          [round(float((_D91.EA * _D91.n).sum() / _D91.n.sum()), 4),
           round(float(_D91[_D91.thuoc != "ciprofloxacin"].EA.mean()), 4)], [0.9428, 0.9615])
    check("Do dong thuan: ciprofloxacin la thuoc duy nhat duoi 0,90, va tri cua no",
          [int((_D91.EA < 0.90).sum()), _D91.loc[_D91.EA.idxmin(), "thuoc"],
           round(float(_D91.EA.min()), 4)], [1, "ciprofloxacin", 0.0032])

    # vi sao: cau truc kiem duyet cua ciprofloxacin, dem thang tu du lieu tho
    _r92 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
    _r92["v"] = pd.to_numeric(_r92.measurement_value, errors="coerce")
    _r92 = _r92[(_r92.evidence == "Laboratory Method") & _r92.v.notna()
                & (_r92.measurement_unit == "mg/L")
                & (_r92.antibiotic == "ciprofloxacin")].copy()
    _r92["sign"] = _r92.measurement_sign.fillna("=")
    _r92 = _r92.drop_duplicates(["genome_id", "antibiotic"])
    _u92 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    _r92 = _r92[_r92.genome_id.astype(str).isin(
        set(_u92[_u92.cohort == "external"].key.astype(str)))]
    _G92 = np.array([2.0 ** k for k in range(-10, 12)])
    _r92["t"] = [float(np.log2(_G92[np.argmin(np.abs(np.log2(_G92) - np.log2(v)))]))
                 if v > 0 else np.nan for v in _r92.v]
    _ex92 = _r92[_r92.sign == "="]
    check("Ciprofloxacin: tong quan sat, so chan trai, so do chinh xac, va so o mot muc duy nhat",
          [len(_r92), int(_r92.sign.isin(["<=", "<"]).sum()), len(_ex92),
           int(_ex92.t.value_counts().iloc[0])], [1677, 1344, 333, 296])

# Doan he NOI BO khong dung lam doan he thu hai duoc: thang MIC thua va dut quang.
_EK = ROOT / "results/gr1_era_20261215/ek_thang_mic.csv"
if _EK.exists():
    _T86 = pd.read_csv(_EK)
    _so_muc = _T86.luoi.str.count("/") + 1
    check("Thang MIC noi bo: so muc moi thuoc, it nhat va nhieu nhat, va so thuoc duoi 5 muc",
          [int(_so_muc.min()), int(_so_muc.max()), int((_so_muc < 5).sum()), len(_T86)],
          [3, 6, 3, 7])
    check("Thang MIC noi bo: TET chi co ba muc va AMP nhay tu 4 len 32",
          [_T86.set_index("thuoc").loc["TET", "luoi"],
           _T86.set_index("thuoc").loc["AMP", "luoi"]], ["4/16/32", "1/2/4/32"])
_LC = ROOT / "results/seqgraph_data/lineage_clusters.csv"
if _LC.exists():
    _L86 = pd.read_csv(_LC)
    _v150 = _L86.cluster_K150.value_counts()
    _v200 = _L86.cluster_K200.value_counts()
    check("Cum dong noi bo: so cum tu 20 bo gen o K150 va K200, va co doan he",
          [int((_v150 >= 20).sum()), int((_v200 >= 20).sum()), len(_L86)], [6, 6, 1167])

# Dot HS (14/12/2026): doi HAM MUC TIEU. Trong so can bang hon han chot chan, va RE hon.
_HS = ROOT / "results/mic_doi_muc_tieu_20270207"
if (_HS / "hs_theo_o.csv").exists():
    _F87 = pd.read_csv(_HS / "hs_theo_o.csv")

    def _g87(c, w):
        gg = _F87[_F87[c].notna() & _F87[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    _b87 = {n: _g87(f"bo_sot_{n}", "n_khang") for n in "ABCDE"}
    _c87 = {n: _g87(f"ti_chac_{n}", "n_te") for n in "ABCDE"}
    _du87 = _b87["A"].notna()
    for n in "BCDE":
        _du87 &= _b87[n].notna()
    _i87 = _du87[_du87].index
    _Q87 = pd.read_csv(ROOT / "results/mic_ghep_20270205/hq_theo_thuoc.csv", index_col=0)
    check("HS nhat quan: nhanh A voi bo_sot_A cua HQ, va nhanh D voi bo_sot_C cua HQ",
          [round(float((_b87["A"].loc[_i87] - _Q87.bo_sot_A.loc[_i87]).abs().max()), 4),
           round(float((_b87["D"].loc[_i87] - _Q87.bo_sot_C.loc[_i87]).abs().max()), 4)],
          [0.0, 0.0])
    check("HS bo sot trung binh, nam nhanh theo thu tu A B C D E",
          [round(float(_b87[n].loc[_i87].mean()), 4) for n in "ABCDE"],
          [0.3230, 0.0390, 0.3230, 0.0852, 0.0297])
    check("HS ti le dam quyet, nam nhanh: B CAO hon D nen doi muc tieu re hon chot chan",
          [round(float(_c87[n].loc[_i87].mean()), 4) for n in "ABCDE"],
          [0.8868, 0.8784, 0.8852, 0.8576, 0.8560])
    check("HS1 so thuoc B giam duoc bo sot (can 4, nen TRUOT); hai thuoc kia dung yen",
          [int((_b87["B"].loc[_i87] < _b87["A"].loc[_i87]).sum()), len(_i87)], [3, 5])
    # nhanh C: bo sot y het nen tren MOI o, nhung do phu va dam quyet thi khac
    _m87 = _F87.bo_sot_A.notna() & _F87.bo_sot_C.notna()
    check("HS4 phat lech: so o khac nen ve bo sot, ve do phu, ve dam quyet",
          [int(((_F87.bo_sot_A - _F87.bo_sot_C).abs()[_m87] > 1e-9).sum()),
           int(((_F87.phu_A - _F87.phu_C).abs() > 1e-9).sum()),
           int(((_F87.ti_chac_A - _F87.ti_chac_C).abs().dropna() > 1e-9).sum())],
          [0, 13, 9])
    # cho ro trong so: lan chay hong va lan sua cho DUNG BANG NHAU ve bo sot
    if (_HS / "hs_theo_o_LOI_RO_TRONG_SO.csv").exists():
        _R87 = pd.read_csv(_HS / "hs_theo_o_LOI_RO_TRONG_SO.csv")
        _J87 = (_R87.set_index(["thuoc", "cham"])[["bo_sot_B", "ti_chac_B"]]
                .join(_F87.set_index(["thuoc", "cham"])[["bo_sot_B", "ti_chac_B"]],
                      lsuffix="_ro", rsuffix="_sach"))
        _mb = _J87.bo_sot_B_ro.notna() & _J87.bo_sot_B_sach.notna()
        _mc = _J87.ti_chac_B_ro.notna() & _J87.ti_chac_B_sach.notna()
        check("HS cho ro trong so: so o lech ve bo sot roi ve dam quyet, va lech lon nhat",
              [int(((_J87.bo_sot_B_ro - _J87.bo_sot_B_sach).abs()[_mb] > 1e-9).sum()),
               int(((_J87.ti_chac_B_ro - _J87.ti_chac_B_sach).abs()[_mc] > 1e-9).sum()),
               round(float((_J87.ti_chac_B_ro - _J87.ti_chac_B_sach).abs()[_mc].max()), 4)],
              [0, 5, 0.0122])

# Dot HU (14/12/2026): Mondrian theo NHAN THAT khong chuyen sang bai toan nay.
_HU = ROOT / "results/mic_theo_nhan_20270208"
if (_HU / "hu_theo_o.csv").exists():
    _F88 = pd.read_csv(_HU / "hu_theo_o.csv")

    def _g88(c, w):
        gg = _F88[_F88[c].notna() & _F88[w].notna()]
        return (gg[c] * gg[w]).groupby(gg.thuoc).sum() / gg.groupby("thuoc")[w].sum()
    _b88 = {n: _g88(f"bo_sot_{n}", "n_khang") for n in "ABC"}
    _i88 = _b88["A"].dropna().index
    check("HU1: Mondrian nhi phan cho bo sot Y HET nen, so thuoc khac nhau va so thuoc do",
          [int(((_b88["C"].loc[_i88] - _b88["A"].loc[_i88]).abs() > 1e-9).sum()), len(_i88)],
          [0, 5])
    check("HU bo sot trung binh ba nhanh A B C tren 4 thuoc con lai sau chan nghiem",
          [round(float(_b88[n].loc[_i88].mean()), 4) for n in "ABC"],
          [0.3230, 0.2230, 0.3230])
    check("HU2: so thuoc nhanh B co nhom suy bien, va so nhom cua ciprofloxacin",
          [int((_F88.groupby("thuoc").suy_bien_B.max() > 0).sum()),
           int(_F88[_F88.thuoc == "ciprofloxacin"].suy_bien_B.max())], [9, 5])
    _p88 = {n: _g88(f"phu_{n}", "n_te") for n in "ABC"}
    check("HU3 va HU6: lech do phu chung giua C va A, va so thuoc C duoi 0,90",
          [round(float((_p88["C"] - _p88["A"]).abs().mean()), 4),
           int((_p88["C"] < 0.90).sum()), len(_p88["C"])], [0.0022, 3, 10])

# Dot HT (14/12/2026): conformal CO TRONG SO dung duoc, va cong voi gop cheo dong thi troi nhat.
_HT = ROOT / "results/mic_trong_so_20270209"
if (_HT / "ht_theo_o.csv").exists():
    _F89 = pd.read_csv(_HT / "ht_theo_o.csv")
    _R89 = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    _J89 = _F89.set_index(["thuoc", "cham"]).join(
        _R89.set_index(["thuoc", "cham"])[["phu_hep", "phu_rong"]], how="inner")
    check("HT nhat quan: nhanh A voi phu_hep cua HR, nhanh C voi phu_rong, tren bao nhieu o",
          [len(_J89), round(float((_J89.phu_A - _J89.phu_hep).abs().max()), 4),
           round(float((_J89.phu_C - _J89.phu_rong).abs().max()), 4)], [74, 0.0, 0.0])
    check("HT hai cong thuc nguong tren CUNG nhanh A: do phu, va so o khac nhau",
          [round(float(_F89.phu_A.mean()), 4), round(float(_F89.phu_A_sach.mean()), 4),
           int((_F89.phu_A != _F89.phu_A_sach).sum()), len(_F89)], [0.8579, 0.8511, 13, 74])
    _bo89 = (_F89[["vd_A", "vd_B", "vd_C", "vd_D"]] > 0.50).any(axis=1)
    _G89 = _F89[~_bo89]
    check("HT chan nghiem suy bien: so o bi bo", int(_bo89.sum()), 11)

    def _gg89(c):
        gg = _G89[_G89[c].notna()]
        return (gg[c] * gg.n_te).groupby(gg.thuoc).sum() / gg.groupby("thuoc").n_te.sum()
    _T89 = pd.DataFrame({f"phu_{n}": _gg89(f"phu_{n}") for n in ["A_sach", "B", "C", "D"]})
    for n in ["A_sach", "B", "C", "D"]:
        _T89[f"rong_{n}"] = _gg89(f"rong_{n}")
    check("HT bien danh doi: do phu cua A chuan, C, B, D",
          [round(float(_T89[f"phu_{n}"].mean()), 4) for n in ["A_sach", "C", "B", "D"]],
          [0.8644, 0.9014, 0.9158, 0.9220])
    check("HT bien danh doi: gia do rong so voi A chuan, cua C, B, D",
          [round(float((_T89[f"rong_{n}"] - _T89.rong_A_sach).mean()), 4)
           for n in ["C", "B", "D"]], [0.3709, 0.8871, 0.3998])
    check("HT so thuoc dat muc danh nghia 0,90: A chuan, C, B, D",
          [int((_T89[f"phu_{n}"] >= 0.90).sum()) for n in ["A_sach", "C", "B", "D"]],
          [0, 5, 8, 9])
    _e89 = _G89.groupby("thuoc").ess_B.median()
    check("HT4: so thuoc co mau hieu dung duoi 50%, va trung vi chung",
          [int((_e89 < 0.50).sum()), len(_e89), round(float(_e89.median()), 4)],
          [10, 10, 0.2115])
    from scipy.stats import spearmanr as _sp89                  # noqa: E402
    check("HT6: rho giua co mau hieu dung va muc nang do phu (nguoc dau nen TRUOT)",
          round(float(_sp89(_G89.ess_B, _G89.phu_B - _G89.phu_A_sach).statistic), 3), -0.198)

    # them sau chot truoc: cai gi quyet dinh DO RONG. Thu HAI dai luong tren muoi thuoc.
    _raw90 = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
    _raw90["v"] = pd.to_numeric(_raw90.measurement_value, errors="coerce")
    _raw90 = _raw90[(_raw90.evidence == "Laboratory Method") & _raw90.v.notna()
                    & (_raw90.measurement_unit == "mg/L")
                    & (_raw90.measurement_sign.isna()
                       | (_raw90.measurement_sign == "="))].copy()
    _raw90 = _raw90.drop_duplicates(["genome_id", "antibiotic"])
    _uni90 = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    _raw90 = _raw90[_raw90.genome_id.astype(str).isin(
        set(_uni90[_uni90.cohort == "external"].key.astype(str)))]
    _mt90 = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
    _raw90["serovar"] = _raw90.genome_id.astype(str).map(
        _mt90.set_index(_mt90.columns[0]).serovar)
    _GR = np.array([2.0 ** k for k in range(-10, 12)])
    _raw90["t"] = [float(np.log2(_GR[np.argmin(np.abs(np.log2(_GR) - np.log2(v)))]))
                   if v > 0 else np.nan for v in _raw90.v]
    _o90 = []
    for _ab, _gg in _raw90.groupby("antibiotic"):
        _m = _gg.groupby("serovar").t.agg(["mean", "count"])
        _m = _m[_m["count"] >= 20]
        if len(_m) < 3 or _ab not in _T89.index:
            continue
        _o90.append(dict(thuoc=_ab, giua=float(_m["mean"].std(ddof=1)),
                         trong=float(_gg.groupby("serovar").t.std(ddof=1).mean()),
                         rong=float(_T89.loc[_ab, "rong_D"])))
    _D90 = pd.DataFrame(_o90)
    check("HT them: so thuoc so sanh duoc, va streptomycin dung dau ca tan GIUA dong lan do rong",
          [len(_D90), _D90.loc[_D90.giua.idxmax(), "thuoc"],
           _D90.loc[_D90.rong.idxmax(), "thuoc"]], [10, "streptomycin", "streptomycin"])
    check("HT them: rho cua tan GIUA dong roi tan TRONG dong voi do rong (thu HAI dai luong)",
          [round(float(_sp89(_D90.giua, _D90.rong).statistic), 3),
           round(float(_sp89(_D90.trong, _D90.rong).statistic), 3)], [0.491, 0.770])

print("=" * 25)
print(f"so phep kiem: {dem_kiem[0]}")
print("TAT CA KHOP" if not bad else f"CO {len(bad)} CHO LECH: {bad}")
