"""Dot AC: mot phan tu con lai cua muc phat thoi ky la thoi ky hay chi la it du lieu.

  python code/gr1_era/part_ac.py > results/gr1_era_20261208/part_ac_console.txt

Dot Y dem nguong than cua nhanh vuot thoi ky so voi nguong than cua nhanh ngau nhien DU CO, ma
nhanh vuot thoi ky huan luyen tren 713 bo gen con nhanh ngau nhien tren khoang 933. Dot P da do
rieng phan do it du lieu o nguong 0,5: 0,0436. Day la phep so da cat co, o nguong than.

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AC.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
SEEDS = list(range(10))
SEEDS_PHU = list(range(100))          # khong chot truoc, chi de thu hep khoang
PENS = {"L2, C=1": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1, C=1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}

s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc); M = Xacc[:, band]
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
print(f"{len(s)} bo gen | {M.shape[1]} cot | cu {int(old.sum())} | moi {int((~old).sum())}")


def fit_predict(tr, te, y, kw):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


def oracle(y, p):
    """Nguong cho F1 cao nhat, chon tren chinh tap kiem. Tra (FN, FP, nguong)."""
    o = np.argsort(-p); yy = y[o]
    tp = np.cumsum(yy); fp = np.cumsum(1 - yy); fn = yy.sum() - tp
    f1 = 2 * tp / np.maximum(2 * tp + fp + fn, 1)
    k = int(np.argmax(f1))
    return int(fn[k]), int(fp[k]), float(p[o][k])


def honest(y, p, g, reps=20):
    """Chon nguong tren mot nua ngau nhien, doc bo sot tren nua kia. Tra (FN, R) cong don."""
    fn_t = r_t = 0
    for _ in range(reps):
        h = g.random(len(y)) < 0.5
        if y[h].sum() < 2 or y[~h].sum() < 1:
            continue
        _, _, thr = oracle(y[h], p[h])
        fn_t += int((y[~h] & (p[~h] < thr)).sum()); r_t += int(y[~h].sum())
    return fn_t, r_t


rows, cells = [], []
for pen, kw in PENS.items():
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        te = np.where(ok & old)[0]                      # tap kiem: thoi ky cu
        tr_other = np.where(ok & ~old)[0]               # tap huan luyen cua nhanh vuot thoi ky
        t = y[te].astype(bool)
        thieu_gene = t & ~K.rule_pred(Xfam, cat_sua, d)[te]   # o khang ma trong gene

        p_cross = fit_predict(tr_other, te, y, kw)
        fn_c, fp_c, _ = oracle(y[te], p_cross)
        for seeds, nhan in ((SEEDS, "chot truoc"), (SEEDS_PHU, "phu, khong chot truoc")):
            for seed in seeds:
                g = np.random.default_rng(seed)
                # nhanh ngau nhien du co: 5 lop tren toan bo bo gen co nhan
                p_full = np.full(len(y), np.nan); perm = g.permutation(idx)
                for f in range(5):
                    tef = perm[f::5]
                    p_full[tef] = fit_predict(np.setdiff1d(idx, tef), tef, y, kw)
                # nhanh cat co: 5 lop tren bo gen cua thoi ky kiem, tap huan luyen cat dung co
                p_m = np.full(len(y), np.nan); sub = g.permutation(te)
                for f in range(5):
                    tef = sub[f::5]
                    pool = np.setdiff1d(idx, tef)
                    trf = g.choice(pool, size=min(len(tr_other), len(pool)), replace=False)
                    p_m[tef] = fit_predict(trf, tef, y, kw)
                p_rand, p_match = p_full[te], p_m[te]
                fn_r, fp_r, _ = oracle(y[te], p_rand)
                fn_m, fp_m, _ = oracle(y[te], p_match)
                row = dict(phat=pen, thuoc=d, hat=seed, nhan=nhan, n=len(te), R=int(t.sum()),
                           FN_than_vuot=fn_c, FN_than_du_co=fn_r, FN_than_cat_co=fn_m,
                           FN05_vuot=int((t & (p_cross < .5)).sum()),
                           FN05_du_co=int((t & (p_rand < .5)).sum()),
                           FN05_cat_co=int((t & (p_match < .5)).sum()),
                           ap_vuot=average_precision_score(t, p_cross),
                           ap_du_co=average_precision_score(t, p_rand),
                           ap_cat_co=average_precision_score(t, p_match))
                if nhan == "chot truoc":
                    gh = np.random.default_rng(1000 + seed)
                    fn_hc, r_hc = honest(y[te], p_cross, gh)
                    gh = np.random.default_rng(1000 + seed)
                    fn_hm, r_hm = honest(y[te], p_match, gh)
                    gh = np.random.default_rng(1000 + seed)
                    fn_hr, r_hr = honest(y[te], p_rand, gh)
                    row.update(FN_tt_vuot=fn_hc, R_tt=r_hc, FN_tt_cat_co=fn_hm, FN_tt_du_co=fn_hr)
                    # AC5: o nao bi bo sot THEM boi nhanh vuot thoi ky, o nguong than
                    _, _, thr_c = oracle(y[te], p_cross)
                    _, _, thr_m = oracle(y[te], p_match)
                    extra = t & (p_cross < thr_c) & (p_match >= thr_m)
                    cells.append(dict(phat=pen, thuoc=d, hat=seed, n_them=int(extra.sum()),
                                      n_them_thieu_gene=int((extra & thieu_gene).sum()),
                                      R=int(t.sum()), R_thieu_gene=int(thieu_gene.sum())))
                rows.append(row)
A = pd.DataFrame(rows); CE = pd.DataFrame(cells)
A.round(4).to_csv(OUT / "ac_branches.csv", index=False)
CE.to_csv(OUT / "ac_extra_cells.csv", index=False)


def gop(sub, cols):
    """Gop o tren bay thuoc roi chia, tung hat."""
    g = sub.groupby("hat").agg(R=("R", "sum"), **{c: (c, "sum") for c in cols})
    for c in cols:
        g[c.replace("FN", "bo_sot")] = g[c] / g.R
    return g


for pen in PENS:
    print("=" * 30, pen)
    sub = A[(A.phat == pen) & (A.nhan == "chot truoc")]
    g = gop(sub, ["FN_than_vuot", "FN_than_du_co", "FN_than_cat_co",
                  "FN05_vuot", "FN05_du_co", "FN05_cat_co"])
    show = g[["bo_sot05_du_co", "bo_sot05_cat_co", "bo_sot05_vuot",
              "bo_sot_than_du_co", "bo_sot_than_cat_co", "bo_sot_than_vuot"]].round(4)
    print("bo sot gop o thoi ky cu, tung hat:"); print(show.to_string())
    m = show.mean().round(4)
    print("trung binh 10 hat:", m.to_dict())
    kc_du = g.bo_sot_than_vuot - g.bo_sot_than_du_co
    kc_cat = g.bo_sot_than_vuot - g.bo_sot_than_cat_co
    gia_co = g.bo_sot_than_cat_co - g.bo_sot_than_du_co
    print(f"  gia cua co tap huan luyen o nguong than: {gia_co.mean():+.4f} "
          f"[{np.percentile(gia_co, 10):+.4f}; {np.percentile(gia_co, 90):+.4f}]")
    print(f"  khoang cach voi nhanh DU CO  (cach dot Y so): {kc_du.mean():+.4f} "
          f"[{np.percentile(kc_du, 10):+.4f}; {np.percentile(kc_du, 90):+.4f}]")
    print(f"  khoang cach voi nhanh CAT CO (cach dung):    {kc_cat.mean():+.4f} "
          f"[{np.percentile(kc_cat, 10):+.4f}; {np.percentile(kc_cat, 90):+.4f}]")
    if pen == "L2, C=1":
        AC1 = float(gia_co.mean())
        print(f"AC1 du doan: cat co bo sot nhieu hon du co tu 0,015 o nguong than -> {AC1:+.4f} -> "
              f"{'dat' if AC1 >= 0.015 else 'TRUOT'}")
        AC2 = float(kc_cat.mean())
        print(f"AC2 du doan: khoang cach voi nhanh cat co duoi 0,015 -> {AC2:+.4f} -> "
              f"{'dat' if AC2 < 0.015 else 'TRUOT'}")
        lo, hi = np.percentile(kc_cat, 10), np.percentile(kc_cat, 90)
        print(f"AC3 du doan: khoang 10 toi 90 phan vi chua so khong -> [{lo:+.4f}; {hi:+.4f}] -> "
              f"{'dat' if lo <= 0 <= hi else 'TRUOT'}")
    else:
        AC4 = float(kc_cat.mean())
        print(f"AC4 du doan: voi L1, khoang cach voi nhanh cat co duoi 0,015 -> {AC4:+.4f} -> "
              f"{'dat' if AC4 < 0.015 else 'TRUOT'}")
    # AC6 nguong that tha
    h = sub.groupby("hat").agg(R=("R_tt", "sum"), v=("FN_tt_vuot", "sum"),
                               c=("FN_tt_cat_co", "sum"), u=("FN_tt_du_co", "sum"))
    tt_v, tt_c, tt_u = h.v / h.R, h.c / h.R, h.u / h.R
    print(f"  nguong that tha: vuot {tt_v.mean():.4f} | cat co {tt_c.mean():.4f} | du co {tt_u.mean():.4f}")
    if pen == "L2, C=1":
        AC6 = float((tt_v - tt_c).mean())
        print(f"AC6 du doan: khoang cach o nguong that tha trong khoang 0,00 toi 0,06 -> {AC6:+.4f} -> "
              f"{'dat' if 0.0 <= AC6 <= 0.06 else 'TRUOT'}")
    # AC7 AP
    ap = sub.groupby("hat")[["ap_vuot", "ap_du_co", "ap_cat_co"]].mean()
    print(f"  AP trung binh theo thuoc: du co {ap.ap_du_co.mean():.4f} | cat co "
          f"{ap.ap_cat_co.mean():.4f} | vuot {ap.ap_vuot.mean():.4f}")
    if pen == "L2, C=1":
        tut_cat = float(ap.ap_du_co.mean() - ap.ap_cat_co.mean())
        tut_vuot = float(ap.ap_du_co.mean() - ap.ap_vuot.mean())
        print(f"AC7 du doan: chenh AP do cat co chiem tu mot nua chenh do vuot thoi ky -> "
              f"{tut_cat:.4f} tren {tut_vuot:.4f} = {tut_cat / tut_vuot:.1%} -> "
              f"{'dat' if tut_cat >= 0.5 * tut_vuot else 'TRUOT'}")
    # ban phu 100 hat
    sp = A[(A.phat == pen) & (A.nhan == "phu, khong chot truoc")]
    gp = gop(sp, ["FN_than_vuot", "FN_than_du_co", "FN_than_cat_co"])
    kcp = gp.bo_sot_than_vuot - gp.bo_sot_than_cat_co
    print(f"  (phu, 100 hat, khong chot truoc) khoang cach voi cat co: {kcp.mean():+.4f} "
          f"[{np.percentile(kcp, 2.5):+.4f}; {np.percentile(kcp, 97.5):+.4f}]")

print("=" * 30, "AC5 o bi bo sot them co phai la o khang ma trong gene")
c2 = CE[CE.phat == "L2, C=1"].groupby("hat").agg(
    n_them=("n_them", "sum"), n_thieu=("n_them_thieu_gene", "sum"),
    R=("R", "sum"), R_thieu=("R_thieu_gene", "sum"))
c2["ti_le_them"] = (c2.n_thieu / c2.n_them.clip(lower=1)).round(4)
c2["muc_nen"] = (c2.R_thieu / c2.R).round(4)
c2["giau_gap"] = (c2.ti_le_them / c2.muc_nen).round(2)
print(c2.to_string())
nen = float(c2.muc_nen.mean()); tl = float(c2.n_thieu.sum() / max(c2.n_them.sum(), 1))
print(f"muc nen o khang ma trong gene: {nen:.4f} | trong cac o bi bo sot them: {tl:.4f} "
      f"({int(c2.n_thieu.sum())} tren {int(c2.n_them.sum())} o, gop 10 hat)")
print(f"AC5 du doan: giau gap tu hai lan -> {tl / nen:.2f} lan -> {'dat' if tl / nen >= 2 else 'TRUOT'}")
print("\nso o bi bo sot them theo thuoc (L2, gop 10 hat):")
print(CE[CE.phat == "L2, C=1"].groupby("thuoc")[["n_them", "n_them_thieu_gene"]].sum().to_string())
