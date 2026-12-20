"""Dot P: chia theo thoi ky thay vi chia ngau nhien, tren cohort noi bo 1.167 bo gen.

  python code/gr1_era/part_p.py > results/gr1_era_20261208/part_p_console.txt

Tren cung mot tap kiem E, so ba thu: du doan tu CV ngau nhien (tap huan luyen co ca bo gen cung
thoi ky), mo hinh huan luyen chi o thoi ky kia, va luat tra gene (khong huan luyen). Them mot nhanh
doi chung cat tap huan luyen xuong dung co cua thoi ky kia, de tach phan do it du lieu.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
rng = np.random.default_rng(20261208)
PRIMARY = K.PRIMARY

s, Xacc, genes = C.load()
Xfam_i, Y, s2, _ = K.load_internal()
Xfam_i = Xfam_i.reindex(s.index)
Y = Y.reindex(s.index)
era = np.where(s.year.values <= 2016, "2015 toi 2016", "2017 toi 2022")
ERAS = ["2015 toi 2016", "2017 toi 2022"]
band = C.band(Xacc)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
print(f"{len(s)} bo gen | {len(band)} cot accessory trong dai 1 toi 99 phan tram")
print("so bo gen moi thoi ky:", {e: int((era == e).sum()) for e in ERAS})
print("danh muc dung o day la ban sua 08/12:"); print(K.fmt_cat_diff(K.CN.FAM_DRUG, cat_sua))

print("=" * 30, "P5 ti le khang theo thoi ky")
rows = []
for d in K.DRUGS:
    y = Y[d]
    r = {}
    for e in ERAS:
        m = (era == e) & y.notna().to_numpy()
        r[e] = float(y[m].mean()) if m.sum() else np.nan
    rows.append(dict(thuoc=d, n_cu=int(((era == ERAS[0]) & y.notna().to_numpy()).sum()),
                     n_moi=int(((era == ERAS[1]) & y.notna().to_numpy()).sum()),
                     p_cu=r[ERAS[0]], p_moi=r[ERAS[1]], chenh=abs(r[ERAS[0]] - r[ERAS[1]])))
P5 = pd.DataFrame(rows)
print(P5.round(4).to_string(index=False)); P5.round(4).to_csv(OUT / "p5_prevalence_by_era.csv", index=False)
k = int(((P5.chenh >= 0.05) & P5.thuoc.isin(PRIMARY)).sum())
print(f"P5 du doan: tu 4 trong 7 thuoc chinh chenh tu 0,05 -> {k} thuoc -> {'dat' if k >= 4 else 'TRUOT'}")


def fit_predict(Xm, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]


def run(Xm, name, keep=None):
    """keep: mat na bo gen duoc giu lai (vd bo cac bo gen khang ma trong gene)."""
    out = []
    for d in K.DRUGS:
        yv = Y[d]
        ok = yv.notna().to_numpy() if keep is None else (yv.notna().to_numpy() & keep)
        y = np.where(yv.notna().to_numpy(), yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        if len(idx) == 0 or y[idx].sum() < 5:
            continue
        rule = K.rule_pred(Xfam_i, cat_sua, d)
        # CV ngau nhien tren toan bo cac bo gen du dieu kien
        p_rand = np.full(len(y), np.nan)
        perm = rng.permutation(idx)
        for f in range(5):
            te = perm[f::5]; tr = np.setdiff1d(idx, te)
            p_rand[te] = fit_predict(Xm, tr, te, y)
        for e in ERAS:
            te_mask = ok & (era == e)
            te = np.where(te_mask)[0]
            if len(te) == 0 or y[te].sum() < 3:
                continue
            tr_other = np.where(ok & (era != e))[0]
            p_cross = fit_predict(Xm, tr_other, te, y)
            # doi chung: cat tap huan luyen xuong dung co cua thoi ky kia, nhung lay tu ca hai thoi ky
            # gan theo chi so bo gen, khong theo vi tri trong te: te_f la mot hoan vi con cua te,
            # nen gan bang mat na se lam lech thu tu du doan.
            p_full = np.full(len(y), np.nan)
            sub = rng.permutation(te)
            for f in range(5):
                te_f = sub[f::5]
                pool = np.setdiff1d(idx, te_f)
                tr_f = rng.choice(pool, size=min(len(tr_other), len(pool)), replace=False)
                p_full[te_f] = fit_predict(Xm, tr_f, te_f, y)
            p_match = p_full[te]
            for branch, p in (("ngau nhien", p_rand[te]), ("ngau nhien cat co", p_match),
                              ("khac thoi ky", p_cross), ("luat", rule[te].astype(float))):
                pred = p >= 0.5
                t = y[te] == 1
                tp = int((t & pred).sum()); fn = int((t & ~pred).sum()); fp = int((~t & pred).sum())
                out.append(dict(dac_trung=name, thuoc=d, thoi_ky=e, nhanh=branch, n=len(te), R=int(t.sum()),
                                FN=fn, FP=fp, TP=tp, bo_sot=fn / max(tp + fn, 1),
                                bao_nham=fp / max(len(te) - t.sum(), 1),
                                f1=2 * tp / max(2 * tp + fn + fp, 1)))
    return pd.DataFrame(out)


print("=" * 30, "P1 toi P3")
A = pd.concat([run(Xacc[:, band], "accessory 4.073 cot"), run(Xfam_i.to_numpy(), "ho gene 30 cot")],
              ignore_index=True)
A.round(4).to_csv(OUT / "p_by_drug.csv", index=False)
for feat in A.dac_trung.unique():
    print("-" * 20, feat)
    sub = A[A.dac_trung == feat]
    piv = sub[sub.thuoc.isin(PRIMARY)].pivot_table(index="nhanh", columns="thoi_ky",
                                                   values=["bo_sot", "f1"], aggfunc="mean").round(4)
    print("trung binh 7 thuoc chinh:"); print(piv.reindex(["ngau nhien", "ngau nhien cat co", "khac thoi ky", "luat"]).to_string())
    gop = sub[sub.thuoc.isin(PRIMARY)].groupby(["nhanh", "thoi_ky"]).agg(
        R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
    gop["bo_sot_gop"] = (gop.FN / gop.R).round(4)
    gop["f1_gop"] = (2 * gop.TP / (2 * gop.TP + gop.FN + gop.FP)).round(4)
    print("gop 7 thuoc chinh:"); print(gop.to_string())
    for e in ERAS:
        r = piv["bo_sot"][e]
        print(f"  {e}: bo sot trung binh, ngau nhien {r['ngau nhien']:.4f} | cat co "
              f"{r['ngau nhien cat co']:.4f} | khac thoi ky {r['khac thoi ky']:.4f} | luat {r['luat']:.4f}")

feat = "accessory 4.073 cot"
sub = A[(A.dac_trung == feat) & A.thuoc.isin(PRIMARY)]
piv = sub.pivot_table(index="nhanh", columns="thoi_ky", values="bo_sot", aggfunc="mean")
gap = {e: float(piv.at["khac thoi ky", e] - piv.at["ngau nhien", e]) for e in ERAS}
gap_m = {e: float(piv.at["khac thoi ky", e] - piv.at["ngau nhien cat co", e]) for e in ERAS}
print(f"P1 du doan: o 2015 toi 2016, khac thoi ky te hon ngau nhien tu 0,05 -> {gap[ERAS[0]]:+.4f} -> "
      f"{'dat' if gap[ERAS[0]] >= 0.05 else 'TRUOT'}")
print(f"   (so voi nhanh cat co, de tach phan do it du lieu: {gap_m[ERAS[0]]:+.4f})")
print(f"P2 du doan: khoang cach o 2017 toi 2022 nho hon -> {gap[ERAS[1]]:+.4f} so voi {gap[ERAS[0]]:+.4f} -> "
      f"{'dat' if gap[ERAS[1]] < gap[ERAS[0]] else 'TRUOT'}")
f1 = sub.groupby(["nhanh", "thoi_ky"]).agg(FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
f1["f1"] = 2 * f1.TP / (2 * f1.TP + f1.FN + f1.FP)
ok3 = all(f1.at[("luat", e), "f1"] > f1.at[("khac thoi ky", e), "f1"] for e in ERAS)
print("P3 F1 gop:", {e: (round(float(f1.at[('luat', e), 'f1']), 4), round(float(f1.at[('khac thoi ky', e), 'f1']), 4))
                     for e in ERAS}, "(luat, khac thoi ky)")
print(f"P3 du doan: luat hon o ca hai thoi ky -> {'dat' if ok3 else 'TRUOT'}")

print("=" * 30, "P4 bo cac bo gen co o khang ma trong gene roi chay lai")
t = C.genome_table(s)
keep = (t.nFN.values == 0)
print(f"bo {int((~keep).sum())} bo gen | con lai theo thoi ky:",
      {e: int(((era == e) & keep).sum()) for e in ERAS})
B = run(Xacc[:, band], "accessory, da bo bo gen khang trong", keep=keep)
B.round(4).to_csv(OUT / "p4_drop_unexplained.csv", index=False)
sub2 = B[B.thuoc.isin(PRIMARY)]
piv2 = sub2.pivot_table(index="nhanh", columns="thoi_ky", values="bo_sot", aggfunc="mean")
print(piv2.round(4).to_string())
gap2 = float(piv2.at["khac thoi ky", ERAS[0]] - piv2.at["ngau nhien", ERAS[0]])
print(f"P4 khoang cach o 2015 toi 2016: {gap[ERAS[0]]:+.4f} truoc, {gap2:+.4f} sau khi bo -> "
      f"giam {1 - gap2 / gap[ERAS[0]]:.1%} -> du doan giam duoi mot nua -> "
      f"{'dat' if gap2 >= 0.5 * gap[ERAS[0]] else 'TRUOT'}")
