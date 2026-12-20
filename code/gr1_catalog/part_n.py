"""Dot N: sau khi danh muc da sua, mot ho don le con them duoc bao nhieu, do ngoai mau.

  python code/gr1_catalog/part_n.py > results/gr1_catalog_20261208/part_n_console.txt

Giao thuc: voi moi serovar giu lai, chon ho them tot nhat tren bay serovar kia (theo F1), roi do
ho da chon tren serovar giu lai. Khong bao gio chon va do tren cung du lieu.
"""
import numpy as np
import pandas as pd
import cat as K

K.utf8()
X, Y, serovar = K.load_external()
SEROVARS = sorted(serovar.dropna().unique())
a_full = K.audit(X, Y, K.CN.FAM_DRUG)
cat_sua = K.revise(a_full, K.CN.FAM_DRUG)


def f1_of(idx, cat, d):
    y = Y[d].reindex(idx).dropna()
    if len(y) == 0 or y.sum() == 0:
        return np.nan, 0, 0, 0
    p = K.rule_pred(X.loc[y.index], cat, d)
    yb = y.to_numpy() > 0
    tp = int((yb & p).sum()); fn = int((yb & ~p).sum()); fp = int((~yb & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1), tp, fn, fp


print("=" * 30, "N them dung mot ho, chon tren bay serovar, do tren serovar giu lai")
rows = []
for d in K.DRUGS:
    for held in SEROVARS:
        tr = serovar.index[serovar != held]; te = serovar.index[serovar == held]
        base_tr, _, _, _ = f1_of(tr, cat_sua, d)
        base_te, tp0, fn0, fp0 = f1_of(te, cat_sua, d)
        if np.isnan(base_tr) or np.isnan(base_te):
            continue
        best, best_f = None, base_tr
        for f in X.columns:
            if f in cat_sua[d]:
                continue
            c2 = {k: (v + [f] if k == d else v) for k, v in cat_sua.items()}
            v, _, _, _ = f1_of(tr, c2, d)
            if not np.isnan(v) and v > best_f + 1e-12:
                best, best_f = f, v
        if best is None:
            rows.append(dict(thuoc=d, giu_lai=held, ho_them="khong", f1_sua=base_te, f1_them=base_te, loi=0.0))
            continue
        c2 = {k: (v + [best] if k == d else v) for k, v in cat_sua.items()}
        new_te, tp1, fn1, fp1 = f1_of(te, c2, d)
        rows.append(dict(thuoc=d, giu_lai=held, ho_them=best, f1_sua=base_te, f1_them=new_te,
                         loi=new_te - base_te, FN_sua=fn0, FN_them=fn1, FP_sua=fp0, FP_them=fp1))
N = pd.DataFrame(rows)
N.round(4).to_csv(K.OUT / "n_one_more_family.csv", index=False)
print(f"{len(N)} o (thuoc, serovar giu lai)")
per = N.groupby("thuoc").agg(o=("loi", "size"), f1_sua=("f1_sua", "mean"), f1_them=("f1_them", "mean"),
                             loi=("loi", "mean"), ho_hay_chon=("ho_them", lambda x: x.value_counts().index[0]))
print(per.round(4).to_string())
per.round(4).to_csv(K.OUT / "n_by_drug.csv")
win = per.index[per.loi >= 0.02]
print(f"N1 du doan: nhieu nhat 1 trong 10 thuoc loi tu 0,02 -> {list(win)} ({len(win)} thuoc) -> "
      f"{'dat' if len(win) <= 1 else 'TRUOT'}")
print("ho duoc chon o moi thuoc:")
for d in sorted(N.thuoc.unique()):
    print(f"  {d}: {N.ho_them[N.thuoc == d].value_counts().to_dict()}")

print("=" * 30, "doi chieu: cung phep quet nhung bat dau tu danh muc GOC")
rows = []
for d in K.DRUGS:
    for held in SEROVARS:
        tr = serovar.index[serovar != held]; te = serovar.index[serovar == held]
        base_tr, _, _, _ = f1_of(tr, K.CN.FAM_DRUG, d)
        base_te, _, _, _ = f1_of(te, K.CN.FAM_DRUG, d)
        if np.isnan(base_tr) or np.isnan(base_te):
            continue
        best, best_f = None, base_tr
        for f in X.columns:
            if f in K.CN.FAM_DRUG[d]:
                continue
            c2 = {k: (v + [f] if k == d else v) for k, v in K.CN.FAM_DRUG.items()}
            v, _, _, _ = f1_of(tr, c2, d)
            if not np.isnan(v) and v > best_f + 1e-12:
                best, best_f = f, v
        new_te = base_te if best is None else f1_of(te, {k: (v + [best] if k == d else v) for k, v in K.CN.FAM_DRUG.items()}, d)[0]
        rows.append(dict(thuoc=d, giu_lai=held, ho_them=best or "khong", f1_goc=base_te, f1_them=new_te, loi=new_te - base_te))
N2 = pd.DataFrame(rows)
p2 = N2.groupby("thuoc").agg(f1_goc=("f1_goc", "mean"), f1_them=("f1_them", "mean"), loi=("loi", "mean"))
print(p2.round(4).to_string())
N2.round(4).to_csv(K.OUT / "n_one_more_family_from_original.csv", index=False)
print("tong F1 trung binh ngoai mau: danh muc goc", round(float(p2.f1_goc.mean()), 4),
      "| goc cong mot ho", round(float(p2.f1_them.mean()), 4),
      "| danh muc sua", round(float(per.f1_sua.mean()), 4),
      "| sua cong mot ho", round(float(per.f1_them.mean()), 4))
