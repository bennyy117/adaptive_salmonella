"""Dot K: danh muc sua phai duoc kiem NGOAI MAU (giu lai mot serovar de suy danh muc).

  python code/gr1_catalog/part_k.py > results/gr1_catalog_20261208/part_k_console.txt
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
import cat as K

K.utf8()
rng = np.random.default_rng(20261208)
X, Y, serovar = K.load_external()
SEROVARS = sorted(serovar.dropna().unique())
print(f"{len(X)} bo gen, {len(SEROVARS)} serovar: {SEROVARS}")
print("so bo gen moi serovar:", serovar.value_counts().to_dict())

# ------------------------------------------------------------------ K1, K2
print("=" * 30, "K1 giu lai mot serovar de suy danh muc")
cats, rows, flags = {}, [], []
for held in SEROVARS:
    tr = serovar.index[serovar != held]; te = serovar.index[serovar == held]
    a_tr = K.audit(X, Y, K.CN.FAM_DRUG, rows_keep=tr)
    cat_tr = K.revise(a_tr, K.CN.FAM_DRUG)
    cats[held] = cat_tr
    for _, r in a_tr[a_tr.liet_sai | a_tr.thieu].iterrows():
        flags.append(dict(giu_lai=held, thuoc=r.thuoc, ho=r.ho, loai="liet_sai" if r.liet_sai else "thieu",
                          n_don=r.n_don, p_don=round(r.p_don, 4)))
    for name, c in (("goc", K.CN.FAM_DRUG), ("sua", cat_tr)):
        t = K.score(X, Y, c, rows_keep=te)
        t["danh_muc"] = name; t["giu_lai"] = held
        rows.append(t)
L = pd.concat(rows, ignore_index=True)
L.round(4).to_csv(K.OUT / "k1_loso_cells.csv", index=False)
F = pd.DataFrame(flags)
F.to_csv(K.OUT / "k2_flags_per_fold.csv", index=False)
print("thay doi danh muc o moi lan giu lai:")
for held in SEROVARS:
    print(f"  giu lai {held}:"); print(K.fmt_cat_diff(K.CN.FAM_DRUG, cats[held]))

po = {}
for name in ("goc", "sua"):
    t = L[L.danh_muc == name]
    po[name] = K.pooled(t)
    print(f"gop ngoai mau, danh muc {name}:", po[name])
d_fp = po["goc"]["bao_nham"] - po["sua"]["bao_nham"]
d_fn = po["sua"]["bo_sot"] - po["goc"]["bo_sot"]
print(f"K1 bao nham ha {d_fp:+.4f} (can tu 0,02) | bo sot tang {d_fn:+.4f} (can duoi 0,02) -> "
      f"{'dat' if (d_fp >= 0.02 and d_fn < 0.02) else 'TRUOT'}")
pv = L.pivot_table(index="thuoc", columns="danh_muc", values=["FN", "FP"], aggfunc="sum")
print(pv.to_string())
pv.to_csv(K.OUT / "k1_by_drug.csv")

print("-" * 20, "K2 on dinh")
full = K.audit(X, Y, K.CN.FAM_DRUG)
pairs = [(r.thuoc, r.ho, "liet_sai" if r.liet_sai else "thieu") for _, r in full[full.liet_sai | full.thieu].iterrows()]
ok = 0
for d, f, kind in pairs:
    n = int(((F.thuoc == d) & (F.ho == f) & (F.loai == kind)).sum())
    print(f"  ({f}, {d}) {kind}: bi gan co o {n} tren 8 lan giu lai")
    ok += n >= 6
extra = F[~F.apply(lambda r: (r.thuoc, r.ho, r.loai) in pairs, axis=1)]
print("cap chi xuat hien o mot so lan giu lai, khong co tren toan bo du lieu:",
      extra.groupby(["thuoc", "ho", "loai"]).size().to_dict() if len(extra) else "khong")
print(f"K2 du doan tu 80% cap on dinh -> {ok}/{len(pairs)} -> {'dat' if ok >= 0.8 * len(pairs) else 'TRUOT'}")

# ------------------------------------------------------------------ K3
print("=" * 30, "K3 mo hinh hoc so voi luat SUA, giao thuc cua dot E")


ap_tiebreak = K.ap_tiebreak


def boot(v, n=2000):
    v = np.asarray(v, float)
    d = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


rows = []
for d in K.DRUGS:
    y_all = Y[d].dropna()
    for held in SEROVARS:
        te = y_all.index[serovar.reindex(y_all.index) == held]
        if len(te) == 0:
            continue
        yte = y_all.loc[te].astype(int).to_numpy()
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        tr = y_all.index[serovar.reindex(y_all.index) != held]
        ytr = y_all.loc[tr].astype(int).to_numpy()
        if len(np.unique(ytr)) < 2:
            continue
        p = LogisticRegression(C=1.0, max_iter=3000).fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
        r_goc = K.rule_pred(X.loc[te], K.CN.FAM_DRUG, d).astype(float)
        r_sua = K.rule_pred(X.loc[te], cats[held], d).astype(float)
        rows.append(dict(thuoc=d, serovar=held, n=len(te), R=int(yte.sum()),
                         ap_LR=average_precision_score(yte, p),
                         ap_goc=ap_tiebreak(yte, r_goc), ap_sua=ap_tiebreak(yte, r_sua),
                         FN_LR=int(((p < .5) & (yte == 1)).sum()), FP_LR=int(((p >= .5) & (yte == 0)).sum()),
                         FN_goc=int(((r_goc < .5) & (yte == 1)).sum()), FP_goc=int(((r_goc >= .5) & (yte == 0)).sum()),
                         FN_sua=int(((r_sua < .5) & (yte == 1)).sum()), FP_sua=int(((r_sua >= .5) & (yte == 0)).sum())))
E = pd.DataFrame(rows)
E.round(4).to_csv(K.OUT / "k3_loso_lr_vs_rules.csv", index=False)
print(f"{len(E)} o du luc | theo thuoc: {E.groupby('thuoc').size().to_dict()}")
print(f"theo serovar: {E.groupby('serovar').size().to_dict()}")
for name, a, b in (("LR tru luat goc", E.ap_LR, E.ap_goc), ("LR tru luat sua", E.ap_LR, E.ap_sua),
                   ("luat sua tru luat goc", E.ap_sua, E.ap_goc)):
    m, lo, hi = boot((a - b).to_numpy())
    print(f"{name}: {m:+.4f} [{lo:+.4f}; {hi:+.4f}] | chua 0: {lo <= 0 <= hi}")
print("theo thuoc, AP cua LR tru AP cua luat sua:")
for d in sorted(E.thuoc.unique()):
    sub = E[E.thuoc == d]
    m, lo, hi = boot((sub.ap_LR - sub.ap_sua).to_numpy())
    print(f"  {d}: o {len(sub)} | {m:+.4f} [{lo:+.4f}; {hi:+.4f}]")
m, lo, hi = boot((E.ap_LR - E.ap_sua).to_numpy())
print(f"K3 du doan: khoang chua 0 hoac nghieng ve luat -> {'dat' if (lo <= 0) else 'TRUOT'}")
print("gop o du luc: bo sot LR", round(E.FN_LR.sum() / E.R.sum(), 4), "| luat goc", round(E.FN_goc.sum() / E.R.sum(), 4),
      "| luat sua", round(E.FN_sua.sum() / E.R.sum(), 4))
print("            bao nham LR", E.FP_LR.sum(), "| luat goc", E.FP_goc.sum(), "| luat sua", E.FP_sua.sum(),
      "tren", int((E.n - E.R).sum()), "ca nhay")
