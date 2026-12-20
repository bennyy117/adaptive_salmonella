"""Dot AE: nua con lai cua cho hon o sulfisoxazole (+0,0177 AP) la gi.

  python code/gr1_catalog/part_ae.py > results/gr1_catalog_20261208/part_ae_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AE.md.
Luat FIS chi co mot ho, 'sul', gop ba allele sul1 sul2 sul3. Gia thuyet: cho hon la SO BAN SAO.
"""
import sys
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
import cat as K

warnings.filterwarnings("ignore")
K.utf8()
rng = np.random.default_rng(20261208)
sys.path.insert(0, str(K.ROOT / "code/gr1_reannot"))
from build_unified import parse, family   # noqa: E402

X, Y, serovar = K.load_external()
Xi, Yi, s_int, _ = K.load_internal()
cat_sua = K.revise(K.audit(X, Y, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
raw = pd.read_csv(K.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
SEROVARS = sorted(serovar.dropna().unique())
SUL = ["sul1", "sul2", "sul3"]


def allele_counts(coh, index):
    """So allele sul rieng biet va tong so allele, cho tung bo gen."""
    r = raw[raw.cohort == coh].set_index("key")
    n_sul = pd.Series(0, index=index, dtype=float)
    n_all = pd.Series(0, index=index, dtype=float)
    for k, cell in r.AMR_genotypes.fillna("").items():
        if k not in n_sul.index:
            continue
        toks = {t for t in parse(cell) if family(t)}
        n_sul[k] = len({t for t in toks if t in SUL})
        n_all[k] = len(toks)
    return n_sul, n_all


NS, NA = allele_counts("external", X.index)
NSi, NAi = allele_counts("internal", Xi.index)
print(f"ngoai: {len(X)} bo gen | mang sul {int((NS > 0).sum())} | "
      f"so allele sul {NS[NS > 0].value_counts().sort_index().to_dict()}")


def boot(v, n=2000):
    v = np.asarray(v, float)
    d = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


def scales(Xte, d, ns, na):
    """Nam thang khong dung nhan, bac nhat luon la 'co ho gene cua thuoc'."""
    r = K.rule_pred(Xte, cat_sua, d).astype(float)
    other = [c for c in Xte.columns if c not in cat_sua[d]]
    n_other = Xte[other].to_numpy().sum(axis=1).astype(float)
    n_tat_ca = Xte.to_numpy().sum(axis=1).astype(float)
    f = lambda v: v / (v.max() + 1.0)      # noqa: E731
    return r, {
        "dem_ho_khac": r + 0.5 * f(n_other),
        "dem_sul": r + 0.5 * (ns.to_numpy() / 3.0),
        "dem_tat_ca": r + 0.5 * f(n_tat_ca),
        "sul_roi_khac": r + 0.3 * (ns.to_numpy() / 3.0) + 0.2 * f(n_other),
        "dem_allele": r + 0.5 * f(na.to_numpy()),
    }


print("=" * 30, "AE1 ti le khang theo so allele sul mang theo")
y_fis = Y["FIS"].dropna()
t = pd.DataFrame(dict(y=y_fis.astype(int), n_sul=NS.reindex(y_fis.index),
                      serovar=serovar.reindex(y_fis.index)))
g = t.groupby("n_sul").agg(n=("y", "size"), R=("y", "sum"))
g["p"] = (g.R / g.n).round(4)
g[["lo", "hi"]] = [K.wilson(int(r.R), int(r.n)) for _, r in g.iterrows()]
print(g.round(4).to_string())
g.round(4).to_csv(K.OUT / "ae1_sul_dose.csv")
have = [k for k in (1.0, 2.0) if k in g.index]
AE1 = (float(g.at[2.0, "p"] - g.at[1.0, "p"]) if len(have) == 2 else np.nan)
print(f"AE1 du doan: hai allele kháng nhieu hon mot allele tu 5 diem -> {AE1:+.4f} -> "
      f"{'dat' if AE1 >= 0.05 else 'TRUOT'}")

print("=" * 30, "AE2 va AE6 nam thang khong dung nhan, tren 6 o cua FIS")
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
        p = LogisticRegression(C=1.0, max_iter=3000, random_state=0) \
            .fit(X.loc[tr], ytr).predict_proba(X.loc[te])[:, 1]
        r, sc = scales(X.loc[te], d, NS.reindex(te), NA.reindex(te))
        row = dict(thuoc=d, serovar=held, n=len(te), R=int(yte.sum()),
                   ap_LR=average_precision_score(yte, p), ap_luat=K.ap_tiebreak(yte, r))
        for k, v in sc.items():
            row[f"ap_{k}"] = average_precision_score(yte, v)
        # chan doan: AUC trong nhom mang sul va nhom khong mang sul
        if d == "FIS":
            has = r > 0
            for nm, m in (("co_sul", has), ("khong_sul", ~has)):
                yy = yte[m]
                row[f"auc_{nm}"] = (roc_auc_score(yy, p[m]) if 0 < yy.sum() < len(yy) else np.nan)
                row[f"n_{nm}"] = int(m.sum()); row[f"R_{nm}"] = int(yy.sum())
        rows.append(row)
V = pd.DataFrame(rows)
V.round(4).to_csv(K.OUT / "ae_scales.csv", index=False)
SC = list(scales(X.iloc[:2], "FIS", NS.iloc[:2], NA.iloc[:2])[1])
fis = V[V.thuoc == "FIS"]
print(f"FIS: {len(fis)} o, {int(fis.R.sum())} ca khang tren {int(fis.n.sum())} nhan")
base, lo0, hi0 = boot((fis.ap_LR - fis.ap_luat).to_numpy())
print(f"  mo hinh tru luat nhi phan: {base:+.4f} [{lo0:+.4f}; {hi0:+.4f}]")
tab = []
for k in SC:
    m, lo, hi = boot((fis.ap_LR - fis[f"ap_{k}"]).to_numpy())
    tab.append(dict(thang=k, LR_tru_thang=round(m, 4), lo=round(lo, 4), hi=round(hi, 4),
                    dong_duoc=round(1 - m / base, 3), duong=int((fis.ap_LR > fis[f"ap_{k}"]).sum())))
T = pd.DataFrame(tab).sort_values("LR_tru_thang")
print(T.to_string(index=False)); T.to_csv(K.OUT / "ae_closing.csv", index=False)
m_sul = float(T[T.thang == "dem_sul"].LR_tru_thang.iloc[0])
du = 0.0177
print(f"AE2 du doan: dem_sul dong tu mot nua phan du +0,0177, tuc LR tru thang khong qua +0,009 -> "
      f"{m_sul:+.4f} -> {'dat' if m_sul <= 0.009 else 'TRUOT'}")
best = T.iloc[0]
print(f"AE6 du doan: thang tot nhat dong tu 60 phan tram cho hon day du -> {best.thang} dong "
      f"{best.dong_duoc:.1%} -> {'dat' if best.dong_duoc >= 0.60 else 'TRUOT'}")

print("=" * 30, "AE3 mo hinh co tim ra co che thu hai cho sulfisoxazole khong")
cols = ["serovar", "n_co_sul", "R_co_sul", "auc_co_sul", "n_khong_sul", "R_khong_sul", "auc_khong_sul"]
print(fis[cols].round(4).to_string(index=False))
# gop: mot lan fit tren bay serovar roi do tren serovar giu lai, nhung gop diem cua moi o
pk, yk, hk = [], [], []
for _, r in fis.iterrows():
    te = y_fis.index[serovar.reindex(y_fis.index) == r.serovar]
    tr = y_fis.index[serovar.reindex(y_fis.index) != r.serovar]
    p = LogisticRegression(C=1.0, max_iter=3000, random_state=0) \
        .fit(X.loc[tr], y_fis.loc[tr].astype(int)).predict_proba(X.loc[te])[:, 1]
    pk.append(p); yk.append(y_fis.loc[te].astype(int).to_numpy())
    hk.append(K.rule_pred(X.loc[te], cat_sua, "FIS"))
pk, yk, hk = np.concatenate(pk), np.concatenate(yk), np.concatenate(hk)
auc = lambda m: (roc_auc_score(yk[m], pk[m]) if 0 < yk[m].sum() < int(m.sum()) else np.nan)  # noqa: E731
auc_khong, auc_co = auc(~hk), auc(hk)
print(f"gop 6 o: khong mang sul n={int((~hk).sum())} R={int(yk[~hk].sum())} AUC={auc_khong:.4f} | "
      f"mang sul n={int(hk.sum())} R={int(yk[hk].sum())} AUC={auc_co:.4f}")
print(f"AE3 du doan: AUC trong nhom khong mang sul duoi 0,70 -> {auc_khong:.4f} -> "
      f"{'dat' if auc_khong < 0.70 else 'TRUOT'}")
w = pd.Series(LogisticRegression(C=1.0, max_iter=3000, random_state=0)
              .fit(X.loc[y_fis.index], y_fis.astype(int)).coef_[0], index=X.columns)
print("mười họ có trọng số lớn nhất ở FIS (fit trên toàn cohort ngoài, chỉ để đọc):")
print(w.sort_values(ascending=False).head(10).round(3).to_string())

print("=" * 30, "AE4 bo o serovar co loi nhat cho mo hinh")
fis2 = fis.assign(hieu=fis.ap_LR - fis.ap_luat).sort_values("hieu", ascending=False)
print(fis2[["serovar", "n", "R", "ap_LR", "ap_luat", "hieu"]].round(4).to_string(index=False))
m2, l2, h2 = boot(fis2.hieu.to_numpy()[1:])
print(f"AE4 du doan: bo o co loi nhat ({fis2.serovar.iloc[0]}) thi van duong -> {m2:+.4f} "
      f"[{l2:+.4f}; {h2:+.4f}] -> {'dat' if m2 > 0 else 'TRUOT'}")

print("=" * 30, "AE5 cohort noi bo Typhimurium, 5 lop ngau nhien")
yv = Yi["FIS"]; ok = yv.notna().to_numpy()
idx = np.where(ok)[0]; y = yv.to_numpy()[idx].astype(int)
perm = np.random.default_rng(20261208).permutation(len(idx))
p_in = np.full(len(idx), np.nan)
for f in range(5):
    tef = perm[f::5]; trf = np.setdiff1d(np.arange(len(idx)), tef)
    p_in[tef] = LogisticRegression(C=1.0, max_iter=3000, random_state=0) \
        .fit(Xi.iloc[idx[trf]], y[trf]).predict_proba(Xi.iloc[idx[tef]])[:, 1]
Xi_te = Xi.iloc[idx]
r_in, sc_in = scales(Xi_te, "FIS", NSi.reindex(Xi_te.index), NAi.reindex(Xi_te.index))
ap_lr = average_precision_score(y, p_in); ap_r = K.ap_tiebreak(y, r_in)
print(f"noi bo: n={len(y)} R={int(y.sum())} | AP mo hinh {ap_lr:.4f} | AP luat nhi phan {ap_r:.4f}")
for k, v in sc_in.items():
    print(f"  AP {k}: {average_precision_score(y, v):.4f} (mo hinh tru thang "
          f"{ap_lr - average_precision_score(y, v):+.4f})")
AE5 = ap_lr - ap_r
print(f"AE5 du doan: cho hon o noi bo duoi +0,02 -> {AE5:+.4f} -> {'dat' if AE5 < 0.02 else 'TRUOT'}")
gi = pd.DataFrame(dict(y=y, n_sul=NSi.reindex(Xi_te.index).to_numpy())).groupby("n_sul").agg(
    n=("y", "size"), R=("y", "sum"))
gi["p"] = (gi.R / gi.n).round(4)
print("noi bo, ti le khang theo so allele sul:"); print(gi.to_string())
