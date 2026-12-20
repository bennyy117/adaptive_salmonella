"""Phan B cua PREREGISTRATION.md: duoi breakpoint con gi de hoc.

  python code/gr1_residual/part_b.py > results/gr1_residual_20261206/part_b_console.txt
"""
import warnings
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GroupKFold
from sklearn.metrics import roc_auc_score

import common as C

warnings.filterwarnings("ignore")
C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
OUT = C.OUT
s, X, genes = C.load()
t = C.genome_table(s)
W = s.nodet.values
print("W (No determinants detected):", int(W.sum()))
year = s.year.values; k300 = s.k300.values; k150 = s.k150.values
SPLIT = {"CHL": 8, "FOX": 4, "AMP": 2, "FIS": 32}   # tu gia tri nay tro len la "tren"


def onehot(v, min_n=1):
    u, c = np.unique(v, return_counts=True)
    keep = u[c >= min_n]
    M = np.zeros((len(v), len(keep) + 1), dtype=np.float32)
    pos = {a: i for i, a in enumerate(keep)}
    for i, a in enumerate(v):
        M[i, pos.get(a, len(keep))] = 1
    if M[:, -1].sum() == 0:
        M = M[:, :-1]
    return M


def cv_auc(F, y, seeds=range(5), groups=None):
    out = []
    if groups is not None:
        gkf = GroupKFold(n_splits=5); p = np.zeros(len(y))
        for tr, te in gkf.split(F, y, groups):
            if len(np.unique(y[tr])) < 2:
                p[te] = y[tr].mean(); continue
            p[te] = LogisticRegression(C=1.0, max_iter=2000).fit(F[tr], y[tr]).predict_proba(F[te])[:, 1]
        return float(roc_auc_score(y, p))
    for sd in seeds:
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=sd); p = np.zeros(len(y))
        for tr, te in skf.split(F, y):
            p[te] = LogisticRegression(C=1.0, max_iter=2000).fit(F[tr], y[tr]).predict_proba(F[te])[:, 1]
        out.append(roc_auc_score(y, p))
    return float(np.mean(out))


# ------------------------------------------------------------------ B1
print("=" * 30, "B1 dot do hay bo gen")
rng = np.random.default_rng(20261209)
rows = []; store = {}
import os
SKIP_B1 = os.environ.get("SKIP_B1") == "1" and (OUT / "b1_batch_vs_genome.csv").exists()
for d, cut in ({} if SKIP_B1 else SPLIT).items():
    m = W & (s[f"{d}_c"] != "R").values
    mic = s[f"{d}_mic"].values[m]; y = (mic >= cut).astype(int)
    yr = year[m]; lin = k300[m]
    Fy = onehot(yr); Fl = onehot(lin, min_n=5)
    acc_cols = C.band(X, mask=m); Fa = X[m][:, acc_cols].astype(np.float32)
    a_y = cv_auc(Fy, y); a_l = cv_auc(Fl, y); a_yl = cv_auc(np.hstack([Fy, Fl]), y)
    a_ya = cv_auc(np.hstack([Fy, Fa]), y); a_a = cv_auc(Fa, y)
    a_ya_lin = cv_auc(np.hstack([Fy, Fa]), y, groups=k150[m]); a_y_lin = cv_auc(Fy, y, groups=k150[m])
    obs = a_yl - a_y
    # hoan vi nhan dong ben trong tung nam
    null = []
    for _ in range(200):
        perm = lin.copy()
        for yy in np.unique(yr):
            ii = np.where(yr == yy)[0]; perm[ii] = rng.permutation(perm[ii])
        null.append(cv_auc(np.hstack([Fy, onehot(perm, min_n=5)]), y) - a_y)
    null = np.array(null); pv = float((np.sum(null >= obs) + 1) / (len(null) + 1))
    row = dict(thuoc=d, n=int(m.sum()), tren=int(y.sum()), ti_le_tren=round(float(y.mean()), 4),
               AUC_nam=round(a_y, 4), AUC_dong=round(a_l, 4), AUC_nam_dong=round(a_yl, 4),
               dong_them=round(obs, 4), p_hoan_vi=round(pv, 4), null_p95=round(float(np.percentile(null, 95)), 4),
               AUC_accessory=round(a_a, 4), AUC_nam_accessory=round(a_ya, 4), accessory_them=round(a_ya - a_y, 4),
               AUC_nam_accessory_giu_dong=round(a_ya_lin, 4), AUC_nam_giu_dong=round(a_y_lin, 4), so_cot_accessory=len(acc_cols))
    print(row); rows.append(row); store[d] = (m, mic)
if SKIP_B1:
    b1 = pd.read_csv(OUT / "b1_batch_vs_genome.csv")
    for d, cut in SPLIT.items():
        m = W & (s[f"{d}_c"] != "R").values; store[d] = (m, s[f"{d}_mic"].values[m])
else:
    b1 = pd.DataFrame(rows); b1.to_csv(OUT / "b1_batch_vs_genome.csv", index=False)
print(b1.to_string(index=False))
print("du doan (i): AUC nam >= 0,60 o it nhat 2/4:", int((b1.AUC_nam >= 0.60).sum()), "thuoc")
print("du doan (ii): dong them < 0,03 o ca 4:", bool((b1.dong_them < 0.03).all()),
      "| thuoc co dong them >= 0,03 va p < 0,05:", list(b1.thuoc[(b1.dong_them >= 0.03) & (b1.p_hoan_vi < 0.05)]))
# phan bo theo nam (mo ta)
for d, cut in SPLIT.items():
    m, mic = store[d]
    tab = pd.crosstab(year[m], mic)
    tab["ti_le_tren"] = pd.Series((mic >= cut).astype(int)).groupby(year[m]).mean().round(3).values
    print(f"-- {d} theo nam (W, o khong khang):"); print(tab.to_string())

# ------------------------------------------------------------------ B2
print("=" * 30, "B2 cac thuoc co lech cung nhau khong")
drugs = list(SPLIT)
res = pd.DataFrame(index=s.index[W])
for d in drugs:
    ok = (s[f"{d}_c"] != "R").values[W]
    lg = np.log2(s[f"{d}_mic"].values[W]).astype(float); lg[~ok] = np.nan
    v = pd.Series(lg, index=res.index)
    res[d] = v - v.groupby(year[W]).transform("mean")
pairs = []
for i, a in enumerate(drugs):
    for b in drugs[i + 1:]:
        ok = res[a].notna() & res[b].notna(); r, p = spearmanr(res[a][ok], res[b][ok])
        pairs.append(dict(cap=f"{a}-{b}", n=int(ok.sum()), rho=round(float(r), 4), p=float(p)))
pairs = pd.DataFrame(pairs); print(pairs.to_string(index=False)); pairs.to_csv(OUT / "b2_cross_drug_correlation.csv", index=False)
print(f"rho duong: {int((pairs.rho > 0).sum())}/6 | trung binh {pairs.rho.mean():.4f}")
z = (res - res.mean()) / res.std()
score = z.mean(axis=1)
# diem chung co theo dong khong: eta binh phuong theo cum K300 (cum < 5 gop), so voi hoan vi trong nam
lin = pd.Series(k300[W], index=res.index); cnt = lin.value_counts(); lin2 = lin.where(lin.map(cnt) >= 5, -1)


def eta2(v, g):
    v = v.values; g = g.values; gm = v.mean()
    ssb = sum(len(v[g == u]) * (v[g == u].mean() - gm) ** 2 for u in np.unique(g))
    return float(ssb / ((v - gm) ** 2).sum())


okS = score.notna().values          # sua 06/12: 1 bo gen W khang ca bon thuoc nen khong co diem
score, lin2 = score[okS], lin2[okS]
obs = eta2(score, lin2); null = []
yrW = year[W][okS]
for _ in range(200):
    perm = lin2.values.copy()
    for yy in np.unique(yrW):
        ii = np.where(yrW == yy)[0]; perm[ii] = rng.permutation(perm[ii])
    null.append(eta2(score, pd.Series(perm, index=score.index)))
print(f"diem chung: eta2 theo cum K300 = {obs:.4f} | hoan vi trong nam: trung binh {np.mean(null):.4f}, p95 {np.percentile(null, 95):.4f}"
      f" | p = {(np.sum(np.array(null) >= obs) + 1) / 201:.4f} | so cum dung {lin2.nunique()}")
pd.DataFrame([dict(eta2=obs, null_mean=float(np.mean(null)), null_p95=float(np.percentile(null, 95)),
                   p=float((np.sum(np.array(null) >= obs) + 1) / 201))]).to_csv(OUT / "b2_shared_score_lineage.csv", index=False)

# ------------------------------------------------------------------ B3
print("=" * 30, "B3 ca trung gian khong gene co phai duoi cua lech chung khong")
rowsB3 = []
for d, others in (("CHL", ["FOX", "AMP", "FIS"]), ("FOX", ["CHL", "AMP", "FIS"]), ("TET", ["CHL", "FOX", "AMP", "FIS"])):
    sc = z[others].mean(axis=1)
    I = (s[f"{d}_c"] == "I").values[W]; S_ = (s[f"{d}_c"] == "S").values[W]
    a, b = sc[I].dropna(), sc[S_].dropna()
    if len(a) >= 3:
        u = mannwhitneyu(a, b, alternative="greater")
        print(f"{d}: I trong W {len(a)} | diem chung tu thuoc khac: trung vi I {a.median():.3f} so voi S {b.median():.3f} | MWU mot phia p {u.pvalue:.4g}")
        rowsB3.append(dict(thuoc=d, n_I=len(a), n_S=len(b), trungvi_I=float(a.median()), trungvi_S=float(b.median()), p=float(u.pvalue)))
    else:
        print(f"{d}: I trong W {len(a)}, duoi 3")
pd.DataFrame(rowsB3).to_csv(OUT / "b3_intermediate_tail.csv", index=False)
# ca I khong gene theo nam va MIC cac thuoc khac (mo ta)
chlI = W & (s.CHL_c == "I").values
print(s.loc[chlI, ["Specimen ID", "year", "k150", "AMP_mic", "FOX_mic", "FIS_mic", "TET_mic", "AUG_mic", "Resistance Pattern"]].to_string())
print("CHL I trong W theo nam:", pd.Series(year[chlI]).value_counts().sort_index().to_dict(), "| W theo nam:", pd.Series(year[W]).value_counts().sort_index().to_dict())

# ------------------------------------------------------------------ B4
print("=" * 30, "B4 tran cua dung bac")
PROF = {"AMP": r"^bla", "AUG": r"^bla", "AXO": r"^bla", "FOX": r"^bla", "CHL": C.GENE["C"], "FIS": C.GENE["Su"], "TET": C.GENE["T"]}
import re
rowsB4 = []
N = len(s)
for d, pat in PROF.items():
    prof = s.det.map(lambda x: "+".join(sorted(g for g in x if re.search(pat, g))) or "none").values
    lg = np.log2(s[f"{d}_mic"].values)
    keys = {"to_hop": [str(a) for a in prof], "to_hop_x_nam": [f"{a}|{b}" for a, b in zip(prof, year)],
            "to_hop_x_dong": [f"{a}|{b}" for a, b in zip(prof, k300)]}
    acc = {k_: [] for k_ in keys}; ea = {k_: [] for k_ in keys}; floor_ex = []; floor_ea = []
    for sd in range(5):
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=sd)
        pred = {k_: np.zeros(N) for k_ in keys}; pf = np.zeros(N)
        strat = (lg > np.median(lg)).astype(int)
        for tr, te in skf.split(np.zeros(N), strat):
            glob = pd.Series(lg[tr]).mode().iloc[0]; pf[te] = glob
            base = pd.Series(lg[tr]).groupby(prof[tr]).agg(lambda v: v.mode().iloc[0]).to_dict()
            for k_, kv in keys.items():
                tab = pd.Series(lg[tr]).groupby([kv[i] for i in tr]).agg(lambda v: v.mode().iloc[0]).to_dict()
                pred[k_][te] = [tab.get(kv[i], base.get(prof[i], glob)) for i in te]
        for k_ in keys:
            acc[k_].append((pred[k_] == lg).mean()); ea[k_].append((np.abs(pred[k_] - lg) <= 1).mean())
        floor_ex.append((pf == lg).mean()); floor_ea.append((np.abs(pf - lg) <= 1).mean())
    row = dict(thuoc=d, san_dung_bac=round(float(np.mean(floor_ex)), 4), san_EA=round(float(np.mean(floor_ea)), 4))
    for k_ in keys:
        row[f"dung_bac_{k_}"] = round(float(np.mean(acc[k_])), 4); row[f"EA_{k_}"] = round(float(np.mean(ea[k_])), 4)
    rowsB4.append(row)
b4 = pd.DataFrame(rowsB4); b4.loc[len(b4)] = ["trung binh"] + b4.drop(columns="thuoc").mean().round(4).tolist()
print(b4.to_string(index=False)); b4.to_csv(OUT / "b4_exact_dilution_ceiling.csv", index=False)
last = b4.iloc[-1]
print(f"them nam: {last.dung_bac_to_hop_x_nam - last.dung_bac_to_hop:+.4f} | them dong: {last.dung_bac_to_hop_x_dong - last.dung_bac_to_hop:+.4f}")
