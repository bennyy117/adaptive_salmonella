"""Phan xu S1-S4 (streptomycin) tren cohort ngoai, CHI nhan Laboratory Method."""
import re, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_str_20261129"
raw = pd.read_csv(OUT / "external_str_raw.csv", dtype=str)
lab = raw[(raw.evidence != "Computational Method")].copy()
lab["mic"] = pd.to_numeric(lab.measurement_value, errors="coerce")
print("ban ghi lab:", len(lab), lab.laboratory_typing_method.value_counts(dropna=False).to_dict())
b = lab[lab.laboratory_typing_method == "Broth dilution"]
ph = b[b.resistant_phenotype.isin(["Resistant", "Susceptible"])].groupby("genome_id").resistant_phenotype.agg(lambda x: x.iloc[0] if x.nunique() == 1 else None).dropna()
mic = b[b.mic.notna() & (b.measurement_unit == "mg/L")].groupby("genome_id").agg(mic=("mic", "first"), sign=("measurement_sign", "first"), n=("mic", "nunique"))
mic = mic[mic.n == 1]
calls = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
calls = calls[calls.cohort == "external"].drop_duplicates("key").set_index("key")
def genes(s):
    return [re.sub(r"=.*", "", g) for g in str(s).replace('"', "").split(",") if g and g != "nan"]
G = calls.AMR_genotypes.map(genes)
STR = re.compile(r"^aadA|^ant\(3''\)|^aph\(3''\)-I|^aph\(6\)-I|^strA$|^strB$")
sg = G.map(lambda L: sorted(g for g in L if STR.search(g)))
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).set_index("Unnamed: 0")
idx = ph.index.intersection(sg.index)
d = pd.DataFrame({"y": (ph[idx] == "Resistant").astype(int), "rule": sg[idx].map(len).gt(0).astype(int),
                  "prof": sg[idx].map(lambda L: "+".join(L) or "none"), "serovar": meta.serovar.reindex(idx)})
d = d.join(mic[["mic", "sign"]])
d.to_csv(OUT / "external_str_broth.csv")
tp = ((d.y == 1) & (d.rule == 1)).sum(); fn = ((d.y == 1) & (d.rule == 0)).sum(); fp = ((d.y == 0) & (d.rule == 1)).sum(); tn = ((d.y == 0) & (d.rule == 0)).sum()
V = []
vme, me = fn / (tp + fn), fp / (fp + tn)
print(f"n {len(d)} | R {d.y.sum()} | TP {tp} FN {fn} FP {fp} TN {tn} | VME {vme:.4f} bao nham {me:.4f}")
V.append(("S1 VME>=0,10 va bao nham>=0,03", f"VME {vme:.4f}, bao nham {me:.4f}", bool(vme >= .10 and me >= .03)))
fpm = d[(d.y == 0) & (d.rule == 1) & d.mic.notna()]; fnm = d[(d.y == 1) & (d.rule == 0) & d.mic.notna()]
print("MIC cua ca bao nham:", fpm.mic.value_counts().sort_index().to_dict(), "| MIC ca bo sot:", fnm.mic.value_counts().sort_index().to_dict())
a = (fpm.mic == 16).mean() if len(fpm) else np.nan; c = (fnm.mic == 32).mean() if len(fnm) else np.nan
V.append(("S2 bao nham MIC=16 >=0,60 va bo sot MIC=32 >=0,60", f"{a:.4f} (n {len(fpm)}), {c:.4f} (n {len(fnm)})", bool(a >= .6 and c >= .6)))
print("MIC theo kieu gen (moi ban ghi broth co MIC):"); m = d[d.mic.notna()]
print(pd.crosstab(m.rule.map({0: "khong gene", 1: "co gene STR"}), m.mic).to_string())
print(pd.crosstab(m.mic, m.y.map({0: "S", 1: "R"})).to_string())
# S4
t = d.groupby("prof").agg(n=("y", "size"), R=("y", "sum")); t["ti_le_R"] = (t.R / t.n).round(3)
t.sort_values("n", ascending=False).to_csv(OUT / "str_by_profile.csv"); print(t[t.n >= 5].sort_values("n", ascending=False).to_string())
only_aad = d[d.prof.str.fullmatch(r"(aadA\d+\+?)+")]; pair = d[d.prof == "aph(3'')-Ib+aph(6)-Id"]
ra, rp = only_aad.y.mean(), pair.y.mean()
V.append(("S4 chi-aadA thap hon cap strAB >=0,10", f"aadA {ra:.4f} (n {len(only_aad)}), cap {rp:.4f} (n {len(pair)})", bool(rp - ra >= .10)))
# S3: LR tren allele STR + moi gene (>=5 bo gen), giu lai mot serovar
allg = sorted({g for L in G[idx] for g in L}); X = pd.DataFrame(0, index=idx, columns=allg, dtype=np.uint8)
for k in idx:
    X.loc[k, sorted(set(G[k]))] = 1
X = X.loc[:, X.sum() >= 5]
rows = []
for s in sorted(d.serovar.dropna().unique()):
    te = d.serovar == s; tr = ~te & d.serovar.notna()
    if d.y[te].sum() < 5 or d.y[tr].nunique() < 2: continue
    p = LogisticRegression(C=1, max_iter=3000).fit(X[tr], d.y[tr]).predict(X[te]); y = d.y[te]; r = d.rule[te]
    rows.append(dict(serovar=s, n=int(te.sum()), R=int(y.sum()), luat_TP=int(((r == 1) & (y == 1)).sum()), luat_FP=int(((r == 1) & (y == 0)).sum()),
                     LR_TP=int(((p == 1) & (y == 1)).sum()), LR_FP=int(((p == 1) & (y == 0)).sum())))
L = pd.DataFrame(rows); L["LR_hon"] = (L.LR_TP > L.luat_TP) & (L.LR_FP <= L.luat_FP); L.to_csv(OUT / "str_loso.csv", index=False)
print(L.to_string(index=False))
V.append(("S3 LR khong hon luat o >=6/8 serovar (hoac >=75% serovar danh gia duoc)", f"LR hon o {int(L.LR_hon.sum())}/{len(L)}", bool((~L.LR_hon).mean() >= .75)))
vd = pd.DataFrame(V, columns=["quy_tac", "gia_tri", "dat"]); vd.to_csv(OUT / "verdicts.csv", index=False); print(vd.to_string(index=False))
print("theo serovar:"); print(d.groupby("serovar").apply(lambda g: pd.Series(dict(n=len(g), R=g.y.sum(), FN=((g.y == 1) & (g.rule == 0)).sum(), FP=((g.y == 0) & (g.rule == 1)).sum()))).to_string())
print("tieu chuan/nam:", b.testing_standard_year.value_counts(dropna=False).to_dict())
