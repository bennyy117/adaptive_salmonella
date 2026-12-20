"""Phan xu E1-E4: nhan cohort ngoai co lan du doan cua may khong."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_evidence_20261129"
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO, canon as C
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
raw = pd.read_csv(OUT / "external_amr_raw.csv", dtype=str)
raw = raw[raw.antibiotic.isin(AB) & raw.resistant_phenotype.isin(["Resistant", "Susceptible"])].copy()
raw["drug"] = raw.antibiotic.map(AB); raw["y"] = (raw.resistant_phenotype == "Resistant").astype(int)
raw["kind"] = np.where(raw.evidence == "Computational Method", "may", "lab")
def cell(g):
    m = g.y.mean(); return np.nan if m == 0.5 else float(m > 0.5)
lab = raw[raw.kind == "lab"].groupby(["genome_id", "drug"]).apply(cell).unstack()
may = raw[raw.kind == "may"].groupby(["genome_id", "drug"]).apply(cell).unstack()
broth = raw[(raw.kind == "lab") & (raw.laboratory_typing_method == "Broth dilution")].groupby(["genome_id", "drug"]).apply(cell).unstack()
X, used, serovar = CO.load("family")
drugs = list(AB.values())
lab, may, broth = (f.reindex(index=used.index, columns=drugs) for f in (lab, may, broth))
rows = []
for d in drugs:
    u = used[d]; has = u.notna(); L = lab[d]; M = may[d]
    only = has & L.isna(); both = L.notna() & M.notna()
    rows.append(dict(drug=d, o_co_nhan=int(has.sum()), co_lab=int((has & L.notna()).sum()),
                     chi_may=int(only.sum()), ti_le_chi_may=round(only.sum() / has.sum(), 4),
                     R_dang_dung=round(u[has].mean(), 4), R_lab=round(L.mean(), 4), R_chi_may=round(u[only].mean(), 4),
                     E2_may_trung_lab=round((M[both] == L[both]).mean(), 4), n_ca_hai=int(both.sum()),
                     E2_may_VME=round(((M == 0) & (L == 1))[both].sum() / max((L[both] == 1).sum(), 1), 4),
                     E2_may_bao_nham=round(((M == 1) & (L == 0))[both].sum() / max((L[both] == 0).sum(), 1), 4),
                     E3_dang_dung_trung_lab=round((u[has & L.notna()] == L[has & L.notna()]).mean(), 4),
                     dang_dung_trung_may=round((u[has & M.notna()] == M[has & M.notna()]).mean(), 4)))
t = pd.DataFrame(rows); t.to_csv(OUT / "evidence_by_drug.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(t.to_string(index=False))
tot = t.chi_may.sum() / t.o_co_nhan.sum()
print(f"\nE1: o chi-may {t.chi_may.sum()}/{t.o_co_nhan.sum()} = {tot:.4f} ->", "XAC NHAN" if tot >= .10 else ("bac" if tot < .01 else "giua"))
# theo serovar
sv = pd.DataFrame({s: {d: round(((used[d].notna()) & lab[d].isna() & (serovar == s)).sum() / max((used[d].notna() & (serovar == s)).sum(), 1), 3) for d in drugs} for s in sorted(serovar.unique())})
sv.to_csv(OUT / "machine_only_share_by_serovar.csv"); print(sv.to_string())
# E4
XI, lab_int = CO.load_internal(); XI = C.to_family_matrix(XI)
cols = sorted(set(XI.columns) & set(X.columns)); res = []
for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    yi = lab_int[d].dropna(); m = LogisticRegression(C=1, max_iter=3000).fit(XI.loc[yi.index, cols], yi.astype(int))
    p = pd.Series(m.predict_proba(X[cols])[:, 1], index=X.index)
    only = used[d].where(lab[d].isna())
    for name, y in (("dang_dung", used[d]), ("lab", lab[d]), ("broth", broth[d]), ("chi_may", only)):
        y = y.dropna()
        if y.nunique() < 2: continue
        q = p[y.index]; pred = q >= .5
        res.append(dict(drug=d, nhan=name, n=len(y), n_R=int(y.sum()), acc=round((pred == y).mean(), 4),
                        auc=round(roc_auc_score(y, q), 4), VME=round(((~pred) & (y == 1)).sum() / y.sum(), 4),
                        bao_nham=round((pred & (y == 0)).sum() / (y == 0).sum(), 4)))
r = pd.DataFrame(res); r.to_csv(OUT / "transfer_by_labelset.csv", index=False)
print(r.pivot(index="drug", columns="nhan", values=["acc", "auc", "VME"]).to_string())
print(r.groupby("nhan")[["acc", "auc", "VME", "bao_nham"]].mean().round(4).to_string())
