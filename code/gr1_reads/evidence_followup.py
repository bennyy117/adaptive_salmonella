"""Bo sung cho E1-E4 (tham do, khong chot truoc): nhan dang dung di theo may hay lab khi hai ben lech;
ghi bang nhan chi-lab; LOSO luat so voi LR tren nhan lab."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_evidence_20261129"
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO, canon as C
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
      "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET", "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
raw = pd.read_csv(OUT / "external_amr_raw.csv", dtype=str)
raw = raw[raw.antibiotic.isin(AB) & raw.resistant_phenotype.isin(["Resistant", "Susceptible"])].copy()
raw["drug"] = raw.antibiotic.map(AB); raw["y"] = (raw.resistant_phenotype == "Resistant").astype(int)
raw["kind"] = np.where(raw.evidence == "Computational Method", "may", "lab")
cell = lambda g: np.nan if g.y.mean() == 0.5 else float(g.y.mean() > 0.5)
X, used, serovar = CO.load("family"); drugs = list(AB.values())
tab = {k: raw[m].groupby(["genome_id", "drug"]).apply(cell).unstack().reindex(index=used.index, columns=drugs)
       for k, m in (("lab", raw.kind == "lab"), ("may", raw.kind == "may"),
                    ("broth", (raw.kind == "lab") & (raw.laboratory_typing_method == "Broth dilution")))}
tab["lab"].to_csv(OUT / "external_labels_lab.csv"); tab["may"].to_csv(OUT / "external_labels_machine.csv")
dis = (tab["lab"] != tab["may"]) & tab["lab"].notna() & tab["may"].notna() & used.notna()
print("o lab lech may:", int(dis.values.sum()), "| nhan dang dung di theo MAY:", int(((used == tab["may"]) & dis).values.sum()),
      "| theo LAB:", int(((used == tab["lab"]) & dis).values.sum()))
print("so bo gen co nhan lab theo thuoc:", tab["lab"].notna().sum().to_dict())
print("so bo gen co nhan broth theo thuoc:", tab["broth"].notna().sum().to_dict())
print("serovar x co nhan lab (AMP):", tab["lab"]["AMP"].notna().groupby(serovar).sum().to_dict())
FAM = C.FAM_DRUG if hasattr(C, "FAM_DRUG") else None
rng = np.random.default_rng(0); rows = []
for name in ("dang_dung", "lab"):
    Y = used if name == "dang_dung" else tab["lab"]
    for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
        fam = [f for f in FAM[d] if f in X.columns]; rule_all = (X[fam].sum(1) > 0).astype(int)
        for s in sorted(serovar.unique()):
            y = Y.loc[serovar == s, d].dropna()
            if (y == 1).sum() < 10 or (y == 0).sum() < 10: continue
            tr = Y.loc[serovar != s, d].dropna()
            p = LogisticRegression(C=1, max_iter=3000).fit(X.loc[tr.index], tr.astype(int)).predict_proba(X.loc[y.index])[:, 1]
            r = rule_all[y.index].values
            ap_r = np.mean([average_precision_score(y, r + 1e-3 * rng.random(len(y))) for _ in range(20)])
            rows.append(dict(nhan=name, drug=d, serovar=s, n=len(y), R=int(y.sum()), n_train=len(tr),
                             VME_luat=((r == 0) & (y == 1)).sum() / y.sum(), VME_LR=((p < .5) & (y == 1)).sum() / y.sum(),
                             FP_luat=((r == 1) & (y == 0)).sum() / (y == 0).sum(), FP_LR=((p >= .5) & (y == 0)).sum() / (y == 0).sum(),
                             AP_luat_nn=ap_r, AP_LR=average_precision_score(y, p)))
L = pd.DataFrame(rows); L.to_csv(OUT / "loso_rule_vs_lr_by_labelset.csv", index=False)
pd.set_option("display.width", 250)
print(L.groupby("nhan").agg(o=("n", "size"), VME_luat=("VME_luat", "mean"), VME_LR=("VME_LR", "mean"), FP_luat=("FP_luat", "mean"), FP_LR=("FP_LR", "mean"), AP_luat_nn=("AP_luat_nn", "mean"), AP_LR=("AP_LR", "mean")).round(4).to_string())
print(L.groupby(["nhan", "drug"]).agg(o=("n", "size"), VME_luat=("VME_luat", "mean"), VME_LR=("VME_LR", "mean"), AP_luat_nn=("AP_luat_nn", "mean"), AP_LR=("AP_LR", "mean")).round(4).to_string())
