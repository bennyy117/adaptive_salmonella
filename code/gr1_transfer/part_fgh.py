"""Dot F, G, H cua PREREGISTRATION.md (07/12/2026).

  python code/gr1_transfer/part_fgh.py > results/gr1_transfer_20261207/part_fgh_console.txt

F: dot 2015 va 2016 co lam lech cac con so noi bo da cong bo khong (dung lai du doan test da luu).
G: streptomycin noi bo, chi cac nam co do.
H: hai lo hong catalog tim thay 06/12.
"""
import sys, re, json, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, GroupKFold
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gr1_residual"))
import common as C   # noqa: E402

C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60)
ROOT = C.ROOT
OUT = ROOT / "results/gr1_transfer_20261207"
RES = ROOT / "results/gr1_residual_20261206"
rng = np.random.default_rng(20261207)
s, X, genes = C.load()
t = C.genome_table(s)
era = np.where(s.year.values <= 2016, "2015-2016", "2017-2022")
s_era = pd.Series(era, index=s.index)
bad = pd.Series((t.nFN.values >= 1), index=s.index)        # bo gen co o khang ma trong gene
m_bs = pd.read_csv(C.DATA / "SAMN2GCA.txt", sep="\t").set_index("GenBank").BioSample

# ------------------------------------------------------------------ F
print("=" * 30, "F1 va F2: du doan test da luu, tach theo thoi ky")
G = "results/gr1_gcn/"
MODELS = {"GCN goc": G + "classification_{d}_test_predictions.csv",
          "GCN sua readout": G + "readout_20261114/test_predictions_M1_norm_{d}.csv",
          "Tap gene G3": G + "geneset_20261115/test_predictions_G3_wide_attn_{d}.csv",
          "LR 18125 cot": G + "geneset_20261115/lr18125_test_{d}.csv"}
RULE = {"AMP": r"^bla", "AUG": r"^blaCMY|^blaCARB", "AXO": C.GENE["AXO"], "CHL": C.GENE["C"], "FOX": r"^blaCMY"}


def met(y, p):
    tp = int((y & p).sum()); fn = int((y & ~p).sum()); fp = int((~y & p).sum())
    return dict(n=len(y), R=int(y.sum()), FN=fn, FP=fp,
                f1=2 * tp / max(2 * tp + fn + fp, 1), vme=fn / max(y.sum(), 1))


rows = []
for d, pat in RULE.items():
    base = pd.read_csv(ROOT / MODELS["LR 18125 cot"].format(d=d))
    gid = base.genome_id
    e = s_era.reindex(gid).to_numpy(); b = bad.reindex(gid).to_numpy()
    y = base.y.astype(int).astype(bool).to_numpy()
    preds = {name: (pd.read_csv(ROOT / path.format(d=d)).set_index("genome_id").probability.reindex(gid).to_numpy() >= 0.5)
             for name, path in MODELS.items()}
    preds["Luat allele"] = s.det.reindex(gid).map(lambda x: C.has(x, pat)).to_numpy()
    for name, p in preds.items():
        for sel, mask in (("ca test", np.ones(len(y), bool)), ("2015-2016", e == "2015-2016"),
                          ("2017-2022", e == "2017-2022"), ("bo bo gen khang trong", ~b)):
            if mask.sum() == 0 or y[mask].sum() == 0:
                continue
            rows.append(dict(thuoc=d, mo_hinh=name, tap=sel, **met(y[mask], p[mask])))
F = pd.DataFrame(rows); F.to_csv(OUT / "f1_by_era.csv", index=False)
piv = F.pivot_table(index="mo_hinh", columns="tap", values=["f1", "vme"], aggfunc="mean").round(4)
order = ["GCN goc", "GCN sua readout", "Tap gene G3", "LR 18125 cot", "Luat allele"]
print(piv.reindex(order).to_string())
print("so bo gen test theo thoi ky:", pd.Series(s_era.reindex(pd.read_csv(ROOT / MODELS['LR 18125 cot'].format(d='AMP')).genome_id)).value_counts().to_dict(),
      "| bo gen khang trong trong test:", int(bad.reindex(pd.read_csv(ROOT / MODELS['LR 18125 cot'].format(d='AMP')).genome_id).sum()))
gap = piv["vme"]["2015-2016"] - piv["vme"]["2017-2022"]
print("F1 du doan: moi mo hinh bo sot nhieu hon o 2015-2016, chenh trung binh >= 0,05")
print("chenh bo sot (2015-2016 tru 2017-2022):", gap.reindex(order).round(4).to_dict(), "| trung binh", round(float(gap.reindex(order[:4]).mean()), 4))
d_all = piv["f1"]["ca test"]; d_drop = piv["f1"]["bo bo gen khang trong"]
print("F2 va F3, doi F1 khi bo bo gen khang trong:", (d_drop - d_all).reindex(order).round(4).to_dict())

print("=" * 30, "F4 mo hinh co nhan ra dot 2015-2016 khong")
cols = C.band(X)
y_era = (s.year.values <= 2016).astype(int)
aucs = []
for sd in range(5):
    skf = StratifiedKFold(5, shuffle=True, random_state=sd); p = np.zeros(len(y_era))
    for tr, te in skf.split(X[:, cols], y_era):
        p[te] = LogisticRegression(C=1.0, max_iter=3000).fit(X[tr][:, cols], y_era[tr]).predict_proba(X[te][:, cols])[:, 1]
    aucs.append(roc_auc_score(y_era, p))
gk = GroupKFold(5); pg = np.zeros(len(y_era))
for tr, te in gk.split(X[:, cols], y_era, s.k150.values):
    pg[te] = LogisticRegression(C=1.0, max_iter=3000).fit(X[tr][:, cols], y_era[tr]).predict_proba(X[te][:, cols])[:, 1]
auc_lin = roc_auc_score(y_era, pg)
print(f"AUC du doan 'phan lap 2015 hoac 2016' tu {len(cols)} cot accessory: {np.mean(aucs):.4f} (chia ngau nhien)"
      f" | {auc_lin:.4f} (giu tron dong K150) | du doan >= 0,80: {np.mean(aucs) >= 0.80}")
pd.DataFrame([dict(auc_random=float(np.mean(aucs)), auc_lineage=float(auc_lin), n_cols=len(cols))]).to_csv(OUT / "f4_era_detectable.csv", index=False)
print("ti le bo gen 2015-2016 theo cum K150 lon:",
      {int(c): round(float((s.year.values[s.k150.values == c] <= 2016).mean()), 3) for c in [90, 98, 105, 75, 66, 84]})

# ------------------------------------------------------------------ G
print("=" * 30, "G streptomycin noi bo, chi 2015 toi 2019")
tested = s.year.values <= 2019
R = t.STR_R.values; Gg = t.STR_G.values
pp = s["Predictive Resistance Pattern"].map(C.pattern_tokens)
narms = pp.map(lambda p: "S" in p).values
alle = sorted({a for d in s.det for a in d if re.search(C.GENE["STR"], a)})
A = np.zeros((len(s), len(alle)), dtype=np.uint8)
for i, dd in enumerate(s.det):
    for j, a in enumerate(alle):
        A[i, j] = a in dd
print(f"{len(alle)} allele STR: {alle}")
rows = []
for name, mask in (("ca 8 nam", np.ones(len(s), bool)), ("2015 toi 2019", tested)):
    for src, pred in (("luat tra gene", Gg), ("du doan chinh thuc NARMS", narms)):
        rows.append(dict(tap=name, nguon=src, **met(R[mask], pred[mask])))
    # LR tren 71 allele (o day la allele STR cong moi allele khac), chia theo dong
    y = R[mask].astype(int)
    Xa = np.zeros((len(s), 0))
    allgenes = sorted({a for d in s.det for a in d})
    Xa = np.array([[a in d for a in allgenes] for d in s.det], dtype=np.uint8)
    keep = Xa[mask].sum(axis=0) >= 5
    Xm = Xa[mask][:, keep]; grp = s.k150.values[mask]
    p = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(Xm, y, grp):
        if len(np.unique(y[tr])) < 2:
            p[te] = y[tr].mean(); continue
        p[te] = LogisticRegression(C=1.0, max_iter=3000).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]
    rows.append(dict(tap=name, nguon=f"LR {int(keep.sum())} allele, chia theo dong", **met(y.astype(bool), p >= 0.5)))
Gt = pd.DataFrame(rows); Gt["me"] = (Gt.FP / (Gt.n - Gt.R)).round(4)
Gt[["f1", "vme"]] = Gt[["f1", "vme"]].round(4)
print(Gt.to_string(index=False)); Gt.to_csv(OUT / "g_str_by_era.csv", index=False)

# ------------------------------------------------------------------ H
print("=" * 30, "H1 them aac(6')-II vao ho nhan qua cua gentamicin")
old_pat = C.GENE["Gen"]; new_pat = old_pat + r"|^aac\(6'\)-II"
Ry = s.pat.map(lambda p: "Gen" in p).values
for name, pat in (("luat cu", old_pat), ("luat them aac(6')-II", new_pat)):
    g = s.det.map(lambda x: C.has(x, pat)).values
    print(f"  {name}: ca khang {int(Ry.sum())}, bo sot {int((Ry & ~g).sum())}, bao nham {int((~Ry & g).sum())}")

print("=" * 30, "H2 bo blaHERA khoi ho nhan qua cua AXO, cohort ngoai")
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO, canon as CN   # noqa: E402
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric)
lab = CO.read_keyed(RES / "external_labels_lab_plus_mic_clsi.csv")
rows = []
for d, fams in (("AXO", CN.FAM_DRUG["AXO"]), ("AMP", CN.FAM_DRUG["AMP"])):
    for name, use in ((f"{d}, luat cu", fams), (f"{d}, bo blaHERA", [f for f in fams if f != "blaHERA"])):
        f = [x for x in use if x in uni.columns]
        r = (uni[f].sum(axis=1) > 0).astype(int)
        y = lab[d].dropna(); i = y.index.intersection(r.index)
        rows.append(dict(luat=name, **met(y[i].astype(bool).to_numpy(), r[i].astype(bool).to_numpy())))
H = pd.DataFrame(rows); H["me"] = (H.FP / (H.n - H.R)).round(4); H[["f1", "vme"]] = H[["f1", "vme"]].round(4)
print(H.to_string(index=False)); H.to_csv(OUT / "h2_blahera.csv", index=False)
onlyH = (uni.blaHERA > 0) & (uni[[c for c in uni.columns if c.startswith("bla") and c != "blaHERA"]].sum(axis=1) == 0)
print("bo gen chi mang blaHERA trong cac bla:", int(onlyH.sum()))
for d in ["AMP", "AUG", "AXO", "FOX"]:
    y = lab[d].reindex(uni.index)[onlyH].dropna()
    print(f"  {d}: co nhan do {len(y)}, khang {int(y.sum())}")
