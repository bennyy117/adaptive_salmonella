"""Phan D (PREREGISTRATION_D_lab_mic.md): suy nhan do that tu MIC lab cua cohort ngoai.

  python code/gr1_residual/part_d.py > results/gr1_residual_20261206/part_d_console.txt

Moi khoa genome_id doc bang dtype=str (xem ghi chu trong code/gr1_scaling/cohort.py: doc bang
float lam sap 13 cap khoa). Hai bien the xep lop:
  - `chot`: dung thuat toan cua tep chot truoc (S_max, R_min hoc tu ban ghi co ca MIC lan kieu hinh)
  - `clsi`: breakpoint CLSI cho Enterobacterales/Salmonella, doi chieu voi chinh cac ban ghi do
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

import common as C

C.utf8()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 300)
ROOT, OUT = C.ROOT, C.OUT
sys.path.insert(0, str(ROOT / "code/gr1_scaling")); sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import cohort as CO   # noqa: E402
import canon as CN    # noqa: E402

AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
      "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET", "ciprofloxacin": "CIP",
      "nalidixic acid": "NAL", "gentamicin": "GEN"}
DRUGS = list(AB.values()); PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
# CLSI M100, Enterobacterales (CIP: Salmonella). (S toi da, R toi thieu), mg/L. FIS: R khi tren 256.
CLSI = {"AMP": (8, 32), "AUG": (8, 32), "AXO": (1, 4), "CHL": (8, 32), "FIS": (256, 512), "FOX": (8, 32),
        "TET": (4, 16), "CIP": (0.06, 1), "NAL": (16, 32), "GEN": (4, 16)}

raw = pd.read_csv(OUT.parent / "gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
lab = raw[(raw.evidence == "Laboratory Method") & raw.antibiotic.isin(AB)].copy()
lab["drug"] = lab.antibiotic.map(AB)
lab["mic"] = pd.to_numeric(lab.measurement_value, errors="coerce")
# Dau trong: o ban ghi Thermo Fisher dau chi duoc ghi khi bi chan (<= va >), gia tri giua khong co dau,
# va khong ban ghi nao cua nha cung cap do ghi '='. Nen dau trong = gia tri chinh xac.
lab["sign"] = lab.measurement_sign.fillna("=")
lo = np.where(lab.sign == ">", lab.mic * 2, np.where(lab.sign.isin(["<=", "<"]), 0.0, lab.mic))
hi = np.where(lab.sign.isin([">", ">="]), np.inf, np.where(lab.sign == "<", lab.mic / 2, lab.mic))
lab["lo"], lab["hi"] = lo, hi
has_mic = lab.mic.notna() & (lab.measurement_unit == "mg/L")
ph = lab.resistant_phenotype
both = lab[has_mic & ph.isin(["Susceptible", "Resistant", "Intermediate"])]
unl = lab[has_mic & ph.isna()]
print(f"ban ghi lab 10 thuoc: {len(lab)} | co MIC: {int(has_mic.sum())} | co ca MIC lan kieu hinh: {len(both)} "
      f"({both.genome_id.nunique()} bo gen) | co MIC ma khong kieu hinh: {len(unl)} ({unl.genome_id.nunique()} bo gen)")

# ------------------------------------------------------------------ D0
print("=" * 30, "D0 breakpoint")


def classify(df, smax, rmin):
    return np.where(df.lo >= rmin, "R", np.where(df.hi <= smax, "S", np.where((df.lo > smax) & (df.hi < rmin), "I", "?")))


learned = {}; rows = []
for d in DRUGS:
    b = both[both.drug == d]
    s_rec = b[(b.resistant_phenotype == "Susceptible") & b.sign.isin(["=", "<=", "<"])]
    r_rec = b[b.resistant_phenotype == "Resistant"]
    # gia tri co ca S lan R: lay theo da so
    smax = np.nan; rmin = np.nan
    if len(s_rec):
        cand = sorted(s_rec.hi.unique(), reverse=True)
        for v in cand:
            nS = int((s_rec.hi == v).sum()); nR = int(((r_rec.lo <= v) & (r_rec.hi >= v) & (r_rec.sign == "=")).sum())
            if nS > nR:
                smax = float(v); break
    if len(r_rec):
        cand = sorted(r_rec.lo.unique())
        for v in cand:
            nR = int((r_rec.lo == v).sum()); nS = int(((b.resistant_phenotype == "Susceptible") & (b.lo == v) & (b.sign == "=")).sum())
            if nR > nS:
                rmin = float(v); break
    learned[d] = (smax, rmin)
    out = {}
    for name, (sm, rm) in (("chot", learned[d]), ("clsi", CLSI[d])):
        if np.isnan(sm) or np.isnan(rm):
            out[name] = (np.nan, 0, 0); continue
        cls = classify(b, sm, rm)
        sr = b.resistant_phenotype.isin(["Susceptible", "Resistant"]).values
        truth = np.where(b.resistant_phenotype == "Resistant", "R", "S")
        agree = (cls[sr] == truth[sr]).mean() if sr.sum() else np.nan
        out[name] = (agree, int(sr.sum()), int((cls[sr] != truth[sr]).sum()))
    rows.append(dict(thuoc=d, n_ca_hai=len(b), n_R=int((b.resistant_phenotype == "Resistant").sum()),
                     chot_Smax=learned[d][0], chot_Rmin=learned[d][1], chot_trung=round(out["chot"][0], 4) if out["chot"][1] else np.nan,
                     chot_lech=out["chot"][2], clsi_Smax=CLSI[d][0], clsi_Rmin=CLSI[d][1],
                     clsi_trung=round(out["clsi"][0], 4), clsi_lech=out["clsi"][2]))
d0 = pd.DataFrame(rows); print(d0.to_string(index=False)); d0.to_csv(OUT / "d0_breakpoints.csv", index=False)
ok_chot = list(d0.thuoc[(d0.chot_trung >= 0.99)]); ok_clsi = list(d0.thuoc[(d0.clsi_trung >= 0.99)])
print("dat nguong 0,99 theo thuat toan chot truoc:", ok_chot, f"({len(ok_chot)}/10)")
print("dat nguong 0,99 theo CLSI:", ok_clsi, f"({len(ok_clsi)}/10)")
# cac ban ghi lech giua CLSI va kieu hinh ghi san
for d in DRUGS:
    b = both[(both.drug == d) & both.resistant_phenotype.isin(["Susceptible", "Resistant"])]
    cls = classify(b, *CLSI[d]); truth = np.where(b.resistant_phenotype == "Resistant", "R", "S")
    bad = b[cls != truth]
    if len(bad):
        print(f"  {d} lech CLSI:", bad.assign(clsi=cls[cls != truth]).groupby(["sign", "mic", "resistant_phenotype", "clsi"]).size().to_dict())

# ------------------------------------------------------------------ nhan theo o
def cell_labels(variant, allowed):
    recs = lab[has_mic & lab.drug.isin(allowed)].copy()
    cls = np.full(len(recs), "?", dtype=object)
    for d in allowed:
        m = (recs.drug == d).values
        sm, rm = (learned[d] if variant == "chot" else CLSI[d])
        cls[m] = classify(recs[m], sm, rm)
    recs["cls"] = cls
    g = recs.groupby(["genome_id", "drug"]).cls.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
    return g.unstack()


used = CO.read_keyed(ROOT / "results/seqgraph_data/external_labels.csv")
lab_ph = CO.read_keyed(OUT.parent / "gr1_evidence_20261129/external_labels_lab.csv").reindex(index=used.index, columns=DRUGS)
mach = CO.read_keyed(OUT.parent / "gr1_evidence_20261129/external_labels_machine.csv").reindex(index=used.index, columns=DRUGS)
meta = CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
serovar = meta.serovar.reindex(used.index)
print("cohort ngoai:", len(used), "bo gen | khoa trung:", int(used.index.duplicated().sum()))

tabs = {}
for variant, allowed in (("chot", ok_chot), ("clsi", ok_clsi)):
    cl = cell_labels(variant, allowed).reindex(index=used.index, columns=DRUGS)
    y = cl.replace({"R": 1.0, "S": 0.0, "I": np.nan, "?": np.nan, "xung dot": np.nan}).astype(float)
    tabs[variant] = (cl, y)
    print(f"[{variant}] o theo lop:", {k: int((cl == k).values.sum()) for k in ("S", "I", "R", "?", "xung dot")})

# ------------------------------------------------------------------ D1 do phu
print("=" * 30, "D1 do phu")
for variant in ("chot", "clsi"):
    cl, ymic = tabs[variant]
    comb = lab_ph.where(lab_ph.notna(), ymic)
    cov = pd.DataFrame({"co_nhan_dang_dung": used[DRUGS].notna().sum(), "lab_kieu_hinh_2911": lab_ph.notna().sum(),
                        "lab_tu_MIC": ymic.notna().sum(), "o_moi": (ymic.notna() & lab_ph.isna()).sum(),
                        "lab_gop": comb.notna().sum()})
    cov["gap_may_lan"] = (cov.lab_gop / cov.lab_kieu_hinh_2911.clip(lower=1)).round(2)
    cov["chi_may_truoc"] = ((used[DRUGS].notna() & lab_ph.isna()).sum() / used[DRUGS].notna().sum()).round(4)
    cov["chi_may_sau"] = ((used[DRUGS].notna() & comb.isna()).sum() / used[DRUGS].notna().sum()).round(4)
    # o MIC va kieu hinh ghi san cung co: co trung nhau khong (kiem cheo o muc o)
    bothc = ymic.notna() & lab_ph.notna()
    cov["o_co_ca_hai"] = bothc.sum(); cov["trung_nhau"] = [round(float((ymic[d][bothc[d]] == lab_ph[d][bothc[d]]).mean()), 4) if bothc[d].sum() else np.nan for d in DRUGS]
    print(f"--- bien the {variant}"); print(cov.to_string()); cov.to_csv(OUT / f"d1_coverage_{variant}.csv")
    print(f"7 thuoc chinh: so thuoc tang it nhat gap doi: {int((cov.loc[PRIMARY, 'gap_may_lan'] >= 2).sum())}/7"
          f" | ti le o chi-may, gop 10 thuoc: truoc {((used[DRUGS].notna() & lab_ph.isna()).values.sum() / used[DRUGS].notna().values.sum()):.4f}"
          f" sau {((used[DRUGS].notna() & comb.isna()).values.sum() / used[DRUGS].notna().values.sum()):.4f}")
    sv = pd.DataFrame({"truoc_AMP": lab_ph.AMP.notna().groupby(serovar).sum(), "sau_AMP": comb.AMP.notna().groupby(serovar).sum(),
                       "truoc_CHL": lab_ph.CHL.notna().groupby(serovar).sum(), "sau_CHL": comb.CHL.notna().groupby(serovar).sum(),
                       "n": serovar.value_counts()})
    print(sv.to_string()); sv.to_csv(OUT / f"d1_coverage_by_serovar_{variant}.csv")
    comb.to_csv(OUT / f"external_labels_lab_plus_mic_{variant}.csv")
    src = pd.DataFrame(np.where(lab_ph.notna(), "kieu_hinh", np.where(ymic.notna(), "MIC", "")), index=used.index, columns=DRUGS)
    src.to_csv(OUT / f"external_labels_lab_plus_mic_{variant}_source.csv")
    cl.to_csv(OUT / f"external_mic_class_{variant}.csv")

# ------------------------------------------------------------------ D2 luat tra catalog
print("=" * 30, "D2 luat tra catalog tren nhan moi")
Xold, _, _ = CO.load("family")
uni = pd.read_csv(OUT.parent / "gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni[uni.cohort == "external"].drop(columns="cohort").set_index("key").apply(pd.to_numeric)
print("ma tran ho: NDARO cu", Xold.shape, "| thong nhat (NCBI AMRFinderPlus)", uni.shape)


def rule(Xf, d):
    fam = [f for f in CN.FAM_DRUG[d] if f in Xf.columns]
    return (Xf[fam].sum(axis=1) > 0).astype(int)


def evalset(y, r):
    idx = y.dropna().index.intersection(r.index); yy = y[idx]; rr = r[idx]
    R = int((yy == 1).sum()); S = int((yy == 0).sum())
    fn = int(((rr == 0) & (yy == 1)).sum()); fp = int(((rr == 1) & (yy == 0)).sum())
    return dict(n=len(idx), R=R, FN=fn, FP=fp, VME=round(fn / R, 4) if R else np.nan, ME=round(fp / S, 4) if S else np.nan)


res = []
for variant in ("clsi", "chot"):
    cl, ymic = tabs[variant]
    new = ymic.where(lab_ph.isna())
    for ann, Xf in (("thong_nhat", uni), ("NDARO_cu", Xold)):
        for d in PRIMARY:
            r = rule(Xf, d)
            for name, y in (("(a) nhan lab 29/11", lab_ph[d]), ("(b) o moi tu MIC", new[d]),
                            ("(c) Saintpaul, o moi", new[d][serovar == "Saintpaul"])):
                res.append(dict(bien_the=variant, chu_giai=ann, thuoc=d, tap=name, **evalset(y, r)))
r2 = pd.DataFrame(res); r2.to_csv(OUT / "d2_rule_on_new_labels.csv", index=False)
for variant in ("clsi", "chot"):
    for ann in ("thong_nhat", "NDARO_cu"):
        q = r2[(r2.bien_the == variant) & (r2.chu_giai == ann)]
        print(f"--- bien the {variant}, chu giai {ann}")
        print(q.pivot(index="thuoc", columns="tap", values=["n", "R", "FN", "FP", "VME", "ME"]).reindex(PRIMARY).to_string())
        g = q.groupby("tap")[["R", "FN", "FP", "n"]].sum()
        g["VME_gop"] = (g.FN / g.R).round(4); g["ME_gop"] = (g.FP / (g.n - g.R)).round(4)
        g["VME_tb"] = q.groupby("tap").VME.mean().round(4); g["ME_tb"] = q.groupby("tap").ME.mean().round(4)
        print(g.to_string())

# theo serovar, bien the clsi, chu giai thong nhat, tat ca nhan lab gop
cl, ymic = tabs["clsi"]; comb = lab_ph.where(lab_ph.notna(), ymic)
rows = []
for d in PRIMARY:
    r = rule(uni, d)
    for sname in sorted(serovar.dropna().unique()):
        rows.append(dict(thuoc=d, serovar=sname, **evalset(comb[d][serovar == sname], r)))
bs = pd.DataFrame(rows); bs.to_csv(OUT / "d2_rule_by_serovar_combined.csv", index=False)
print("--- luat tren toan bo nhan lab gop (clsi, chu giai thong nhat), theo serovar: VME")
print(bs.pivot(index="serovar", columns="thuoc", values="VME").reindex(columns=PRIMARY).to_string())
print(bs.pivot(index="serovar", columns="thuoc", values="R").reindex(columns=PRIMARY).to_string())
tot = bs.groupby("thuoc")[["n", "R", "FN", "FP"]].sum().reindex(PRIMARY)
tot["VME"] = (tot.FN / tot.R).round(4); tot["ME"] = (tot.FP / (tot.n - tot.R)).round(4); print(tot.to_string())
tot.to_csv(OUT / "d2_rule_combined_total.csv")

# ------------------------------------------------------------------ D3 nhan may so voi nhan do moi
print("=" * 30, "D3 nhan may so voi nhan do moi")
rows = []
for variant in ("clsi",):
    cl, ymic = tabs[variant]; new = ymic.where(lab_ph.isna())
    for d in DRUGS:
        m = new[d].notna() & mach[d].notna()
        if m.sum() == 0:
            continue
        a = new[d][m]; b = mach[d][m]
        rows.append(dict(thuoc=d, n=int(m.sum()), R_do=int((a == 1).sum()), trung=round(float((a == b).mean()), 4),
                         may_bo_sot=round(float(((b == 0) & (a == 1)).sum() / max((a == 1).sum(), 1)), 4),
                         may_bao_nham=round(float(((b == 1) & (a == 0)).sum() / max((a == 0).sum(), 1)), 4)))
d3 = pd.DataFrame(rows); print(d3.to_string(index=False)); d3.to_csv(OUT / "d3_machine_vs_new_lab.csv", index=False)
# nhan dang dung (lan may) so voi nhan do gop
rows = []
for d in DRUGS:
    m = comb[d].notna() & used[d].notna()
    rows.append(dict(thuoc=d, n=int(m.sum()), dang_dung_trung_do=round(float((comb[d][m] == used[d][m]).mean()), 4),
                     R_do=round(float(comb[d][m].mean()), 4), R_dang_dung=round(float(used[d][m].mean()), 4)))
print(pd.DataFrame(rows).to_string(index=False))
