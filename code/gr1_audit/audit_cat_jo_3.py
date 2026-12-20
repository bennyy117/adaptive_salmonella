"""Kiem toan doc lap, ho claim cat_jo, phan 3: cac phep kiem phu quanh C1, C2, C4, C5.

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_3.py > results/gr1_audit_20261208/cat_jo_3_console.txt

(a) nguon goc that cua nhan (ban ghi tho) cho moi o; (b) bo gen trung biosample; (c) soat lai danh muc chi tren
o MIC / chi tren o kieu hinh; (d) CIP: 86 bo gen khang bi loai khoi cohort va bang QRDR cua chinh du an;
(e) aph mot minh co mang ant hay khong; (f) dem allele; (g) cohort noi bo: ant va gyrA.
"""
import sys
import re
import numpy as np
import pandas as pd

import audit_cat_jo_lib as L

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 500)

E = L.Ext()
ALL = np.ones(len(E.XA), bool)
ROOT = L.ROOT
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL",
      "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET", "ciprofloxacin": "CIP",
      "nalidixic acid": "NAL", "gentamicin": "GEN"}

# ============================================================================= (a) nguon goc nhan
print("=" * 100)
print("(a) Nhan 'kieu_hinh' trong bang lab_plus_mic co phai du doan cua may khong? Doc ban ghi tho.")
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.antibiotic.isin(AB)].copy()
raw["drug"] = raw.antibiotic.map(AB)
print("evidence x co kieu hinh S/R (10 thuoc, moi bo gen):")
print(pd.crosstab(raw.evidence.fillna("(trong)"), raw.resistant_phenotype.fillna("(trong)")).to_string())
keyset = set(E.keys)
rc = raw[raw.genome_id.isin(keyset)]
sr = rc[rc.resistant_phenotype.isin(["Resistant", "Susceptible"])]
lab_sr = set(zip(sr[sr.evidence == "Laboratory Method"].genome_id, sr[sr.evidence == "Laboratory Method"].drug))
nan_sr = set(zip(sr[sr.evidence.isna()].genome_id, sr[sr.evidence.isna()].drug))
comp_sr = set(zip(sr[sr.evidence == "Computational Method"].genome_id, sr[sr.evidence == "Computational Method"].drug))
mic_lab = rc[(rc.evidence == "Laboratory Method") & (rc.measurement_unit == "mg/L") & pd.to_numeric(rc.measurement_value, errors="coerce").notna()]
lab_mic = set(zip(mic_lab.genome_id, mic_lab.drug))
tot = dict(kieu_hinh=0, kh_co_lab=0, kh_chi_nan=0, kh_khong_gi=0, MIC=0, mic_co_lab=0)
per_method = {}
for d in L.DRUGS:
    s = E.S[d]
    for k in E.keys[(s == "kieu_hinh").to_numpy()]:
        tot["kieu_hinh"] += 1
        if (k, d) in lab_sr:
            tot["kh_co_lab"] += 1
        elif (k, d) in nan_sr:
            tot["kh_chi_nan"] += 1
        else:
            tot["kh_khong_gi"] += 1
    for k in E.keys[(s == "MIC").to_numpy()]:
        tot["MIC"] += 1
        tot["mic_co_lab"] += (k, d) in lab_mic
print(f"o nguon 'kieu_hinh' trong cohort 2.518: {tot['kieu_hinh']} | co it nhat mot ban ghi Laboratory Method mang S/R: {tot['kh_co_lab']}"
      f" | chi co ban ghi evidence trong: {tot['kh_chi_nan']} | khong co ban ghi nao: {tot['kh_khong_gi']}")
print(f"o nguon 'MIC': {tot['MIC']} | co ban ghi Laboratory Method kem MIC mg/L: {tot['mic_co_lab']}")
n_cells = int(E.Y.notna().to_numpy().sum())
print(f"=> trong {n_cells} o co nhan cua cohort, so o dua tren du doan cua may: 0 (bang nay chi lay ban ghi khong phai may);"
      f" ti le 'kieu_hinh' {tot['kieu_hinh'] / n_cells:.1%}, 'MIC' {tot['MIC'] / n_cells:.1%}")
m_ = sr[sr.evidence == "Laboratory Method"].copy()
print("phuong phap do cua cac ban ghi lab co S/R (cohort 2.518, 10 thuoc):", m_.laboratory_typing_method.fillna("(trong)").value_counts().to_dict())

# ============================================================================= (b) trung biosample
print("\n" + "=" * 100)
print("(b) Bo gen trung nhau (cung biosample) trong cohort ngoai")
calls = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
cr = calls[calls.cohort == "external"].set_index("key").loc[E.keys]
dup = cr.biosample_acc.duplicated(keep=False)
print(f"so bo gen chia chung biosample voi bo gen khac: {int(dup.sum())} | so biosample bi lap: {int(cr.biosample_acc[dup].nunique())} | "
      f"biosample trong: {int(cr.biosample_acc.isna().sum())}")
bs = cr.biosample_acc.to_numpy()
CAP = [("blaHERA", "AXO"), ("gyrA", "CIP"), ("aph", "GEN"), ("ant", "GEN")]
for f, d in CAP:
    y = E.Y[d].to_numpy()
    has = ~np.isnan(y)
    other = np.zeros(len(y), bool)
    for g in L.ORIG[d]:
        if g != f and g in E.fidx:
            other |= E.carries(g)
    solo = has & E.carries(f) & ~other
    ub = pd.DataFrame({"bs": bs[solo], "y": y[solo]}).groupby("bs").y.agg(["size", "max", "min"])
    print(f"  {f} mot minh, {d}: {int(solo.sum())} bo gen = {len(ub)} biosample khac nhau | khang (theo biosample): {int(ub['max'].sum())}"
          f" | biosample co nhan mau thuan: {int((ub['max'] != ub['min']).sum())}")
# toan cohort: bo trung roi cham lai luat goc va luat sua
first = ~pd.Series(bs).duplicated(keep="first").to_numpy()
for name, cat in (("goc", L.ORIG), ("sua (bon dong)", L.REV)):
    fn = fp = 0
    for d in L.DRUGS:
        y = E.Y[d].to_numpy(); has = ~np.isnan(y) & first
        c = E.calls(cat, d)
        fn += int((has & (y == 1) & ~c).sum()); fp += int((has & (y == 0) & c).sum())
    print(f"  chi giu mot bo gen moi biosample ({int(first.sum())} bo gen), danh muc {name}: bo sot {fn}, bao nham {fp}")

# ============================================================================= (c) soat lai theo nguon nhan
print("\n" + "=" * 100)
print("(c) Soat lai 300 cap chi tren o nguon MIC, va chi tren o nguon kieu_hinh")
for srcname in ("MIC", "kieu_hinh"):
    Ysave = E.Y.copy()
    E.Y = Ysave.where(E.S == srcname)
    a = E.scan(ALL, L.ORIG)
    sai, thieu = E.flags(a)
    print(f"-- chi o '{srcname}': nhan theo thuoc { {d: int(E.Y[d].notna().sum()) for d in L.DRUGS} }")
    print("   liet sai:", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a[sai].iterrows()],
          "| thieu:", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a[thieu].iterrows()])
    for f, d in CAP:
        r = a[(a.thuoc == d) & (a.ho == f)].iloc[0]
        print(f"   {f}/{d}: n_don {int(r.n_don)}, khang {int(r.R_don)}")
    E.Y = Ysave

# ============================================================================= (d) CIP
print("\n" + "=" * 100)
print("(d) CIP: cohort 2.518 chi con 1 bo gen khang; 86 bo gen khang nam trong 157 bo gen bi loai")
lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str)
lab = lab.set_index(lab.columns[0])
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
meta = meta.set_index(meta.columns[0])
cip_all = pd.to_numeric(lab.CIP)
out_keys = [k for k in lab.index if k not in keyset]
print(f"bang nhan day du: nhan CIP {int(cip_all.notna().sum())}, khang {int((cip_all == 1).sum())} | trong cohort 2.518: nhan "
      f"{int(cip_all.reindex(E.keys).notna().sum())}, khang {int((cip_all.reindex(E.keys) == 1).sum())} | trong 157 bi loai: nhan "
      f"{int(cip_all.reindex(out_keys).notna().sum())}, khang {int((cip_all.reindex(out_keys) == 1).sum())}")
print("  serovar cua 157 bo gen bi loai:", meta.reindex(out_keys).serovar.value_counts().to_dict())
y = E.Y["CIP"].to_numpy(); has = ~np.isnan(y)
print("  moi ho co tap don tu 10 o CIP deu tu dong co p_don <= 0,25 vi ca cohort chi co 1 ca khang:")
a = E.scan(ALL, L.ORIG)
print(a[(a.thuoc == "CIP") & (a.n_don >= 10)].sort_values("n_don", ascending=False)[["ho", "liet", "n_don", "R_don", "p_don"]].head(12).round(3).to_string(index=False))
q = pd.read_csv(ROOT / "results/seqgraph_data/external_qrdr.csv", dtype=str)
q = q.set_index(q.columns[0]).apply(pd.to_numeric)
old = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", dtype=str)
old = old.set_index(old.columns[0])
oldq = (pd.to_numeric(old["Quinolone"]).fillna(0) > 0) | (pd.to_numeric(old["qnrS"]).fillna(0) > 0)
print("  bang QRDR cua chinh du an (results/seqgraph_data/external_qrdr.csv, doc residue 83/87 gyrA va 80/84 parC):")
for name, ks in (("cohort 2.518", list(E.keys)), ("157 bi loai", out_keys), ("ca 2.675", list(lab.index))):
    s = q.reindex(ks); c = cip_all.reindex(ks)
    g = ((s.gyrA_83_mut > 0) | (s.gyrA_87_mut > 0)).to_numpy()
    p = ((s.parC_80_mut > 0) | (s.parC_84_mut > 0)).to_numpy()
    qn = oldq.reindex(ks).fillna(False).to_numpy()
    cl = c.to_numpy()
    for lbl, m in (("gyrA dot bien, khong parC", g & ~p), ("gyrA dot bien, khong parC, khong qnr (chu giai cu)", g & ~p & ~qn), ("gyrA + parC", g & p)):
        n = int((m & ~np.isnan(cl)).sum()); k = int((m & (cl == 1)).sum())
        print(f"    {name:13s} {lbl}: co nhan CIP {n}, khang {k}" + (f" ({k / n:.3f})" if n else ""))
# MIC CIP do duoc: lop CLSI cua ca cohort
rcip = raw[(raw.drug == "CIP") & (raw.evidence == "Laboratory Method") & (raw.measurement_unit == "mg/L")].copy()
rcip["mic"] = pd.to_numeric(rcip.measurement_value, errors="coerce")
rcip = rcip[rcip.mic.notna()]
rcip["sign"] = rcip.measurement_sign.fillna("=")


def clsi_cip(mic, sign):
    lo_ = mic * 2 if sign == ">" else (0.0 if sign in ("<", "<=") else mic)
    hi_ = np.inf if sign in (">", ">=") else (mic / 2 if sign == "<" else mic)
    if lo_ >= 1:
        return "R"
    if hi_ <= 0.06:
        return "S"
    if lo_ > 0.06 and hi_ < 1:
        return "I"
    return "?"


rcip["cls"] = [clsi_cip(m, s) for m, s in zip(rcip.mic, rcip.sign)]
per = rcip.groupby("genome_id").cls.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
pc = per.reindex(E.keys)
print(f"  MIC CIP do bang phong thi nghiem, cohort 2.518: {int(pc.notna().sum())} bo gen | lop CLSI (S<=0,06; I 0,12-0,5; R>=1): {pc.value_counts().to_dict()}")
gy = E.carries("gyrA")
oth = np.zeros(len(E.XA), bool)
for g_ in L.ORIG["CIP"]:
    if g_ != "gyrA" and g_ in E.fidx:
        oth |= E.carries(g_)
solo_g = gy & ~oth
print(f"  gyrA mot minh: {int(solo_g.sum())} bo gen | co nhan CIP cua du an {int((solo_g & has).sum())} | co MIC CIP {int(pc[solo_g].notna().sum())}: {pc[solo_g].value_counts().to_dict()}")
print(f"  nen CIP (khong ho nao): co MIC {int(pc[~gy & ~oth].notna().sum())}: {pc[~gy & ~oth].value_counts().to_dict()}")
# neu nhan CIP = kieu hinh san co, bo sung bang MIC-CLSI o cho trong (bo I), nhu cach lam cho 8 thuoc kia
ycip = pd.Series(y, index=E.keys)
fill = pc.map({"R": 1.0, "S": 0.0})
y2 = ycip.where(ycip.notna(), fill)
print(f"  neu bo sung nhan CIP bang MIC-CLSI nhu 8 thuoc kia: nhan {int(y2.notna().sum())}, khang {int((y2 == 1).sum())} | gyrA mot minh: n {int((solo_g & y2.notna().to_numpy()).sum())}, "
      f"khang {int((solo_g & (y2 == 1).to_numpy()).sum())}")
# cac bo gen gyrA mot minh khong co nhan: ban ghi tho noi gi
nol = E.keys[solo_g & ~has]
rr = raw[(raw.drug == "CIP") & raw.genome_id.isin(set(nol)) & (raw.evidence == "Laboratory Method")]
print(f"  {len(nol)} bo gen gyrA mot minh KHONG co nhan CIP: ban ghi lab {len(rr)} tren {rr.genome_id.nunique()} bo gen | kieu hinh ghi san: "
      f"{rr.resistant_phenotype.fillna('(trong)').value_counts().to_dict()}")

# ============================================================================= (e) aph mot minh va ant
print("\n" + "=" * 100)
print("(e) 16 ca khang trong tap don aph cho GEN: co mang ant khong")
y = E.Y["GEN"].to_numpy(); has = ~np.isnan(y)
aph = E.carries("aph"); aac = E.carries("aac"); ant = E.carries("ant")
m = has & aph & ~aac
print(f"aph khong aac, co nhan GEN: {int(m.sum())}, khang {int((m & (y == 1)).sum())}")
print(f"   trong do CO ant: {int((m & ant).sum())}, khang {int((m & ant & (y == 1)).sum())} | KHONG ant: {int((m & ~ant).sum())}, khang {int((m & ~ant & (y == 1)).sum())}")
print(f"ant khong aac (bat ke aph): {int((has & ant & ~aac).sum())}, khang {int((has & ant & ~aac & (y == 1)).sum())}")
mm = has & ~aph & ~aac & ~ant
print(f"khong aac, khong aph, khong ant: {int(mm.sum())}, khang {int((mm & (y == 1)).sum())}")

# ============================================================================= (f) dem allele
print("\n" + "=" * 100)
print("(f) Dem allele ho aph o cohort ngoai (SUMMARY muc 2: 423, 417, 104, 77, 76, 60)")
cell = cr.AMR_genotypes
for al in ["aph(3'')-Ib", "aph(6)-Id", "aph(3')-Ia", "aph(6)-Ic", "aph(3')-IIa", "aph(4)-Ia"]:
    n_all = n_keep = n_any = 0
    for c in cell:
        if not isinstance(c, str):
            continue
        toks = [t.strip() for t in c.strip('"').split(",")]
        names_all = {t.partition("=")[0] for t in toks}
        names_keep = {t.partition("=")[0] for t in toks if t.partition("=")[2] not in L.DROP}
        n_all += al in names_all
        n_keep += al in names_keep
        n_any += al in c
    print(f"  {al:14s}: giu ca MISTRANSLATION/HMM {n_all} | bo MISTRANSLATION/HMM (dung quy tac cua ma tran ho) {n_keep} | chuoi con {n_any}")
call_all = calls[calls.cohort == "external"]
n423 = sum(isinstance(c, str) and "aph(3'')-Ib" in {t.strip().partition('=')[0] for t in c.strip('"').split(',')} for c in call_all.AMR_genotypes)
print(f"  (so dong ngoai trong unified_raw_calls.csv: {len(call_all)}; aph(3'')-Ib giu ca hau to: {n423})")

# ============================================================================= (g) noi bo
print("\n" + "=" * 100)
print("(g) Cohort noi bo: 3 bo gen mang ant, 6 bo gen gyrA mot minh, va cot du doan cua chinh NARMS")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
Xi = uni[uni.cohort == "internal"].set_index("key")[E.fams].astype(int)
ss = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
ss["gid"] = ss["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
ss = ss.set_index("gid").loc[Xi.index]
tok = ss["Resistance Pattern"].map(lambda p: [] if p.startswith("No ") else re.findall(r"[A-Z][a-z]*", p))
gen = tok.map(lambda t: "Gen" in t).to_numpy()
cipR = tok.map(lambda t: "Cip" in t).to_numpy()
nal = tok.map(lambda t: "Nal" in t).to_numpy()
a_ = Xi["ant"].to_numpy() == 1
print("3 bo gen noi bo mang ho ant:")
print(ss[a_][["Specimen ID", "Data Year", "Resistance Pattern", "Resistance Determinants", "Predictive Resistance Pattern"]].to_string(index=False))
print(f"   khang GEN theo kieu hinh: {int(gen[a_].sum())} tren {int(a_.sum())} | mang aac: {int((Xi['aac'].to_numpy()[a_] == 1).sum())}")
gy = Xi["gyrA"].to_numpy() == 1
oth = np.zeros(len(Xi), bool)
for g_ in L.ORIG["CIP"]:
    if g_ != "gyrA" and g_ in E.fidx:
        oth |= Xi[g_].to_numpy() == 1
print(f"gyrA mot minh (noi bo): {int((gy & ~oth).sum())} | co token Cip: {int((gy & ~oth & cipR).sum())} | co token Nal: {int((gy & ~oth & nal).sum())}")
print(ss[gy & ~oth][["Specimen ID", "Data Year", "Resistance Pattern", "Resistance Determinants", "Predictive Resistance Pattern"]].to_string(index=False))
pred_cip = ss["Predictive Resistance Pattern"].str.contains(r"Cip\(I/R\)", regex=True).to_numpy()
rule_cip = np.zeros(len(Xi), bool)
for g_ in L.ORIG["CIP"]:
    if g_ in E.fidx:
        rule_cip |= Xi[g_].to_numpy() == 1
rule_cip_rev = np.zeros(len(Xi), bool)
for g_ in L.REV["CIP"]:
    if g_ in E.fidx:
        rule_cip_rev |= Xi[g_].to_numpy() == 1
print(f"noi bo CIP: token Cip (khang) {int(cipR.sum())} | NARMS tu du doan 'Cip(I/R)' {int(pred_cip.sum())} | luat goc goi {int(rule_cip.sum())} | luat sua goi {int(rule_cip_rev.sum())}")
print(f"   trong {int((rule_cip & ~cipR).sum())} o 'bao nham' CIP cua luat goc, NARMS cung du doan Cip(I/R) o {int((rule_cip & ~cipR & pred_cip).sum())} o")
print("   (bang noi bo khong co cot MIC cua CIP, nen khong tach duoc muc trung gian; token 'Cip' chi la muc khang)")
by_era = {}
yr = ss["Data Year"].str.replace("*", "", regex=False).astype(int).to_numpy()
