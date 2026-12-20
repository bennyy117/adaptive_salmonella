"""Dem thu nam (08/12/2026): em tu xac minh cac phat hien LON cua dot kiem toan doc lap.

  python code/gr1_audit/xac_minh_dem5.py > results/gr1_audit_20261208/xac_minh_dem5_console.txt

Cac agent phan xu cheo cua dot kiem toan khong chay duoc (het han muc), nen moi phat hien lon ma
em dinh hanh dong theo deu duoc tinh lai o day bang ma cua chinh em, doc thang tep goc, khong goi
cat.py hay common.py. Bon muc:
  1. Bo gen ngoai bi dem hai lan (cung BioSample).
  2. Muc nen "khang ma trong ho gene" cua cohort ngoai co dong nhat giua cac serovar khong, va mau
     so nao cho ra khoang cach giua hai cohort.
  3. Nhan CIP cua hai cohort co tach trung gian khoi nhay khong.
  4. MIC CIP do that cua bo gen mang rieng gyrA hoac qnr.
"""
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, chi2_contingency

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results"
DRUG6 = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]


def keyed(path):
    f = pd.read_csv(path, dtype=str)
    return f.set_index(f.columns[0])


# ------------------------------------------------------------------ nap
uni = pd.read_csv(RES / "gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
fam_cols = [c for c in uni.columns if c not in ("cohort", "key")]
ext = uni[uni.cohort == "external"].set_index("key")[fam_cols].astype(int)
inn = uni[uni.cohort == "internal"].set_index("key")[fam_cols].astype(int)
lab = keyed(RES / "gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
src = keyed(RES / "gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
meta = keyed(RES / "seqgraph_data/external_meta.csv")
coh = ext.index.intersection(lab.index).intersection(meta.index)
print(f"cohort ngoai: {len(coh)} khoa bo gen (giao cua ma tran ho, bang nhan, meta)")
ext = ext.loc[coh]; lab = lab.loc[coh]; src = src.reindex(coh); sv = meta.serovar.loc[coh]

# ------------------------------------------------------------------ 1. trung BioSample
print("\n" + "=" * 30, "1. bo gen ngoai dem hai lan")
raw = pd.read_csv(RES / "gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
re_ = raw[(raw.cohort == "external") & raw.key.isin(coh)]
bs = re_.groupby("biosample_acc").key.nunique()
dup = bs[bs > 1]
print(f"khoa co BioSample: {re_.key.nunique()} | BioSample khac nhau: {re_.biosample_acc.nunique()} | "
      f"BioSample xuat hien o hai khoa tro len: {len(dup)} ({int(dup.sum())} khoa)")
asm = re_.groupby("biosample_acc").asm_acc.nunique()
print(f"  trong {len(dup)} cap ay, so cap cung mot asm_acc: {int((asm[dup.index] == 1).sum())}")
fam_same = 0
for b in dup.index:
    ks = re_.key[re_.biosample_acc == b].tolist()
    fam_same += int((ext.loc[ks].nunique(axis=0) == 1).all())
print(f"  so cap co hang ho gene giong het: {fam_same}")
ri = raw[raw.cohort == "internal"]
print(f"noi bo: {ri.key.nunique()} khoa, {ri.biosample_acc.nunique()} BioSample; "
      f"BioSample chung voi cohort ngoai: {len(set(ri.biosample_acc) & set(re_.biosample_acc))}")

# ------------------------------------------------------------------ 2. muc nen theo serovar
print("\n" + "=" * 30, "2. muc nen 'khang ma trong ho gene' cua cohort ngoai")
zero_e = ext.sum(axis=1) == 0
y = lab[DRUG6].apply(pd.to_numeric)
mic = src[DRUG6] == "MIC"
res_mic = ((y == 1) & mic).any(axis=1)
lab_mic = (y.notna() & mic).any(axis=1)
t = pd.DataFrame({"serovar": sv, "zero": zero_e, "R": res_mic, "co_nhan": lab_mic})
g = t[t.co_nhan].groupby("serovar").agg(n=("R", "size"), R=("R", "sum"),
                                         zero=("zero", "sum"))
g["R_zero"] = t[t.co_nhan & t.R & t.zero].groupby("serovar").size().reindex(g.index).fillna(0).astype(int)
g["ti_le_trong_trong_R"] = (g.R_zero / g.R).round(4)
g["ti_le_trong_ho_toan_bo"] = (g.zero / g.n).round(4)
g["ti_le_R_trong_trong_ho"] = (g.R_zero / g.zero.clip(lower=1)).round(4)
print("chi bo gen co nhan MIC o sau thuoc (nua MIC, nhu dot AK):")
print(g.to_string())
tot = g.sum(numeric_only=True)
print(f"gop: bo gen co khang {int(tot.R)}, trong ho gene {int(tot.R_zero)} = {tot.R_zero / tot.R:.4f}; "
      f"bo gen trong ho gene {int(tot.zero)}, trong so ay co khang {int(tot.R_zero)} = "
      f"{tot.R_zero / tot.zero:.4f}")
ct = np.array([g.R_zero.values, (g.R - g.R_zero).values])
print(f"dong nhat giua serovar (mau so = bo gen co khang), chi binh phuong p = "
      f"{chi2_contingency(ct)[1]:.3g} (it o nho, chi de tham khao)")
ct2 = np.array([g.R_zero.values, (g.zero - g.R_zero).values])
keep = g.zero.values > 0
print(f"dong nhat giua serovar (mau so = bo gen trong ho gene), chi binh phuong p = "
      f"{chi2_contingency(ct2[:, keep])[1]:.3g}")

# noi bo, cung dinh nghia
s = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
s["key"] = s["NCBI Accession Number"].map(m)
s = s.set_index("key")
inn = inn.reindex(s.index)
yr = s["Data Year"].str.rstrip("*").astype(int)
zero_i = inn.sum(axis=1) == 0
res_i = pd.concat([(s[f"{d} Concl"] == "R") for d in DRUG6], axis=1).any(axis=1)
for ten, mm in (("ca cohort", yr > 0), ("2015 toi 2016", yr <= 2016), ("2017 toi 2022", yr >= 2017)):
    a = int((res_i & zero_i & mm).sum()); b = int((res_i & mm).sum()); c = int((zero_i & mm).sum())
    print(f"noi bo, {ten}: co khang {b}, trong ho gene {a} = {a / b:.4f} | bo gen trong ho gene {c}, "
          f"co khang {a} = {a / c:.4f}")
a_e, z_e = int(tot.R_zero), int(tot.zero)
for ten, mm in (("ca cohort", yr > 0), ("2015 toi 2016", yr <= 2016), ("2017 toi 2022", yr >= 2017)):
    a = int((res_i & zero_i & mm).sum()); c = int((zero_i & mm).sum())
    p = fisher_exact([[a, c - a], [a_e, z_e - a_e]])[1]
    print(f"  mau so bo gen trong ho gene, noi bo {ten} so voi ngoai: {a}/{c} so voi {a_e}/{z_e}, "
          f"Fisher hai phia p = {p:.3g}")
o = yr <= 2016
a1, c1 = int((res_i & zero_i & o).sum()), int((res_i & o).sum())
a2, c2 = int((res_i & zero_i & ~o).sum()), int((res_i & ~o).sum())
print(f"hai thoi ky noi bo, mau so bo gen co khang: {a1}/{c1} so voi {a2}/{c2}, Fisher hai phia p = "
      f"{fisher_exact([[a1, c1 - a1], [a2, c2 - a2]])[1]:.3g}, ti so {(a1 / c1) / (a2 / c2):.1f}")
z1, z2 = int((zero_i & o).sum()), int((zero_i & ~o).sum())
print(f"hai thoi ky noi bo, mau so bo gen trong ho gene: {a1}/{z1} so voi {a2}/{z2}, Fisher hai phia p = "
      f"{fisher_exact([[a1, z1 - a1], [a2, z2 - a2]])[1]:.3g}, ti so {(a1 / z1) / (a2 / z2):.1f}")

# ------------------------------------------------------------------ 3. nhan CIP
print("\n" + "=" * 30, "3. nhan CIP co tach trung gian khoi nhay khong")


def toks(x):
    return [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)


TOK = {"AMP": "A", "AUG": "Au", "AXO": "Ax", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T"}
pat = s["Resistance Pattern"].map(toks)
print("token trong cot kieu hinh co mat khi Concl la R hay ca I (bay thuoc co MIC):")
for d, tk in TOK.items():
    c = s[f"{d} Concl"]
    has = pat.map(lambda p, tk=tk: tk in p)
    if d == "AXO":
        has = pat.map(lambda p: "Cx" in p or "Ax" in p)
    print(f"  {d}: R co token {int((has & (c == 'R')).sum())}/{int((c == 'R').sum())} | "
          f"I co token {int((has & (c == 'I')).sum())}/{int((c == 'I').sum())}")
print("  token 'Cip(I/R)' trong cot kieu hinh:", int(pat.map(lambda p: "Cip(I/R)" in p).sum()),
      "| trong cot du doan cua NARMS:",
      int(s["Predictive Resistance Pattern"].fillna("").str.contains(r"Cip\(I/R\)", regex=True).sum()))
print("  => noi bo, nhan CIP = 1 chi khi kieu hinh ghi khang; moi bo gen trung gian mang nhan 0.")

ycip = pd.to_numeric(lab["CIP"])
print(f"ngoai: o CIP co nhan {int(ycip.notna().sum())}, khang {int((ycip == 1).sum())}; nguon: "
      f"{src['CIP'][ycip.notna()].value_counts().to_dict()}")
lab_all = keyed(RES / "gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
yall = pd.to_numeric(lab_all["CIP"])
print(f"  bang nhan day du ({len(lab_all)} bo gen): CIP khang {int((yall == 1).sum())}; trong cohort "
      f"{len(coh)}: {int((yall.reindex(coh) == 1).sum())}; so bo gen khang CIP khong vao duoc cohort: "
      f"{int((yall == 1).sum()) - int((yall.reindex(coh) == 1).sum())}")
miss = yall[(yall == 1) & ~yall.index.isin(coh)].index
print("  serovar cua cac bo gen khang CIP bi rot:", meta.serovar.reindex(miss).value_counts().to_dict())

# ------------------------------------------------------------------ 4. MIC CIP do that
print("\n" + "=" * 30, "4. MIC CIP do that cua bo gen mang rieng gyrA hoac qnr (CLSI: S <= 0.06, R >= 1)")
rawamr = pd.read_csv(RES / "gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
r = rawamr[(rawamr.antibiotic == "ciprofloxacin") & (rawamr.evidence == "Laboratory Method")].copy()
r["v"] = pd.to_numeric(r.measurement_value, errors="coerce")
r = r[r.v.notna() & r.genome_id.isin(coh) & (r.measurement_unit == "mg/L")]


def lop(row):
    sign = row.measurement_sign.strip() if isinstance(row.measurement_sign, str) else ""
    v = row.v
    if sign in ("<=", "<") and v <= 0.06:
        return "S"
    if sign in (">", ">=") and v >= 1:
        return "R"
    if sign in ("", "=", "=="):
        return "S" if v <= 0.06 else ("R" if v >= 1 else "I")
    return "?"


r["lop"] = r.apply(lop, axis=1)
cls = r.groupby("genome_id").lop.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung_dot")
listed = ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"]
X = ext.loc[cls.index, listed]
nhom = np.where((X.gyrA > 0) & (X[["qnr", "parC", "aac6Ib-cr", "oqx"]].sum(axis=1) == 0), "chi gyrA",
       np.where((X.qnr > 0) & (X[["gyrA", "parC", "aac6Ib-cr", "oqx"]].sum(axis=1) == 0), "chi qnr",
       np.where(X.sum(axis=1) == 0, "khong ho nao", "ho khac hoac to hop")))
print(pd.crosstab(pd.Series(nhom, index=cls.index, name="nhom"), cls.rename("lop_CLSI")).to_string())
lab_g = ycip.reindex(cls.index)
print("doi chieu voi nhan dang dung o nhom chi gyrA:",
      pd.crosstab(cls[nhom == "chi gyrA"], lab_g[nhom == "chi gyrA"].fillna(-1)).to_dict())
