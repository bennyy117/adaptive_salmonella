# -*- coding: utf-8 -*-
"""audit docs_a, buoc 2: 17 bo gen mang gyrA mot minh co MIC ciprofloxacin (deck 57, slide two_more).
Slide noi: cao nhat dung bang nguong (1), 'khang tu 1', va bang method noi 0 tren 93 khang.
Kiem: MIC tho, dau, kieu hinh ghi san, tieu chuan, nhan trong bang nhan, nguon nhan."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 80); pd.set_option("display.max_rows", 500)

def keyed(p):
    f = pd.read_csv(p, dtype=str); f = f.set_index(f.columns[0]); f.index.name = "genome_id"; return f

lab = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv").apply(pd.to_numeric, errors="coerce")
src = keyed(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
meta = keyed(ROOT / "results/seqgraph_data/external_meta.csv")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
ext = uni[uni.cohort == "external"].set_index("key").drop(columns="cohort").apply(pd.to_numeric)
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
print("ban ghi tho:", raw.shape, "| evidence:", raw.evidence.value_counts(dropna=False).to_dict())

FAM_CIP = ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"]
solo_all = ext.index[(ext["gyrA"] > 0) & (ext[[f for f in FAM_CIP if f != "gyrA"]].max(axis=1) == 0)]
y = lab["CIP"].reindex(ext.index)
solo_lab = [k for k in solo_all if not np.isnan(y[k])]
print(f"gyrA mot minh trong 2.518: {len(solo_all)} | co nhan CIP: {len(solo_lab)} | khang: {int(y[solo_lab].sum())}")
print("nguon nhan CIP cua 93:", src.loc[solo_lab, "CIP"].value_counts(dropna=False).to_dict())

cip = raw[(raw.antibiotic == "ciprofloxacin")].copy()
cl = cip[cip.evidence == "Laboratory Method"].copy()
cl["mic"] = pd.to_numeric(cl.measurement_value, errors="coerce")
print("\nban ghi CIP phong thi nghiem:", len(cl), "| co MIC mg/L:", int((cl.mic.notna() & (cl.measurement_unit == "mg/L")).sum()),
      "| co kieu hinh ghi san:", int(cl.resistant_phenotype.notna().sum()))
print("kieu hinh ghi san (ban ghi lab CIP):", cl.resistant_phenotype.value_counts(dropna=False).to_dict())
print("tieu chuan:", cl.testing_standard.value_counts(dropna=False).to_dict())
print("nam tieu chuan:", cl.testing_standard_year.value_counts(dropna=False).head(8).to_dict())
print("phuong phap:", cl.laboratory_typing_method.value_counts(dropna=False).to_dict())

s = cl[cl.genome_id.isin(solo_lab)]
sm = s[s.mic.notna()]
print(f"\nban ghi lab CIP cua 93 bo gen gyrA mot minh: {len(s)} ({s.genome_id.nunique()} bo gen) | co MIC: {len(sm)} ({sm.genome_id.nunique()} bo gen)")
cols = ["genome_id", "measurement_sign", "measurement_value", "measurement_unit", "resistant_phenotype", "laboratory_typing_method", "testing_standard", "testing_standard_year", "vendor"]
out = sm[cols].copy(); out["serovar"] = out.genome_id.map(meta.serovar); out["nam"] = out.genome_id.map(meta.year)
out["nhan"] = out.genome_id.map(y); out["nguon"] = out.genome_id.map(src["CIP"])
print(out.sort_values("measurement_value").to_string(index=False))

# xep lop CLSI M100 hien hanh cho Salmonella, CIP: S <= 0,06; I 0,12 toi 0,5; R >= 1 (dung so cua part_d.py: (0.06, 1))
def clsi_cip(v, sign):
    if pd.isna(v): return "?"
    sign = "=" if pd.isna(sign) else sign
    lo = v * 2 if sign == ">" else (0.0 if sign in ("<", "<=") else v)
    hi = np.inf if sign in (">", ">=") else (v / 2 if sign == "<" else v)
    if lo >= 1: return "R"
    if hi <= 0.06: return "S"
    if lo > 0.06 and hi < 1: return "I"
    return "?"
out["clsi"] = [clsi_cip(float(v), sg) for v, sg in zip(out.measurement_value, out.measurement_sign)]
g = out.groupby("genome_id").clsi.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
print("\n17 bo gen gyrA mot minh co MIC, xep lop CLSI (S<=0,06; I 0,12 toi 0,5; R>=1):", g.value_counts().to_dict())
print("nhan trong bang nhan cua chung:", y[g.index].value_counts(dropna=False).to_dict(), "| nguon:", src.loc[g.index, "CIP"].value_counts(dropna=False).to_dict())

# toan bo o CIP co ca MIC lan kieu hinh trong 2.518: nhan dang dung so voi CLSI tu MIC
allm = cl[cl.mic.notna() & (cl.measurement_unit == "mg/L") & cl.genome_id.isin(ext.index)].copy()
allm["clsi"] = [clsi_cip(float(v), sg) for v, sg in zip(allm.measurement_value, allm.measurement_sign)]
gg = allm.groupby("genome_id").clsi.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
tab = pd.DataFrame(dict(clsi=gg, nhan=y.reindex(gg.index), nguon=src["CIP"].reindex(gg.index)))
print("\nmoi bo gen trong 2.518 co MIC CIP: xep lop CLSI x nhan dang dung")
print(pd.crosstab(tab.clsi, tab.nhan.fillna(-1).map({0.0: "nhan 0", 1.0: "nhan 1", -1.0: "khong nhan"})).to_string())
print("nguon nhan theo lop CLSI:"); print(pd.crosstab(tab.clsi, tab.nguon.fillna("khong")).to_string())
# nen CIP: bao nhieu ban ghi bi chan trai
bg = ext.index[ext[FAM_CIP].max(axis=1) == 0]
b = allm[allm.genome_id.isin(bg)]
print(f"\nnen CIP (khong ho nao duoc liet): {b.genome_id.nunique()} bo gen co MIC | dau va gia tri:")
print(b.groupby([b.measurement_sign.fillna('='), "measurement_value"]).size().to_string())
