# -*- coding: utf-8 -*-
"""audit docs_a, buoc 3: dung 17 bo gen ma part_m.py dung cho (gyrA, CIP): gyrA mot minh trong ca 2.518,
co ban ghi MIC phong thi nghiem. Tai tao 'val' (dau > nhan 2, dau <,<= chia 2), roi xep lop CLSI."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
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
FAM_CIP = ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"]
solo = ext.index[(ext["gyrA"] > 0) & (ext[[f for f in FAM_CIP if f != "gyrA"]].max(axis=1) == 0)]
nen = ext.index[ext[FAM_CIP].max(axis=1) == 0]
cl = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence == "Laboratory Method")].copy()
cl["mic"] = pd.to_numeric(cl.measurement_value, errors="coerce")
cl = cl[cl.mic.notna() & (cl.measurement_unit == "mg/L")]
cl["sign"] = cl.measurement_sign.fillna("=")
cl["val"] = cl.mic * np.where(cl.sign == ">", 2.0, np.where(cl.sign.isin(["<", "<="]), 0.5, 1.0))
med = cl.groupby("genome_id").val.median()
a_s = med.reindex(solo).dropna(); a_n = med.reindex(nen).dropna()
print(f"gyrA mot minh co MIC: n {len(a_s)} | phan phoi {a_s.value_counts().sort_index().to_dict()} | trung vi {a_s.median()} | max {a_s.max()}")
print(f"nen co MIC: n {len(a_n)} | trung vi {a_n.median()} | phan phoi {a_n.value_counts().sort_index().to_dict()}")
u, p = mannwhitneyu(a_s, a_n, alternative="two-sided")
print(f"Mann Whitney hai phia p = {p:.3e} | Holm x3 = {min(1, 3 * p):.3e}")
print("\nban ghi tho cua 17 bo gen:")
s = cl[cl.genome_id.isin(a_s.index)].copy()
s["serovar"] = s.genome_id.map(meta.serovar); s["nam"] = s.genome_id.map(meta.year)
s["nhan_CIP"] = s.genome_id.map(lab["CIP"]); s["nguon"] = s.genome_id.map(src["CIP"])
print(s[["genome_id", "sign", "mic", "measurement_value", "resistant_phenotype", "laboratory_typing_method", "testing_standard", "testing_standard_year", "serovar", "nam", "nhan_CIP", "nguon"]]
      .sort_values(["mic", "genome_id"]).to_string(index=False))

def clsi(v, sign):
    lo = v * 2 if sign == ">" else (0.0 if sign in ("<", "<=") else v)
    hi = np.inf if sign in (">", ">=") else (v / 2 if sign == "<" else v)
    return "R" if lo >= 1 else ("S" if hi <= 0.06 else ("I" if (lo > 0.06 and hi < 1) else "?"))
s["clsi"] = [clsi(v, sg) for v, sg in zip(s.mic, s.sign)]
g = s.groupby("genome_id").clsi.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot")
print("\n17 bo gen theo lop CLSI M100 (Salmonella, CIP: S<=0,06, I 0,12-0,5, R>=1):", g.value_counts().to_dict())
print("co nhan trong bang nhan:", lab["CIP"].reindex(g.index).value_counts(dropna=False).to_dict())
# ti le boi so
print(f"\nti so trung vi: {a_s.median()} / {a_n.median()} = {a_s.median() / a_n.median():.1f} lan (nen da chia doi vi bi chan trai)")
bn = cl[cl.genome_id.isin(a_n.index)]
print("nen: ti le ban ghi bi chan trai (<= hoac <):", round(float(bn.sign.isin(['<', '<=']).mean()), 4), "| gia tri tho pho bien:", bn.groupby(['sign', 'mic']).size().sort_values(ascending=False).head(4).to_dict())
print(f"neu KHONG chia doi gia tri bi chan trai: trung vi nen = {bn.groupby('genome_id').mic.median().median()} -> it nhat {a_s.median() / bn.groupby('genome_id').mic.median().median():.1f} lan")
