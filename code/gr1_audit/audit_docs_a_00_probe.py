# -*- coding: utf-8 -*-
"""audit docs_a, buoc 0: tham do du lieu tho (khong qua helper cua du an).
Chi doc, khong ghi gi ngoai console."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(__file__).resolve().parents[2]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 80); pd.set_option("display.max_rows", 400)

lab = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", dtype=str).set_index("genome_id")
src = pd.read_csv(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv", dtype=str).set_index("genome_id")
meta = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str)
meta = meta.set_index(meta.columns[0])
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
ext = uni[uni.cohort == "external"].set_index("key").drop(columns="cohort").apply(pd.to_numeric)
print("nhan:", lab.shape, "| nguon:", src.shape, "| meta:", meta.shape, "| ho ngoai:", ext.shape)
print("khoa trung: nhan", lab.index.duplicated().sum(), "meta", meta.index.duplicated().sum(), "ho", ext.index.duplicated().sum())
L = lab.apply(pd.to_numeric, errors="coerce")
print("gia tri nhan khac 0/1:", sorted(set(np.unique(L.to_numpy()[~np.isnan(L.to_numpy())]))))
inn = L.index.isin(ext.index)
print("bo gen co nhan nam trong ma tran ho:", int(inn.sum()), "| ngoai ma tran:", int((~inn).sum()))
print("bo gen ma tran ho khong co trong bang nhan:", int((~ext.index.isin(L.index)).sum()), "| khong co trong meta:", int((~ext.index.isin(meta.index)).sum()))
print("\nso nhan / so khang, ca bang 2.675 va rieng 2.518:")
for d in L.columns:
    a = L[d]; b = L.loc[inn, d]
    print(f"  {d}: ca bang n {int(a.notna().sum())} R {int((a==1).sum())} | trong ma tran n {int(b.notna().sum())} R {int((b==1).sum())} | bi loai n {int(a.notna().sum()-b.notna().sum())} R {int((a==1).sum()-(b==1).sum())}")
print("\nserovar cua 157 bo gen bi loai:")
print(meta.reindex(L.index[~inn]).serovar.value_counts(dropna=False).to_string())
print("\nserovar cua 2.518 bo gen trong ma tran:")
print(meta.reindex(ext.index).serovar.value_counts(dropna=False).to_string())
out = L.index[~inn]
print("\nCIP cua nhom bi loai: ", L.loc[out, "CIP"].value_counts(dropna=False).to_dict())
print("nguon nhan CIP cua nhom bi loai:", src.loc[out, "CIP"].value_counts(dropna=False).to_dict())
print("nguon nhan CIP cua nhom trong ma tran:", src.loc[L.index[inn], "CIP"].value_counts(dropna=False).to_dict())
print("nam cua nhom bi loai:", meta.reindex(out).year.value_counts(dropna=False).head(12).to_dict())
