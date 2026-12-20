"""Dot CG: o luat sai co don vao nhan chu o ca chin thuoc chinh khong (dem thu muoi chin).

  /c/Python313/python.exe code/gr1_catalog/part_cg.py > results/gr1_catalog_20261208/part_cg_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CG.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
Xe, Ye, sv = K.load_external()
keys = list(Xe.index)
TEN = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone", "CHL": "chloramphenicol",
       "FIS": "sulfisoxazole", "FOX": "cefoxitin", "TET": "tetracycline", "NAL": "nalidixic acid", "GEN": "gentamicin"}
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"')) for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
chu = raw[(raw.evidence != "Computational Method") & raw.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
rows = []
for d, ten in TEN.items():
    co_chu = set(chu.loc[chu.antibiotic == ten, "genome_id"])
    for k in keys:
        v = Ye.at[k, d]
        if pd.isna(v):
            continue
        luat = any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set()))
        rows.append(dict(thuoc=d, khoa=k, nhan=int(v), luat=int(luat), nguon="chu" if k in co_chu else "MIC"))
D = pd.DataFrame(rows); D.to_csv(OUT / "cg_nguon_nhan.csv", index=False)
print(f"o co nhan: {len(D)} | nguon: {D.nguon.value_counts().to_dict()}")
tab = []
for d in list(TEN) + ["gop"]:
    q = D if d == "gop" else D[D.thuoc == d]
    for ng in ("chu", "MIC"):
        r = q[q.nguon == ng]
        pos = r[r.luat == 1]; res = r[r.nhan == 1]
        tab.append(dict(thuoc=d, nguon=ng, o=len(r), luat_goi=len(pos), bao_nham=int((pos.nhan == 0).sum()),
                        ti_le_bao_nham=float((pos.nhan == 0).mean()) if len(pos) else np.nan,
                        khang=len(res), bo_sot=int((res.luat == 0).sum()),
                        ti_le_bo_sot=float((res.luat == 0).mean()) if len(res) else np.nan))
T = pd.DataFrame(tab); T.round(4).to_csv(OUT / "cg_theo_thuoc.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(4).to_string(index=False))
g = T[T.thuoc == "gop"].set_index("nguon")
f1, f2 = g.at["chu", "ti_le_bao_nham"], g.at["MIC", "ti_le_bao_nham"]
m1, m2 = g.at["chu", "ti_le_bo_sot"], g.at["MIC", "ti_le_bo_sot"]
P = T[T.thuoc != "gop"].pivot_table(index="thuoc", columns="nguon", values="ti_le_bao_nham")
n3 = int((P["chu"] > P["MIC"]).sum())
print("\n" + "=" * 30, "cham du doan")
print(f"CG1 du doan: bao nham nhan chu it nhat gap doi nhan MIC -> {f1:.4f} so voi {f2:.4f} -> {'dat' if f1 >= 2 * f2 else 'TRUOT'}")
print(f"CG2 du doan: bo sot nhan chu it nhat gap ruoi nhan MIC -> {m1:.4f} so voi {m2:.4f} -> {'dat' if m1 >= 1.5 * m2 else 'TRUOT'}")
print(f"CG3 du doan: bao nham nhan chu cao hon o it nhat 5 tren 9 thuoc -> {n3}/9 -> {'dat' if n3 >= 5 else 'TRUOT'}")
