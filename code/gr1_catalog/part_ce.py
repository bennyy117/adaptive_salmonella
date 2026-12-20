"""Dot CE: bao nham streptomycin co phai chuyen nguong khong (dem thu muoi tam).

  /c/Python313/python.exe code/gr1_catalog/part_ce.py > results/gr1_catalog_20261208/part_ce_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CE.md. Nguon nhan dung lai dung thu tu cua part_aw.py.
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
SVS = pd.Series(np.asarray(sv), index=keys)
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
lab = pd.to_numeric(AW["STR"].reindex(keys), errors="coerce")
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"')) for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}
ver = rc.set_index("key").amrfinder_version
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw = raw[raw.genome_id.isin(keys) & (raw.antibiotic.str.lower() == "streptomycin")]
chu = raw[(raw.evidence != "Computational Method") & raw.resistant_phenotype.isin(["Resistant", "Susceptible", "Intermediate"])]
co_chu = set(chu.genome_id)
mic = raw[(raw.evidence == "Laboratory Method") & (raw.measurement_unit == "mg/L")].copy()
mic["v"] = pd.to_numeric(mic.measurement_value.str.split("/").str[0], errors="coerce")
mic_by = mic.groupby("genome_id").v.apply(lambda v: sorted(set(v.dropna())))

rows = []
for k in keys:
    if np.isnan(lab[k]):
        continue
    gay = sorted(a for a in al_by.get(k, set()) if "STR" in thuoc_of.get(a, set()))
    rows.append(dict(khoa=k, serovar=SVS[k], nhan=int(lab[k]), luat=int(bool(gay)), allele=" ".join(gay),
                     nguon="chu" if k in co_chu else "MIC", mic=" ".join(f"{v:g}" for v in mic_by.get(k, [])),
                     ban=ver.get(k)))
D = pd.DataFrame(rows); D.to_csv(OUT / "ce_streptomycin.csv", index=False)
FP = D[(D.luat == 1) & (D.nhan == 0)]
print(f"bo gen co nhan streptomycin: {len(D)} | nguon nhan: {D.nguon.value_counts().to_dict()} | luat goi khang: {int(D.luat.sum())} | "
      f"bao nham: {len(FP)} | bo sot: {int(((D.luat == 0) & (D.nhan == 1)).sum())}")
print("bao nham theo nguon:", FP.nguon.value_counts().to_dict(), "| theo phien ban:", FP.ban.value_counts().to_dict())
print("allele gay bao nham:", pd.Series(" ".join(FP.allele).split()).value_counts().head(6).to_dict())
fpm = FP[FP.mic != ""]
co1632 = fpm.mic.map(lambda m: any(float(x) in (16.0, 32.0) for x in m.split()))
print(f"bao nham co MIC ghi duoc: {len(fpm)} | trong do co MIC 16 hoac 32: {int(co1632.sum())}")
print("MIC cua bao nham:", fpm.mic.value_counts().head(8).to_dict())
R_ = D[D.luat == 1]
tl = R_.groupby("nguon").nhan.agg(lambda v: float((v == 0).mean()))
print("ti phan nhan nhay khi luat goi khang, theo nguon:", tl.round(4).to_dict(), "| so bo gen:", R_.nguon.value_counts().to_dict())

print("\n" + "=" * 30, "cham du doan")
s1 = float((FP.nguon == "chu").mean())
print(f"CE1 du doan: it nhat 60 phan tram bao nham co nhan tu chu -> {s1:.4f} -> {'dat' if s1 >= 0.6 else 'TRUOT'}")
s2 = float(co1632.mean()) if len(fpm) else float("nan")
print(f"CE2 du doan: it nhat 60 phan tram bao nham co MIC ghi duoc mang MIC 16 hoac 32 -> {s2:.4f} -> {'dat' if s2 >= 0.6 else 'TRUOT'}")
a, b = tl.get("chu", np.nan), tl.get("MIC", np.nan)
print(f"CE3 du doan: ti phan nhay o nhan chu it nhat gap doi nhan MIC -> {a:.4f} so voi {b:.4f} -> {'dat' if a >= 2 * b else 'TRUOT'}")
