"""Dot GF: chon bo gen xet va lay khang sinh do phong thi nghiem BV-BRC cho cac luot chay quanh chung, SAU khi viet PREREGISTRATION_GF.md.

  /c/Python313/python.exe -P code/gr1_era/gf_lay.py > results/lang_gieng_kh_20270102/gf_lay_console.txt
"""
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lang_gieng_kh_20270102"
sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
R = pd.read_csv(ROOT / "results/quet_du_an_20261231/gd_ena_prjna292661.tsv", sep="\t", dtype=str)
R["so"] = pd.to_numeric(R.run_accession.str.extract(r"(\d+)$")[0], errors="coerce")
R = R.sort_values("so").reset_index(drop=True)
B = pd.read_csv(ROOT / "results/quet_du_an_20261231/gd_bvbrc_theo_sra.csv", dtype=str)
m = {}
for g, s in zip(B.genome_id, B.sra_accession.fillna("")):
    for r in s.replace(";", ",").split(","):
        r = r.strip()
        if r and r not in m:
            m[r] = g
R["bo_gen"] = R.run_accession.map(m).fillna("")
G = pd.read_csv(ROOT / "results/lech_ban_ghi_20261228/fu_da_so.csv", dtype={"bo_gen": str}).set_index("bo_gen")
BO = {f"SRR{i}" for i in range(3664702, 3664715)}
R["cohort"] = R.bo_gen.isin(G.index)
R["o_sai"] = R.bo_gen.map(G.o_sai).fillna(False).astype(bool)
xet = R[R.cohort & ~R.run_accession.isin(BO)]
co = xet[xet.o_sai]
rng = np.random.default_rng(2026)
kh = xet[~xet.o_sai]
dc = kh.iloc[np.sort(rng.choice(len(kh), min(100, len(kh)), replace=False))]
V = pd.concat([co.assign(vai="co_o_sai"), dc.assign(vai="doi_chung")])
V[["run_accession", "bo_gen", "vai"]].to_csv(OUT / "gf_xet.csv", index=False)
print(f"bo gen cohort trong du an: {int(R.cohort.sum())} | co o sai (ngoai bo xoay): {len(co)} | doi chung: {len(dc)}")
can = set()
for i in V.index:
    for j in range(max(0, i - 12), min(len(R), i + 13)):
        g = R.bo_gen.iloc[j]
        if g and not R.cohort.iloc[j]:
            can.add(g)
can = sorted(can)
print(f"ban ghi ngoai cohort trong cac cua so can khang sinh do: {len(can)}")
rows = []
for k in range(0, len(can), 100):
    q = (f"genome_amr/?in(genome_id,({','.join(can[k:k + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,"
         "measurement_sign,measurement_value)&limit(5000)")
    for lan in range(6):
        try:
            rows += json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                      timeout=300, context=CTX).read())
            break
        except Exception as e:  # noqa: BLE001
            print("  thu lai", lan + 1, type(e).__name__); time.sleep(10 * (lan + 1))
pd.DataFrame(rows).to_csv(OUT / "gf_bvbrc_amr.csv", index=False)
R.to_csv(OUT / "gf_thu_tu_luot.csv", index=False)
print(f"dong khang sinh do: {len(rows)}")
print("XONG")
