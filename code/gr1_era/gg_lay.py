"""Dot GG: lay metadata cua moi bo gen Salmonella co AMR Panel tren BV-BRC, SAU khi viet PREREGISTRATION_GG.md. Chi lay va luu.

  /c/Python313/python.exe -P code/gr1_era/gg_lay.py > results/quet_csdl_20270103/gg_lay_console.txt
"""
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/quet_csdl_20270103"
sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
truong = "genome_id,genome_name,serovar,mlst,sra_accession,bioproject_accession,biosample_accession,collection_year,strain,isolation_source"
rows = []
for k in range(0, 25000, 2500):
    q = (f"genome/?eq(genus,Salmonella)&eq(antimicrobial_resistance_evidence,AMR%20Panel)&select({truong})&sort(+genome_id)&limit(2500,{k})")
    for lan in range(6):
        try:
            d = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                  timeout=600, context=CTX).read())
            break
        except Exception as e:  # noqa: BLE001
            print("  thu lai", lan + 1, type(e).__name__, flush=True); time.sleep(15 * (lan + 1)); d = []
    rows += d
    print(f"  {k + len(d)} ban ghi", flush=True)
    if len(d) < 2500:
        break
M = pd.DataFrame(rows).drop_duplicates("genome_id")
M.to_csv(OUT / "gg_bvbrc_meta.csv", index=False)
print(f"ban ghi: {len(M)}")
print("XONG")
