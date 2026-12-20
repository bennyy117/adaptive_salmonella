"""Dot GC: lay khang sinh do phong thi nghiem tu BV-BRC cho bon ban ghi ngoai cohort trong bo 13 luot, SAU khi da viet PREREGISTRATION_GC.md.

  /c/Python313/python.exe -P code/gr1_era/gc_lay.py > results/xoay_20261230/gc_lay_console.txt
"""
import json
import ssl
import sys
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/xoay_20261230"
sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
ids = ["590.12892", "590.12894", "590.12897", "590.12898"]
q = (f"genome_amr/?in(genome_id,({','.join(ids)}))&select(genome_id,antibiotic,resistant_phenotype,measurement,measurement_sign,measurement_value,"
     "measurement_unit,laboratory_typing_method,evidence,testing_standard)&limit(1000)")
d = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                      timeout=300, context=CTX).read())
A = pd.DataFrame(d)
A.to_csv(OUT / "gc_bvbrc_amr.csv", index=False)
print(f"dong AMR lay duoc: {len(A)}; theo bo gen:", A.groupby("genome_id").size().to_dict() if len(A) else {})
