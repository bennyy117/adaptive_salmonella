"""Tai kieu hinh streptomycin cua cohort ngoai tu BV-BRC genome_amr."""
import requests, time, json, urllib.parse
import pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_str_20261129"
API = "https://www.bv-brc.org/api/genome_amr/"
H = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"}
ids = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).iloc[:, 0].tolist()
rows = []
for i in range(0, len(ids), 40):
    body = ("and(in(genome_id,(%s)),eq(antibiotic,streptomycin))&select(genome_id,antibiotic,"
            "resistant_phenotype,measurement,measurement_sign,measurement_value,measurement_unit,"
            "laboratory_typing_method,testing_standard,testing_standard_year,evidence)&limit(20000)"
            % ",".join(ids[i:i + 40]))
    for t in range(4):
        try:
            r = requests.post(API, data=body, headers=H, timeout=180)
            if r.status_code == 200:
                rows += r.json(); break
        except Exception:
            pass
        time.sleep(2 + 3 * t)
    if i % 400 == 0: print(i, len(rows), flush=True)
pd.DataFrame(rows).to_csv(OUT / "external_str_raw.csv", index=False)
print("xong", len(ids), "bo gen,", len(rows), "ban ghi")
