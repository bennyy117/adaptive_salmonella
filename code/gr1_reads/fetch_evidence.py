"""Tai lai genome_amr cua cohort ngoai, GIU truong evidence va phuong phap, cho moi khang sinh."""
import requests, time
import pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT / "results/gr1_evidence_20261129"
API = "https://www.bv-brc.org/api/genome_amr/"
H = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"}
ids = pd.read_csv(ROOT / "results/seqgraph_data/external_meta.csv", dtype=str).iloc[:, 0].tolist()
rows = []
for i in range(0, len(ids), 25):
    body = ("in(genome_id,(%s))&select(genome_id,antibiotic,resistant_phenotype,measurement_sign,"
            "measurement_value,measurement_unit,laboratory_typing_method,testing_standard,"
            "testing_standard_year,evidence,computational_method,computational_method_version,vendor,source)"
            "&limit(25000)" % ",".join(ids[i:i + 25]))
    ok = False
    for t in range(5):
        try:
            r = requests.post(API, data=body, headers=H, timeout=180)
            if r.status_code == 200:
                js = r.json(); rows += js; ok = True
                if len(js) >= 25000: print("!! cham tran limit o", i, flush=True)
                break
        except Exception:
            pass
        time.sleep(2 + 3 * t)
    if not ok: print("!! that bai lo", i, flush=True)
    if i % 500 == 0: print(i, len(rows), flush=True)
pd.DataFrame(rows).to_csv(OUT / "external_amr_raw.csv", index=False)
print("xong", len(ids), "bo gen,", len(rows), "ban ghi")
