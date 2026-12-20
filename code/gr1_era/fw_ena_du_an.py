"""Dem thu bon muoi mot, HAU NGHIEM: danh sach luot chay ENA cua PRJNA292661 quanh khoi truot, de xac dinh hai dau chuoi.

  /c/Python313/python.exe -P code/gr1_era/fw_ena_du_an.py > results/lech_mot_20261229/fw_ena_du_an_console.txt
"""
import io
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lech_mot_20261229"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
f = OUT / "fw_ena_prjna292661.tsv"
if not f.exists():
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(dict(
        accession="PRJNA292661", result="read_run", format="tsv", limit=0,
        fields="run_accession,sample_accession,library_name,experiment_title,first_public,base_count"))
    for i in range(6):
        try:
            t = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script"}), timeout=600, context=CTX).read().decode()
            break
        except Exception as e:  # noqa: BLE001
            print("thu lai", i + 1, type(e).__name__); time.sleep(10 * (i + 1))
    f.write_text(t, encoding="utf-8")
R = pd.read_csv(f, sep="\t", dtype=str)
print(f"luot chay cua PRJNA292661: {len(R)}")
R["so"] = pd.to_numeric(R.run_accession.str.replace("SRR", "", regex=False), errors="coerce")
bv = pd.concat([pd.read_csv(OUT / "fw_bvbrc_meta.csv", dtype=str)[["genome_id", "sra_accession", "serovar"]],
                pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str)[["genome_id", "sra_accession"]]]).drop_duplicates("genome_id")
bv = bv[bv.sra_accession.notna()]
m = {s.strip(): g for g, ss in zip(bv.genome_id, bv.sra_accession) for s in str(ss).replace(";", ",").split(",")}
R["bvbrc"] = R.run_accession.map(m).fillna("")
V = R[R.so.between(3664685, 3664745)].sort_values("so")
print(V[["run_accession", "sample_accession", "library_name", "bvbrc", "first_public", "experiment_title"]].to_string(index=False))
print("\nluot chay trong khoang khong co ban ghi BV-BRC:", V[V.bvbrc == ""].run_accession.tolist())
