"""Dem thu bon muoi ba (du kien): lay serovar ghi cua moi luot chay PRJNA292661 (ENA) va MLST cua ban ghi BV-BRC tuong ung.
CHI CHAY SAU KHI DA VIET PREREGISTRATION cua dem 43. Chi lay va luu.

  /c/Python313/python.exe -P code/gr1_era/gd_lay.py > results/<thu muc dem 43>/gd_lay_console.txt
"""
import io
import json
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results/quet_du_an_20261231"
OUT.mkdir(exist_ok=True)
sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def lay(url, accept="application/json", lan=6, timeout=900):
    for i in range(lan):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "research-script", "Accept": accept}),
                                          timeout=timeout, context=CTX).read().decode()
        except Exception as e:  # noqa: BLE001
            print(f"  thu lai {i + 1}: {type(e).__name__} {str(e)[:60]}", flush=True); time.sleep(10 * (i + 1))
    raise RuntimeError(url[:80])


f = OUT / "gd_ena_prjna292661.tsv"
if not f.exists():
    t = lay("https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(dict(
        accession="PRJNA292661", result="read_run", format="tsv", limit=0,
        fields="run_accession,sample_accession,serovar,serotype,strain,library_name,experiment_title,first_public")), accept="text/plain")
    f.write_text(t, encoding="utf-8")
R = pd.read_csv(f, sep="\t", dtype=str)
print(f"luot chay ENA: {len(R)}", flush=True)
f2 = OUT / "gd_bvbrc_theo_sra.csv"
rows = []
runs = R.run_accession.dropna().tolist()
for i in range(0, len(runs), 100):
    q = f"genome/?in(sra_accession,({','.join(runs[i:i + 100])}))&select(genome_id,sra_accession,serovar,mlst,genome_status,contigs,genome_length,collection_year)&limit(1000)"
    rows += json.loads(lay("https://www.bv-brc.org/api/" + q))
    if i % 2000 == 0:
        print(f"  BV-BRC {i + 100}/{len(runs)}: {len(rows)} ban ghi", flush=True)
pd.DataFrame(rows).to_csv(f2, index=False)
print(f"ban ghi BV-BRC khop so SRA: {len(rows)}")
print("XONG")
