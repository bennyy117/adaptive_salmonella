"""Dem thu ba muoi lam: lay metadata giai trinh tu cho cohort ngoai, CHUA nhin ket qua.

  /c/Python313/python.exe -P code/gr1_era/fm_lay_metadata.py > results/gr1_era_20261223/fm_lay_metadata_console.txt

Chi lay va luu: so BioSample, so SRA, ngay cong bo lan dau cua luot doc (ENA), trung tam giai trinh tu, nam thu mau.
Khong tach theo nhom bo sot hay bao nham; chi in do phu cua tung truong tren toan cohort.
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
OUT = ROOT / "results/gr1_era_20261223"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
UA = {"User-Agent": "research-script"}


def lay(url, data=None, accept="application/json", lan=6):
    for i in range(lan):
        try:
            h = dict(UA, Accept=accept)
            body = None
            if data is not None:
                body = urllib.parse.urlencode(data).encode(); h["Content-Type"] = "application/x-www-form-urlencoded"
            req = urllib.request.Request(url, data=body, headers=h)
            return urllib.request.urlopen(req, timeout=180, context=CTX).read().decode("utf-8")
        except Exception as e:  # noqa: BLE001
            print(f"  thu lai {i + 1}: {type(e).__name__} {str(e)[:80]}", flush=True)
            time.sleep(5 * (i + 1))
    raise RuntimeError("het lan thu: " + url[:80])


ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
keys = [str(k) for k in Ye.index]
print(f"bo gen ngoai co nhan: {len(keys)}")

f_bv = OUT / "fm_bvbrc_meta.csv"
if f_bv.exists():
    BV = pd.read_csv(f_bv, dtype=str)
else:
    truong = "genome_id,biosample_accession,sra_accession,assembly_accession,bioproject_accession,completion_date,date_inserted,sequencing_centers,collection_date,collection_year,isolation_source,host_name"
    rows = []
    for i in range(0, len(keys), 100):
        lo = keys[i:i + 100]
        q = f"in(genome_id,({','.join(lo)}))&select({truong})&limit(200)"
        rows += json.loads(lay("https://www.bv-brc.org/api/genome/?" + q))
        print(f"  BV-BRC {min(i + 100, len(keys))}/{len(keys)}", flush=True)
    BV = pd.DataFrame(rows).astype(str)
    BV.to_csv(f_bv, index=False)
print(f"BV-BRC tra ve {len(BV)} dong; thieu {len(set(keys) - set(BV.genome_id))} bo gen")
for c in ["biosample_accession", "sra_accession", "completion_date", "sequencing_centers", "collection_year"]:
    v = BV[c].replace({"nan": None, "": None})
    print(f"  co {c}: {int(v.notna().sum())}")

f_ena = OUT / "fm_ena_run.tsv"
if f_ena.exists():
    EN = pd.read_csv(f_ena, sep="\t", dtype=str)
else:
    sam = sorted({s for s in BV.biosample_accession if isinstance(s, str) and s.startswith("SAM")})
    parts = []
    for i in range(0, len(sam), 150):
        lo = sam[i:i + 150]
        txt = lay("https://www.ebi.ac.uk/ena/portal/api/search", data=dict(
            result="read_run", includeAccessionType="sample", includeAccessions=",".join(lo),
            fields="run_accession,sample_accession,secondary_sample_accession,first_public,center_name,instrument_platform,instrument_model",
            format="tsv", limit="0"), accept="text/plain")
        if txt.strip():
            parts.append(pd.read_csv(io.StringIO(txt), sep="\t", dtype=str))
        print(f"  ENA {min(i + 150, len(sam))}/{len(sam)}", flush=True)
    EN = pd.concat(parts, ignore_index=True)
    EN.to_csv(f_ena, sep="\t", index=False)
print(f"ENA tra ve {len(EN)} luot doc cho {EN.sample_accession.nunique()} BioSample")
print("nen tang:", EN.instrument_platform.value_counts().to_dict())
print("trung tam pho bien:", EN.center_name.value_counts().head(8).to_dict())
