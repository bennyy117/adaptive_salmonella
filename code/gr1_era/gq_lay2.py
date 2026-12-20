"""Dot GQ, lan hai: doc tho lai cac ung vien con thieu bang doc_tho_kmer.dem_mot_run_ben (ben voi luong bi cat).

  C:\\Python313\\python.exe -P code\\gr1_era\\gq_lay2.py
"""
import datetime as dt
import json
import ssl
import sys
import time
import traceback
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/ung_vien_moi_20270113"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

CSDL = r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr"
LOG = open(OUT / "gq_lay2_log.txt", "a", encoding="utf-8")


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n"); LOG.flush()


CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
U = pd.read_csv(OUT / "gq_ung_vien.csv", dtype=str)
CAN = ["590.15405", "590.16351"]
db = D.nap_csdl(CSDL)
for g in CAN:
    f = OUT / f"gq_doc_tho_{g}.csv"
    if f.exists():
        log(f"{g}: da co"); continue
    luot = U[U.bo_gen == g].luot.iloc[0]
    j = urllib.request.urlopen(urllib.request.Request(
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={luot}&result=read_run&fields=run_accession,fastq_ftp&format=json",
        headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read()
    ftp = json.loads(j)[0]["fastq_ftp"].split(";")[0]
    for lan in range(4):
        try:
            log(f"{g} luot {luot}: bat dau lan {lan + 1}")
            kq = D.dem_mot_run_ben(ftp, db, toi_da=800_000)
            df, chuan = D.do_phu_tuong_doi(kq, db)
            df.insert(0, "bo_gen", g); df.insert(1, "luot", luot)
            df["so_doc_doc"] = kq["so_doc_doc"]; df["so_doc_dung"] = kq["so_doc_dung"]; df["chuan_mdsAB"] = chuan
            df.to_csv(f, index=False)
            log(f"{g}: xong, {kq['so_doc_dung']} doc dung, chuan mdsAB {chuan:.4f}")
            break
        except Exception:  # noqa: BLE001
            log(f"{g}: loi lan {lan + 1}", traceback.format_exc().splitlines()[-1]); time.sleep(20 * (lan + 1))
log("XONG")
