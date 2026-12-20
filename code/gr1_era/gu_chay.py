"""Dot GU: chay phep doc tho muc PROTEIN tren cac luot chay cua dem 34 va 36. SAU khi viet PREREGISTRATION_GU.md.
Moi luot ghi mot tep ket_qua/<bo_gen>.csv, nen chay lai la chay tiep.

  C:\\Python313\\python.exe -P code\\gr1_era\\gu_chay.py <so_tho> <tong_so_tho>
"""
import datetime as dt
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/protein_doc_tho_20270117"
(OUT / "ket_qua").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_protein as P  # noqa: E402

CSDL = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr")
w, W = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
LOG = open(OUT / f"gu_log_{w}.txt", "a", encoding="utf-8")
# 13/12/2026: chay bang pythonw, khong co console (de khong bi Ctrl+C cua phien khac giet), nen tu ghi stderr ra tep
sys.stderr = open(OUT / f"gu_stderr_{w}.txt", "a", encoding="utf-8", buffering=1)


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n"); LOG.flush()


R = pd.read_csv(ROOT / "results/ban_thao_q1/phu_luc_S1_luot_doc.csv", dtype=str)
A = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
can = set(A[A.loai.str.startswith("bo sot, gene vang trong doc tho")].bo_gen)
R = R[R.genome.isin(can) | R.group.isin(["dung_khang", "sinh_doi_khong_khang"])].drop_duplicates("genome")
R = R[R.run.notna()]
log(f"tong bo gen can chay: {len(R)} (tho {w}/{W})")
db = P.nap_csdl_p(CSDL)
import json, ssl, urllib.request  # noqa: E402
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def ftp_cua(run):
    u = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run&fields=run_accession,fastq_ftp&format=json")
    d = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read())
    return d[0]["fastq_ftp"].split(";")[0]


n = 0
for k, r in enumerate(R.itertuples()):
    if k % W != w:
        continue
    f = OUT / "ket_qua" / f"{r.genome}.csv"
    if f.exists():
        continue
    for lan in range(3):
        try:
            kq = P.dem_mot_run_p(ftp_cua(r.run), db, toi_da=600_000)
            df, chuan = P.do_phu_p(kq["hist"], db)
            df.insert(0, "bo_gen", r.genome); df.insert(1, "luot", r.run); df.insert(2, "nhom", r.group)
            df["so_doc_dung"] = kq["so_doc_dung"]; df["chuan_mdsAB"] = chuan
            for ng in (2, 3, 4, 5, 6):
                df[f"doc_tu_{ng}"] = kq["hist"][:, ng:].sum(axis=1)
            df.to_csv(f, index=False)
            n += 1
            log(f"{r.genome} ({r.group}) luot {r.run}: xong, {kq['so_doc_dung']} doc dung, neo {int(df[df.ho.isin(['mdsA','mdsB'])].doc_ung_ho.sum())}")
            break
        except Exception:  # noqa: BLE001
            log("loi", r.genome, traceback.format_exc().splitlines()[-1])
            import time
            time.sleep(20 * (lan + 1))   # 13/12/2026: nghi giua cac lan thu, ENA hay tra 500 lien tiep
log(f"XONG tho {w}, chay moi {n} bo gen")
