"""Tho dem doc tho cho cohort ngoai (dot FL). Giu cho bang tep khoa nhu doc_tho_chay2.py.

  python doc_tho_chay_ngoai.py <ten_tho>
"""
import csv
import os
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

ten = sys.argv[1]
OUT = ROOT / "results/doc_tho_20261222"
KQ = OUT / "ket_qua_ngoai"
CSDL = r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr"
run = {r["bo_gen"]: (r["run_accession"], r["fastq_r1"]) for r in
       csv.DictReader(open(OUT / "ena_run_ngoai.tsv", encoding="utf-8"), delimiter="\t") if r["fastq_r1"] and r["run_accession"] != "LOI"}
db = D.nap_csdl(CSDL)
log = open(OUT / f"tom_tat_ngoai_{ten}.tsv", "a", encoding="utf-8")
for bg, (acc, r1) in run.items():
    f_out = KQ / f"{bg}.csv"; khoa = KQ / f"{bg}.lock"
    if f_out.exists():
        continue
    try:
        fd = os.open(khoa, os.O_CREAT | os.O_EXCL | os.O_WRONLY); os.close(fd)
    except FileExistsError:
        continue
    t0 = time.time()
    for lan in range(3):
        try:
            kq = D.dem_mot_run(r1, db, toi_da=800_000)
            df, chuan = D.do_phu_tuong_doi(kq, db)
            df.insert(0, "bo_gen", bg)
            df.to_csv(f_out, index=False)
            log.write(f"{bg}\t\t{acc}\t{kq['so_doc_doc']}\t{kq['so_doc_dung']}\t{kq['tong_base']}\t{chuan:.6f}\t{time.time()-t0:.0f}\n")
            log.flush()
            break
        except Exception:
            log.write(f"{bg}\t\t{acc}\tLOI_LAN_{lan}\t{traceback.format_exc().splitlines()[-1]}\n"); log.flush()
            time.sleep(20)
log.write("XONG\n"); log.close()
