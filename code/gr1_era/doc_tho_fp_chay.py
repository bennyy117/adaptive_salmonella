"""Tho doc tho cho dot FP: chay cac bo gen cua ena_run_fp.tsv theo manh, giu ket qua dut quang khi co tu 300.000 doc dung.

  python doc_tho_fo_chay.py <manh> <so_manh>
"""
import csv
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

manh = int(sys.argv[1]); so_manh = int(sys.argv[2])
OUT = ROOT / "results/doc_tho_20261224"
KQ = OUT / "ket_qua_fp"
CSDL = r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr"
viec = [(r["bo_gen"], r["run_accession"], r["fastq_r1"]) for r in csv.DictReader(open(OUT / "ena_run_fp.tsv", encoding="utf-8"), delimiter="\t")]
db = D.nap_csdl(CSDL)
log = open(OUT / f"tom_tat_fp_{manh}.tsv", "a", encoding="utf-8")
for i_viec, (bg, acc, r1) in enumerate(viec):
    if i_viec % so_manh != manh:
        continue
    f_out = KQ / f"{bg}.csv"
    if f_out.exists():
        continue
    t0 = time.time()
    for lan in range(4):
        try:
            kq = D.dem_mot_run_ben(r1, db, toi_da=800_000)
            if kq["dut_quang"] and kq["so_doc_dung"] < 300_000:
                raise RuntimeError(f"dut quang som o {kq['so_doc_dung']} doc ({kq['dut_quang']})")
            df, chuan = D.do_phu_tuong_doi(kq, db)
            df.insert(0, "bo_gen", bg)
            df.to_csv(f_out, index=False)
            log.write(f"{bg}\t\t{acc}\t{kq['so_doc_doc']}\t{kq['so_doc_dung']}\t{kq['tong_base']}\t{chuan:.6f}\t{time.time()-t0:.0f}\t{kq['dut_quang']}\n")
            log.flush()
            break
        except Exception:
            log.write(f"{bg}\t\t{acc}\tLOI_FP_{lan}\t{traceback.format_exc().splitlines()[-1]}\n"); log.flush()
            time.sleep(30)
log.write("XONG\n"); log.close()
