"""Tho don dep: chay lai tuan tu cac bo gen chua co ket qua, chap nhan ket qua dut quang neu co tu 300.000 doc dung.

  python doc_tho_don_dep.py <noi|ngoai> [manh] [so_manh]
"""
import csv
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402

phia = sys.argv[1]
manh = int(sys.argv[2]) if len(sys.argv) > 2 else 0
so_manh = int(sys.argv[3]) if len(sys.argv) > 3 else 1
OUT = ROOT / "results/doc_tho_20261222"
CSDL = r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad\csdl_amr"
if phia == "noi":
    KQ = OUT / "ket_qua"
    ds = list(csv.DictReader(open(OUT / "danh_sach_bo_gen.csv", encoding="utf-8")))
    samn = {r["bo_gen"]: r["samn"] for r in ds}
    run = {}
    for r in csv.DictReader(open(OUT / "ena_run.tsv", encoding="utf-8"), delimiter="\t"):
        if r.get("fastq_ftp"):
            run[r["samn"]] = (r["run_accession"], r["fastq_ftp"].split(";")[0])
    viec = [(bg, run[samn[bg]]) for bg in dict.fromkeys(r["bo_gen"] for r in ds)]
else:
    KQ = OUT / "ket_qua_ngoai"
    viec = [(r["bo_gen"], (r["run_accession"], r["fastq_r1"])) for r in
            csv.DictReader(open(OUT / "ena_run_ngoai.tsv", encoding="utf-8"), delimiter="\t")
            if r["fastq_r1"] and r["run_accession"] != "LOI"]
db = D.nap_csdl(CSDL)
log = open(OUT / f"tom_tat_ben_{phia}_{manh}.tsv", "a", encoding="utf-8")
for i_viec, (bg, (acc, r1)) in enumerate(viec):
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
            log.write(f"{bg}\t\t{acc}\tLOI_DON_DEP_{lan}\t{traceback.format_exc().splitlines()[-1]}\n"); log.flush()
            time.sleep(30)
log.write("XONG\n"); log.close()
