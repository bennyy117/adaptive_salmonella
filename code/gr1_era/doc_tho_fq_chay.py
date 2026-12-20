"""Tho doc tho cho dot FQ va FR: chay cac bo gen cua ena_run_fq_fr.tsv theo manh.

  python doc_tho_fq_chay.py <manh> <so_manh>
"""
import csv
import sys
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import doc_tho_tham_chieu as T  # noqa: E402

manh = int(sys.argv[1]); so_manh = int(sys.argv[2])
OUT = ROOT / "results/doc_tho_20261225"
KQ = OUT / "ket_qua_fq"
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
viec = [(r["bo_gen"], r["run_accession"], r["fastq_r1"]) for r in csv.DictReader(open(OUT / "ena_run_fq_fr.tsv", encoding="utf-8"), delimiter="\t")]
db = D.nap_csdl(TM / "csdl_amr")
ref = np.load(TM / "tham_chieu" / "LT2_km.npy")
log = open(OUT / f"tom_tat_fq_{manh}.tsv", "a", encoding="utf-8")
for i_viec, (bg, acc, r1) in enumerate(viec):
    if i_viec % so_manh != manh:
        continue
    f_out = KQ / f"{bg}.csv"
    if f_out.exists():
        continue
    t0 = time.time()
    for lan in range(4):
        try:
            kq = T.dem_ca_hai(r1, db, ref, toi_da=800_000)
            df, chuan = D.do_phu_tuong_doi(kq, db)
            df.insert(0, "bo_gen", bg)
            (KQ / f"{bg}_hist.csv").write_text(",".join(str(int(x)) for x in kq["hist"]) + "\n", encoding="utf-8")
            df.to_csv(f_out, index=False)
            log.write(f"{bg}\t\t{acc}\t{kq['so_doc_doc']}\t{kq['so_doc_dung']}\t{kq['tong_base']}\t{chuan:.6f}\t{time.time()-t0:.0f}\t{kq['dut_quang']}\n")
            log.flush()
            break
        except Exception:
            log.write(f"{bg}\t\t{acc}\tLOI_FQ_{lan}\t{traceback.format_exc().splitlines()[-1]}\n"); log.flush()
            time.sleep(30)
log.write("XONG\n"); log.close()
