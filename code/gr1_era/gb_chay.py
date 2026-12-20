"""Dot GB: dem doc tho cua bon luot chay trong bo 13 luot bi xoay (do khop LT2), SAU khi da viet PREREGISTRATION_GA_GB.md.

  /c/Python313/python.exe -P code/gr1_era/gb_chay.py
"""
import ssl
import sys
import time
import traceback
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import doc_tho_tham_chieu as T  # noqa: E402

OUT = ROOT / "results/xoay_20261230"; KQ = OUT / "ket_qua_gb"; KQ.mkdir(exist_ok=True)
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
db = D.nap_csdl(TM / "csdl_amr")
ref = np.load(TM / "tham_chieu" / "LT2_km.npy")
log = open(OUT / "gb_log.txt", "a", encoding="utf-8")
for acc in ("SRR3664707", "SRR3664702", "SRR3664706", "SRR3664703"):
    if (KQ / f"{acc}_hist.csv").exists():
        continue
    t = urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(
        dict(accession=acc, result="read_run", fields="run_accession,fastq_ftp", format="tsv")), headers={"User-Agent": "research-script"}),
        timeout=120, context=CTX).read().decode()
    ftp = t.splitlines()[1].split("\t")[1].split(";")[0]
    t0 = time.time()
    for lan in range(4):
        try:
            kq = T.dem_ca_hai(ftp, db, ref, toi_da=800_000)
            (KQ / f"{acc}_hist.csv").write_text(",".join(str(int(x)) for x in kq["hist"]) + "\n", encoding="utf-8")
            log.write(f"{acc}\t{ftp}\t{kq['so_doc_doc']}\t{kq['so_doc_dung']}\t{time.time() - t0:.0f}\n"); log.flush()
            break
        except Exception:
            log.write(f"{acc}\tLOI_{lan}\t{traceback.format_exc().splitlines()[-1]}\n"); log.flush(); time.sleep(30)
log.write("XONG\n"); log.close()
