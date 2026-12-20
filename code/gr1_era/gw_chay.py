"""Dot GW: dung lai bay locus nhiem sac the tu doc tho cho 46 bo gen Typhimurium noi bo. SAU khi viet PREREGISTRATION_GW.md.
Moi bo gen ghi mot tep ket_qua/<bo_gen>.csv va ket_qua/<bo_gen>_dieu_hoa.csv, nen chay lai la chay tiep.

  C:\\Python313\\pythonw.exe -P code\\gr1_era\\gw_chay.py <so_tho> <tong_so_tho>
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
OUT = ROOT / "results/nhiem_sac_the_20270119"
(OUT / "ket_qua").mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_locus as DL  # noqa: E402

w, W = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
LOG = open(OUT / f"gw_log_{w}.txt", "a", encoding="utf-8", buffering=1)
sys.stderr = open(OUT / f"gw_stderr_{w}.txt", "a", encoding="utf-8", buffering=1)
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n")


def ftp_cua(run, so_lan=6):
    u = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
         f"&result=read_run&fields=run_accession,fastq_ftp&format=json")
    for lan in range(so_lan):
        try:
            d = json.loads(urllib.request.urlopen(
                urllib.request.Request(u, headers={"User-Agent": "research-script"}), timeout=300, context=CTX).read())
            return d[0]["fastq_ftp"].split(";")[0]
        except Exception as e:  # noqa: BLE001
            if lan == so_lan - 1:
                raise
            log(f"  ENA loi ({type(e).__name__}), thu lai lan {lan + 2}")
            time.sleep(min(60, 10 * (lan + 1)))


R = pd.read_csv(ROOT / "results/ban_thao_q1/phu_luc_S1_luot_doc.csv", dtype=str)
A = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
can = set(A[A.loai.str.startswith("bo sot, gene vang trong doc tho")].bo_gen)
R = R[R.genome.isin(can) | R.group.isin(["dung_khang", "sinh_doi_khong_khang"])].drop_duplicates("genome")
R = R[R.run.notna()]
# CHOT TRUOC: chi cohort noi bo (Typhimurium), vi hieu chuan cho thay phep do khong du dac hieu khi serovar khac LT2
R = R[R.genome.str.startswith("GCA_")]
log(f"tong bo gen can chay: {len(R)} (tho {w}/{W}) | nhom: {dict(R.group.value_counts())}")
T = DL.nap_tham_chieu()
log("nap tham chieu xong")

n = 0
for k, r in enumerate(R.itertuples()):
    if k % W != w:
        continue
    f = OUT / "ket_qua" / f"{r.genome}.csv"
    if f.exists():
        continue
    for lan in range(3):
        try:
            B = DL.doc_mot_run(ftp_cua(r.run), T, toi_da=600_000)
            cds, dh, su_kien = DL.goi_bien_the(B, T)
            pd.DataFrame(cds).assign(bo_gen=r.genome, luot=r.run, nhom=r.group,
                                     so_doc=B.so_doc, so_doc_vao=B.so_doc_vao).to_csv(f, index=False)
            pd.DataFrame(dh).assign(bo_gen=r.genome, luot=r.run, nhom=r.group).to_csv(
                OUT / "ket_qua" / f"{r.genome}_dieu_hoa.csv", index=False)
            pd.DataFrame(su_kien).assign(bo_gen=r.genome, nhom=r.group).to_csv(
                OUT / "ket_qua" / f"{r.genome}_su_kien.csv", index=False)
            n += 1
            sau = [c["do_sau_trung_vi"] for c in cds]
            log(f"{r.genome} ({r.group}) luot {r.run}: xong, {B.so_doc} doc, {B.so_doc_vao} dinh vi, "
                f"sau trung vi {min(sau):.0f} toi {max(sau):.0f}")
            break
        except Exception:  # noqa: BLE001
            log("loi", r.genome, traceback.format_exc().splitlines()[-1])
            time.sleep(20 * (lan + 1))
log(f"XONG tho {w}, chay moi {n} bo gen")
