"""Dot GW, hieu chinh bang doi chung duong THAT, chay khong console (pythonw), truoc khi viet PREREGISTRATION_GW.md.

Ba bo gen cong khai co thay doi ramR da duoc AMRFinderPlus (qua BV-BRC, truong AMR_genotypes) ghi:
  192955.92                      SRR2567119   ramR_L74RfsTer9   lech khung      (Kentucky)
  28901.814                      SRR5573072   ramR_T57HfsTer89  lech khung
  GCA_015919205.1_PDT000898162.1 SRR13123675  ramR_T50P         thay axit amin  (Typhimurium, cung serovar voi LT2)
Khong bo gen nao trong ba o nam trong 41 bo gen bi bo sot, nen dung lam hieu chinh khong ro ri vao phep thu.
Moi luot: 600.000 doc dau cua R1, dung bang cach doc cua dot GU.

  C:\\Python313\\pythonw.exe -P code\\gr1_era\\gw_hieu_chinh_chay.py
Ket qua: results/nhiem_sac_the_20270119/gw_hieu_chinh_console.txt (noi them) va gw_hieu_chinh_<luot>.csv
"""
import datetime as dt
import json
import ssl
import sys
import time
import traceback
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/nhiem_sac_the_20270119"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_era"))
LOG = open(OUT / "gw_hieu_chinh_console.txt", "a", encoding="utf-8", buffering=1)
sys.stderr = open(OUT / "gw_hieu_chinh_stderr.txt", "a", encoding="utf-8", buffering=1)
import pandas as pd  # noqa: E402

import doc_tho_locus as DL  # noqa: E402

CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
DOI_CHUNG = [("SRR13123675", "GCA_015919205.1 noi bo Typhimurium", "ramR_T50P"),
             ("SRR2567119", "192955.92 Kentucky", "ramR_L74RfsTer9"),
             ("SRR5573072", "28901.814", "ramR_T57HfsTer89")]


def p(*a):
    LOG.write(" ".join(str(x) for x in a) + "\n")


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
            p(f"  ENA loi ({type(e).__name__}), thu lai lan {lan + 2}")
            time.sleep(min(60, 10 * (lan + 1)))


p(f"\n######## hieu chinh GW, toa do CDS da sua (tim khop chuoi trong LT2), bat dau {dt.datetime.now():%H:%M:%S}")
T = DL.nap_tham_chieu()
p(DL.kiem_tham_chieu(T))
for run, nhan, bien_the in DOI_CHUNG:
    p(f"\n===== {nhan} | luot {run} | AMRFinderPlus ghi: {bien_the} | {dt.datetime.now():%H:%M:%S}")
    try:
        B = DL.doc_mot_run(ftp_cua(run), T, toi_da=600_000)
        cds, dh, su_kien = DL.goi_bien_the(B, T)
        p(f"doc da doc {B.so_doc}, doc dinh vi duoc {B.so_doc_vao} ({100.0 * B.so_doc_vao / max(B.so_doc, 1):.3f} phan tram)")
        p(f"{'gen':6s} {'vai':9s} {'sau_tv':>7s} {'phu>=4':>7s} {'aa_N':>5s}  mat_chuc_nang | thay_aa")
        for r in cds:
            p(f"{r['gen']:6s} {r['vai']:9s} {r['do_sau_trung_vi']:7.1f} {r['phu_tu_4']:7.3f} {r['so_aa_chua_goi']:5d}  "
              f"{r['mat_chuc_nang'] or '-'} | {r['thay_aa'][:120] or '-'}")
        p("vung dieu hoa:")
        for r in dh:
            p(f"  {r['vung']:18s} sau_tv {r['do_sau_trung_vi']:6.1f} phu>=4 {r['phu_tu_4']:.3f} "
              f"snp {r['snp'][:90] or '-'} su kien {r['su_kien'] or '-'}")
        p("su kien manh nhat (indel va diem gay), ke ca chua dat nguong:")
        for e in sorted(su_kien, key=lambda e: -e["so_doc"])[:10]:
            p(f"  {e['loai']:9s} {e['cua_so']:5s} vi tri {e['vi_tri']} lech {e['lech']} so doc {e['so_doc']} "
              f"nen {e['do_sau_quanh']:.1f} dat {e['dat']}")
        pd.DataFrame(cds).assign(luot=run, nhan=nhan).to_csv(OUT / f"gw_hieu_chinh_{run}.csv", index=False)
        pd.DataFrame(dh).assign(luot=run, nhan=nhan).to_csv(OUT / f"gw_hieu_chinh_{run}_dieu_hoa.csv", index=False)
    except Exception:  # noqa: BLE001
        p("LOI:", traceback.format_exc().splitlines()[-1])
    p(f"xong luot {run} {dt.datetime.now():%H:%M:%S}")
p(f"\nXONG hieu chinh {dt.datetime.now():%H:%M:%S}")
