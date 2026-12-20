"""Dot GW, hieu chinh phep dung lai bay locus nhiem sac the bang DOI CHUNG DUONG THAT, truoc khi viet PREREGISTRATION_GW.md.

Doi chung duong: ba bo gen cong khai ma chu giai AMRFinderPlus (do BV-BRC chay, truong AMR_genotypes) da ghi mot thay doi o ramR:
  192955.92                      ramR_L74RfsTer9   (lech khung, SAMN03894317)
  28901.814                      ramR_T57HfsTer89  (lech khung, SAMN02911942)
  GCA_015919205.1_PDT000898162.1 ramR_T50P         (thay axit amin, SAMN16879395)
Khong bo gen nao trong ba o nam trong 41 bo gen bi bo sot cua dem nay, nen dung lam hieu chinh thi khong ro ri.

  C:\\Python313\\python.exe -P code\\gr1_era\\gw_hieu_chinh.py <luot> <nhan> >> results\\nhiem_sac_the_20270119\\gw_hieu_chinh_console.txt
"""
import datetime as dt
import json
import ssl
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_locus as DL  # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def ftp_cua(run, so_lan=6):
    """ENA filereport hay tra HTTP 500 hoac JSON cat doi; thu lai voi cho tang dan."""
    import time
    u = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}"
         f"&result=read_run&fields=run_accession,fastq_ftp&format=json")
    for lan in range(so_lan):
        try:
            d = json.loads(urllib.request.urlopen(
                urllib.request.Request(u, headers={"User-Agent": "research-script"}),
                timeout=300, context=CTX).read())
            return d[0]["fastq_ftp"].split(";")[0]
        except Exception as e:  # noqa: BLE001
            if lan == so_lan - 1:
                raise
            print(f"  ENA loi ({type(e).__name__}), thu lai lan {lan + 2}", flush=True)
            time.sleep(min(60, 5 * (lan + 1)))


run = sys.argv[1]
nhan = sys.argv[2] if len(sys.argv) > 2 else run
toi_da = int(sys.argv[3]) if len(sys.argv) > 3 else 1_000_000
print(f"\n===== {nhan} | luot {run} | toi da {toi_da} doc | {dt.datetime.now():%H:%M:%S}")
T = DL.nap_tham_chieu()
B = DL.doc_mot_run(ftp_cua(run), T, toi_da=toi_da)
cds, dh, su_kien = DL.goi_bien_the(B, T)
print(f"doc da doc {B.so_doc}, doc dinh vi duoc {B.so_doc_vao} ({100.0 * B.so_doc_vao / max(B.so_doc, 1):.3f} phan tram)")
print(f"{'gen':6s} {'vai':9s} {'sau_tv':>7s} {'phu>=4':>7s} {'aa_N':>5s}  mat_chuc_nang | thay_aa")
for r in cds:
    print(f"{r['gen']:6s} {r['vai']:9s} {r['do_sau_trung_vi']:7.1f} {r['phu_tu_4']:7.3f} {r['so_aa_chua_goi']:5d}  "
          f"{r['mat_chuc_nang'] or '-'} | {r['thay_aa'][:110] or '-'}")
print("vung dieu hoa:")
for r in dh:
    print(f"  {r['vung']:18s} sau_tv {r['do_sau_trung_vi']:6.1f} phu>=4 {r['phu_tu_4']:.3f} snp {r['snp'][:90] or '-'} "
          f"su kien {r['su_kien'] or '-'}")
print("su kien (indel va diem gay), ke ca chua dat nguong:")
for e in sorted(su_kien, key=lambda e: -e["so_doc"])[:14]:
    print(f"  {e['loai']:9s} {e['cua_so']:5s} vi tri {e['vi_tri']} lech {e['lech']} so doc {e['so_doc']} "
          f"nen {e['do_sau_quanh']:.1f} dat {e['dat']}")
print(f"xong {dt.datetime.now():%H:%M:%S}")
