"""Dot GR: quet gene moi bo gen cua PRJNA183847. SAU khi viet PREREGISTRATION_GR.md. Dung lai ket qua da co o dem 51 va 55.

  C:\\Python313\\python.exe -P code\\gr1_era\\gr_lay.py
"""
import datetime as dt
import json
import ssl
import sys
import time
import traceback
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lap_lai_du_an_20270114"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import gene_nhanh as GN  # noqa: E402
import ft_ho_so as F     # noqa: E402

LOG = open(OUT / "gr_lay_log.txt", "a", encoding="utf-8")


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n"); LOG.flush()


CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def api(q):
    for lan in range(6):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                     timeout=600, context=CTX).read())
        except Exception as e:  # noqa: BLE001
            log("thu lai", lan + 1, type(e).__name__); time.sleep(10 * (lan + 1))
    return []


E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
P = E[E.bioproject_accession == "PRJNA183847"].drop_duplicates("genome_id")
P.to_csv(OUT / "gr_ban_ghi.csv", index=False)
ids = sorted(P.genome_id)
log(f"ban ghi cua PRJNA183847: {len(ids)}")
f_amr = OUT / "gr_bvbrc_amr.csv"
if not f_amr.exists():
    rows = []
    for k in range(0, len(ids), 100):
        rows += api(f"genome_amr/?in(genome_id,({','.join(ids[k:k + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,"
                    f"resistant_phenotype,measurement_sign,measurement_value)&limit(20000)")
        log(f"khang sinh do {min(k + 100, len(ids))}/{len(ids)}: {len(rows)} dong")
    pd.DataFrame(rows).to_csv(f_amr, index=False)
db = GN.nap()
TUNG = OUT / "gr_gene_tung"; TUNG.mkdir(exist_ok=True)
CU = ROOT / "results/csdl_sai_goi_20270108/gl_gene_tung"
CU2 = ROOT / "results/du_an_moi_20270112/gp_gene_tung"
dung_lai = 0
for g in ids:
    a, b = (CU / f"{g}.csv" if (CU / f"{g}.csv").exists() else CU2 / f"{g}.csv"), TUNG / f"{g}.csv"
    if a.exists() and not b.exists():
        b.write_bytes(a.read_bytes()); dung_lai += 1
log(f"dung lai tu dem 51: {dung_lai}")


def mot(bg):
    f = TUNG / f"{bg}.csv"
    if f.exists():
        return bg, "da co"
    for lan in range(3):
        try:
            d = F.lay(bg)
            if not d:
                pd.DataFrame([dict(bo_gen=bg, ho="_KHONG_CO_LAP_RAP", lop="", ti_le=0, phan_lop="")]).to_csv(f, index=False)
                return bg, "khong co lap rap"
            km = GN.kmer_ban_lap_rap([c.get("sequence") or "" for c in d])
            g = GN.goi(km, db, 0.5)
            rs = [dict(bo_gen=bg, ho=r.ho, lop=r.lop, ti_le=round(r.ti_le, 3), phan_lop=r.phan_lop) for r in g.itertuples()]
            rs.append(dict(bo_gen=bg, ho="_DA_TIM", lop="", ti_le=len(km), phan_lop=""))
            pd.DataFrame(rs).to_csv(f, index=False)
            return bg, f"xong {len(g)} ho"
        except Exception:  # noqa: BLE001
            log("loi", bg, traceback.format_exc().splitlines()[-1]); time.sleep(15)
    return bg, "LOI"


n = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    for bg, kq in ex.map(mot, ids):
        n += 1
        if n % 25 == 0 or kq == "LOI":
            log(f"{n}/{len(ids)} {bg} {kq}")
log("XONG")
