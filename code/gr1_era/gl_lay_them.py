"""Dot GL: chon ban ghi, lay khang sinh do va tim gene nhanh tren ban lap rap. SAU khi viet PREREGISTRATION_GL.md. Chi lay va luu.
Ghi nhat ky vao results/csdl_sai_goi_20270108/gl_lay_log.txt; luu ket qua tung bo gen de chay tiep duoc.

  C:\\Python313\\python.exe -P code\\gr1_era\\gl_lay.py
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

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/csdl_sai_goi_20270108"
sys.path.insert(0, str(ROOT / "code/gr1_era")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import gene_nhanh as GN  # noqa: E402
import ft_ho_so as F     # noqa: E402
import cat as K          # noqa: E402

LOG = open(OUT / "gl_lay_them_log.txt", "a", encoding="utf-8")


def log(*a):
    LOG.write(dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a) + "\n"); LOG.flush()


CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT


def api(q):
    for lan in range(6):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                     timeout=300, context=CTX).read())
        except Exception as e:  # noqa: BLE001
            log("thu lai", lan + 1, type(e).__name__); time.sleep(10 * (lan + 1))
    return []


log("bat dau")
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
_, Ye, _ = K.load_external()
coh = set(str(k) for k in Ye.index)
P = E[E.ss.notna() & ~E.genome_id.isin(coh)].drop_duplicates("genome_id")
trai = P[P.trai == "True"]
khop = P[P.trai != "True"]
rng = np.random.default_rng(2026)
_dau = khop.iloc[np.sort(rng.choice(len(khop), min(800, len(khop)), replace=False))]
rng2 = np.random.default_rng(2027)
_con = khop[~khop.genome_id.isin(_dau.genome_id)]
dc = _con.iloc[np.sort(rng2.choice(len(_con), min(1600, len(_con)), replace=False))]
trai = trai.iloc[0:0]
V = pd.concat([trai.assign(nhom="trai"), dc.assign(nhom="doi_chung")])[["genome_id", "luot", "sv", "st", "ss", "bioproject_accession", "collection_year", "nhom"]]
V.to_csv(OUT / "gl_chon_them.csv", index=False)
log(f"quan the ngoai cohort phan giai duoc {len(P)} | trai {len(trai)} | doi chung {len(dc)}")
f_amr = OUT / "gl_bvbrc_amr_them.csv"
if not f_amr.exists():
    ids = V.genome_id.tolist(); rows = []
    for k in range(0, len(ids), 100):
        rows += api(f"genome_amr/?in(genome_id,({','.join(ids[k:k + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,"
                    "measurement_sign,measurement_value)&limit(10000)")
        log(f"khang sinh do {min(k + 100, len(ids))}/{len(ids)}: {len(rows)} dong")
    pd.DataFrame(rows).to_csv(f_amr, index=False)
A = pd.read_csv(f_amr, dtype=str)
TEN = {"ampicillin", "amoxicillin/clavulanic acid", "ceftriaxone", "chloramphenicol", "sulfisoxazole", "cefoxitin", "tetracycline"}
co_kh = A[A.antibiotic.str.lower().isin(TEN)].groupby("genome_id").antibiotic.apply(lambda x: x.str.lower().nunique())
can = [g for g in V.genome_id if co_kh.get(g, 0) >= 5]
log(f"ban ghi co kieu hinh it nhat nam thuoc: {len(can)}")
db = GN.nap()
TUNG = OUT / "gl_gene_tung"; TUNG.mkdir(exist_ok=True)


def mot(bg):
    f = TUNG / f"{bg}.csv"
    if f.exists():
        return bg, "da co"
    for lan in range(3):
        try:
            d = F.lay(bg)
            if not d:
                pd.DataFrame([dict(bo_gen=bg, ho="_KHONG_CO_LAP_RAP", lop="", ti_le=0)]).to_csv(f, index=False)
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
    for bg, kq in ex.map(mot, can):
        n += 1
        if n % 25 == 0 or kq == "LOI":
            log(f"{n}/{len(can)} {bg} {kq}")
pd.concat([pd.read_csv(f, dtype=str) for f in sorted(TUNG.glob("*.csv"))]).to_csv(OUT / "gl_gene_them_xong.csv", index=False)
log("XONG")
