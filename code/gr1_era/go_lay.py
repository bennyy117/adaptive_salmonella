"""Dot GO: tim ban ghi lien ke cua 936 ban ghi dem 51 va lay khang sinh do cua chung. SAU khi viet PREREGISTRATION_GO.md.

  C:\\Python313\\python.exe -P code\\gr1_era\\go_lay.py
"""
import datetime as dt
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lang_gieng_csdl_20270111"
OUT.mkdir(exist_ok=True)
LOG = open(OUT / "go_lay_log.txt", "a", encoding="utf-8")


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


R = pd.read_csv(ROOT / "results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv", dtype={"genome_id": str})
R = R[R.du == True]  # noqa: E712
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
E = E[E.luot.notna()].drop_duplicates("genome_id")
E["so_i"] = pd.to_numeric(E["so"], errors="coerce")
log(f"ban ghi xet {len(R)} | kho tra cuu {len(E)}")
cap = []
for r in R.itertuples():
    me = E[E.genome_id == str(r.genome_id)]
    if not len(me):
        continue
    me = me.iloc[0]
    if pd.isna(me.so_i):
        continue
    cung = E[(E.tien_to == me.tien_to) & (E.bioproject_accession.fillna("") == str(me.bioproject_accession or ""))]
    for d in (-2, -1, 1, 2):
        n = cung[cung.so_i == me.so_i + d]
        for x in n.itertuples():
            cap.append(dict(bo_gen=str(r.genome_id), nhom=r.nhom, luot=me.luot, lang_gieng=x.genome_id, luot_lg=x.luot, lech=d))
C = pd.DataFrame(cap)
C.to_csv(OUT / "go_cap.csv", index=False)
log(f"cap lang gieng: {len(C)} | ban ghi co it nhat mot lang gieng: {C.bo_gen.nunique() if len(C) else 0}")
ids = sorted(set(C.lang_gieng)) if len(C) else []
f = OUT / "go_bvbrc_amr.csv"
if not f.exists() and ids:
    rows = []
    for k in range(0, len(ids), 100):
        rows += api(f"genome_amr/?in(genome_id,({','.join(ids[k:k + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,"
                    f"resistant_phenotype,measurement_sign,measurement_value)&limit(20000)")
        log(f"khang sinh do {min(k + 100, len(ids))}/{len(ids)}: {len(rows)} dong")
    pd.DataFrame(rows).to_csv(f, index=False)
log("XONG")
