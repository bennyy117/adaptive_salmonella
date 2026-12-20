"""Dot GS: lay chu giai CARD cua BV-BRC cho toan bo cohort ngoai. SAU khi viet PREREGISTRATION_GS.md.

  C:\\Python313\\python.exe -P code\\gr1_era\\gs_lay.py
"""
import datetime as dt
import json
import ssl
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/co_che_khac_20270115"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

LOG = open(OUT / "gs_lay_log.txt", "a", encoding="utf-8")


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


X, Y, serovar = K.load_external()
ids = sorted(str(g) for g in Y.index)
log(f"bo gen cohort ngoai: {len(ids)}")
pr = "%22" + urllib.parse.quote("Antibiotic Resistance") + "%22"
f = OUT / "gs_card.csv"
cu = pd.read_csv(f, dtype=str) if f.exists() else None
xong = set(cu.genome_id.astype(str)) if cu is not None else set()
rows = cu.to_dict("records") if cu is not None else []
con = [g for g in ids if g not in xong]
log(f"con phai lay: {len(con)}")
for k in range(0, len(con), 40):
    lo = con[k:k + 40]
    r = api(f"sp_gene/?in(genome_id,({','.join(lo)}))&eq(property,{pr})&select(genome_id,product,source,property)&limit(60000)")
    rows += r
    for g in lo:
        if not any(str(x.get("genome_id")) == g for x in r):
            rows.append(dict(genome_id=g, product=None, source=None, property="_KHONG_CO"))
    if (k // 40) % 5 == 0 or k + 40 >= len(con):
        log(f"{min(k + 40, len(con))}/{len(con)}: {len(rows)} dong")
        pd.DataFrame(rows).to_csv(f, index=False)
pd.DataFrame(rows).to_csv(f, index=False)
log("XONG")
