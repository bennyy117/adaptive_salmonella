"""Dot GJ: tra ban ghi BV-BRC cua cac luot chay cach bay bo gen Z toi nam luot, lay khang sinh do va tim gene tren ban lap rap. SAU khi viet PREREGISTRATION_GJ.md.

  /c/Python313/python.exe -P code/gr1_era/gi_lay.py > results/doi_tac_20270106/gi_lay_console.txt
"""
import json
import re
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doi_tac_20270106"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import ft_ho_so as F      # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
Z = {"590.12350": "SRR3056931", "590.14838": "SRR3182552", "590.15276": "SRR3184189", "590.16068": "SRR3194564", "590.16138": "SRR3194571",
     "590.13676": "SRR3224091", "590.15818": "SRR3295878"}


def api(q):
    for lan in range(6):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                     timeout=300, context=CTX).read())
        except Exception as e:  # noqa: BLE001
            print("  thu lai", lan + 1, type(e).__name__, flush=True); time.sleep(10 * (lan + 1))
    return []


rows = []
for z, run in Z.items():
    pre, n = run[:3], int(run[3:])
    for d in (-5, -4, -3, -2, -1, 1, 2, 3, 4, 5):
        r = f"{pre}{n + d}"
        for x in api(f"genome/?eq(sra_accession,{r})&select(genome_id,genome_name,serovar,mlst,sra_accession,bioproject_accession,collection_year)&limit(20)"):
            rows.append(dict(bo_gen_z=z, luot_z=run, lech=d, luot=r, **x))
L = pd.DataFrame(rows)
L.to_csv(OUT / "gj_lang_gieng.csv", index=False)
print(f"ban ghi lang gieng tim thay: {len(L)}; theo bo gen Z: {L.groupby('bo_gen_z').size().to_dict() if len(L) else {}}")
ids = sorted(set(L.genome_id)) if len(L) else []
amr = api(f"genome_amr/?in(genome_id,({','.join(ids)}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,measurement_sign,measurement_value)&limit(5000)") if ids else []
pd.DataFrame(amr).to_csv(OUT / "gj_bvbrc_amr.csv", index=False)
print(f"dong khang sinh do cua lang gieng: {len(amr)}")
db = D.nap_csdl(TM / "csdl_amr"); F_ = len(db["ten"])
TUNG = OUT / "gj_gene_tung"; TUNG.mkdir(exist_ok=True)
import shutil as _sh
for _f in (ROOT / "results/z_lang_gieng_20270105/gi_gene_tung").glob("*.csv"):
    if not (TUNG / _f.name).exists():
        _sh.copy(_f, TUNG / _f.name)
import datetime as _dt
print("gio bat dau lay du lieu:", _dt.datetime.now().strftime("%H:%M:%S"), flush=True)


def tim_gene(bg):
    d = F.lay(bg)
    u_ = np.zeros(F_, dtype=np.int64)
    for c in d:
        sq = (c.get("sequence") or "").upper()
        if len(sq) < D.L:
            continue
        cua = [sq[i:i + D.L] for i in range(0, len(sq) - D.L + 1, 5)]
        for k in range(0, len(cua), 50_000):
            buf = cua[k:k + 50_000]
            arr = np.frombuffer("".join(buf).encode(), dtype=np.uint8).reshape(len(buf), D.L)
            code = D.MA[arr]; code = code[~(code == 255).any(axis=1)]
            if not len(code):
                continue
            km = D._kmer_chinh_tac(code)
            pos = np.searchsorted(db["km"], km); pos[pos >= len(db["km"])] = 0
            r_idx, c_idx = np.nonzero(db["km"][pos] == km)
            if not len(r_idx):
                continue
            fam = db["fa"][pos[r_idx, c_idx]]
            uu, nn = np.unique(r_idx.astype(np.int64) * F_ + fam, return_counts=True)
            np.add.at(u_, (uu[nn >= D.NGUONG] % F_).astype(np.int64), 1)
    kv = np.maximum((db["do_dai"] - D.L) / 5 + 1, 1)
    return [(db["ten"][j], db["lop"][j], int(u_[j]), round(float(u_[j] / kv[j]), 2)) for j in np.flatnonzero(u_ >= 0.5 * kv)], len(d)


for bg in ids:
    f = TUNG / f"{bg}.csv"
    if f.exists():
        continue
    for lan in range(3):
        try:
            gs, nc = tim_gene(bg)
            rs = [dict(bo_gen=bg, ho=t, lop=l, cua_so=n_, ti_le=ti) for t, l, n_, ti in gs]
            rs.append(dict(bo_gen=bg, ho="_DA_TIM", lop="", cua_so=nc, ti_le=0))
            pd.DataFrame(rs).to_csv(f, index=False)
            break
        except Exception as e:  # noqa: BLE001
            print("  loi", bg, type(e).__name__, flush=True); time.sleep(20)
    print(f"  xong {bg}", flush=True)
if ids:
    pd.concat([pd.read_csv(f, dtype=str) for f in sorted(TUNG.glob("*.csv"))]).to_csv(OUT / "gj_gene.csv", index=False)
print("XONG")
