"""Dot GH (chay lai sau khi sua loi doc ST o dot GG; danh sach cap tinh tu gg_ban_ghi.csv da sua; luu tung bo gen de chay tiep duoc): lay khang sinh do va tim gene tren ban lap rap cho ba ung vien cua dot GG, SAU khi viet PREREGISTRATION_GH.md. Chi lay va luu.

  /c/Python313/python.exe -P code/gr1_era/gh_lay.py > results/kiem_ung_vien_20270104/gh_lay_console.txt
"""
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/kiem_ung_vien_20270104"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import ft_ho_so as F      # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
E = pd.read_csv(ROOT / "results/quet_csdl_20270103/gg_ban_ghi.csv", dtype=str)
E["so"] = pd.to_numeric(E.so, errors="coerce")
E = E.sort_values(["tien_to", "so"]).reset_index(drop=True)
lien = [(E.tien_to.iloc[i] == E.tien_to.iloc[i + 1]) and (E.so.iloc[i + 1] - E.so.iloc[i] <= 5) for i in range(len(E) - 1)]
doan = [0]
for i in range(1, len(E)):
    doan.append(doan[-1] + (0 if lien[i - 1] else 1))
ss = E.ss.fillna("").values; sv = E.sv.fillna("").values
tr = [i for i in range(len(E)) if ss[i] and ss[i] != sv[i]]
cap = []
for a in range(len(tr)):
    for b in range(a + 1, len(tr)):
        i, j = tr[a], tr[b]
        if j - i > 5 or doan[j] != doan[i]:
            break
        if ss[i] == sv[j] and ss[j] == sv[i] and E.bioproject_accession.iloc[i] == "PRJNA817369" and E.bioproject_accession.iloc[j] == "PRJNA817369":
            cap.append((E.genome_id.iloc[i], E.genome_id.iloc[j]))
P = pd.DataFrame(cap, columns=["a", "b"]); P.to_csv(OUT / "gh_cap_prjna817369.csv", index=False)
ung = sorted(set(P.a) | set(P.b) | {"590.17313", "590.12690", "590.12692"})
print(f"cap PRJNA817369: {len(P)} | bo gen can kiem: {len(ung)}")
rows = []
for k in range(0, len(ung), 100):
    q = (f"genome_amr/?in(genome_id,({','.join(ung[k:k + 100])}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,"
         "measurement_sign,measurement_value)&limit(5000)")
    rows += json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                              timeout=300, context=CTX).read())
pd.DataFrame(rows).to_csv(OUT / "gh_bvbrc_amr.csv", index=False)
print(f"dong khang sinh do: {len(rows)}")
db = D.nap_csdl(TM / "csdl_amr"); F_ = len(db["ten"])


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
            uu, n = np.unique(r_idx.astype(np.int64) * F_ + fam, return_counts=True)
            np.add.at(u_, (uu[n >= D.NGUONG] % F_).astype(np.int64), 1)
    kv = np.maximum((db["do_dai"] - D.L) / 5 + 1, 1)
    return [(db["ten"][j], db["lop"][j], int(u_[j]), round(float(u_[j] / kv[j]), 2)) for j in np.flatnonzero(u_ >= 0.5 * kv)]


TUNG = OUT / "gh_gene_tung"; TUNG.mkdir(exist_ok=True)
for bg in ung:
    f = TUNG / f"{bg}.csv"
    if f.exists():
        continue
    for lan in range(3):
        try:
            rs = [dict(bo_gen=bg, ho=ten, lop=lop, cua_so=n, ti_le=ti) for ten, lop, n, ti in tim_gene(bg)]
            rs.append(dict(bo_gen=bg, ho="_DA_TIM", lop="", cua_so=0, ti_le=0))
            pd.DataFrame(rs).to_csv(f, index=False)
            break
        except Exception as e:  # noqa: BLE001
            print("  loi", bg, type(e).__name__, flush=True); time.sleep(20)
    print(f"  xong {bg}", flush=True)
pd.concat([pd.read_csv(f, dtype=str) for f in sorted(TUNG.glob("*.csv"))]).to_csv(OUT / "gh_gene.csv", index=False)
print("XONG")
