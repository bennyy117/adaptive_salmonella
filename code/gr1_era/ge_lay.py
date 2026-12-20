"""Dot GE: lay khang sinh do va ban lap rap cua 12 ban ghi trong sau cap trao, roi tim gene tren ban lap rap bang cua so 100 base.
SAU khi da viet PREREGISTRATION_GE.md. Chi lay, tim gene va luu; khong so voi kieu hinh.

  /c/Python313/python.exe -P code/gr1_era/ge_lay.py > results/trao_20270101/ge_lay_console.txt
"""
import json
import ssl
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/trao_20270101"
sys.path.insert(0, str(ROOT / "code/gr1_era"))
import doc_tho_kmer as D  # noqa: E402
import ft_ho_so as F      # noqa: E402

sys.stdout.reconfigure(encoding="utf-8")
CTX = ssl.create_default_context(); CTX.verify_flags &= ~ssl.VERIFY_X509_STRICT
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
CAP = [("SRR3665015", "SRR3665020"), ("SRR3665216", "SRR3665218"), ("SRR3665272", "SRR3665273"), ("SRR3932886", "SRR3932889"),
       ("SRR3932887", "SRR3932888"), ("SRR3932945", "SRR3932946")]
B = pd.read_csv(ROOT / "results/quet_du_an_20261231/gd_bvbrc_theo_sra.csv", dtype=str)
m = {}
for g, s in zip(B.genome_id, B.sra_accession.fillna("")):
    for r in s.replace(";", ",").split(","):
        r = r.strip()
        if r and r not in m:
            m[r] = g
rows = [dict(cap=i, vai=v, luot=r, bo_gen=m.get(r, "")) for i, c in enumerate(CAP) for v, r in zip("AB", c)]
T = pd.DataFrame(rows); T.to_csv(OUT / "ge_cap.csv", index=False)
print(T.to_string(index=False))
ids = [g for g in T.bo_gen if g]
q = (f"genome_amr/?in(genome_id,({','.join(ids)}))&eq(evidence,Laboratory%20Method)&select(genome_id,antibiotic,resistant_phenotype,measurement_sign,"
     "measurement_value,laboratory_typing_method)&limit(2000)")
A = pd.DataFrame(json.loads(urllib.request.urlopen(urllib.request.Request("https://www.bv-brc.org/api/" + q, headers={"Accept": "application/json", "User-Agent": "research-script"}),
                                                   timeout=300, context=CTX).read()))
A.to_csv(OUT / "ge_bvbrc_amr.csv", index=False)
print(f"\ndong khang sinh do phong thi nghiem: {len(A)}; theo bo gen: {A.groupby('genome_id').size().to_dict() if len(A) else {}}")

db = D.nap_csdl(TM / "csdl_amr")
F_ = len(db["ten"])


def tim_gene(bg):
    d = F.lay(bg)
    ung = np.zeros(F_, dtype=np.int64)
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
            trung = db["km"][pos] == km
            r_idx, c_idx = np.nonzero(trung)
            if not len(r_idx):
                continue
            fam = db["fa"][pos[r_idx, c_idx]]
            u, n = np.unique(r_idx.astype(np.int64) * F_ + fam, return_counts=True)
            np.add.at(ung, (u[n >= D.NGUONG] % F_).astype(np.int64), 1)
    ky_vong = np.maximum((db["do_dai"] - D.L) / 5 + 1, 1)
    co = ung >= 0.5 * ky_vong
    return [(db["ten"][j], db["lop"][j], int(ung[j]), round(float(ung[j] / ky_vong[j]), 2)) for j in np.flatnonzero(co)]


G = []
for bg in ids:
    for ten, lop, n, ti in tim_gene(bg):
        G.append(dict(bo_gen=bg, ho=ten, lop=lop, cua_so=n, ti_le=ti))
    print(f"  tim gene xong {bg}", flush=True)
pd.DataFrame(G).to_csv(OUT / "ge_gene.csv", index=False)
print("XONG")
