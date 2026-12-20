"""Dot FK: bo gen bi bo sot co ngan hon sinh doi o cohort ngoai khong (dem thu ba muoi bon).

  /c/Python313/python.exe -P code/gr1_era/part_fk.py > results/doc_tho_20261222/part_fk_console.txt

Moi dinh nghia chep tu results/doc_tho_20261222/PREREGISTRATION_FK.md. Thong so lap rap lay tu API cong khai cua BV-BRC.
"""
import json
import ssl
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
nhom = {}
for k in Xe.index:
    nhom.setdefault((SV.get(str(k), ""), ALS.get(str(k), "")), []).append(str(k))
sot = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna(); lu = K.rule_pred(Xe.loc[y.index], cat_noi, d)
    for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
        if a and not b:
            sot.append((str(k), d))
gens = sorted({k for k, _ in sot})
can = set(gens)
for k in gens:
    can |= set(nhom[(SV.get(k, ""), ALS.get(k, ""))])
can = sorted(can)
print(f"bo gen bo sot: {len(gens)} | can lay thong so cho {len(can)} bo gen (bo sot va sinh doi)")

f_cache = OUT / "fk_bvbrc_thong_so.csv"
if f_cache.exists():
    TS = pd.read_csv(f_cache, dtype={"genome_id": str})
else:
    ctx = ssl.create_default_context(); ctx.verify_flags &= ~ssl.VERIFY_X509_STRICT
    rows = []
    for i in range(0, len(can), 100):
        lo = can[i:i + 100]
        q = f"in(genome_id,({','.join(lo)}))&select(genome_id,genome_length,contigs,contig_n50)&limit(200)"
        req = urllib.request.Request("https://www.bv-brc.org/api/genome/?" + q,
                                     headers={"Accept": "application/json", "User-Agent": "research-script"})
        rows += json.loads(urllib.request.urlopen(req, timeout=120, context=ctx).read())
    TS = pd.DataFrame(rows).astype({"genome_id": str})
    TS.to_csv(f_cache, index=False)
TS = TS.set_index("genome_id")
print(f"lay duoc thong so cho {len(TS)} bo gen")
hd, hc = [], []
chi = []
for k in gens:
    if k not in TS.index:
        continue
    sd = [j for j in nhom[(SV.get(k, ""), ALS.get(k, ""))] if j != k and j in TS.index]
    if len(sd) < 2:
        continue
    d_len = float(TS.at[k, "genome_length"]) - float(TS.loc[sd, "genome_length"].median())
    d_ctg = float(TS.at[k, "contigs"]) - float(TS.loc[sd, "contigs"].median())
    hd.append(d_len); hc.append(d_ctg)
    chi.append(dict(bo_gen=k, serovar=SV.get(k, ""), so_sinh_doi=len(sd), hieu_do_dai=d_len, hieu_contig=d_ctg,
                    khong_allele=not ALS.get(k, "")))
C = pd.DataFrame(chi)
C.to_csv(OUT / "fk_hieu_voi_sinh_doi.csv", index=False)
print(C.to_string(index=False))
n = len(C)
print(f"\nso bo gen co hieu voi sinh doi: {n}")
if n >= 10:
    med_l, med_c = float(np.median(hd)), float(np.median(hc))
    p = float(wilcoxon(hd, alternative="less").pvalue)
    print(f"trung vi hieu do dai {med_l:.0f} bp | ngan hon {sum(1 for v in hd if v < 0)} tren {n} | Wilcoxon mot phia p {p:.4f}")
    print(f"trung vi hieu so contig {med_c:.1f} | it contig hon {sum(1 for v in hc if v < 0)} tren {n}")
    # phan tach theo co mang allele hay khong, chi de doc them
    for kh in (True, False):
        q = C[C.khong_allele == kh]
        if len(q):
            print(f"  khong mang allele = {kh}: {len(q)} bo gen, trung vi hieu do dai {q.hieu_do_dai.median():.0f} bp")
    P = [("FK1", med_l < 0, f"trung vi hieu do dai {med_l:.0f} bp", 60),
         ("FK2", p < 0.05, f"Wilcoxon mot phia p {p:.4f}", 50),
         ("FK3", med_c < 0, f"trung vi hieu so contig {med_c:.1f}", 55),
         ("FK4", med_l <= -5115, f"trung vi hieu do dai {med_l:.0f} bp, can tu am 5.115 tro xuong", 45)]
else:
    P = [(f"FK{i}", None, f"chi {n} bo gen", t) for i, t in zip(range(1, 5), (60, 50, 55, 45))]
print("=" * 30, "cham du doan")
for nn, ok, vi, tin in P:
    kq = "KHONG PHAI PHEP THU" if ok is None else ("DAT" if ok else "TRUOT")
    print(f"{nn} (tin {tin}): {kq} | {vi}")
