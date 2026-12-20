"""Dot FR, HAU NGHIEM (viet sau khi thay ket qua): phan bo ti le doc la cua doi chung, thu hang cua bon bo gen dich, va cac doi chung cao nhat.

  /c/Python313/python.exe -P code/gr1_era/part_fr_hau_nghiem.py > results/doc_tho_20261225/part_fr_hau_nghiem_console.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261225"
pd.set_option("display.width", 220)
R = pd.read_csv(OUT / "fr_ti_le_doc_la.csv", dtype={"bo_gen": str})
for coh in ("noi", "ngoai"):
    dc = R[(R.nhom == "fq") & (R.cohort == coh)].ti_le_doc_la.to_numpy()
    q = np.percentile(dc, [10, 25, 50, 75, 90]).round(4)
    print(f"doi chung {coh}: n {len(dc)} | phan vi 10, 25, 50, 75, 90: {q.tolist()}")
    for _, r in R[(R.nhom == "fr") & (R.cohort == coh)].iterrows():
        print(f"   dich {r.bo_gen} ({r.serovar}): {r.ti_le_doc_la:.4f} | ti le doi chung thap hon hoac bang: {(dc <= r.ti_le_doc_la).mean():.3f}")
print("\nbon doi chung noi bo cao nhat:")
top = R[(R.nhom == "fq") & (R.cohort == "noi")].sort_values("ti_le_doc_la", ascending=False).head(4)
for _, r in top.iterrows():
    df = pd.read_csv(OUT / "ket_qua_fq" / f"{r.bo_gen}.csv")
    co = df[(df.doc_ung_ho >= 3) & (~df.ho.isin(["mdsA", "mdsB"]))].sort_values("do_phu_tuong_doi", ascending=False)
    print(f"  {r.bo_gen}: doc la {r.ti_le_doc_la:.4f} | ho khang (do phu): {dict(zip(co.ho.head(8), co.do_phu_tuong_doi.head(8).round(2)))}")
