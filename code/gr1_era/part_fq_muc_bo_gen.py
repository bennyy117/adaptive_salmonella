"""Hau nghiem theo phep soat lan ba: phep so FQ2 o muc bo gen (o dung chung bo gen nen phep so muc o thoi phong).

  /c/Python313/python.exe -P code/gr1_era/part_fq_muc_bo_gen.py > results/doc_tho_20261225/part_fq_muc_bo_gen_console.txt
"""
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
FO = pd.read_csv(ROOT / "results/doc_tho_20261224/fo_moi_o.csv", dtype={"bo_gen": str})
FQ = pd.read_csv(ROOT / "results/doc_tho_20261225/fq_moi_o.csv", dtype={"bo_gen": str})
fo = FO[FO.cohort == "noi"].groupby("bo_gen").do_phu.min() < 0.5
fq = FQ[FQ.cohort == "noi"].groupby("bo_gen").do_phu.min() < 0.5
a, b, c, d = int(fo.sum()), int((~fo).sum()), int(fq.sum()), int((~fq).sum())
p1 = fisher_exact([[a, b], [c, d]], alternative="greater")[1]
print(f"bo gen bao nham noi bo co gene duoi mot ban sao: {a} tren {a + b} | bo gen goi dung noi bo: {c} tren {c + d} | Fisher mot phia p {p1:.4f}")
print(f"o goi dung duoi mot ban sao theo bo gen: {FQ[(FQ.cohort == 'noi') & (FQ.do_phu < 0.5)].groupby('bo_gen').size().to_dict()}")
ALL = pd.concat([FO.assign(loai="bao nham"), FQ.assign(loai="goi dung")])
print("o duoi mot ban sao theo loai va cohort, so bo gen:", ALL[ALL.do_phu < 0.5].groupby(["loai", "cohort"]).bo_gen.nunique().to_dict())
