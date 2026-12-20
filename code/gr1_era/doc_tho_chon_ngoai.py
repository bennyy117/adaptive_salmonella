"""Chon bo gen cho phep lap lai doc tho tren cohort ngoai (dot FL).

  /c/Python313/python.exe -P code/gr1_era/doc_tho_chon_ngoai.py > results/doc_tho_20261222/doc_tho_chon_ngoai_console.txt

- nhom bo sot ngoai: moi bo gen ngoai KHONG mang allele nao ma co it nhat mot o bi luat bo sot (danh muc soat tren noi bo).
- doi chung duong: 10 bo gen ngoai luat goi khang dung, hat giong 2027.
- doi chung am: moi bo gen bo sot lay mot sinh doi (cung serovar, cung tap allele rong) mang nhan KHONG khang cho thuoc ay.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
meta = {str(m["genome_id"]): m for m in json.load(open(ROOT / "results/gr1_reannot_20261120/cache/external_genome_meta.json",
                                                      encoding="utf-8"))}
nhom = {}
for k in Xe.index:
    nhom.setdefault((SV.get(str(k), ""), ALS.get(str(k), "")), []).append(str(k))
rows = []
for d in K.PRIMARY:
    if d not in Ye.columns:
        continue
    y = Ye[d].dropna(); lu = K.rule_pred(Xe.loc[y.index], cat_noi, d)
    cols = [f for f in cat_noi[d] if f in Xe.columns]
    for k, a, b in zip(y.index, y.to_numpy() > 0, lu):
        k = str(k)
        if a and not b and not ALS.get(k, ""):
            rows.append(dict(bo_gen=k, thuoc=d, nhom="bo_sot", ho_trong_luat="", tap_allele=""))
        elif a and b:
            ho = [f for f in cols if float(Xe.at[k, f]) > 0]
            rows.append(dict(bo_gen=k, thuoc=d, nhom="dung_khang", ho_trong_luat="/".join(ho), tap_allele=ALS.get(k, "")))
T = pd.DataFrame(rows)
bs = T[T.nhom == "bo_sot"]
rng = np.random.default_rng(2027)
dk = T[(T.nhom == "dung_khang") & (~T.bo_gen.isin(set(bs.bo_gen)))].groupby("bo_gen").head(1)
dk = dk.iloc[rng.choice(len(dk), size=10, replace=False)]
am = []
for bg, q in bs.groupby("bo_gen"):
    d = q.thuoc.iloc[0]; y = Ye[d]
    ung = [j for j in nhom[(SV.get(bg, ""), "")] if j != bg and pd.notna(y.get(j)) and float(y[j]) <= 0
           and j not in set(bs.bo_gen)]
    if ung:
        am.append(dict(bo_gen=ung[rng.integers(len(ung))], thuoc=d, nhom="sinh_doi_khong_khang", ho_trong_luat="",
                       tap_allele="", sinh_doi_cua=bg))
D = pd.concat([bs.assign(sinh_doi_cua=""), dk.assign(sinh_doi_cua=""), pd.DataFrame(am)], ignore_index=True)
D["sra"] = D.bo_gen.map(lambda k: meta.get(k, {}).get("sra_accession", ""))
D["samn"] = D.bo_gen.map(lambda k: meta.get(k, {}).get("biosample_accession", ""))
D["serovar"] = D.bo_gen.map(lambda k: SV.get(k, ""))
D.to_csv(OUT / "danh_sach_ngoai.csv", index=False)
print(f"o bo sot ngoai o bo gen khong allele: {len(bs)} tren {bs.bo_gen.nunique()} bo gen")
print(bs.groupby("thuoc").size().to_string())
print(f"doi chung duong {len(dk)}, doi chung am {len(am)} | tong bo gen {D.bo_gen.nunique()} | thieu SRA: {int((D.sra == '').sum())}")
print(D.groupby(["nhom", "serovar"]).bo_gen.nunique().to_string())
