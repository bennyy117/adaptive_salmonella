"""Chon bo gen cho thi nghiem doc tho: 21 bo gen bi luat bo sot, va hai nhom doi chung.

  /c/Python313/python.exe code/gr1_era/doc_tho_chon.py > results/doc_tho_20261222/doc_tho_chon_console.txt

- nhom bo sot: moi bo gen noi bo co it nhat mot thuoc K.PRIMARY ma nhan du an la khang va luat (danh muc soat
  tren cohort ngoai, dung nhu cac dem truoc) goi khong khang.
- doi chung duong: bo gen noi bo ma luat goi khang DUNG cho chinh thuoc ay (nhan khang, luat khang); boc ngau nhien
  10 bo, hat giong 2026, moi bo kem thuoc va ho gene ma luat da dua vao.
- doi chung am: sinh doi (cung tap allele) cua bo gen bi bo sot, mang nhan KHONG khang cho chinh thuoc bi bo sot;
  boc toi da mot sinh doi cho moi bo gen bi bo sot.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
samn = dict(zip(s.index.astype(str), s["NCBI Accession Number"]))

rows = []
for d in K.PRIMARY:
    y = Yi[d].dropna()
    lu = K.rule_pred(Xi.loc[y.index], CAT, d)
    yv = y.to_numpy() > 0
    cols = [f for f in CAT[d] if f in Xi.columns]
    for k, a, b in zip(y.index, yv, lu):
        nhom = "bo_sot" if (a and not b) else ("dung_khang" if (a and b) else None)
        if nhom:
            ho = [f for f in cols if float(Xi.at[k, f]) > 0]
            rows.append(dict(bo_gen=str(k), samn=samn.get(str(k), ""), thuoc=d, nhom=nhom,
                             ho_trong_luat="/".join(ho), tap_allele=ALS.get(str(k), "")))
T = pd.DataFrame(rows)
bs = T[T.nhom == "bo_sot"]
print(f"o bo sot: {len(bs)} o tren {bs.bo_gen.nunique()} bo gen")
print(bs.groupby("thuoc").size().to_string())

rng = np.random.default_rng(2026)
# doi chung duong: 10 bo gen, moi bo mot o dung khang, khong trung bo gen bi bo sot
dk = T[(T.nhom == "dung_khang") & (~T.bo_gen.isin(set(bs.bo_gen)))]
chon_dk = dk.groupby("bo_gen").head(1)
chon_dk = chon_dk.iloc[rng.choice(len(chon_dk), size=10, replace=False)]

# doi chung am: moi bo gen bi bo sot lay toi da mot sinh doi khong khang cho thuoc bi bo sot
nhom = {}
for k in Xi.index:
    nhom.setdefault(ALS.get(str(k), ""), []).append(str(k))
am = []
for bg, q in bs.groupby("bo_gen"):
    d = q.thuoc.iloc[0]
    y = Yi[d]
    ung = [j for j in nhom.get(ALS.get(bg, ""), []) if j != bg and pd.notna(y.get(j)) and float(y[j]) <= 0
           and j not in set(bs.bo_gen)]
    if ung:
        j = ung[rng.integers(len(ung))]
        am.append(dict(bo_gen=j, samn=samn.get(j, ""), thuoc=d, nhom="sinh_doi_khong_khang",
                       ho_trong_luat="", tap_allele=ALS.get(j, ""), sinh_doi_cua=bg))
AM = pd.DataFrame(am)
D = pd.concat([bs.assign(sinh_doi_cua=""), chon_dk.assign(sinh_doi_cua=""), AM], ignore_index=True)
D.to_csv(OUT / "danh_sach_bo_gen.csv", index=False)
print(f"\nchon: {bs.bo_gen.nunique()} bo gen bo sot ({len(bs)} o), {len(chon_dk)} doi chung duong, "
      f"{len(AM)} doi chung am | tong bo gen khac nhau: {D.bo_gen.nunique()}")
print(f"bo gen thieu SAMN: {int((D.samn == '').sum())}")
print("\ntap allele cua cac bo gen bi bo sot (de thay chung mang gi):")
print(bs.groupby("tap_allele").bo_gen.nunique().sort_values(ascending=False).head(12).to_string())
