"""Dot FO va FP, HAU NGHIEM (viet sau khi thay ket qua): cac bo gen co gene o do phu duoi mot ban sao, va bo gen co blaVIM.

  /c/Python313/python.exe -P code/gr1_era/part_fo_hau_nghiem.py > results/doc_tho_20261224/part_fo_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261224"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import common as C   # noqa: E402
import ngoai30 as N  # noqa: E402
import cat as K      # noqa: E402

K.utf8()
pd.set_option("display.width", 220)
s, _, _ = C.load()
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
R = pd.read_csv(OUT / "fo_moi_o.csv", dtype={"bo_gen": str})
duoi = R[R.muc != "du"]
print("bo gen bao nham co o duoi muc mot ban sao:")
for bg, q in duoi.groupby("bo_gen"):
    df = pd.read_csv(OUT / "ket_qua_fo" / f"{bg}.csv")
    co = df[(df.doc_ung_ho >= 3) & (~df.ho.isin(["mdsA", "mdsB"]))].sort_values("do_phu_tuong_doi", ascending=False)
    if bg in s.index.astype(str):
        r = s.loc[bg]
        meta = f"noi bo {r['Specimen ID']}, nam {r.year}, do tre {r.lag}, kieu hinh NARMS '{r['Resistance Pattern']}', gene NARMS '{r['Resistance Determinants']}'"
    else:
        meta = f"ngoai {SV.get(bg, '')}, nam thu {nam.get(bg, '')}"
    print(f"\n== {bg} | {meta}")
    print(f"   allele lap rap: {ALS.get(bg, '')}")
    print(f"   o bao nham duoi muc mot ban sao: {q[['thuoc', 'ho_ncbi', 'do_phu', 'muc']].to_dict('records')}")
    print("   moi ho co tu 3 doc (do phu tuong doi):", {r_.ho: round(float(r_.do_phu_tuong_doi), 3) for _, r_ in co.iterrows()})
f = OUT / "ket_qua_fp" / "192955.369.csv"
if f.exists():
    df = pd.read_csv(f)
    co = df[(df.doc_ung_ho >= 3) & (~df.ho.isin(["mdsA", "mdsB"]))].sort_values("do_phu_tuong_doi", ascending=False)
    print(f"\n== 192955.369 (Kentucky, dot FP) | allele lap rap: {ALS.get('192955.369', '')}")
    print("   moi ho co tu 3 doc:", {r_.ho: round(float(r_.do_phu_tuong_doi), 3) for _, r_ in co.iterrows()})
    print("   nhan cua bo gen nay:", {d: Ye.at["192955.369", d] for d in K.PRIMARY if d in Ye.columns} if "192955.369" in Ye.index.astype(str) else "")
