"""Dot FP (dem thu ba muoi sau): o bo sot ngoai o bo gen co allele, gene co trong doc tho khong.

  /c/Python313/python.exe -P code/gr1_era/part_fp.py > results/doc_tho_20261224/part_fp_console.txt

Moi dinh nghia chep tu results/doc_tho_20261224/PREREGISTRATION_FP.md.
"""
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261224"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
LOP_THUOC = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
             "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}


def ho_du_an(f):
    if f == "blaPSE":
        return "blaCARB"
    if f == "blaHER":
        return "blaHERA"
    for p in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p):
            return p
    return re.sub(r"-\d+$", "", f)


T = pd.read_csv(OUT / "danh_sach_fp.csv", dtype=str).fillna("")
KQ = {p.stem: pd.read_csv(p) for p in (OUT / "ket_qua_fp").glob("*.csv")}
kem = sorted(bg for bg, df in KQ.items() if int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) < 50)
print(f"bo gen co ket qua: {len(KQ)} tren {T.bo_gen.nunique()} | bi loai vi duoi 50 doc mds: {kem if kem else 'khong'}")
rows = []
for _, r in T.iterrows():
    if r.bo_gen not in KQ or r.bo_gen in kem:
        continue
    df = KQ[r.bo_gen]; lop = LOP_THUOC[r.thuoc]
    q = df[df.lop == lop]
    co = q[(q.do_phu_tuong_doi >= 0.2) & (q.doc_ung_ho >= 10)]
    vet = q[(q.do_phu_tuong_doi >= 0.01) & (q.do_phu_tuong_doi < 0.2) & (q.doc_ung_ho >= 3)]
    if len(co):
        top = co.loc[co.do_phu_tuong_doi.idxmax()]
        ho = str(top.ho); tt = "co mat"
        loai = "danh roi" if ho_du_an(ho) in K.CN.FAM_DRUG[r.thuoc] else "lo hong danh muc"
        dp = float(top.do_phu_tuong_doi)
    elif len(vet):
        top = vet.loc[vet.do_phu_tuong_doi.idxmax()]; ho = str(top.ho); tt = "vet"; loai = ""; dp = float(top.do_phu_tuong_doi)
    else:
        ho = ""; tt = "vang"; loai = ""; dp = 0.0
    rows.append(dict(bo_gen=r.bo_gen, serovar=r.serovar, thuoc=r.thuoc, tap_allele=r.tap_allele, trang_thai=tt, ho_tim_thay=ho,
                     loai=loai, do_phu=round(dp, 4)))
R = pd.DataFrame(rows)
R.to_csv(OUT / "fp_moi_o.csv", index=False)
print(f"o phan tich duoc: {len(R)} tren {len(T)}")
print(R.to_string(index=False))
print("\ntheo trang thai:", R.trang_thai.value_counts().to_dict(), "| theo loai (o co mat):", R[R.trang_thai == "co mat"].loai.value_counts().to_dict())
print("\n" + "=" * 30 + " cham du doan")
if len(R) < 15:
    for m_ in ("FP1 (tin 50)", "FP2 (tin 65)", "FP3 (tin 60)"):
        print(f"{m_}: KHONG PHAI PHEP THU | {len(R)} o")
else:
    ti = float((R.trang_thai == "co mat").mean())
    print(f"FP1 (tin 50): {'DAT' if ti >= 0.5 else 'TRUOT'} | ti le co mat {ti:.4f} ({int((R.trang_thai == 'co mat').sum())}/{len(R)})")
    nd = int((R.loai == "danh roi").sum())
    print(f"FP2 (tin 65): {'DAT' if nd == 0 else 'TRUOT'} | {nd} o danh roi")
    nv = int((R.trang_thai == "vet").sum())
    print(f"FP3 (tin 60): {'DAT' if nv == 0 else 'TRUOT'} | {nv} o chi co vet")
