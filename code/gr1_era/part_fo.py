"""Dot FO (dem thu ba muoi sau): o bao nham co gene that trong doc tho khong.

  /c/Python313/python.exe -P code/gr1_era/part_fo.py > results/doc_tho_20261224/part_fo_console.txt

Moi dinh nghia chep tu results/doc_tho_20261224/PREREGISTRATION_FO.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261224"
O34 = ROOT / "results/doc_tho_20261222"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230); pd.set_option("display.max_rows", 200)


def ho_du_an(f):
    if f == "blaPSE":
        return "blaCARB"
    if f == "blaHER":
        return "blaHERA"
    for p in ("tet", "sul", "cat", "cmlA", "floR"):
        if f.startswith(p):
            return p
    return re.sub(r"-\d+$", "", f)


def doc_kq(thu_muc):
    return {p.stem: pd.read_csv(p) for p in thu_muc.glob("*.csv")}


def mds(df):
    return int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum())


def do_phu_luat(df, luat):
    q = df[df.ho.map(ho_du_an).isin(luat)]
    if not len(q):
        return 0.0, 0, ""
    r = q.loc[q.do_phu_tuong_doi.idxmax()]
    return float(r.do_phu_tuong_doi), int(r.doc_ung_ho), str(r.ho)


def muc(dp, doc):
    if dp >= 0.5:
        return "du"
    if dp >= 0.2 and doc >= 10:
        return "mot phan"
    if dp >= 0.01 and doc >= 3:
        return "vet"
    return "vang"


# ---- doi chung duong cua dem 34, cung cach tinh
dc = []
for ds_f, kq_d in ((O34 / "danh_sach_bo_gen.csv", O34 / "ket_qua"), (O34 / "danh_sach_ngoai.csv", O34 / "ket_qua_ngoai")):
    ds = pd.read_csv(ds_f, dtype=str).fillna("")
    KQ34 = doc_kq(kq_d)
    for _, r in ds[ds.nhom == "dung_khang"].iterrows():
        if r.bo_gen in KQ34 and mds(KQ34[r.bo_gen]) >= 50:
            dc.append(do_phu_luat(KQ34[r.bo_gen], set(r.ho_trong_luat.split("/")) - {""})[0])
dc = np.array(dc)
print(f"doi chung duong dem 34: {len(dc)} o | trung vi do phu ho cua luat {np.median(dc):.3f} | thap nhat {dc.min():.2f}, cao nhat {dc.max():.2f}")

# ---- o bao nham
T = pd.read_csv(OUT / "danh_sach_fo.csv", dtype=str).fillna("")
KQ = doc_kq(OUT / "ket_qua_fo")
co = set(KQ)
kem = sorted(bg for bg in co if mds(KQ[bg]) < 50)
print(f"bo gen co ket qua: {len(co)} tren {T.bo_gen.nunique()} | bi loai vi duoi 50 doc mds: {kem if kem else 'khong'}")
rows = []
for _, r in T.iterrows():
    if r.bo_gen not in co or r.bo_gen in kem:
        continue
    dp, doc, ho = do_phu_luat(KQ[r.bo_gen], set(r.ho_trong_luat.split("/")) - {""})
    rows.append(dict(bo_gen=r.bo_gen, cohort=r.cohort, serovar=r.serovar, thuoc=r.thuoc, ho_trong_luat=r.ho_trong_luat,
                     ho_ncbi=ho, do_phu=round(dp, 4), doc=doc, muc=muc(dp, doc)))
R = pd.DataFrame(rows)
R.to_csv(OUT / "fo_moi_o.csv", index=False)
print(f"o phan tich duoc: {len(R)} tren {len(T)} (noi bo {int((R.cohort == 'noi').sum())}, ngoai {int((R.cohort == 'ngoai').sum())})")
print("\ntheo muc:", R.muc.value_counts().to_dict())
print(R.groupby(["cohort", "muc"]).size().to_string())
print("\ncac o khong o muc du:")
print(R[R.muc != "du"].to_string(index=False))
print("\ntheo thuoc va ho (trung vi do phu, so o):")
print(R.groupby(["cohort", "thuoc", "ho_trong_luat"]).agg(n=("do_phu", "size"), trung_vi=("do_phu", "median"),
                                                          thap_nhat=("do_phu", "min")).to_string())

print("\n" + "=" * 30 + " cham du doan")
n = len(R)
if n < 20:
    for m_ in ("FO1 (tin 75)", "FO2 (tin 70)", "FO3 (tin 60)"):
        print(f"{m_}: KHONG PHAI PHEP THU | {n} o")
else:
    ti = float((R.muc == "du").mean())
    print(f"FO1 (tin 75): {'DAT' if ti >= 0.90 else 'TRUOT'} | ti le o muc du {ti:.4f} ({int((R.muc == 'du').sum())}/{n})")
    nv = int(R.muc.isin(["vet", "vang"]).sum())
    print(f"FO2 (tin 70): {'DAT' if nv == 0 else 'TRUOT'} | {nv} o o muc vet hoac vang")
    ts = float(R.do_phu.median() / np.median(dc))
    print(f"FO3 (tin 60): {'DAT' if 0.5 <= ts <= 2.0 else 'TRUOT'} | trung vi bao nham {R.do_phu.median():.3f}, doi chung {np.median(dc):.3f}, ti so {ts:.3f}")
h = R[(R.cohort == "ngoai") & (R.thuoc == "AXO") & R.ho_trong_luat.str.split("/").map(lambda x: "blaHERA" in x)]
if len(h) < 5:
    print(f"FO4 (tin 80): KHONG PHAI PHEP THU | {len(h)} o")
else:
    dh = []
    for _, r in h.iterrows():
        df = KQ[r.bo_gen]; q = df[df.ho == "blaHER"]
        dh.append(float(q.do_phu_tuong_doi.max()) if len(q) else 0.0)
    dh = np.array(dh)
    print(f"FO4 (tin 80): {'DAT' if (dh >= 0.5).all() else 'TRUOT'} | {len(h)} o, blaHER thap nhat {dh.min():.3f}, trung vi {np.median(dh):.3f}")
ni = R[R.cohort == "noi"]
if len(ni) < 5:
    print(f"FO5 (tin 55): KHONG PHAI PHEP THU | {len(ni)} o")
else:
    print(f"FO5 (tin 55): {'DAT' if (ni.muc == 'du').all() else 'TRUOT'} | {int((ni.muc == 'du').sum())} tren {len(ni)} o noi bo o muc du")
