"""Cham dot FL (dem thu ba muoi bon): lap lai phep soi doc tho tren cohort ngoai.

  /c/Python313/python.exe -P code/gr1_era/part_fl.py > results/doc_tho_20261222/part_fl_console.txt

Moi dinh nghia chep tu results/doc_tho_20261222/PREREGISTRATION_FL.md (dinh nghia doc tho nhu dot FG).
"""
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doc_tho_20261222"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
pd.set_option("display.width", 240)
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


ds = pd.read_csv(OUT / "danh_sach_ngoai.csv", dtype=str).fillna("")
KQ = {p.stem: pd.read_csv(p) for p in (OUT / "ket_qua_ngoai").glob("*.csv")}
mds = {bg: int(df[df.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum()) for bg, df in KQ.items()}
kem = sorted(bg for bg, n in mds.items() if n < 50)
print(f"bo gen ngoai co ket qua: {len(KQ)} tren {ds.bo_gen.nunique()} | bi loai vi do phu kem: {kem if kem else 'khong'}")
print("thieu ket qua:", sorted(set(ds.bo_gen) - set(KQ)))


def trang_thai(bg, lop):
    q = KQ[bg][KQ[bg].lop == lop]
    co = q[(q.do_phu_tuong_doi >= 0.2) & (q.doc_ung_ho >= 10)]
    if len(co):
        b = co.sort_values("do_phu_tuong_doi", ascending=False).iloc[0]
        return "co mat", b.ho, float(b.do_phu_tuong_doi), int(b.doc_ung_ho)
    vet = q[(q.do_phu_tuong_doi >= 0.01) & (q.do_phu_tuong_doi < 0.2) & (q.doc_ung_ho >= 3)]
    if len(vet):
        b = vet.sort_values("do_phu_tuong_doi", ascending=False).iloc[0]
        return "vet", b.ho, float(b.do_phu_tuong_doi), int(b.doc_ung_ho)
    return "vang", "", 0.0, 0


rows = []
for _, r in ds.iterrows():
    if r.bo_gen not in KQ or r.bo_gen in kem:
        continue
    st, ho, dp, n = trang_thai(r.bo_gen, LOP_THUOC[r.thuoc])
    rows.append(dict(bo_gen=r.bo_gen, serovar=r.serovar, nhom=r.nhom, thuoc=r.thuoc, trang_thai=st, ho_tim_thay=ho,
                     do_phu=round(dp, 4), doc=n, ho_trong_luat=r.ho_trong_luat))
O = pd.DataFrame(rows)
O.to_csv(OUT / "fl_moi_o.csv", index=False)
for nh in ("bo_sot", "dung_khang", "sinh_doi_khong_khang"):
    q = O[O.nhom == nh]
    print(f"\n{nh}: {len(q)} o | {q.trang_thai.value_counts().to_dict()}")
print("\nchi tiet o bo sot:")
print(O[O.nhom == "bo_sot"].to_string(index=False))
bs = O[O.nhom == "bo_sot"]
n_bs_gen = bs.bo_gen.nunique()
ti_co = float((bs.trang_thai == "co mat").mean()) if len(bs) else float("nan")
gf_co = []
for bg in bs.bo_gen.unique():
    df = KQ[bg]
    q = df[(df.lop != "DOI_CHUNG") & (df.do_phu_tuong_doi >= 0.2) & (df.doc_ung_ho >= 10)]
    if len(q):
        gf_co.append((bg, "/".join(f"{a}:{b:.2f}" for a, b in zip(q.ho, q.do_phu_tuong_doi))))
dk = O[O.nhom == "dung_khang"]
fl3 = []
for _, r in dk.iterrows():
    luat = set(r.ho_trong_luat.split("/")) - {""}
    q = KQ[r.bo_gen][KQ[r.bo_gen].ho.map(ho_du_an).isin(luat)]
    fl3.append(float(q.do_phu_tuong_doi.max()) if len(q) else 0.0)
am = O[O.nhom == "sinh_doi_khong_khang"]
print(f"\nbo gen bo sot phan tich duoc: {n_bs_gen} | co gene bat ky: {gf_co}")
print(f"do phu lon nhat ho trong luat o doi chung duong: {[round(x, 2) for x in fl3]}")
print(f"doi chung am co gene cua lop thuoc: {int((am.trang_thai == 'co mat').sum())} tren {len(am)}")
print("=" * 30, "cham du doan")
du = n_bs_gen >= 10
P = [("FL1", (ti_co < 0.25) if du else None, f"ti le o bo sot co gene {ti_co:.4f}, can duoi 0,25", 65),
     ("FL2", (len(gf_co) <= 2) if du else None, f"{len(gf_co)} bo gen bo sot co gene bat ky, can nhieu nhat 2", 60),
     ("FL3", all(x >= 0.5 for x in fl3) and len(fl3) > 0, f"{sum(x >= 0.5 for x in fl3)} tren {len(fl3)} doi chung duong dat 0,5", 80),
     ("FL4", int((am.trang_thai == "co mat").sum()) == 0, f"{int((am.trang_thai == 'co mat').sum())} doi chung am co gene", 75)]
for n, ok, vi, tin in P:
    kq = "KHONG PHAI PHEP THU" if ok is None else ("DAT" if ok else "TRUOT")
    print(f"{n} (tin {tin}): {kq} | {vi}")
