"""Dem thu sau muoi: cham GU1 toi GU4 theo PREREGISTRATION_GU.md.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gu.py > results/protein_doc_tho_20270117/part_gu_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/protein_doc_tho_20270117"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
LOP = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
       "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
NGUONG_DOC = 15
A = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
O = A[A.loai.str.startswith("bo sot, gene vang trong doc tho")].copy()
R = pd.read_csv(ROOT / "results/ban_thao_q1/phu_luc_S1_luot_doc.csv", dtype=str).drop_duplicates("genome")
tep = {f.stem: f for f in (OUT / "ket_qua").glob("*.csv")}
print(f"o bo sot loai 'gene vang trong doc tho': {len(O)} | bo gen {O.bo_gen.nunique()} | da chay protein {len(tep)}")
D = {}
for g, f in tep.items():
    d = pd.read_csv(f)
    neo = int(d[d.ho.isin(["mdsA", "mdsB"])].doc_ung_ho.sum())
    D[g] = dict(df=d, neo=neo, nhom=str(d.nhom.iloc[0]), doc=int(d.so_doc_dung.iloc[0]))
dat_neo = {g for g, v in D.items() if v["neo"] >= 50}
print(f"\nGU1: luot chay dat neo mdsAB tu 50 doc: {len(dat_neo)}/{len(D)} = {len(dat_neo) / max(len(D), 1):.4f}")
kq = {"GU1": "DAT" if len(dat_neo) / max(len(D), 1) >= 0.85 else "TRUOT"}


def co_tin_hieu(g, lop):
    d = D[g]["df"]
    x = d[(d.lop == lop) & (d.doc_ung_ho >= NGUONG_DOC)]
    return sorted(x.ho), x


O["lop"] = O.thuoc.map(LOP)
O["co_tep"] = O.bo_gen.isin(dat_neo)
X = O[O.co_tep].copy()
print(f"\no co neo dat: {len(X)}/{len(O)}")
rows = []
for r in X.itertuples():
    ho, x = co_tin_hieu(r.bo_gen, r.lop)
    rows.append(dict(cohort=r.cohort, bo_gen=r.bo_gen, thuoc=r.thuoc, lop=r.lop, ho_protein=";".join(ho),
                     so_ho=len(ho), doc_cao_nhat=int(x.doc_ung_ho.max()) if len(x) else 0))
K = pd.DataFrame(rows)
K.to_csv(OUT / "gu_o_bo_sot.csv", index=False)
im = int((K.so_ho == 0).sum())
print(f"GU2: o ma phep protein CUNG khong thay ho nao cua lop: {im}/{len(K)} = {im / max(len(K), 1):.4f}")
du = len(K) >= 50
kq["GU2"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if im / len(K) >= 0.85 else "TRUOT")
moi = K[K.so_ho > 0]
print(f"GU3: o ma protein thay con nucleotide thi khong: {len(moi)}")
if len(moi):
    print(moi[["cohort", "bo_gen", "thuoc", "lop", "ho_protein", "doc_cao_nhat"]].to_string(index=False))
kq["GU3"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if len(moi) <= 7 else "TRUOT")
dk = [g for g, v in D.items() if v["nhom"] == "dung_khang" and g in dat_neo]
print(f"\nGU4: bo gen doi chung dung_khang co neo dat: {len(dk)}")
if len(dk) >= 15:
    ok = 0
    for g in dk:
        d = D[g]["df"]
        ok += int(((d.lop != "DOI_CHUNG") & (d.doc_ung_ho >= NGUONG_DOC)).any())
    print(f"     thay it nhat mot ho khang thuoc: {ok}/{len(dk)} = {ok / len(dk):.4f}")
    kq["GU4"] = "DAT" if ok / len(dk) >= 0.85 else "TRUOT"
else:
    print("     khong du"); kq["GU4"] = "KHONG PHAI PHEP THU"
sd = [g for g, v in D.items() if v["nhom"] == "sinh_doi_khong_khang" and g in dat_neo]
if sd:
    n0 = sum(1 for g in sd if not ((D[g]["df"].lop != "DOI_CHUNG") & (D[g]["df"].doc_ung_ho >= NGUONG_DOC)).any())
    print(f"\nmo ta: doi chung sinh doi khong khang, khong ho khang thuoc nao: {n0}/{len(sd)}")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gu_ket_qua.csv", header=["ket_qua"])
