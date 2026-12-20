"""Dem thu nam muoi ba: cham GN1 toi GN3 theo PREREGISTRATION_GN.md. Doi chieu phep tim gene nhanh cua em voi chu giai sp_gene cua BV-BRC.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gn.py > results/doi_chieu_gene_20270110/part_gn_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doi_chieu_gene_20270110"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 220)
LOP = ("BETA-LACTAM", "PHENICOL", "SULFONAMIDE", "TETRACYCLINE")
S = pd.read_csv(OUT / "gn_sp_gene.csv", dtype=str)
S["product"] = S["product"].fillna("")


def lop_bvbrc(product):
    p = str(product).lower()
    r = set()
    if "beta-lactamase" in p or "carbapenemase" in p or "cephalosporinase" in p:
        r.add("BETA-LACTAM")
    if "chloramphenicol" in p or "florfenicol" in p or "phenicol" in p:
        r.add("PHENICOL")
    if "dihydropteroate synthase" in p or "sulfonamide" in p or "sulphonamide" in p:
        r.add("SULFONAMIDE")
    if "tetracycline" in p:
        r.add("TETRACYCLINE")
    return r


co_cg = set(S[S.property != "_KHONG_CO"].genome_id.astype(str))
N = S[(S.property != "_KHONG_CO") & (S.source == "NDARO")]
bv = {}
for g, d in N.groupby("genome_id"):
    r = set()
    for x in d.itertuples():
        r |= lop_bvbrc(x.product)
    bv[str(g)] = r
print(f"dong khang thuoc {int((S.property != '_KHONG_CO').sum())} | trong do NDARO {len(N)} | bo gen co dong NDARO {N.genome_id.nunique()}")
TUNG = ROOT / "results/csdl_sai_goi_20270108/gl_gene_tung"
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted(TUNG.glob("*.csv"))])
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
em = {str(g): set(d.lop) for g, d in Gn.groupby("bo_gen")}
bo_gen = sorted(set(str(p.stem) for p in TUNG.glob("*.csv")))
co = [g for g in bo_gen if g in co_cg]
print(f"bo gen da quet o dem 51: {len(bo_gen)} | co chu giai BV-BRC: {len(co)} | khong co: {len(bo_gen) - len(co)}")
rows = []
for g in co:
    a, b = em.get(g, set()), bv.get(g, set())
    for l in LOP:
        rows.append(dict(bo_gen=g, lop=l, em=l in a, bvbrc=l in b))
R = pd.DataFrame(rows)
R.to_csv(OUT / "gn_doi_chieu.csv", index=False)
kq = {}
du = len(co) >= 300
khop = int((R.em == R.bvbrc).sum()); tong = len(R)
print(f"\nGN1: khop {khop}/{tong} = {khop / tong:.4f}" if tong else "GN1: trong")
kq["GN1"] = "KHONG PHAI PHEP THU" if not du else ("DAT" if khop / tong >= 0.95 else "TRUOT")
L = R[R.em != R.bvbrc]
chi_em = int((L.em & ~L.bvbrc).sum()); chi_bv = int((~L.em & L.bvbrc).sum())
print(f"GN2: o lech {len(L)} | chi phep cua em goi co {chi_em} ({chi_em / max(len(L), 1):.3f}) | chi BV-BRC goi co {chi_bv}")
kq["GN2"] = "KHONG PHAI PHEP THU" if (not du or len(L) < 30) else ("DAT" if chi_em / max(len(L), 1) >= 0.6 else "TRUOT")
theo = R.groupby("lop").apply(lambda d: pd.Series(dict(khop=(d.em == d.bvbrc).mean(), n=len(d),
                                                       chi_em=int((d.em & ~d.bvbrc).sum()), chi_bv=int((~d.em & d.bvbrc).sum()))), include_groups=False)
print("\ntheo lop:"); print(theo.to_string())
if du:
    hai = float(theo.loc[["SULFONAMIDE", "TETRACYCLINE"], "khop"].min())
    bl = float(theo.loc["BETA-LACTAM", "khop"])
    print(f"GN3: khop thap nhat cua hai lop {hai:.4f} | khop BETA-LACTAM {bl:.4f} | chenh {hai - bl:+.4f}")
    kq["GN3"] = "DAT" if hai - bl >= 0.02 else "TRUOT"
else:
    kq["GN3"] = "KHONG PHAI PHEP THU"
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gn_ket_qua.csv", header=["ket_qua"])
