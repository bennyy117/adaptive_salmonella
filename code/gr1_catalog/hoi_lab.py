"""Danh sach bo gen de hoi phong giu chung (08/12/2026, dem thu nam).

  python code/gr1_catalog/hoi_lab.py > results/gr1_catalog_20261208/hoi_lab_console.txt

Thay cho ah_per_genome.csv, tep ma chi muc da dung nham lam danh sach ban giao: tep ay chi co thoi
ky cu (16 dong), thieu 2019AM-3554 va co 2016AM-3908, mot bo gen co mang gene (kiem toan dot AH, X3).

Danh sach dung = 17 bo gen giu 34 o ma luat tra gene (danh muc sua 08/12, bay thuoc chinh) bo sot vi
bo gen khong mang ho nao cua thuoc ay:
  nhom A: 16 bo gen khang it nhat mot thuoc chinh ma mang 0 tren 30 ho gene (Z16);
  nhom B: 2016AM-3908, mang blaCMY-2, sul2, tet(A), chi thieu mot gene cho CHL. Ghi rieng.
Kem: vung gui, so BioSample, do tre giai trinh tu, chuoi lien so mau (dot AO), WGS ID.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xf, Y, _, _ = K.load_internal()
Xf = Xf.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
raw = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
m = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
raw["genome"] = raw["NCBI Accession Number"].map(m)
raw = raw.set_index("genome").reindex(s.index)
ao = pd.read_csv(OUT / "ao_s20.csv").set_index("genome")

so_ho = Xf.sum(axis=1)
rows = []
for g in s.index:
    bo_sot = []
    for d in K.PRIMARY:
        y = Y.at[g, d]
        if pd.notna(y) and y > 0 and not K.rule_pred(Xf.loc[[g]], cat_sua, d)[0]:
            bo_sot.append(d)
    if not bo_sot:
        continue
    nhom = "A, trong ho gene" if so_ho[g] == 0 else "B, thieu mot gene"
    rows.append(dict(nhom=nhom, specimen_id=raw.at[g, "Specimen ID"], wgs_id=raw.at[g, "WGS ID"],
                     biosample=raw.at[g, "NCBI Accession Number"], genome=g,
                     nam=int(s.at[g, "year"]), vung=raw.at[g, "Region Name"], do_tre=int(s.at[g, "lag"]),
                     chuoi=ao.chuoi.get(g, "khong thuoc S20"), o_bo_sot=len(bo_sot),
                     thuoc_bo_sot=" ".join(bo_sot), so_ho=int(so_ho[g]),
                     kieu_hinh=raw.at[g, "Resistance Pattern"],
                     determinant_narms=raw.at[g, "Resistance Determinants"]))
T = pd.DataFrame(rows)

# Them dem thu sau: mau cho nghi ngo (dot AR). Trong vong 2 so mau (chot truoc) va trong vong 5 so (hau
# nghiem): mau dung canh cung tien to co kieu gene tren bay thuoc trung DUNG kieu hinh bay thuoc cua bo gen.
P7 = {g: tuple(d for d in K.PRIMARY if s.at[g, f"{d}_c"] == "R") for g in s.index}
G7 = {g: tuple(d for d in K.PRIMARY if K.rule_pred(Xf.loc[[g]], cat_sua, d)[0]) for g in s.index}
mm = s["Specimen ID"].str.extract(r"^(\d{4}AM)-(\d+)$")
pre_ = dict(zip(s.index, mm[0])); num_ = dict(zip(s.index, pd.to_numeric(mm[1])))
def cho(g, k):
    out = []
    for j in s.index:
        if j == g or pre_[j] != pre_[g] or pd.isna(pre_[g]) or abs(num_[j] - num_[g]) > k:
            continue
        if G7[j] and G7[j] == P7[g]:
            out.append(s.at[j, "Specimen ID"])
    return " ".join(out)
T["mau_cho_trong_2_so"] = [cho(g, 2) for g in T.genome]
T["mau_cho_trong_5_so_hau_nghiem"] = [cho(g, 5) for g in T.genome]
# chi giu bo gen co o bo sot do thieu ho cua chinh thuoc ay o nhom A, va moi bo gen nhom B
T = T.sort_values(["nhom", "nam", "specimen_id"]).reset_index(drop=True)
print(f"bo gen co it nhat mot o bo sot (danh muc sua, bay thuoc chinh): {len(T)}")
print(f"  nhom A, trong ho gene: {int((T.nhom.str.startswith('A')).sum())} bo gen, "
      f"{int(T.o_bo_sot[T.nhom.str.startswith('A')].sum())} o")
print(f"  nhom B, co mang ho gene: {int((T.nhom.str.startswith('B')).sum())} bo gen, "
      f"{int(T.o_bo_sot[T.nhom.str.startswith('B')].sum())} o")
print(T.drop(columns=["genome", "determinant_narms"]).to_string(index=False))
T.to_csv(OUT / "hoi_lab_bo_gen.csv", index=False)
print(f"\nghi {OUT / 'hoi_lab_bo_gen.csv'}")
