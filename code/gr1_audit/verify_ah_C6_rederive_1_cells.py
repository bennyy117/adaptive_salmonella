# -*- coding: utf-8 -*-
# verify_ah_C6_rederive_1_cells.py
# Buoc 1 cua viec tinh lai C6 bang duong thu ba: dung lai tu du lieu tho
#   - nhan khang / nhay cua 7 thuoc chinh tu cot '<DRUG> Concl' cua source_samples.csv
#   - luat tra gene theo danh muc SUA (bo blaHERA khoi AXO; CIP, GEN khong thuoc 7 thuoc chinh)
#   - o bo sot = khang ma luat noi khong
#   - nhom A cua tung thuoc (bo gen mang o bo sot) theo vai cach doc dinh nghia chot truoc
# Khong mo part_ah*.py, khong mo audit_ah_*.py, khong dung cat.py / common.py.
import sys, re, json
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd

R = "C:/Users/naryl/Downloads/salmonella/salmonella/"
OUT = R + "results/gr1_audit_20261208/"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# danh muc goc chep tay tu code/seqgraph_pipeline/canon.py (FAM_DRUG), roi sua theo de bai
FAM_GOC = {
    "AMP": ["blaTEM","blaCARB","blaOXA","blaSHV","blaCMY","blaCTX-M","blaHERA","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AUG": ["blaCMY","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AXO": ["blaCTX-M","blaSHV","blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC","blaHERA"],
    "FOX": ["blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "CHL": ["floR","cat","cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
FAM_SUA = {d: list(v) for d, v in FAM_GOC.items()}
FAM_SUA["AXO"] = [f for f in FAM_SUA["AXO"] if f != "blaHERA"]

# ---------- nap du lieu tho ----------
src = pd.read_csv(R + "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(R + "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
assert mp["BioSample"].is_unique and mp["GenBank"].is_unique
src = src.merge(mp, left_on="NCBI Accession Number", right_on="BioSample", how="left", validate="one_to_one")
assert src["GenBank"].notna().all(), "co mau khong co ma bo gen"
src["nam"] = src["Data Year"].str.replace("*", "", regex=False).astype(int)

z = np.load(R + "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
genomes = [str(g) for g in z["genomes"]]
assert len(set(genomes)) == len(genomes) == 1167
src = src.set_index("GenBank").loc[genomes]          # xep theo thu tu cua ma tran accessory

fam = pd.read_csv(R + "results/gr1_reannot_20261120/unified_family_amr.csv", dtype={"key": str})
fam = fam[fam["cohort"] == "internal"].set_index("key")
fam_cols = [c for c in fam.columns if c != "cohort"]
assert len(fam_cols) == 30
print("so bo gen noi bo trong ma tran ho gene:", len(fam), "| khop voi accessory:", len(set(fam.index) & set(genomes)))
fam = fam.loc[genomes, fam_cols].astype(int)

# ---------- nhan va luat ----------
rows = []
tong_khang = 0; tong_sot = 0
lab = {}; call = {}
for d in DRUGS:
    concl = src[d + " Concl"].fillna("")
    lab[d] = concl
    co = [f for f in FAM_SUA[d] if f in fam.columns]
    thieu = [f for f in FAM_SUA[d] if f not in fam.columns]
    call[d] = (fam[co].sum(axis=1) > 0)
    khang = concl == "R"
    sot = khang & ~call[d]
    tong_khang += int(khang.sum()); tong_sot += int(sot.sum())
    print(f"{d}: Concl = {dict(concl.value_counts())} | ho co trong ma tran = {co} | ho khong co cot = {thieu} | khang = {int(khang.sum())} | bo sot = {int(sot.sum())}")
    for g in src.index[sot]:
        rows.append(dict(key=g, specimen=src.at[g, "Specimen ID"], nam=int(src.at[g, "nam"]), drug=d,
                         mic=src.at[g, d + " Rslt"], pattern=src.at[g, "Resistance Pattern"],
                         determinants=src.at[g, "Resistance Determinants"],
                         n_ho=int(fam.loc[g].sum()), ho="|".join([c for c in fam_cols if fam.at[g, c] == 1])))
cells = pd.DataFrame(rows)
print(f"\nTong: o khang = {tong_khang}, o bo sot = {tong_sot}, ti le = {tong_sot / tong_khang:.4f}")
print("so bo gen co it nhat mot o bo sot:", cells["key"].nunique())
pg = cells.groupby("key").agg(n_o=("drug", "size"), thuoc=("drug", lambda s: "|".join(s)), nam=("nam", "first"),
                              n_ho=("n_ho", "first"), ho=("ho", "first"), determinants=("determinants", "first"),
                              pattern=("pattern", "first"), specimen=("specimen", "first")).reset_index()
print(pg.sort_values(["n_ho", "nam", "specimen"]).to_string())

# ---------- hai cach doc "o khong gene" ----------
# cach 1: moi o bo sot (38 o neu khop C1)
# cach 2: o bo sot trong bo gen KHONG mang ho beta lactam nao lien quan (bo cac o AUG trong bo gen mang blaCARB)
#         ta khong doan: ta tach theo viec bo gen co mang ho gene AMR nao hay khong, va theo cot determinant
cells["trong_ho"] = cells["n_ho"] == 0
det_trong = cells["determinants"].fillna("").str.strip().str.lower().isin(["", "no determinants detected"])
cells["det_trong"] = det_trong
print("\nO bo sot theo thuoc x (bo gen mang 0 ho gene):")
print(pd.crosstab(cells["drug"], cells["trong_ho"]).to_string())
print("\nO bo sot theo thuoc x (cot determinant trong):")
print(pd.crosstab(cells["drug"], cells["det_trong"]).to_string())
cells.to_csv(OUT + "verify_ah_C6_rederive_cells.csv", index=False)
pg.to_csv(OUT + "verify_ah_C6_rederive_genomes.csv", index=False)
print("\nda ghi verify_ah_C6_rederive_cells.csv va verify_ah_C6_rederive_genomes.csv")
