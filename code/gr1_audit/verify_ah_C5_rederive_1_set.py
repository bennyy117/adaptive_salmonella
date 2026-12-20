# -*- coding: utf-8 -*-
# verify_ah_C5_rederive_1_set.py
# Kiem lai C5 (dot AH) bang duong thu ba: KHONG mo part_ah*.py, KHONG mo audit_ah*.py,
# KHONG import cat.py / common.py / cohort.py. Chi doc tep du lieu tho va canon.FAM_DRUG
# duoc chep tay vao day (de khong chay code cua tac gia).
#
# Buoc 1: dung lai tap bo gen "co it nhat mot o bo sot" tu du lieu tho, theo hai dinh nghia:
#   (A) luat sua 08/12 tren ma tran ho gene chu giai lai, 7 thuoc chinh;
#   (B) dinh nghia 06/12: lop khang (BL, C, Su, T) ma cot determinant cua NARMS khong giai thich.
# Buoc 2: dem nam thu mau cua tung tap.
import sys, os, re
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import pandas as pd

ROOT = "C:/Users/naryl/Downloads/salmonella/salmonella"
OUT = ROOT + "/results/gr1_audit_20261208"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# ---- danh muc GOC, chep tay tu code/seqgraph_pipeline/canon.py (FAM_DRUG), chi 7 thuoc chinh
CAT_GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
# ---- danh muc SUA: bo blaHERA khoi AXO (gyrA/CIP, aph/GEN, ant/GEN khong dung toi 7 thuoc chinh)
CAT_SUA = {d: [f for f in fams if not (d == "AXO" and f == "blaHERA")] for d, fams in CAT_GOC.items()}

# ---- 1. bang mau tho
s = pd.read_csv(ROOT + "/data/gr1_gcn/source_samples.csv", dtype=str, keep_default_na=False)
assert len(s) == 1167
m = pd.read_csv(ROOT + "/data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
assert m["BioSample"].is_unique and m["GenBank"].is_unique
s = s.merge(m, left_on="NCBI Accession Number", right_on="BioSample", how="left", validate="one_to_one")
assert s["GenBank"].notna().all()
s["nam"] = s["Data Year"].str.replace("*", "", regex=False).astype(int)
s["nam_trong_ma"] = s["Specimen ID"].str.slice(0, 4).astype(int)
print("so bo gen:", len(s))
print("Data Year (bo dau *) trung voi 4 chu so dau cua Specimen ID:", int((s["nam"] == s["nam_trong_ma"]).sum()), "tren", len(s))
print("dem theo nam:", s["nam"].value_counts().sort_index().to_dict())
s["cu"] = s["nam"].isin([2015, 2016])
n_cu = int(s["cu"].sum())
print("thoi ky cu 2015-2016:", n_cu, "| thoi ky moi 2017-2022:", int((~s["cu"]).sum()), "| muc nen =", round(n_cu / len(s), 6))

# ---- 2. ma tran ho gene chu giai lai (noi bo)
u = pd.read_csv(ROOT + "/results/gr1_reannot_20261120/unified_family_amr.csv", dtype={"key": str})
ui = u[u["cohort"] == "internal"].drop(columns=["cohort"]).set_index("key")
assert len(ui) == 1167 and ui.index.is_unique
assert set(ui.index) == set(s["GenBank"])
F = ui.loc[s["GenBank"]].reset_index(drop=True)
fam_cols = list(F.columns)
print("so cot ho gene:", len(fam_cols))
s["n_ho"] = F.sum(axis=1).to_numpy()
print("bo gen mang 0 ho gene:", int((s["n_ho"] == 0).sum()), "=", round(float((s["n_ho"] == 0).mean()), 4))

# ---- 3. nhan va luat
def nhan(d):
    c = s[d + " Concl"]
    return np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))

def luat(d, cat):
    cols = [f for f in cat[d] if f in fam_cols]
    return (F[cols].sum(axis=1).to_numpy() > 0).astype(int)

rows = []
for ten, cat in [("goc", CAT_GOC), ("sua", CAT_SUA)]:
    tot_r = 0; tot_fn = 0; tot_fp = 0
    for d in DRUGS:
        y = nhan(d); p = luat(d, cat)
        r = (y == 1); fn = r & (p == 0); fp = (y == 0) & (p == 1)
        tot_r += int(r.sum()); tot_fn += int(fn.sum()); tot_fp += int(fp.sum())
        if ten == "sua":
            print(f"  {d}: khang {int(r.sum())}, bo sot {int(fn.sum())}, bao nham {int(fp.sum())}")
            for i in np.where(fn)[0]:
                rows.append(dict(idx=int(i), specimen=s.at[i, "Specimen ID"], genbank=s.at[i, "GenBank"],
                                 nam=int(s.at[i, "nam"]), drug=d, mic=s.at[i, d + " Rslt"],
                                 n_ho=int(s.at[i, "n_ho"]),
                                 ho_mang=";".join([f for f in fam_cols if F.at[i, f] > 0]),
                                 narms_det=s.at[i, "Resistance Determinants"],
                                 kieu_hinh=s.at[i, "Resistance Pattern"]))
    print(f"danh muc {ten}: o khang {tot_r}, bo sot {tot_fn} ({tot_fn / tot_r:.4f}), bao nham {tot_fp}")

cells = pd.DataFrame(rows)
cells.to_csv(OUT + "/verify_ah_C5_rederive_1_cells.csv", index=False, encoding="utf-8")
print()
print("=== (A) bo gen co it nhat mot o bo sot theo luat sua, 7 thuoc chinh ===")
gA = cells.groupby("specimen").agg(nam=("nam", "first"), so_o=("drug", "size"), thuoc=("drug", lambda x: "+".join(x)),
                                   n_ho=("n_ho", "first"), ho_mang=("ho_mang", "first"),
                                   narms_det=("narms_det", "first"), kieu_hinh=("kieu_hinh", "first")).reset_index()
gA = gA.sort_values(["nam", "specimen"]).reset_index(drop=True)
print(gA.to_string())
print("so bo gen (A):", len(gA), "| so o:", int(gA["so_o"].sum()))
print("theo nam (A):", gA["nam"].value_counts().sort_index().to_dict())
print("thuoc 2015-2016 (A):", int(gA["nam"].isin([2015, 2016]).sum()), "tren", len(gA))

# ---- 4. dinh nghia 06/12: lop khang ma cot determinant cua NARMS khong giai thich
# Lop kieu hinh, tinh tu cot Concl (khong dung token Resistance Pattern de khoi phu thuoc cach tach token):
#   BL = khang it nhat mot trong AMP, AUG, AXO, FOX ; C = CHL ; Su = FIS ; T = TET
# Lop gene theo cot 'Resistance Determinants' cua NARMS (chuoi tho):
#   BL = co token bat dau bang 'bla' ; C = floR / cat* / cml* ; Su = sul* ; T = tet*
def tok(x):
    x = x.strip()
    if x == "" or x.lower().startswith("no determinants"):
        return []
    return [t.strip() for t in re.split(r"[,;]\s*|\s+", x) if t.strip()]

s["det_tok"] = s["Resistance Determinants"].map(tok)
all_tok = sorted({t for L in s["det_tok"] for t in L})
print()
print("so token determinant khac nhau:", len(all_tok))
print(all_tok)

def co(L, f):
    return any(f(t.lower()) for t in L)

s["g_BL"] = s["det_tok"].map(lambda L: co(L, lambda t: t.startswith("bla")))
s["g_C"] = s["det_tok"].map(lambda L: co(L, lambda t: t.startswith("flor") or t.startswith("cat") or t.startswith("cml")))
s["g_Su"] = s["det_tok"].map(lambda L: co(L, lambda t: t.startswith("sul")))
s["g_T"] = s["det_tok"].map(lambda L: co(L, lambda t: t.startswith("tet")))
s["p_BL"] = (s[["AMP Concl", "AUG Concl", "AXO Concl", "FOX Concl"]] == "R").any(axis=1)
s["p_C"] = s["CHL Concl"] == "R"
s["p_Su"] = s["FIS Concl"] == "R"
s["p_T"] = s["TET Concl"] == "R"
for k in ["BL", "C", "Su", "T"]:
    s["hut_" + k] = s["p_" + k] & ~s["g_" + k]
    s["thua_" + k] = ~s["p_" + k] & s["g_" + k]
s["n_hut"] = s[["hut_BL", "hut_C", "hut_Su", "hut_T"]].sum(axis=1)
gB = s[s["n_hut"] > 0].copy()
print()
print("=== (B) bo gen co it nhat mot lop khang ma cot determinant NARMS khong giai thich ===")
print("so bo gen (B):", len(gB), "| phan bo so lop hut:", gB["n_hut"].value_counts().sort_index().to_dict())
print("theo nam (B):", gB["nam"].value_counts().sort_index().to_dict())
print("thuoc 2015-2016 (B):", int(gB["cu"].sum()), "tren", len(gB))
print("cot determinant trong hoan toan (B):", int((gB["det_tok"].map(len) == 0).sum()), "tren", len(gB))
print("mang 0 ho gene trong ma tran chu giai lai (B):", int((gB["n_ho"] == 0).sum()), "tren", len(gB))

setA = set(gA["specimen"]); setB = set(gB["Specimen ID"])
print()
print("A giao B:", len(setA & setB), "| chi A:", sorted(setA - setB), "| chi B:", sorted(setB - setA))

# o bo sot (luat sua) nam trong tap B
cells["trong_B"] = cells["specimen"].isin(setB)
print("o bo sot thuoc tap B:", int(cells["trong_B"].sum()), "tren", len(cells),
      "| so bo gen cua cac o ay:", cells.loc[cells["trong_B"], "specimen"].nunique())
c34 = cells[cells["trong_B"]]
g17 = sorted(set(c34["specimen"]))
y17 = s.set_index("Specimen ID").loc[g17, "nam"]
print("nam cua cac bo gen giu cac o ay:", y17.value_counts().sort_index().to_dict(),
      "| 2015-2016:", int(y17.isin([2015, 2016]).sum()), "tren", len(g17))
print("o con lai ngoai B:")
print(cells[~cells["trong_B"]][["specimen", "nam", "drug", "mic", "ho_mang", "narms_det", "kieu_hinh"]].to_string())

# ---- 5. luu bang bo gen
keep = ["Specimen ID", "WGS ID", "NCBI Accession Number", "GenBank", "Data Year", "nam", "cu", "Region Name",
        "Resistance Pattern", "Resistance Determinants", "n_ho", "n_hut", "hut_BL", "hut_C", "hut_Su", "hut_T"]
o = s[keep].copy()
o["trong_A"] = o["Specimen ID"].isin(setA)
o["trong_B"] = o["Specimen ID"].isin(setB)
o["khang_it_nhat_mot_lop"] = (s[["p_BL", "p_C", "p_Su", "p_T"]]).any(axis=1).to_numpy()
o["khang_theo_pattern"] = (s["Resistance Pattern"].str.strip() != "No resistance detected").to_numpy()
o.to_csv(OUT + "/verify_ah_C5_rederive_1_genomes.csv", index=False, encoding="utf-8")
print()
print("bo gen khang it nhat mot lop (7 thuoc):", int(o["khang_it_nhat_mot_lop"].sum()),
      "| trong do cu:", int((o["khang_it_nhat_mot_lop"] & o["cu"]).sum()))
print("bo gen co Resistance Pattern khac 'No resistance detected':", int(o["khang_theo_pattern"].sum()),
      "| trong do cu:", int((o["khang_theo_pattern"] & o["cu"]).sum()))
print("da luu:", OUT + "/verify_ah_C5_rederive_1_genomes.csv")
