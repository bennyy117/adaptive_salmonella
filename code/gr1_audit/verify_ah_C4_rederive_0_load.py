# -*- coding: utf-8 -*-
# verify_ah_C4_rederive_0_load.py
# Buoc nap du lieu dung chung cho cac tep verify_ah_C4_rederive_*.
# Duong thu ba: KHONG goi cat.py, common.py, cohort.py, part_ah*.py hay audit_ah_*.py.
# Chi doc tep tho: source_samples.csv, SAMN2GCA.txt, unified_family_amr.csv, lineage_clusters.csv.
import sys
import numpy as np
import pandas as pd

R = "C:/Users/naryl/Downloads/salmonella/salmonella/"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]

# Danh muc goc chep tay tu canon.py (FAM_DRUG), roi sua theo de bai:
# bo blaHERA khoi AXO (gyrA khoi CIP, aph khoi GEN, them ant vao GEN khong dung toi o 7 thuoc chinh).
CAT_GOC = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA",
            "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM",
            "blaVIM", "blaKPC", "blaHERA"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
}
CAT_SUA = {d: [f for f in v if not (d == "AXO" and f == "blaHERA")] for d, v in CAT_GOC.items()}


def nap():
    """Tra ve bang 1 dong moi bo gen noi bo: key, nam, specimen, cum K*, nhan 7 thuoc, loi goi cua luat."""
    s = pd.read_csv(R + "data/gr1_gcn/source_samples.csv", dtype=str)
    m = pd.read_csv(R + "data/gr1_gcn/SAMN2GCA.txt", sep=None, engine="python", dtype=str)
    m.columns = ["BioSample", "GenBank"]
    assert m["BioSample"].is_unique and m["GenBank"].is_unique
    s = s.merge(m, left_on="NCBI Accession Number", right_on="BioSample", how="left", validate="1:1")
    assert s["GenBank"].notna().all()
    u = pd.read_csv(R + "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
    u = u[u["cohort"] == "internal"].drop(columns=["cohort"]).copy()
    fams = [c for c in u.columns if c != "key"]
    for c in fams:
        u[c] = pd.to_numeric(u[c])
    assert u["key"].is_unique
    d = s.merge(u, left_on="GenBank", right_on="key", how="left", validate="1:1")
    assert d["key"].notna().all(), "thieu bo gen trong ma tran ho gene"
    lc = pd.read_csv(R + "results/seqgraph_data/lineage_clusters.csv", dtype=str)
    for c in lc.columns:
        if c != "genome_id":
            lc[c] = lc[c].astype(int)
    d = d.merge(lc, left_on="GenBank", right_on="genome_id", how="left", validate="1:1")
    assert d["genome_id"].notna().all(), "thieu bo gen trong bang cum"
    d["nam"] = d["Data Year"].str.extract(r"([0-9]{4})")[0].astype(int)  # co gia tri kieu "2019*"
    for drug in DRUGS:
        c = d[drug + " Concl"].fillna("").str.strip().str.upper()
        y = np.where(c == "R", 1.0, np.where(c == "S", 0.0, np.nan))
        d["y_" + drug] = y
        cols = [f for f in CAT_SUA[drug] if f in fams]
        d["goi_" + drug] = (d[cols].sum(axis=1) > 0).astype(int)
    d["n_ho"] = (d[fams] > 0).sum(axis=1)
    return d, fams


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    d, fams = nap()
    print("so bo gen noi bo:", len(d), "| so ho gene:", len(fams))
    tot_R = 0; tot_miss = 0
    for drug in DRUGS:
        y = d["y_" + drug]; g = d["goi_" + drug]
        nR = int((y == 1).sum()); miss = int(((y == 1) & (g == 0)).sum())
        nS = int((y == 0).sum()); nI = int(y.isna().sum())
        fp = int(((y == 0) & (g == 1)).sum())
        tot_R += nR; tot_miss += miss
        print(f"{drug}: khang {nR:4d} nhay {nS:4d} bo nhan {nI:3d} | bo sot {miss:3d} bao nham {fp:3d}")
    print("tong o khang:", tot_R, "| luat sua bo sot:", tot_miss, "| ti le:", round(tot_miss / tot_R, 4))
