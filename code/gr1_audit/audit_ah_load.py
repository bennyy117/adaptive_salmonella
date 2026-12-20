"""Kiem toan dot AH (o ma luat tra gene bo sot tren cohort noi bo): bo nap du lieu DOC LAP.

Khong import cat.py, common.py, cohort.py hay canon.py. Moi thu doc thang tu tep tho:
  data/gr1_gcn/source_samples.csv, SAMN2GCA.txt, accessory_original.npz
  results/gr1_reannot_20261120/unified_family_amr.csv
  results/seqgraph_data/lineage_clusters.csv  (cum dong K300, nguon goc cua folds.csv)
Thu tu dong la thu tu cua source_samples.csv (KHAC thu tu npz ma ban goc dung), moi phep noi di
qua khoa genome_id, khong di qua vi tri.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_audit_20261208"
CATDIR = ROOT / "results/gr1_catalog_20261208"
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
NGUONG_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32, "TET": 16}

# Danh muc GOC, go tay tu de bai (script 1 so lai voi van ban cua canon.py bang cach doc tep).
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
    "CIP": ["qnr", "gyrA", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "aph"],
}


def danh_muc_sua():
    """Danh muc SUA theo de bai: bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN."""
    c = {d: list(v) for d, v in CAT_GOC.items()}
    c["AXO"].remove("blaHERA")
    c["CIP"].remove("gyrA")
    c["GEN"].remove("aph")
    c["GEN"].append("ant")
    return c


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 80)
    pd.set_option("display.max_rows", 500)


def tach_kieu_hinh(x):
    """'ACSSuTAuCxFox' -> ['A','C','S','Su','T','Au','Cx','Fox']; tu viet, kiem bang ghep lai."""
    if x.startswith("No "):
        return []
    out, i = [], 0
    while i < len(x):
        if x.startswith("Cip(I/R)", i):
            out.append("Cip(I/R)"); i += 8; continue
        assert x[i].isupper(), x
        j = i + 1
        while j < len(x) and x[j].islower():
            j += 1
        out.append(x[i:j]); i = j
    assert "".join(out) == x, x
    return out


# bieu thuc cua 6 lop, chep tu results/gr1_residual_20261206/PREREGISTRATION.md (bang "Dinh nghia dung chung")
LOP_GENE = {
    "AMP": r"^bla", "AXO": r"^blaCMY|^blaCTX|^blaSHV|^blaFOX",
    "C": r"^floR|^cmlA|^catA", "Su": r"^sul", "T": r"^tet\(",
    "Gen": r"^aac\(3\)|^ant\(2''\)", "Cot": r"^dfrA",
}
SAU_LOP = ["BL", "C", "Su", "T", "Gen", "Cot"]


def nap_noi_bo():
    """Tra ve DataFrame g (mot dong moi bo gen, chi so genome_id, THU TU source_samples.csv)."""
    src = pd.read_csv(DATA / "source_samples.csv", dtype=str, keep_default_na=False)
    assert len(src) == 1167
    mp = {}
    with open(DATA / "SAMN2GCA.txt", encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        assert head == ["BioSample", "GenBank"], head
        for line in fh:
            a, b = line.rstrip("\n").split("\t")
            assert a not in mp
            mp[a] = b
    assert len(set(mp.values())) == len(mp) == 1167
    g = pd.DataFrame(index=pd.Index([mp[x] for x in src["NCBI Accession Number"]], name="genome"))
    assert g.index.is_unique
    g["specimen"] = src["Specimen ID"].values
    g["samn"] = src["NCBI Accession Number"].values
    g["year"] = [int(x[:4]) for x in src["Data Year"]]
    g["pattern"] = src["Resistance Pattern"].values
    g["determ"] = src["Resistance Determinants"].values
    g["tok"] = [tach_kieu_hinh(x) for x in g.pattern]
    g["det"] = [[] if x.startswith("No ") else x.split() for x in g.determ]
    g["nodet"] = [x.startswith("No ") for x in g.determ]
    for d in PRIMARY:
        g[f"{d}_mic"] = pd.to_numeric(src[f"{d} Rslt"].values)
        c = src[f"{d} Concl"].values
        assert set(c) <= {"S", "I", "R"}, set(c)
        g[f"{d}_c"] = c
    g["old"] = g.year <= 2016
    return g


def sau_lop(g):
    """Bang 6 lop (BL, C, Su, T, Gen, Cot): R, G, FN theo dinh nghia 06/12. Tu viet."""
    def co(det, pat):
        return any(re.search(pat, t) for t in det)
    t = pd.DataFrame(index=g.index)
    ampR = (g.AMP_c == "R").values; axoR = (g.AXO_c == "R").values
    gAMP = np.array([co(x, LOP_GENE["AMP"]) for x in g.det])
    gAXO = np.array([co(x, LOP_GENE["AXO"]) for x in g.det])
    t["BL_R"] = ampR | axoR
    t["BL_FN"] = (ampR & ~gAMP) | (axoR & ~gAXO)
    t["BL_FP"] = (gAMP & ~ampR) | (gAXO & ~axoR)
    for lop, d in (("C", "CHL"), ("Su", "FIS"), ("T", "TET")):
        R = (g[f"{d}_c"] == "R").values
        G = np.array([co(x, LOP_GENE[lop]) for x in g.det])
        t[f"{lop}_R"] = R; t[f"{lop}_FN"] = R & ~G; t[f"{lop}_FP"] = G & ~R
    for lop in ("Gen", "Cot"):
        R = np.array([lop in x for x in g.tok])
        G = np.array([co(x, LOP_GENE[lop]) for x in g.det])
        t[f"{lop}_R"] = R; t[f"{lop}_FN"] = R & ~G; t[f"{lop}_FP"] = G & ~R
    t["nR"] = t[[f"{c}_R" for c in SAU_LOP]].sum(axis=1)
    t["nFN"] = t[[f"{c}_FN" for c in SAU_LOP]].sum(axis=1)
    t["nFP"] = t[[f"{c}_FP" for c in SAU_LOP]].sum(axis=1)
    t["FNset"] = [" ".join(c for c in SAU_LOP if t.at[i, f"{c}_FN"]) for i in t.index]
    return t


def nap_ho(g, cohort="internal"):
    """Ma tran 30 ho gene, dong theo thu tu cua g (noi bang khoa)."""
    u = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str,
                    keep_default_na=False)
    u = u[u.cohort == cohort].drop(columns="cohort")
    assert u.key.is_unique
    u = u.set_index("key")
    X = u.apply(pd.to_numeric).astype(np.int8)
    assert X.isin([0, 1]).all().all()
    if g is not None:
        assert set(X.index) == set(g.index)
        X = X.loc[g.index]
    return X


def nap_accessory(g):
    """Ma tran accessory (1167 x 18125), sap lai theo thu tu cua g bang khoa."""
    z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    gen = [str(x) for x in z["genomes"]]
    assert len(set(gen)) == len(gen) == 1167 and set(gen) == set(g.index)
    pos = {k: i for i, k in enumerate(gen)}
    order = np.array([pos[k] for k in g.index])
    X = z["X"][order]
    return X, np.array([str(x) for x in z["genes"]]), gen


def nap_cum(g, cot="cluster_K300"):
    c = pd.read_csv(ROOT / "results/seqgraph_data/lineage_clusters.csv", dtype=str)
    assert c.genome_id.is_unique and set(c.genome_id) == set(g.index)
    return c.set_index("genome_id")[cot].astype(int).loc[g.index]


def luat(X, cat, d):
    """Luat tra gene: co it nhat mot ho duoc liet cho thuoc d. Ho khong co cot thi coi nhu vang."""
    cols = [f for f in cat[d] if f in X.columns]
    if not cols:
        return np.zeros(len(X), bool)
    return X[cols].to_numpy().sum(axis=1) > 0


def wilson(k, n, z=1.959963984540054):
    """Khoang Wilson, tu viet (cong thuc dang tam +- nua do rong)."""
    if n == 0:
        return (float("nan"), float("nan"))
    ph = k / n
    tam = (ph + z * z / (2 * n)) / (1 + z * z / n)
    nua = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (max(0.0, tam - nua), min(1.0, tam + nua))
