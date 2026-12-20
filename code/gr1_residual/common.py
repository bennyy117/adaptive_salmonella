"""Dung chung cho nhanh gr1_residual (06/12/2026): nap du lieu, dinh nghia lop, o FN/FP.

Moi dinh nghia o day chep dung tu results/gr1_residual_20261206/PREREGISTRATION.md.
"""
import re, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_residual_20261206"
DATA = ROOT / "data/gr1_gcn"
LIN = ROOT / "results/gr1_gcn/lineage_20261116"

CLASSES = ["BL", "C", "Su", "T", "Gen", "Cot"]
GENE = {
    "AMP": r"^bla", "AXO": r"^blaCMY|^blaCTX|^blaSHV|^blaFOX",
    "C": r"^floR|^cmlA|^catA", "Su": r"^sul", "T": r"^tet\(",
    "Gen": r"^aac\(3\)|^ant\(2''\)", "Cot": r"^dfrA",
    "STR": r"^aadA|^ant\(3''\)|^aph\(3''\)-I|^aph\(6\)-I|^strA$|^strB$",
}
MIC_DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]


def utf8():
    sys.stdout.reconfigure(encoding="utf-8")


def pattern_tokens(x):
    return [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)


def det_tokens(x):
    return [] if (not isinstance(x, str) or x.startswith("No ")) else x.split()


def has(tokens, pattern):
    return any(re.search(pattern, t) for t in tokens)


def load():
    """Mot dong moi bo gen, chi so la genome_id (GCA_..._PDT...), dung thu tu ma tran accessory."""
    s = pd.read_csv(DATA / "source_samples.csv", dtype=str)
    m = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t").set_index("BioSample").GenBank
    s["genome_id"] = s["NCBI Accession Number"].map(m)
    assert s.genome_id.notna().all() and s.genome_id.is_unique
    s["year"] = s["Data Year"].str.rstrip("*").astype(int)
    s["samn"] = s["NCBI Accession Number"].str.replace("SAMN", "").astype(int)
    s["pat"] = s["Resistance Pattern"].map(pattern_tokens)
    s["det"] = s["Resistance Determinants"].map(det_tokens)
    s["nodet"] = s["Resistance Determinants"].fillna("").str.startswith("No ")
    for d in MIC_DRUGS:
        s[f"{d}_mic"] = pd.to_numeric(s[f"{d} Rslt"])
        s[f"{d}_c"] = s[f"{d} Concl"]
    # do tre giai trinh tu (PREREGISTRATION, dinh nghia dung chung)
    p5 = s.groupby("year").samn.quantile(0.05)
    def lag(r):
        ys = [y for y in p5.index if p5[y] <= r.samn]
        return (max(ys) if ys else r.year) - r.year
    s["lag"] = s.apply(lag, axis=1)
    s["retro"] = s.lag >= 2
    f = pd.read_csv(LIN / "folds.csv").set_index("genome_id")
    s = s.set_index("genome_id")
    s["k150"] = f.cluster_L150.reindex(s.index).astype(int)
    s["k300"] = f.cluster_L300.reindex(s.index).astype(int)
    z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    genomes = list(z["genomes"])
    assert set(genomes) == set(s.index)
    s = s.loc[genomes]
    return s, z["X"], np.array(z["genes"])


def cells(s):
    """Bang o: voi moi lop, R (kieu hinh khang), G (co gene), FN, FP. Dung dinh nghia chot truoc."""
    out = {}
    ampR = (s.AMP_c == "R").values; axoR = (s.AXO_c == "R").values
    gAMP = s.det.map(lambda t: has(t, GENE["AMP"])).values
    gAXO = s.det.map(lambda t: has(t, GENE["AXO"])).values
    out["BL"] = dict(R=ampR | axoR, G=gAMP,
                     FN=(ampR & ~gAMP) | (axoR & ~gAXO), FP=(gAMP & ~ampR) | (gAXO & ~axoR))
    for cls, drug in (("C", "CHL"), ("Su", "FIS"), ("T", "TET")):
        R = (s[f"{drug}_c"] == "R").values; G = s.det.map(lambda t: has(t, GENE[cls])).values
        out[cls] = dict(R=R, G=G, FN=R & ~G, FP=G & ~R)
    for cls, tok in (("Gen", "Gen"), ("Cot", "Cot"), ("STR", "S")):
        R = s.pat.map(lambda p: tok in p).values; G = s.det.map(lambda t: has(t, GENE[cls])).values
        out[cls] = dict(R=R, G=G, FN=R & ~G, FP=G & ~R)
    return out


def genome_table(s):
    c = cells(s)
    t = pd.DataFrame(index=s.index)
    for cls in CLASSES + ["STR"]:
        for k in ("R", "G", "FN", "FP"):
            t[f"{cls}_{k}"] = c[cls][k]
    t["nFN"] = t[[f"{c_}_FN" for c_ in CLASSES]].sum(axis=1)
    t["nFP"] = t[[f"{c_}_FP" for c_ in CLASSES]].sum(axis=1)
    t["nR"] = t[[f"{c_}_R" for c_ in CLASSES]].sum(axis=1)
    t["nG"] = t[[f"{c_}_G" for c_ in CLASSES]].sum(axis=1)
    t["khop"] = (t.nFN == 0) & (t.nFP == 0)
    t["FNset"] = ["".join(c_ + " " for c_ in CLASSES if t.at[i, f"{c_}_FN"]).strip() for i in t.index]
    t["FPset"] = ["".join(c_ + " " for c_ in CLASSES if t.at[i, f"{c_}_FP"]).strip() for i in t.index]
    return t


def band(X, lo=0.01, hi=0.99, mask=None):
    """Cot accessory co tan suat trong [lo, hi] (tinh tren mask neu co)."""
    f = (X if mask is None else X[mask]).mean(axis=0)
    return np.where((f >= lo) & (f <= hi))[0]
