"""Co che o MUC ALLELE, theo dung danh muc may cua dot AV (results/gr1_catalog_20261208).

Thay cho ban do FAM_DRUG gop theo tien to ba chu, von gan nham aph (strA, strB: streptomycin)
cho gentamicin va bo ant(2'')-Ia. Dinh chinh ay co tren dia tu 08/12/2026
(results/gr1_reannot_20261120/SUMMARY_VI.md, dong dau).

Tap allele moi bo gen: AMR_genotypes trong unified_raw_calls.csv, tach dung nhu part_av.tach
(giu token co hau to, chi cat phan '=...'). Allele sang thuoc: cot 'thuoc' cua av_bang_allele.csv.
"""
from pathlib import Path
import re

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
MA = {"amoxicillin/clavulanic acid": "AUG", "cefoxitin": "FOX", "chloramphenicol": "CHL",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}


def tach(s):
    out = set()
    for tok in str(s if isinstance(s, str) else "").strip('"').split(","):
        tok = tok.strip().strip('"')
        if tok:
            out.add(re.sub(r"=.*$", "", tok))
    return out


def co_che():
    """Tra DataFrame index genome_id, cot = ten thuoc, gia tri 1 neu mang allele cua thuoc."""
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    rc = rc[rc.cohort == "external"]
    B = pd.read_csv(ROOT / "results/gr1_catalog_20261208/av_bang_allele.csv", dtype=str)
    thuoc = {a: set(str(t).split()) if isinstance(t, str) else set()
             for a, t in zip(B.allele, B.thuoc)}
    hang = {}
    for k, s in zip(rc.key, rc.AMR_genotypes):
        al = tach(s)
        hang[str(k)] = {ten: int(any(ma in thuoc.get(a, set()) for a in al))
                        for ten, ma in MA.items()}
    return pd.DataFrame.from_dict(hang, orient="index")


def allele_cua(gid):
    rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
    r = rc[rc.key.astype(str) == str(gid)]
    return sorted(tach(r.AMR_genotypes.iloc[0])) if len(r) else []
