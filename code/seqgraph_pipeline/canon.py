"""Canonical AMR gene-family mapping so Typhimurium (NARMS, allele-level) and
external (NDARO, family-level) determinants share one mechanism vocabulary."""
import re
import numpy as np, pandas as pd

def canon(tok):
    t = tok.strip()
    tl = t.lower()
    # --- beta-lactamases -> family ---
    for key, fam in [("tem","blaTEM"),("cmy","blaCMY"),("ampc","blaCMY"),("carb","blaCARB"),
                     ("ctx-m","blaCTX-M"),("shv","blaSHV"),("fox","blaFOX"),("oxa","blaOXA"),
                     ("her","blaHERA"),("ndm","blaNDM"),("vim","blaVIM"),("kpc","blaKPC"),
                     ("dha","blaDHA"),("acc","blaACC")]:
        if key in tl: return fam
    if tl == "bla": return None                      # too generic
    # --- phenicol ---
    if "flor" in tl: return "floR"
    if tl.startswith("cat") or "cata" in tl or "catb" in tl: return "cat"
    if "cml" in tl: return "cmlA"
    # --- sulfonamide / trimethoprim ---
    if tl.startswith("sul") or tl == "folp": return "sul"
    if tl.startswith("dfr"): return "dfrA"
    # --- tetracycline ---
    if tl.startswith("tet"): return "tet"
    # --- fluoroquinolone ---
    if tl.startswith("qnr") or tl == "quinolone": return "qnr"
    if "aac(6')-ib-cr" in tl: return "aac6Ib-cr"
    if tl.startswith("oqx"): return "oqx"
    if tl.startswith("gyra"): return "gyrA"
    if tl.startswith("gyrb"): return "gyrB"
    if tl.startswith("parc"): return "parC"
    if tl.startswith("pare"): return "parE"
    if "acrb" in tl: return None                     # intrinsic efflux -> drop
    # --- aminoglycoside ---
    if tl.startswith("aac"): return "aac"
    if tl.startswith("aada"): return "aadA"
    if tl.startswith("ant"): return "ant"
    if tl.startswith("aph") or tl in ("stra","strb"): return "aph"
    # --- macrolide / lincosamide ---
    if tl.startswith("mph"): return "mph"
    if tl.startswith("msr"): return "msr"
    if tl.startswith("ere"): return "ere"
    if tl.startswith("erm"): return "erm"
    if tl.startswith("mef"): return "mef"
    if tl.startswith("lnu"): return "lnu"
    # --- other ---
    if tl.startswith("qac"): return "qac"
    if tl.startswith("arr"): return "arr"
    if tl.startswith("fosa"): return "fosA"
    if tl.startswith("van"): return "van"
    return None

def to_family_matrix(determ_df, vocab=None):
    """Collapse a determinant multi-hot DataFrame (genomes x tokens) to family multi-hot."""
    fam_of = {c: canon(c) for c in determ_df.columns}
    fams = sorted({f for f in fam_of.values() if f}) if vocab is None else vocab
    F = pd.DataFrame(0, index=determ_df.index, columns=fams, dtype=np.uint8)
    for c in determ_df.columns:
        f = fam_of[c]
        if f and f in F.columns:
            F[f] = np.maximum(F[f].to_numpy(), determ_df[c].to_numpy().astype(np.uint8))
    return F

# family -> drug (mechanism rule map) for the rule-based comparator
FAM_DRUG = {
    "AMP": ["blaTEM","blaCARB","blaOXA","blaSHV","blaCMY","blaCTX-M","blaHERA","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AUG": ["blaCMY","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "AXO": ["blaCTX-M","blaSHV","blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC","blaHERA"],
    "FOX": ["blaCMY","blaFOX","blaDHA","blaACC","blaNDM","blaVIM","blaKPC"],
    "CHL": ["floR","cat","cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr","gyrA","parC","aac6Ib-cr","oqx"],
    "NAL": ["qnr","gyrA","parC","oqx"],
    "GEN": ["aac","aph"],
}
