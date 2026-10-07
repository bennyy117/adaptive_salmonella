"""PHASE 1a — find the best experimental DHPS structure for docking/MD.

Strategy: RCSB sequence search with the Salmonella folP consensus (Phase 0) -> homologs ranked by
identity; then pull per-entry metadata (resolution, organism, non-polymer ligands). Prefer:
  (i) a bound sulfonamide or pterin ligand (defines the pABA/pterin pocket + enables redock validation),
  (ii) good resolution, (iii) phylogenetic closeness (Enterobacteriaceae / E. coli) to Salmonella.
Writes structural/results/phase1_candidates.csv and prints a ranked shortlist.
"""
import os, json, time, requests, warnings
warnings.filterwarnings("ignore")
REPO = "/Users/nloan/Downloads/salmonella"
RES = f"{REPO}/structural/results"; os.makedirs(RES, exist_ok=True)
consensus = open(f"{REPO}/structural/data/folp_consensus.fasta").read().split("\n")[1].strip()

# --- RCSB sequence search (mmseqs2) ---
q = {
    "query": {"type": "terminal", "service": "sequence",
              "parameters": {"evalue_cutoff": 1, "identity_cutoff": 0.25,
                             "sequence_type": "protein", "value": consensus}},
    "request_options": {"scoring_strategy": "sequence",
                        "paginate": {"start": 0, "rows": 100}},
    "return_type": "polymer_entity"}
r = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q, timeout=120)
hits = r.json().get("result_set", []) if r.status_code == 200 else []
print(f"sequence-search hits: {len(hits)} (http {r.status_code})", flush=True)
ident = {}
for h in hits:
    eid = h["identifier"]  # e.g. 1AJ0_1
    sc = h.get("services", [{}])[0].get("nodes", [{}])[0].get("match_context", [{}])[0]
    ident[eid] = sc.get("sequence_identity")

# ligands of interest (pterin / sulfonamide analogs commonly bound in DHPS pockets)
PTERIN = {"MOP", "HP6", "H4B", "GP6", "DP6", "PH2", "POp", "PO4"}
SULFON = {"SUF", "SAS", "STZ", "SMM", "SU1", "0R0", "TOP", "S80", "MSF", "SFM", "SLF", "AB9"}

rows = []
seen = set()
for eid in list(ident)[:60]:
    pdb = eid.split("_")[0]
    if pdb in seen:
        continue
    seen.add(pdb)
    try:
        e = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", timeout=60).json()
    except Exception:
        continue
    resol = (e.get("rcsb_entry_info", {}) or {}).get("resolution_combined", [None])
    resol = resol[0] if resol else None
    method = (e.get("exptl", [{}]) or [{}])[0].get("method")
    nonpoly = (e.get("rcsb_entry_info", {}) or {}).get("nonpolymer_bound_components", []) or []
    # organism
    org = None
    try:
        pe = requests.get(f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb}/1", timeout=60).json()
        org = (pe.get("rcsb_entity_source_organism", [{}]) or [{}])[0].get("scientific_name")
    except Exception:
        pass
    rows.append(dict(pdb=pdb, identity=ident.get(eid), resolution=resol, method=method,
                     organism=org, ligands=";".join(nonpoly),
                     has_pterin=bool(set(nonpoly) & PTERIN),
                     has_sulfon=bool(set(nonpoly) & SULFON)))
    time.sleep(0.1)

import pandas as pd
df = pd.DataFrame(rows)
if len(df):
    df["entero"] = df["organism"].fillna("").str.contains("coli|Salmonella|Klebsiella|Enterobac", case=False)
    # score: prefer ligand(pterin/sulfon), identity, resolution, enterobacteriaceae
    df["score"] = (df["has_sulfon"].astype(int) * 3 + df["has_pterin"].astype(int) * 2
                   + df["entero"].astype(int) * 2 + df["identity"].fillna(0) * 2
                   - df["resolution"].fillna(9) * 0.2)
    df = df.sort_values("score", ascending=False)
    df.to_csv(f"{RES}/phase1_candidates.csv", index=False)
    pd.set_option("display.width", 200); pd.set_option("display.max_columns", 20)
    print(df.head(20).to_string(index=False))
    print("\nwrote phase1_candidates.csv")
else:
    print("no hits")
