"""Stage 3a: fetch external cross-serovar Salmonella from BV-BRC.
For 8 non-Typhimurium serovars: genome list (+ mlst), AMR phenotypes (genome_amr),
acquired determinants (sp_gene source=NDARO = AMRFinderPlus).
Outputs external_labels.csv, external_determ.csv, external_meta.csv."""
import requests, urllib.parse, json, time, collections, re
import numpy as np, pandas as pd

API = "https://www.bv-brc.org/api"
H = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"}
BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
OUT = f"{BASE}/external"; import os; os.makedirs(OUT, exist_ok=True)

SEROVARS = ["Newport", "Enteritidis", "Heidelberg", "Kentucky",
            "Infantis", "Saintpaul", "Anatum", "Montevideo"]
PER = 350                       # cap genomes per serovar
DRUGS = {"AMP": "ampicillin", "AUG": "amoxicillin/clavulanic acid", "AXO": "ceftriaxone",
         "CHL": "chloramphenicol", "FIS": "sulfisoxazole", "FOX": "cefoxitin",
         "TET": "tetracycline", "CIP": "ciprofloxacin", "NAL": "nalidixic acid",
         "GEN": "gentamicin"}
DRUG_BY_AB = {v: k for k, v in DRUGS.items()}
AMRP = urllib.parse.quote("AMR Panel")

def post(ep, body, tries=4):
    for t in range(tries):
        try:
            r = requests.post(f"{API}/{ep}/", data=body, headers=H, timeout=180)
            if r.status_code == 200: return r.json()
        except Exception as e:
            pass
        time.sleep(2 + 3 * t)
    print("  !! failed", ep, body[:80], flush=True); return []

def batches(lst, n):
    for i in range(0, len(lst), n): yield lst[i:i+n]

# ---- 1. genome lists per serovar ----
meta = {}
for sv in SEROVARS:
    body = ('and(eq(serovar,%s),eq(antimicrobial_resistance_evidence,%s))'
            '&select(genome_id,serovar,mlst,geographic_group,collection_year)&limit(%d)'
            % (urllib.parse.quote(sv), AMRP, PER))
    js = post("genome", body)
    for d in js:
        meta[d["genome_id"]] = {"serovar": sv, "mlst": d.get("mlst", ""),
                                "geo": d.get("geographic_group", ""), "year": d.get("collection_year", "")}
    print(f"{sv:14s} genomes: {len(js)}", flush=True)
gids = list(meta.keys())
print("total external genomes:", len(gids), flush=True)

# ---- 2. phenotypes ----
lab = collections.defaultdict(dict)
for bt in batches(gids, 40):
    idl = ",".join(bt)
    js = post("genome_amr", "in(genome_id,(%s))&select(genome_id,antibiotic,resistant_phenotype)&limit(20000)" % idl)
    for x in js:
        ab = x.get("antibiotic"); ph = x.get("resistant_phenotype", "")
        if ab in DRUG_BY_AB and ph in ("Resistant", "Susceptible"):
            lab[x["genome_id"]][DRUG_BY_AB[ab]] = 1 if ph == "Resistant" else 0
print("genomes with >=1 phenotype:", len(lab), flush=True)

# ---- 3. determinants (NDARO) ----
def fam(gene, product):
    g = (gene or "").strip()
    if g: return g
    p = (product or "")
    m = re.search(r"=>\s*([A-Za-z0-9/_-]+)", p)      # AMRFinder family after =>
    if m: return m.group(1).split("/")[0]
    return ""
det = collections.defaultdict(set)
for bt in batches(gids, 40):
    idl = ",".join(bt)
    js = post("sp_gene", "and(in(genome_id,(%s)),eq(source,NDARO))&select(genome_id,gene,product)&limit(20000)" % idl)
    for x in js:
        f = fam(x.get("gene"), x.get("product"))
        if f: det[x["genome_id"]].add(f)
print("genomes with >=1 determinant:", len(det), flush=True)

# ---- 4. assemble & save ----
keep = [g for g in gids if g in lab]     # need phenotype
allele_vocab = sorted({a for g in keep for a in det.get(g, set())})
print("external determinant vocab size:", len(allele_vocab), flush=True)
D = pd.DataFrame(0, index=keep, columns=allele_vocab, dtype=np.uint8)
for g in keep:
    for a in det.get(g, set()):
        D.loc[g, a] = 1
L = pd.DataFrame(index=keep, columns=list(DRUGS.keys()), dtype="float")
for g in keep:
    for d, v in lab[g].items(): L.loc[g, d] = v
M = pd.DataFrame({k: {kk: vv for kk, vv in meta[k].items()} for k in keep}).T
D.to_csv(f"{OUT}/external_determ.csv"); L.to_csv(f"{OUT}/external_labels.csv"); M.to_csv(f"{OUT}/external_meta.csv")
print("\nsaved. R-counts per drug (external):", flush=True)
for d in DRUGS:
    n = int((L[d] == 1).sum()); s = int((L[d] == 0).sum())
    print(f"   {d}: R={n} S={s} (n={n+s})", flush=True)
print("serovar counts:", M["serovar"].value_counts().to_dict(), flush=True)
