"""Stage 1 backbone: build aligned labels, allele-resolved determinant features,
and cache the accessory presence matrix.  All keyed to the accessory-matrix genome order.
"""
import os, re, json, time
import numpy as np, pandas as pd

BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
REPO = f"{BASE}/data_repo"
ACC = f"{REPO}/results/Roary/accessory gene existence matrix.csv"
SAMPLES = f"{REPO}/data/data acquisition/Salmonella_resistance_data_samples.csv"
S2G = f"{REPO}/data/data acquisition/SAMN2GCA.txt"
OUT = f"{BASE}/features"; os.makedirs(OUT, exist_ok=True)

t0 = time.time()
# ---- accessory presence matrix (genome x gene) -> genome order ----
print("loading accessory matrix...", flush=True)
acc = pd.read_csv(ACC, index_col=0)
acc = acc.astype(np.uint8)
genomes = list(acc.index)
print("  accessory:", acc.shape, "genomes:", len(genomes), flush=True)
np.savez_compressed(f"{OUT}/accessory.npz",
                    X=acc.to_numpy(), genes=np.array(acc.columns, dtype=object),
                    genomes=np.array(genomes, dtype=object))

# ---- SAMN -> GCA map ----
s2g = {}
for i, line in enumerate(open(S2G)):
    if i == 0: continue
    a, b = line.rstrip("\n").split("\t"); s2g[a] = b
g2s = {v: k for k, v in s2g.items()}

# ---- samples metadata + labels (7 drugs) ----
sm = pd.read_csv(SAMPLES)
sm["GCA"] = sm["NCBI Accession Number"].map(s2g)
sm = sm.dropna(subset=["GCA"]).set_index("GCA")
sm = sm.reindex(genomes)   # align to accessory order
assert sm.index.equals(pd.Index(genomes))
print("  metadata aligned; missing rows:", int(sm["Specimen ID"].isna().sum()), flush=True)

DRUGS = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
labels = pd.DataFrame(index=genomes)
mic = pd.DataFrame(index=genomes)
for d in DRUGS:
    concl = sm[f"{d} Concl"].astype(str).str.strip()
    y = concl.map({"R": 1, "S": 0})          # I -> NaN (dropped per-drug downstream)
    labels[d] = y
    mic[d] = pd.to_numeric(sm[f"{d} Rslt"], errors="coerce")
labels.to_csv(f"{OUT}/labels.csv")
mic.to_csv(f"{OUT}/mic.csv")
print("  label R-counts:", {d: int(labels[d].sum()) for d in DRUGS}, flush=True)
print("  label I-counts (dropped):",
      {d: int((sm[f"{d} Concl"].astype(str).str.strip()=="I").sum()) for d in DRUGS}, flush=True)

# metadata for lineage-independent context (serotype/year/region)
meta = sm[["Serotype", "Data Year", "Region Name"]].copy()
meta.to_csv(f"{OUT}/meta.csv")

# ---- parse Resistance Determinants -> allele multi-hot + gene-collapsed + QRDR/PMQR ----
det_col = sm["Resistance Determinants"].astype(str)

def tokens(s):
    if s in ("No determinants detected", "nan", ""): return []
    return [t for t in re.split(r"[\s,;]+", s.strip()) if t]

def gene_collapse(tok):
    g = re.sub(r"\(.*?\)", "", tok)          # drop (83) style position
    g = re.sub(r"-[0-9].*$", "", g)          # drop -1B / -2 allele suffix
    return g if g else tok

all_alleles, all_genes = set(), set()
per_genome_tok = []
for s in det_col:
    tk = tokens(s); per_genome_tok.append(tk)
    for t in tk:
        all_alleles.add(t); all_genes.add(gene_collapse(t))
alleles = sorted(all_alleles); genes_c = sorted(all_genes)
print(f"  distinct determinant alleles: {len(alleles)} ; gene-collapsed: {len(genes_c)}", flush=True)

A = np.zeros((len(genomes), len(alleles)), np.uint8)
G = np.zeros((len(genomes), len(genes_c)), np.uint8)
ai = {a: i for i, a in enumerate(alleles)}; gi = {g: i for i, g in enumerate(genes_c)}
for r, tk in enumerate(per_genome_tok):
    for t in tk:
        A[r, ai[t]] = 1; G[r, gi[gene_collapse(t)]] = 1
pd.DataFrame(A, index=genomes, columns=alleles).to_csv(f"{OUT}/determ_allele.csv")
pd.DataFrame(G, index=genomes, columns=genes_c).to_csv(f"{OUT}/determ_gene.csv")

# QRDR / PMQR fluoroquinolone-relevant tokens (for Stage 3)
fq = [a for a in alleles if re.match(r"(gyrA|gyrB|parC|parE|qnr|oqx|qep|aac\(6'\)-Ib)", a)]
print("  fluoroquinolone-relevant determinant tokens:", fq, flush=True)
json.dump({"alleles": alleles, "genes": genes_c, "fq_tokens": fq},
          open(f"{OUT}/determ_meta.json", "w"))

print("done  %.1fs" % (time.time() - t0), flush=True)
