"""PHASE 0 — folP (chromosomal DHPS) variant catalogue from the project data.

Sulfonamide (FIS) resistance in this dataset is driven by ACQUIRED sul1/sul2 (see
results/NEWGAP_DARKMATTER.md), not folP point mutations. To still build a data-grounded
WT-vs-point-mutant pair, we:
  1. fetch all "Dihydropteroate synthase" protein copies for FIS-susceptible, sul-negative genomes
     (these are native chromosomal folP) from the BV-BRC API;
  2. take the dominant length class = folP, build the modal consensus (= WT target sequence);
  3. tabulate every observed amino-acid polymorphism vs consensus and its frequency.

Outputs:
  structural/data/folp_consensus.fasta        WT folP consensus (modeling target)
  structural/data/folp_copies.fasta           all folP copies kept (modal length)
  structural/results/folp_variant_table.csv   position, consensus_aa, variant_aa, count, freq
  structural/results/phase0_summary.json
No fabricated data: every sequence comes from the live API; positions are 1-based on the consensus.
"""
import os, sys, json, time, urllib.parse, collections, warnings
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, requests

REPO = "/Users/nloan/Downloads/salmonella"
DATA = f"{REPO}/structural/data"; RES = f"{REPO}/structural/results"
os.makedirs(DATA, exist_ok=True); os.makedirs(RES, exist_ok=True)
CACHE = f"{REPO}/structural/data/_dhps_seq_cache.json"
RNG = np.random.RandomState(7)
API = "https://www.bv-brc.org/api"
HD = {"Accept": "application/json", "Content-Type": "application/x-www-form-urlencoded"}
PE = urllib.parse.quote('"Dihydropteroate synthase"')

def post(ep, body, tries=5):
    for t in range(tries):
        try:
            r = requests.post(f"{API}/{ep}/", data=body, headers=HD, timeout=120)
            if r.status_code == 200:
                return r.json()
        except Exception as e:
            print("  retry", t, e, flush=True)
        time.sleep(2 + 3 * t)
    return []

def batches(l, n):
    for i in range(0, len(l), n):
        yield l[i:i + n]

# --- select FIS-susceptible, sul-negative genomes (native folP source) ---
mic = pd.read_csv(f"{REPO}/results/external_labels_brothMIC.csv", index_col=0)
mic.index = mic.index.astype(str)
det = pd.read_csv(f"{REPO}/results/seqgraph_data/external_determ.csv", index_col=0)
det.index = det.index.astype(str)
sus = mic.index[(mic["FIS"] == 0)]
nosul = det.index[(det.get("sul1", 0) == 0) & (det.get("sul2", 0) == 0)]
folp_genomes = sorted(set(sus) & set(nosul))
print(f"FIS-S genomes={ (mic['FIS']==0).sum() }, sul-neg={len(nosul)}, intersection(folP source)={len(folp_genomes)}", flush=True)
# cap for a reasonable fetch; seeded
if len(folp_genomes) > 200:
    folp_genomes = sorted(RNG.choice(folp_genomes, 200, replace=False))
print(f"fetching DHPS copies for {len(folp_genomes)} genomes", flush=True)

# --- fetch DHPS protein sequences ---
if os.path.exists(CACHE):
    g2seq = json.load(open(CACHE))
    print(f"loaded cache: {len(g2seq)} genomes", flush=True)
else:
    g2md5, md5set = {}, set()
    for bt in batches(folp_genomes, 30):
        idl = ",".join(bt)
        js = post("genome_feature",
                  f"and(in(genome_id,({idl})),eq(product,{PE}))&select(genome_id,aa_sequence_md5,aa_length)&limit(5000)")
        for x in js:
            m = x.get("aa_sequence_md5")
            if m:
                g2md5.setdefault(x["genome_id"], []).append(m); md5set.add(m)
    print(f"  {len(g2md5)} genomes have DHPS; {len(md5set)} unique md5", flush=True)
    md5seq = {}
    for bt in batches(list(md5set), 50):
        for x in post("feature_sequence", "in(md5,(%s))&select(md5,sequence)&limit(5000)" % ",".join(bt)):
            md5seq[x["md5"]] = x["sequence"]
    g2seq = {g: [md5seq[m] for m in ms if m in md5seq] for g, ms in g2md5.items()}
    json.dump(g2seq, open(CACHE, "w"))
    print(f"  cached {len(g2seq)} genomes", flush=True)

all_copies = [s for v in g2seq.values() for s in v if s and len(s) > 50]
print(f"total DHPS copies: {len(all_copies)}", flush=True)
lendist = collections.Counter(len(s) for s in all_copies)
print("length distribution (top):", lendist.most_common(6), flush=True)

# --- dominant length class = folP ---
modal_len = lendist.most_common(1)[0][0]
folp = [s for s in all_copies if len(s) == modal_len]
print(f"folP copies at modal length {modal_len}: {len(folp)}", flush=True)

# consensus (per-position mode)
mat = np.array([list(s) for s in folp])
consensus = "".join(collections.Counter(mat[:, j]).most_common(1)[0][0] for j in range(modal_len))

# per-position variant frequencies vs consensus
rows = []
for j in range(modal_len):
    col = collections.Counter(mat[:, j])
    cons_aa = consensus[j]
    for aa, c in col.items():
        if aa != cons_aa:
            rows.append(dict(position=j + 1, consensus_aa=cons_aa, variant_aa=aa,
                             count=int(c), freq=round(c / len(folp), 4)))
vt = pd.DataFrame(rows).sort_values(["count", "position"], ascending=[False, True])
vt.to_csv(f"{RES}/folp_variant_table.csv", index=False)

# write FASTA
with open(f"{DATA}/folp_consensus.fasta", "w") as fh:
    fh.write(f">folP_consensus_Salmonella_len{modal_len}_n{len(folp)}\n{consensus}\n")
with open(f"{DATA}/folp_copies.fasta", "w") as fh:
    seen = {}
    for g, seqs in g2seq.items():
        for i, s in enumerate(seqs):
            if len(s) == modal_len:
                fh.write(f">{g}|copy{i}\n{s}\n")

summary = dict(
    n_folp_source_genomes=len(folp_genomes),
    n_genomes_with_dhps=len(g2seq),
    total_dhps_copies=len(all_copies),
    length_distribution=dict(lendist.most_common(10)),
    modal_length=int(modal_len),
    n_folp_copies=len(folp),
    n_polymorphic_positions=int(vt["position"].nunique()) if len(vt) else 0,
    top_variants=vt.head(15).to_dict("records") if len(vt) else [],
    consensus_sha_len=len(consensus),
)
json.dump(summary, open(f"{RES}/phase0_summary.json", "w"), indent=2)
print("\n=== PHASE 0 SUMMARY ===")
print(json.dumps(summary, indent=2))
print(f"\nmost frequent polymorphisms:\n{vt.head(15).to_string(index=False) if len(vt) else '(none — folP is monomorphic in this sample)'}")
print("\nwrote folp_consensus.fasta, folp_copies.fasta, folp_variant_table.csv, phase0_summary.json")
