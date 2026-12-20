"""Stage 2: shared AMR-determinant allele sequence-similarity graph + embeddings.
Union vocab = Typhimurium (NARMS) + external (NDARO) acquired alleles.
Sequences from AMRFinderPlus AMRProt (exact allele -> gene-family fallback).
Protein 3-mer cosine similarity -> kNN graph -> spectral embedding.
Outputs allele_graph.npz (kmer vectors, embedding, adjacency, allele list)."""
import re, json, numpy as np, pandas as pd
from collections import defaultdict
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.manifold import SpectralEmbedding

BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
AMRPROT = f"{BASE}/amrfinder_ref/AMRProt"

def collapse(tok):
    g = re.sub(r"\(.*?\)", "", tok); g = re.sub(r"-[0-9].*$", "", g); return g or tok
def is_point_mut(tok):      # gyrA(87), acrB(717), gyrB(466)
    return bool(re.search(r"\(\d+\)$", tok))

# ---- vocab ----
typh = json.load(open(f"{BASE}/features/determ_meta.json"))["alleles"]
ext = list(pd.read_csv(f"{BASE}/external/external_determ.csv", index_col=0).columns)
vocab = sorted({a for a in set(typh) | set(ext) if not is_point_mut(a)})
print("union acquired vocab:", len(vocab), flush=True)

# ---- parse AMRProt ----
allele2seq = {}; fam2seqs = defaultdict(list); cur = None; buf = []
def flush():
    global cur, buf
    if cur and buf:
        seq = "".join(buf); allele2seq[cur[0]] = seq; fam2seqs[cur[1]].append(seq)
for line in open(AMRPROT):
    if line.startswith(">"):
        flush(); buf = []
        p = line[1:].strip().split("|")
        cur = (p[4], p[5]) if len(p) >= 6 else (p[-1], p[-1])
    else:
        buf.append(line.strip())
flush()
print("AMRProt alleles parsed:", len(allele2seq), flush=True)

# ---- sequence per vocab allele ----
def norm_alias(a):
    # old->new name aliases so they hit the catalog
    return {"strA": "aph(3'')-Ib", "strB": "aph(6)-Id"}.get(a, a)
seqs = {}; miss = []
for a in vocab:
    a2 = norm_alias(a)
    if a2 in allele2seq: seqs[a] = allele2seq[a2]; continue
    fam = collapse(a2)
    cand = fam2seqs.get(fam) or fam2seqs.get(collapse(a))
    if not cand:  # try any allele whose family-collapse matches
        cand = [s for al, s in allele2seq.items() if collapse(al) == fam]
    if cand:
        seqs[a] = max(cand, key=len)     # representative = longest in family
    else:
        miss.append(a)
print(f"sequence found for {len(seqs)}/{len(vocab)}; missing: {miss}", flush=True)
vocab = [a for a in vocab if a in seqs]

# ---- protein 3-mer TF-IDF vectors ----
def kmers(s, k=3): return " ".join(s[i:i+k] for i in range(len(s)-k+1))
docs = [kmers(seqs[a]) for a in vocab]
vec = TfidfVectorizer(analyzer="word", token_pattern=r"[^ ]+", min_df=1)
K = vec.fit_transform(docs)                       # (n_alleles, n_kmers) sparse
print("kmer matrix:", K.shape, flush=True)

# ---- similarity + kNN graph ----
S = cosine_similarity(K)
np.fill_diagonal(S, 0.0)
kk = 8
A = np.zeros_like(S)
for i in range(S.shape[0]):
    nn = np.argsort(-S[i])[:kk]
    A[i, nn] = S[i, nn]
A = np.maximum(A, A.T)                              # symmetric

# ---- spectral embedding of the allele graph ----
d = min(32, len(vocab) - 2)
emb = SpectralEmbedding(n_components=d, affinity="precomputed",
                        random_state=0).fit_transform(A + 1e-9)
print("embedding:", emb.shape, flush=True)

np.savez_compressed(f"{BASE}/allele_graph.npz",
                    vocab=np.array(vocab, dtype=object),
                    kmer=K.toarray().astype(np.float32),
                    emb=emb.astype(np.float32),
                    adj=A.astype(np.float32))
# report a few nearest-neighbour sanity checks (should group same family/mechanism)
print("\nNN sanity:")
for a in ["blaCMY-2", "tet(A)", "sul1", "blaTEM-1B", "aadA1"]:
    if a in vocab:
        i = vocab.index(a); nn = np.argsort(-S[i])[:4]
        print(f"  {a:12s} -> " + ", ".join(f"{vocab[j]}({S[i,j]:.2f})" for j in nn))
print("saved allele_graph.npz", flush=True)
