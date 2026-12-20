"""Build lineage clusters from the core-SNP matrix for blocked CV.
coreSNP.csv is positions x genomes (126087 x 1167), values are nucleotide chars.
Output: lineage_clusters.csv  (genome_id, cluster_K10, cluster_K20, cluster_K30)
"""
import os, sys, time
import numpy as np, pandas as pd
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, fcluster

BASE = "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
SNP = f"{BASE}/data_repo/results/MAFFT/coreSNP.csv"
OUT = f"{BASE}/lineage_clusters.csv"

t0 = time.time()
print("loading coreSNP (positions x genomes)...", flush=True)
# read as strings; first column is position index
df = pd.read_csv(SNP, index_col=0, dtype=str)
print("  shape (pos x genomes):", df.shape, "  %.1fs" % (time.time()-t0), flush=True)
genomes = list(df.columns)

# genomes x positions matrix of char codes
M = df.T.to_numpy()  # (1167, 126087) dtype object/str
print("  transposed:", M.shape, flush=True)

# encode nucleotides to small ints; treat gaps/N as a distinct code
# vectorized mapping via np.unique
codes, inv = np.unique(M, return_inverse=True)
print("  distinct symbols:", codes[:20], flush=True)
Mi = inv.reshape(M.shape).astype(np.int16)

Mi = Mi.astype(np.uint8)
npos = Mi.shape[1]
print("  BLAS hamming via per-symbol matmul...", flush=True)
n = Mi.shape[0]
matches = np.zeros((n, n), np.float32)
for s in np.unique(Mi):
    Is = (Mi == s).astype(np.float32)
    matches += Is @ Is.T
Dsq = 1.0 - matches / npos            # squared? no: fraction mismatch = hamming
np.fill_diagonal(Dsq, 0.0)
from scipy.spatial.distance import squareform
D = squareform(Dsq, checks=False)
print("  linkage average...", "%.1fs" % (time.time()-t0), flush=True)
Z = linkage(D, method="average")  # average linkage on hamming

np.save(f"{BASE}/linkage_Z.npy", Z)
out = pd.DataFrame({"genome_id": genomes})
Ks = (10, 20, 30, 50, 100, 150, 200, 300)
for K in Ks:
    out[f"cluster_K{K}"] = fcluster(Z, t=K, criterion="maxclust")
out.to_csv(OUT, index=False)
for K in Ks:
    vc = out[f"cluster_K{K}"].value_counts()
    # size of largest, how many clusters hold >=5, effective n via Simpson
    p = (vc / vc.sum()).to_numpy(); eff = 1.0 / (p**2).sum()
    print(f"K={K}: {len(vc)} clusters, largest={vc.iloc[0]}, "
          f">=5-members={int((vc>=5).sum())}, eff_lineages={eff:.1f}", flush=True)
print("wrote", OUT, "  total %.1fs" % (time.time()-t0), flush=True)
