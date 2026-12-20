"""Exp L: reference-free DISCOVERY — do the top resistance-associated k-mers rediscover the
known causal determinant families? For each drug, rank FracMinHash k-mers by chi2 vs resistance,
decode to DNA, and map each top k-mer to the determinant family whose genome-presence vector it
matches best (Jaccard). If top k-mers land on the known causal family (canon.FAM_DRUG), the
reference-free model has rediscovered the biology (the 'discovery' half of the pyseer/k-mer C2)."""
import sys, json, pickle, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.feature_selection import chi2
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
SC="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; K=21
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]

sk=pickle.load(open(f"{SC}/kmer_cache/sketches.pkl","rb"))
order=[g for g in sk if sk[g]]
ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
order=[g for g in order if g in ext_lab.index and g in ext_det.index]
print(f"{len(order)} genomes",flush=True)

# k-mer presence matrix (df>=5)
kc=Counter()
for g in order:
    for k in sk[g]: kc[k]+=1
kv=[k for k,c in kc.items() if 5<=c<=0.95*len(order)]; kidx={k:i for i,k in enumerate(kv)}
import scipy.sparse as sp
rows=[];cols=[]
for r,g in enumerate(order):
    for k in sk[g]:
        if k in kidx: rows.append(r);cols.append(kidx[k])
Xk=sp.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(order),len(kv)))
print(f"kmer vocab {len(kv)}",flush=True)

# determinant family presence
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fdf=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam_vocab)
Fpres={f:Fdf[f].to_numpy().astype(bool) for f in fam_vocab}

def decode(x):
    s=[];
    for j in range(K):
        b=(x>>(2*(K-1-j)))&3; s.append("ACGT"[b])
    return "".join(s)
def jacc(a,b):
    inter=(a&b).sum(); uni=(a|b).sum(); return inter/uni if uni else 0.0

rows_out=[]
for drug in DRUGS:
    y=ext_lab[drug].reindex(order); m=y.notna().to_numpy(); yv=y[m].astype(int).to_numpy()
    if yv.sum()<15 or (yv==0).sum()<15: continue
    Xm=Xk[m]
    ch,_=chi2(Xm,yv); ch=np.nan_to_num(ch)
    top=np.argsort(-ch)[:100]
    # map each top kmer -> best determinant family by Jaccard on genomes (restricted to labeled set)
    kmer_pres=np.asarray(Xm.todense()).astype(bool)
    Fp_m={f:Fpres[f][m] for f in fam_vocab}
    fam_hits=Counter(); best_examples=[]
    for rank,j in enumerate(top):
        kp=kmer_pres[:,j]
        best_f,best_j=None,0.0
        for f in fam_vocab:
            jj=jacc(kp,Fp_m[f])
            if jj>best_j: best_j,best_f=jj,f
        if best_f and best_j>=0.3:
            fam_hits[best_f]+=1
            if rank<8: best_examples.append((decode(kv[j]),best_f,round(best_j,2)))
    causal=set(C.FAM_DRUG.get(drug,[]))
    n_mapped=sum(fam_hits.values())
    n_causal=sum(v for f,v in fam_hits.items() if f in causal)
    top_fams=fam_hits.most_common(4)
    rows_out.append(dict(drug=drug,n_R=int(yv.sum()),
                         top_kmers_mapped=n_mapped,
                         frac_to_causal_family=round(n_causal/max(n_mapped,1),3),
                         top_families=";".join(f"{f}:{v}" for f,v in top_fams),
                         causal_families=";".join(sorted(causal)) or "(mutational/none)"))
    print(f"{drug}: {n_causal}/{n_mapped} top-kmers map to causal family {sorted(causal)} | top={top_fams}",flush=True)
    for ex in best_examples[:4]:
        print(f"     e.g. {ex[0]} -> {ex[1]} (J={ex[2]})",flush=True)

out=pd.DataFrame(rows_out); out.to_csv(f"{RESULTS}/kmer_discovery.csv",index=False)
print("\n=== reference-free k-mer discovery of causal determinant families ===")
print(out[["drug","n_R","top_kmers_mapped","frac_to_causal_family","top_families"]].to_string(index=False))
print("wrote kmer_discovery.csv")
