"""#4 close: k-mer (FracMinHash) LOSO on expanded set (120/serovar ~960, vs 40/serovar before).
Reads FROZEN data. Extends sketch cache then LOSO mechanism vs k-mer, per-drug + Wilcoxon."""
import sys, os, time, json, pickle, warnings, requests, numpy as np, pandas as pd
import scipy.sparse as sp
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import MaxAbsScaler
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
from scipy.stats import wilcoxon
DATA="/Users/nloan/Downloads/salmonella/results/seqgraph_data"
sys.path.insert(0,"/Users/nloan/Downloads/salmonella/code/seqgraph_pipeline"); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/kmer_cache"
API="https://www.bv-brc.org/api";HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
rng=np.random.RandomState(5);K=21;SCALE=100;N_PER=120
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]
MASK=(1<<(2*K))-1;MULT=np.uint64(0x9E3779B97F4A7C15)
def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=180)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    return []
MAPB=np.full(256,255,np.uint8)
for ch,v in zip("ACGT",[0,1,2,3]): MAPB[ord(ch)]=v
def sketch(seq):
    b=np.frombuffer(seq.encode(),np.uint8);code=MAPB[b];keep=set()
    idx=np.where(code==255)[0];segs=[];start=0
    for p in idx:
        if p-start>=K: segs.append((start,p))
        start=p+1
    if len(code)-start>=K: segs.append((start,len(code)))
    pw=np.array([1<<(2*(K-1-j)) for j in range(K)],dtype=np.uint64)
    for a,bnd in segs:
        c=code[a:bnd].astype(np.uint64);n=len(c)-K+1
        if n<=0: continue
        win=np.lib.stride_tricks.sliding_window_view(c,K);fwd=(win*pw).sum(1)&np.uint64(MASK)
        comp=(np.uint64(3)-c);winc=np.lib.stride_tricks.sliding_window_view(comp,K)[:,::-1];rc=(winc*pw).sum(1)&np.uint64(MASK)
        canon=np.minimum(fwd,rc);h=(canon*MULT);sel=canon[(h%np.uint64(SCALE))==0];keep.update(int(x) for x in sel)
    return keep

ext_lab=pd.read_csv(f"{DATA}/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{DATA}/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{DATA}/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
sub=[]
for sv in sorted(ext_meta["serovar"].unique()):
    ids=ext_meta[ext_meta["serovar"]==sv].index.tolist()
    sub+=list(rng.choice(ids,min(N_PER,len(ids)),replace=False))
sub=[str(x) for x in sub]
skf=f"{CACHE}/sketches.pkl";sketches=pickle.load(open(skf,"rb")) if os.path.exists(skf) else {}
todo=[g for g in sub if g not in sketches]
print(f"target {len(sub)}, cached {len(sketches)}, fetch {len(todo)}",flush=True)
for i,g in enumerate(todo):
    js=post("genome_sequence",f"eq(genome_id,{g})&select(sequence)&limit(1000)")
    seq="".join(x.get("sequence","") for x in js).upper()
    sketches[g]=sketch(seq) if len(seq)>=100000 else set()
    if i%25==0: pickle.dump(sketches,open(skf,"wb"));print(f"  {i}/{len(todo)}",flush=True)
pickle.dump(sketches,open(skf,"wb"))
order=[g for g in sub if sketches.get(g)]
print(f"genomes with sketch: {len(order)}",flush=True)
kc=Counter()
for g in order:
    for k in sketches[g]: kc[k]+=1
kv=[k for k,c in kc.items() if 5<=c<=0.95*len(order)];kidx={k:i for i,k in enumerate(kv)}
rows=[];cols=[]
for r,g in enumerate(order):
    for k in sketches[g]:
        if k in kidx: rows.append(r);cols.append(kidx[k])
Xk=sp.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(order),len(kv)))
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fmat=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam).to_numpy().astype(float)
lab=ext_lab.reindex(order);serov=ext_meta.reindex(order)["serovar"].to_numpy()
print(f"kmer vocab {len(kv)}",flush=True)
def fe(Xtr,ytr,Xte,yte,hi):
    if hi and Xtr.shape[1]>3000:
        sel=SelectKBest(chi2,k=3000).fit(Xtr,ytr);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
    sc=MaxAbsScaler().fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=3000,C=0.5).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
    pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)
res=[]
for d in DRUGS:
    y=lab[d];m=y.notna().to_numpy()
    if m.sum()<50: continue
    yv=y[m].astype(int).to_numpy();Xkm=Xk[m];Fm=Fmat[m];sv=serov[m]
    for s in sorted(set(sv)):
        te=(sv==s);tr=~te
        if te.sum()<10 or len(set(yv[te]))<2 or yv[tr].sum()<3 or (yv[tr]==0).sum()<3: continue
        mk=fe(Xkm[tr],yv[tr],Xkm[te],yv[te],True);mf=fe(Fm[tr],yv[tr],Fm[te],yv[te],False)
        res.append(dict(drug=d,held_serovar=s,rep="kmer_reffree",n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mk.items()}))
        res.append(dict(drug=d,held_serovar=s,rep="mechanism_family",n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mf.items()}))
    print(f"{d} done",flush=True)
out=pd.DataFrame(res);out.to_csv(f"{RESULTS}/loso_kmer_vs_mechanism_FULL.csv",index=False)
print("\n=== expanded k-mer LOSO (mean) ===")
print(out.groupby("rep")[["acc","f1","bacc","auc"]].mean().round(3))
piv=out.pivot_table(index=["drug","held_serovar"],columns="rep",values="f1").dropna()
dd=(piv["mechanism_family"]-piv["kmer_reffree"])
print(f"\nmechanism - kmer F1: mean Δ={dd.mean():+.3f}, wins {int((dd>0).sum())}/{len(dd)}, Wilcoxon p={wilcoxon(dd).pvalue:.4f}")
print("wrote loso_kmer_vs_mechanism_FULL.csv")
