"""Exp G (C2, fixed): reference-free k-mer baseline via FracMinHash sketches.
The HashingVectorizer version was degenerate (hash collisions -> all-ones). Here each genome
is sketched by canonical 21-mers whose hash % SCALE == 0 (sourmash-style FracMinHash, SCALE=100
=> ~1% of k-mers kept, deterministic & comparable across genomes). Presence matrix over the
sketch vocabulary (df-filtered). Cross-serovar LOSO + random-CV vs mechanism features."""
import sys, os, time, json, pickle, warnings, requests, numpy as np, pandas as pd
import scipy.sparse as sp
warnings.filterwarnings("ignore")
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import MaxAbsScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
BASE=OLD; RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/kmer_cache"; os.makedirs(CACHE,exist_ok=True)
API="https://www.bv-brc.org/api"; HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
rng=np.random.RandomState(5); K=21; SCALE=100; N_PER=40
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]
MASK=(1<<(2*K))-1; MULT=np.uint64(0x9E3779B97F4A7C15)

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
RC={0:3,1:2,2:1,3:0}
def sketch(seq):
    """canonical 21-mer FracMinHash sketch -> set of uint64 kept hashes."""
    b=np.frombuffer(seq.encode(),np.uint8); code=MAPB[b]
    keep=set()
    # split on invalid (N) into runs
    valid=code!=255
    idx=np.where(~valid)[0]
    segs=[]; start=0
    for p in idx:
        if p-start>=K: segs.append((start,p))
        start=p+1
    if len(code)-start>=K: segs.append((start,len(code)))
    pw=np.array([1<<(2*(K-1-j)) for j in range(K)],dtype=np.uint64)
    for a,bnd in segs:
        c=code[a:bnd].astype(np.uint64)
        n=len(c)-K+1
        if n<=0: continue
        # sliding window (n,K)
        win=np.lib.stride_tricks.sliding_window_view(c,K)         # (n,K)
        fwd=(win*pw).sum(1)&np.uint64(MASK)
        # reverse complement: complement then reverse, weights reversed
        comp=(np.uint64(3)-c)
        winc=np.lib.stride_tricks.sliding_window_view(comp,K)[:, ::-1]
        rc=(winc*pw).sum(1)&np.uint64(MASK)
        canon=np.minimum(fwd,rc)
        h=(canon*MULT)                                            # wraps mod 2^64
        sel=canon[(h%np.uint64(SCALE))==0]
        keep.update(int(x) for x in sel)
    return keep

ext_lab=pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0,dtype={0:str})
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0,dtype={0:str})
ext_det=pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0,dtype={0:str})
for df in (ext_lab,ext_meta,ext_det): df.index=df.index.astype(str)
ext_lab=ext_lab[~ext_lab.index.duplicated()];ext_meta=ext_meta[~ext_meta.index.duplicated()];ext_det=ext_det[~ext_det.index.duplicated()]

sub=[]
for sv in sorted(ext_meta["serovar"].unique()):
    ids=ext_meta[ext_meta["serovar"]==sv].index.tolist()
    sub+=list(rng.choice(ids,min(N_PER,len(ids)),replace=False))
sub=[str(x) for x in sub]

skfile=f"{CACHE}/sketches.pkl"
if os.path.exists(skfile):
    sketches=pickle.load(open(skfile,"rb"))
else: sketches={}
todo=[g for g in sub if g not in sketches]
print(f"sketches cached {len(sketches)}, to build {len(todo)}",flush=True)
for i,g in enumerate(todo):
    js=post("genome_sequence",f"eq(genome_id,{g})&select(sequence)&limit(1000)")
    seq="".join(x.get("sequence","") for x in js).upper()
    if len(seq)<100000: sketches[g]=set(); continue
    sketches[g]=sketch(seq)
    if i%20==0:
        pickle.dump(sketches,open(skfile,"wb")); print(f"  built {i+1}/{len(todo)} last {g} sketch={len(sketches[g])}",flush=True)
pickle.dump(sketches,open(skfile,"wb"))
order=[g for g in sub if sketches.get(g)]
print(f"genomes with sketch: {len(order)}, mean sketch size {np.mean([len(sketches[g]) for g in order]):.0f}",flush=True)

# vocab: k-mers in >=5 and <=0.95N genomes
from collections import Counter
dfc=Counter()
for g in order:
    for k in sketches[g]: dfc[k]+=1
N=len(order); lo=5; hi=0.95*N
vocab=[k for k,c in dfc.items() if lo<=c<=hi]; vidx={k:i for i,k in enumerate(vocab)}
print(f"kmer vocab (df in [{lo},{hi:.0f}]): {len(vocab)}",flush=True)
rows=[];cols=[]
for r,g in enumerate(order):
    for k in sketches[g]:
        if k in vidx: rows.append(r);cols.append(vidx[k])
Xk=sp.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(order),len(vocab)))

lab=ext_lab.reindex(order);serov=ext_meta.reindex(order)["serovar"].to_numpy()
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fmat=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam_vocab).to_numpy().astype(float)

def fiteval(Xtr,ytr,Xte,yte,fs):
    if fs and Xtr.shape[1]>3000:
        sel=SelectKBest(chi2,k=3000).fit(Xtr,ytr);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
    sc=MaxAbsScaler().fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=3000,C=0.5).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
    pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)

serovars=sorted(set(serov)); res=[]
for drug in DRUGS:
    y=lab[drug];m=y.notna().to_numpy()
    if m.sum()<40: continue
    yv=y[m].astype(int).to_numpy();Xkm=Xk[m];Fm=Fmat[m];sv=serov[m]
    # random-CV (in-distribution) for both
    for rep,X,fs in [("kmer_reffree",Xkm,True),("mechanism_family",Fm,False)]:
        skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(yv));ok=True
        for tr,te in skf.split(X,yv):
            if len(set(yv[tr]))<2: ok=False;break
            m2=fiteval(X[tr],yv[tr],X[te],yv[te],fs);
        # recompute pooled oof properly
        oof=np.zeros(len(yv))
        for tr,te in skf.split(X,yv):
            Xt,Xe=(X[tr],X[te])
            if fs and Xt.shape[1]>3000:
                sel=SelectKBest(chi2,k=3000).fit(Xt,yv[tr]);Xt,Xe=sel.transform(Xt),sel.transform(Xe)
            sc=MaxAbsScaler().fit(Xt);Xt,Xe=sc.transform(Xt),sc.transform(Xe)
            c=LogisticRegression(class_weight="balanced",max_iter=3000,C=0.5).fit(Xt,yv[tr]);oof[te]=c.predict_proba(Xe)[:,1]
        rauc=roc_auc_score(yv,oof) if len(set(yv))>1 else np.nan
        res.append(dict(drug=drug,mode="random_cv",rep=rep,n_R=int(yv.sum()),auc=round(rauc,4)))
    # LOSO
    for s in serovars:
        te=(sv==s);tr=~te
        if te.sum()<8 or len(set(yv[te]))<2 or yv[tr].sum()<3 or (yv[tr]==0).sum()<3: continue
        mk=fiteval(Xkm[tr],yv[tr],Xkm[te],yv[te],True)
        mf=fiteval(Fm[tr],yv[tr],Fm[te],yv[te],False)
        res.append(dict(drug=drug,mode="loso",held_serovar=s,rep="kmer_reffree",n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mk.items()}))
        res.append(dict(drug=drug,mode="loso",held_serovar=s,rep="mechanism_family",n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mf.items()}))
    print(f"{drug} done",flush=True)

out=pd.DataFrame(res);out.to_csv(f"{RESULTS}/loso_kmer_vs_mechanism.csv",index=False)
print("\n=== random-CV AUC (in-distribution) ===")
print(out[out['mode']=='random_cv'].groupby('rep')['auc'].mean().round(3))
print("\n=== LOSO (cross-serovar) mean ===")
print(out[out['mode']=='loso'].groupby('rep')[['acc','f1','bacc','auc']].mean().round(3))
piv=out[out['mode']=='loso'].pivot_table(index=['drug','held_serovar'],columns='rep',values='f1')
if {'kmer_reffree','mechanism_family'}.issubset(piv.columns):
    d=(piv['mechanism_family']-piv['kmer_reffree']).dropna()
    from scipy.stats import wilcoxon
    print(f"\nmechanism - kmer LOSO F1: mean Δ={d.mean():.3f}, wins {int((d>0).sum())}/{len(d)}, wilcoxon p={wilcoxon(d).pvalue:.5f}" if len(d)>=5 else f"Δ={d.mean():.3f}")
print("wrote loso_kmer_vs_mechanism.csv")
