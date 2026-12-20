"""Exp E (C3, revised): portable pangenome (PGFam) presence/absence vs mechanism features,
CROSS-SEROVAR via leave-one-serovar-out, EXTERNAL ONLY (internal NARMS accessions are not
in BV-BRC, only 8/1167 map). Quantifies 'pangenome presence/absence collapses cross-serovar'
while mechanism features transfer. Fetches pgfam_id per genome from BV-BRC.
Incremental cache so progress survives restarts."""
import sys, os, time, json, warnings, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD)
import canon as C
BASE=OLD; RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/pgfam_cache"
os.makedirs(CACHE,exist_ok=True)
API="https://www.bv-brc.org/api"; HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
rng=np.random.RandomState(3)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]
N_PER=120

def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=180)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    print("  !! fail",ep,body[:60],flush=True); return []
def batches(l,n):
    for i in range(0,len(l),n): yield l[i:i+n]

ext_lab =pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0,dtype={0:str})
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0,dtype={0:str})
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0,dtype={0:str})
ext_lab.index=ext_lab.index.astype(str);ext_meta.index=ext_meta.index.astype(str);ext_det.index=ext_det.index.astype(str)
ext_lab=ext_lab[~ext_lab.index.duplicated()];ext_meta=ext_meta[~ext_meta.index.duplicated()];ext_det=ext_det[~ext_det.index.duplicated()]

ext_sub=[]
for sv in sorted(ext_meta["serovar"].unique()):
    ids=ext_meta[ext_meta["serovar"]==sv].index.tolist()
    ext_sub+=list(rng.choice(ids,min(N_PER,len(ids)),replace=False))
ext_sub=[str(x) for x in ext_sub]
print(f"external subsample: {len(ext_sub)} genomes over {ext_meta['serovar'].nunique()} serovars",flush=True)

# ---- fetch pgfam per genome, incremental cache ----
cf=f"{CACHE}/pgfam_ext_loso.json"
pg=json.load(open(cf)) if os.path.exists(cf) else {}
todo=[g for g in ext_sub if g not in pg]
print(f"pgfam cached {len(pg)}, to fetch {len(todo)}",flush=True)
for i,bt in enumerate(batches(todo,5)):
    idl=",".join(bt)
    js=post("genome_feature",f"and(in(genome_id,({idl})),eq(feature_type,CDS))&select(genome_id,pgfam_id)&limit(60000)")
    got={}
    for x in js:
        pf=x.get("pgfam_id")
        if pf: got.setdefault(x["genome_id"],set()).add(pf)
    for g in bt: pg[g]=sorted(got.get(g,[]))   # cache even empties to avoid refetch
    if i%10==0:
        json.dump(pg,open(cf,"w")); print(f"  fetched batch {i}, total {len(pg)}",flush=True)
    time.sleep(0.2)
json.dump(pg,open(cf,"w"))
ext_sub=[g for g in ext_sub if pg.get(g)]     # keep only genomes with pgfam
print(f"genomes with pgfam: {len(ext_sub)}",flush=True)

# ---- build matrices on ext_sub ----
cnt=Counter()
for g in ext_sub:
    for pf in pg[g]: cnt[pf]+=1
vocab=sorted([pf for pf,c in cnt.items() if c>=5]); vidx={pf:i for i,pf in enumerate(vocab)}
print(f"PGFam vocab (>=5 genomes): {len(vocab)}",flush=True)
P=np.zeros((len(ext_sub),len(vocab)),np.float32)
for r,g in enumerate(ext_sub):
    for pf in pg[g]:
        if pf in vidx: P[r,vidx[pf]]=1
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fdf=C.to_family_matrix(ext_det.reindex(ext_sub).fillna(0),fam_vocab); Fmat=Fdf.to_numpy().astype(float)
lab=ext_lab.reindex(ext_sub); serov=ext_meta.reindex(ext_sub)["serovar"].to_numpy()

def fit_eval(Xtr,ytr,Xte,yte,kind):
    if kind=="pangenome" and Xtr.shape[1]>300:
        k=min(300,Xtr.shape[1]);sel=SelectKBest(chi2,k=k).fit(Xtr,ytr);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1]
    # threshold tuned on train
    ptr=clf.predict_proba(Xtr)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)))
    bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0));pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)

rows=[]
serovars=sorted(set(serov))
for drug in DRUGS:
    y=lab[drug]; m=y.notna().to_numpy()
    if m.sum()<50: continue
    for s in serovars:
        te=(serov==s)&m; tr=(serov!=s)&m
        ytr=y[tr].astype(int).to_numpy(); yte=y[te].astype(int).to_numpy()
        if te.sum()<10 or len(set(yte))<2 or ytr.sum()<3 or (ytr==0).sum()<3: continue
        for kind,X in [("pangenome_PGFam",P),("mechanism_family",Fmat)]:
            mm=fit_eval(X[tr],ytr,X[te],yte,"pangenome" if kind.startswith("pan") else "mech")
            rows.append(dict(drug=drug,held_serovar=s,rep=kind,n_te=int(te.sum()),n_R=int(yte.sum()),
                             **{k:round(v,4) for k,v in mm.items()}))
    print(f"{drug} LOSO done",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/loso_pangenome_vs_mechanism.csv",index=False)
print("\n=== mean over (drug,held-serovar) by representation ===")
print(out.groupby("rep")[["acc","f1","bacc","auc"]].mean().round(3))
# paired per (drug,serovar)
piv=out.pivot_table(index=["drug","held_serovar"],columns="rep",values="f1")
if {"pangenome_PGFam","mechanism_family"}.issubset(piv.columns):
    d=(piv["mechanism_family"]-piv["pangenome_PGFam"]).dropna()
    print(f"\nmechanism - pangenome F1 (LOSO): mean Δ={d.mean():.3f}, wins {int((d>0).sum())}/{len(d)}")
    from scipy.stats import wilcoxon
    if len(d)>=5: print("wilcoxon p=",round(wilcoxon(piv['mechanism_family'].dropna().align(piv['pangenome_PGFam'].dropna(),join='inner')[0], piv['pangenome_PGFam'].dropna().align(piv['mechanism_family'].dropna(),join='inner')[0]).pvalue,5))
print("wrote loso_pangenome_vs_mechanism.csv")
