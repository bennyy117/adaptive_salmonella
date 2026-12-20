"""#4 close: PGFam LOSO on FULL external (all 2662, not 120/serovar subsample). Reads FROZEN data
(results/seqgraph_data; OLD scratchpad was partially cleaned). Extends pgfam cache then LOSO
mechanism vs pangenome, per-drug + Wilcoxon across cells."""
import sys, os, time, json, warnings, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
from scipy.stats import wilcoxon
DATA="/Users/nloan/Downloads/salmonella/results/seqgraph_data"
sys.path.insert(0,"/Users/nloan/Downloads/salmonella/code/seqgraph_pipeline"); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/pgfam_cache"
API="https://www.bv-brc.org/api";HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]
def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=180)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    return []
def batches(l,n):
    for i in range(0,len(l),n): yield l[i:i+n]

ext_lab=pd.read_csv(f"{DATA}/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{DATA}/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{DATA}/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
allg=[g for g in ext_meta.index]
cf=f"{CACHE}/pgfam_ext_loso.json"; pg=json.load(open(cf)) if os.path.exists(cf) else {}
todo=[g for g in allg if g not in pg]
print(f"total {len(allg)}, cached {len([g for g in pg if pg.get(g)])}, fetch {len(todo)}",flush=True)
for i,bt in enumerate(batches(todo,5)):
    js=post("genome_feature",f"and(in(genome_id,({','.join(bt)})),eq(feature_type,CDS))&select(genome_id,pgfam_id)&limit(60000)")
    got={}
    for x in js:
        pf=x.get("pgfam_id")
        if pf: got.setdefault(x["genome_id"],set()).add(pf)
    for g in bt: pg[g]=sorted(got.get(g,[]))
    if i%15==0: json.dump(pg,open(cf,"w"));print(f"  {i*5}/{len(todo)}",flush=True)
    time.sleep(0.15)
json.dump(pg,open(cf,"w"))
order=[g for g in allg if pg.get(g)]
print(f"genomes with pgfam: {len(order)}",flush=True)

cnt=Counter()
for g in order:
    for pf in pg[g]: cnt[pf]+=1
vocab=[k for k,c in cnt.items() if 5<=c<=0.95*len(order)];vidx={k:i for i,k in enumerate(vocab)}
P=np.zeros((len(order),len(vocab)),np.float32)
for r,g in enumerate(order):
    for pf in pg[g]:
        if pf in vidx: P[r,vidx[pf]]=1
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fmat=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam).to_numpy().astype(float)
lab=ext_lab.reindex(order);serov=ext_meta.reindex(order)["serovar"].to_numpy()
print(f"PGFam vocab {len(vocab)}; mechanism dim {Fmat.shape[1]}",flush=True)

def fe(Xtr,ytr,Xte,yte,hi):
    if hi and Xtr.shape[1]>300:
        sel=SelectKBest(chi2,k=300).fit(Xtr,ytr);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
    pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)
res=[]
for d in DRUGS:
    y=lab[d];m=y.notna().to_numpy()
    if m.sum()<50: continue
    yv=y[m].astype(int).to_numpy();sv=serov[m]
    for s in sorted(set(sv)):
        te=(sv==s);tr=~te
        if te.sum()<10 or len(set(yv[te]))<2 or yv[tr].sum()<3 or (yv[tr]==0).sum()<3: continue
        for nm,X,hi in [("pangenome_PGFam",P[m],True),("mechanism_family",Fmat[m],False)]:
            mm=fe(X[tr],yv[tr],X[te],yv[te],hi)
            res.append(dict(drug=d,held_serovar=s,rep=nm,n_te=int(te.sum()),n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mm.items()}))
    print(f"{d} done",flush=True)
out=pd.DataFrame(res);out.to_csv(f"{RESULTS}/loso_pangenome_vs_mechanism_FULL.csv",index=False)
print("\n=== FULL external PGFam LOSO (mean over drug,serovar) ===")
print(out.groupby("rep")[["acc","f1","bacc","auc"]].mean().round(3))
piv=out.pivot_table(index=["drug","held_serovar"],columns="rep",values="f1").dropna()
dd=(piv["mechanism_family"]-piv["pangenome_PGFam"])
print(f"\nmechanism - pangenome F1: mean Δ={dd.mean():+.3f}, wins {int((dd>0).sum())}/{len(dd)} cells, Wilcoxon p={wilcoxon(dd).pvalue:.2e}")
print("wrote loso_pangenome_vs_mechanism_FULL.csv")
