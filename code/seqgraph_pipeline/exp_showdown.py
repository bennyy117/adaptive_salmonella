"""Exp J: fair matched 3-way reference showdown on IDENTICAL genomes + protocol.
mechanism_family vs pangenome_PGFam vs kmer_FracMinHash, all on the 153 genomes present in
both the k-mer and PGFam caches, same leave-one-serovar-out, same chi2 top-2000 for high-dim reps.
Resolves the C2/C3 tension (why k-mer transfers but pan-genome family-presence collapses)."""
import sys, json, pickle, warnings, numpy as np, pandas as pd
import scipy.sparse as sp
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import MaxAbsScaler, StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
from scipy.stats import friedmanchisquare
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
SC="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]

sk=pickle.load(open(f"{SC}/kmer_cache/sketches.pkl","rb"))
pg=json.load(open(f"{SC}/pgfam_cache/pgfam_ext_loso.json"))
order=sorted(set(g for g in sk if sk[g]) & set(g for g in pg if pg[g]))
ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str}); ext_lab.index=ext_lab.index.astype(str); ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str}); ext_meta.index=ext_meta.index.astype(str); ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str}); ext_det.index=ext_det.index.astype(str); ext_det=ext_det[~ext_det.index.duplicated()]
print(f"showdown on {len(order)} genomes",flush=True)

# mechanism
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fmat=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam_vocab).to_numpy().astype(float)
# pgfam presence
dfc=Counter()
for g in order:
    for pf in pg[g]: dfc[pf]+=1
pv=[k for k,c in dfc.items() if 5<=c<=0.95*len(order)]; pidx={k:i for i,k in enumerate(pv)}
Pmat=np.zeros((len(order),len(pv)),np.float32)
for r,g in enumerate(order):
    for pf in pg[g]:
        if pf in pidx: Pmat[r,pidx[pf]]=1
# kmer presence
kc=Counter()
for g in order:
    for k in sk[g]: kc[k]+=1
kv=[k for k,c in kc.items() if 5<=c<=0.95*len(order)]; kidx={k:i for i,k in enumerate(kv)}
rows=[];cols=[]
for r,g in enumerate(order):
    for k in sk[g]:
        if k in kidx: rows.append(r);cols.append(kidx[k])
Kmat=sp.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(order),len(kv)))
print(f"dims: mechanism {Fmat.shape[1]}, pgfam {Pmat.shape[1]}, kmer {Kmat.shape[1]}",flush=True)

lab=ext_lab.reindex(order); serov=ext_meta.reindex(order)["serovar"].to_numpy()
def fiteval(Xtr,ytr,Xte,yte,hi):
    if hi and Xtr.shape[1]>2000:
        sel=SelectKBest(chi2,k=2000).fit(Xtr,ytr);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
    sc=MaxAbsScaler().fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=3000,C=0.5).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
    pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)

reps={"mechanism_family":(Fmat,False),"pangenome_PGFam":(Pmat,True),"kmer_FracMinHash":(Kmat,True)}
serovars=sorted(set(serov)); res=[]
for drug in DRUGS:
    y=lab[drug];m=y.notna().to_numpy()
    if m.sum()<30: continue
    yv=y[m].astype(int).to_numpy();sv=serov[m]
    for s in serovars:
        te=(sv==s);tr=~te
        if te.sum()<6 or len(set(yv[te]))<2 or yv[tr].sum()<3 or (yv[tr]==0).sum()<3: continue
        for name,(X,hi) in reps.items():
            Xm=X[m]; Xtr,Xte=(Xm[tr],Xm[te])
            mm=fiteval(Xtr,yv[tr],Xte,yv[te],hi)
            res.append(dict(drug=drug,held_serovar=s,rep=name,n_te=int(te.sum()),n_R=int(yv[te].sum()),**{k:round(v,4) for k,v in mm.items()}))
    print(f"{drug} done",flush=True)

out=pd.DataFrame(res); out.to_csv(f"{RESULTS}/showdown_3rep_matched.csv",index=False)
print("\n=== matched LOSO (same 153 genomes) mean over (drug,serovar) ===")
print(out.groupby("rep")[["acc","f1","bacc","auc"]].mean().round(3))
piv=out.pivot_table(index=["drug","held_serovar"],columns="rep",values="f1").dropna()
print(f"\nmatched cells: {len(piv)}")
if len(piv)>=5:
    for a,b in [("mechanism_family","pangenome_PGFam"),("mechanism_family","kmer_FracMinHash"),("kmer_FracMinHash","pangenome_PGFam")]:
        from scipy.stats import wilcoxon
        d=(piv[a]-piv[b])
        print(f"{a} - {b}: mean ΔF1={d.mean():+.3f}, wins {int((d>0).sum())}/{len(d)}, wilcoxon p={wilcoxon(d).pvalue:.4f}")
    try:
        fp=friedmanchisquare(piv['mechanism_family'],piv['pangenome_PGFam'],piv['kmer_FracMinHash']).pvalue
        print(f"Friedman test (3 reps) p={fp:.4f}")
    except Exception as e: print("friedman:",e)
print("wrote showdown_3rep_matched.csv")
