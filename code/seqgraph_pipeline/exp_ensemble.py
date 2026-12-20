"""Exp K: complementarity — does mechanism + k-mer (reference-free) beat mechanism alone
cross-serovar? Same 153 genomes / LOSO. If k-mer adds orthogonal signal, the union wins."""
import sys, json, pickle, warnings, numpy as np, pandas as pd
import scipy.sparse as sp
warnings.filterwarnings("ignore")
from collections import Counter
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import MaxAbsScaler
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
from scipy.stats import wilcoxon
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
SC="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]

sk=pickle.load(open(f"{SC}/kmer_cache/sketches.pkl","rb"))
order=sorted(set(g for g in sk if sk[g]) & set(json.load(open(f"{SC}/pgfam_cache/pgfam_ext_loso.json")).keys()))
ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]

fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fmat=C.to_family_matrix(ext_det.reindex(order).fillna(0),fam_vocab).to_numpy().astype(np.float32)
kc=Counter()
for g in order:
    for k in sk[g]: kc[k]+=1
kv=[k for k,c in kc.items() if 5<=c<=0.95*len(order)];kidx={k:i for i,k in enumerate(kv)}
rows=[];cols=[]
for r,g in enumerate(order):
    for k in sk[g]:
        if k in kidx: rows.append(r);cols.append(kidx[k])
Kmat=sp.csr_matrix((np.ones(len(rows),np.float32),(rows,cols)),shape=(len(order),len(kv)))
lab=ext_lab.reindex(order);serov=ext_meta.reindex(order)["serovar"].to_numpy()

def loso_pred(getX,drug,hi):
    y=lab[drug];m=y.notna().to_numpy();yv=y[m].astype(int).to_numpy();sv=serov[m]
    out=[]
    for s in sorted(set(sv)):
        te=(sv==s);tr=~te
        if te.sum()<6 or len(set(yv[te]))<2 or yv[tr].sum()<3 or (yv[tr]==0).sum()<3: continue
        Xtr,Xte=getX(m,tr,te)
        if hi and Xtr.shape[1]>2000:
            sel=SelectKBest(chi2,k=2000).fit(Xtr,yv[tr]);Xtr,Xte=sel.transform(Xtr),sel.transform(Xte)
        scl=MaxAbsScaler().fit(Xtr);Xtr,Xte=scl.transform(Xtr),scl.transform(Xte)
        clf=LogisticRegression(class_weight="balanced",max_iter=3000,C=0.5).fit(Xtr,yv[tr])
        pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
        ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(yv[tr],(ptr>=t).astype(int),zero_division=0))
        pred=(pr>=bt).astype(int);yy=yv[te]
        out.append((drug,s,f1_score(yy,pred,zero_division=0),roc_auc_score(yy,pr) if len(set(yy))>1 else np.nan))
    return out

def getF(m,tr,te): X=Fmat[m];return X[tr],X[te]
def getK(m,tr,te): X=Kmat[m];return X[tr],X[te]
def getU(m,tr,te):
    Xf=Fmat[m];Xk=Kmat[m]
    return sp.hstack([sp.csr_matrix(Xf[tr]),Xk[tr]]).tocsr(),sp.hstack([sp.csr_matrix(Xf[te]),Xk[te]]).tocsr()

res=[]
for drug in DRUGS:
    if lab[drug].notna().sum()<30: continue
    for name,fn,hi in [("mechanism",getF,False),("kmer",getK,True),("mechanism+kmer",getU,True)]:
        for d,s,f1,auc in loso_pred(fn,drug,hi):
            res.append(dict(drug=d,held_serovar=s,rep=name,f1=round(f1,4),auc=round(auc,4)))
    print(f"{drug} done",flush=True)
out=pd.DataFrame(res);out.to_csv(f"{RESULTS}/ensemble_mechanism_kmer.csv",index=False)
print("\n=== mean F1/AUC by rep ===")
print(out.groupby("rep")[["f1","auc"]].mean().round(3))
piv=out.pivot_table(index=["drug","held_serovar"],columns="rep",values="f1").dropna()
for a,b in [("mechanism+kmer","mechanism"),("mechanism+kmer","kmer")]:
    d=(piv[a]-piv[b])
    print(f"{a} - {b}: ΔF1={d.mean():+.3f}, wins {int((d>0).sum())}/{len(d)}, wilcoxon p={wilcoxon(d).pvalue:.4f}")
print("wrote ensemble_mechanism_kmer.csv")
