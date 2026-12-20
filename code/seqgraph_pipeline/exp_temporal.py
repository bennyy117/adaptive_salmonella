"""Exp O: temporal generalization (novel robustness axis). Does a model trained on OLDER
isolates predict NEWER ones (and vice versa)? Within external, mechanism-family features,
split by collection year 2015. Compare future-prediction / past-prediction vs random-CV (same n).
Stable => temporally robust; degraded => temporal drift."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(2)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]; CUT=2015

ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
F=C.to_family_matrix(ext_det.reindex(ext_lab.index).fillna(0),fam_vocab).to_numpy().astype(float)
yr=pd.to_numeric(ext_meta.reindex(ext_lab.index)["year"],errors="coerce").to_numpy()

def evl(Xtr,ytr,Xte,yte):
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,ytr)
    pr=clf.predict_proba(Xte)[:,1];ptr=clf.predict_proba(Xtr)[:,1]
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
    pred=(pr>=bt).astype(int);R=yte==1;S=yte==0
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan,
                vme=((pred==0)&R).sum()/max(R.sum(),1))

def randomcv(X,y):
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(y));oofp=np.zeros(len(y))
    for tr,te in skf.split(X,y):
        sc=StandardScaler(with_mean=False).fit(X[tr]);A,B=sc.transform(X[tr]),sc.transform(X[te])
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,y[tr]);p=c.predict_proba(B)[:,1]
        ptr=c.predict_proba(A)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(y[tr],(ptr>=t).astype(int),zero_division=0))
        oof[te]=(p>=bt).astype(int);oofp[te]=p
    R=y==1
    return dict(acc=accuracy_score(y,oof),f1=f1_score(y,oof,zero_division=0),
                bacc=balanced_accuracy_score(y,oof),auc=roc_auc_score(y,oofp) if len(set(y))>1 else np.nan,
                vme=((oof==0)&R).sum()/max(R.sum(),1))

rows=[]
for d in DRUGS:
    y=ext_lab[d];m=y.notna().to_numpy()&~np.isnan(yr)
    yv=y[m].astype(int).to_numpy();Xm=F[m];yy=yr[m]
    old=yy<=CUT;new=yy>CUT
    if old.sum()<50 or new.sum()<30: continue
    def okcls(mask): return len(set(yv[mask]))>1 and yv[mask].sum()>=3 and (yv[mask]==0).sum()>=3
    r={}
    if okcls(old)&okcls(new):
        f=evl(Xm[old],yv[old],Xm[new],yv[new])   # train old -> predict future
        p=evl(Xm[new],yv[new],Xm[old],yv[old])   # train new -> predict past
        r["future"]=f; r["past"]=p
    if okcls(np.ones(len(yv),bool)): r["random_cv"]=randomcv(Xm,yv)
    for mode,mm in r.items():
        rows.append(dict(drug=d,mode=mode,n_old=int(old.sum()),n_new=int(new.sum()),**{k:round(v,4) for k,v in mm.items()}))
    if "future" in r and "random_cv" in r:
        print(f"{d}: future F1={r['future']['f1']:.3f} AUC={r['future']['auc']:.3f} | random F1={r['random_cv']['f1']:.3f} AUC={r['random_cv']['auc']:.3f}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/temporal_generalization.csv",index=False)
print("\n=== mean by mode ===")
print(out.groupby("mode")[["acc","f1","bacc","auc","vme"]].mean().round(3))
piv=out.pivot_table(index="drug",columns="mode",values="auc")
if {"future","random_cv"}.issubset(piv.columns):
    d=(piv["random_cv"]-piv["future"]).dropna()
    print(f"\nAUC drop (random - future): mean {d.mean():+.3f} over {len(d)} drugs")
print("wrote temporal_generalization.csv")
