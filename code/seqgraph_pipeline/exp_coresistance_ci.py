"""Consolidate the co-resistance chain with CLEAN broth-MIC labels + statistics.
Cross-serovar LOSO. Target outcome = broth-MIC (gold standard, 7 core drugs). Co-resistance
features = other drugs' predicted resistance proba (helper models on the full/mixed panel, LOSO,
no leak). Compare independent vs chain per (serovar,drug) cell; Wilcoxon across cells + per-drug.
Clinical framing: use the full (quick) AST panel as covariates to sharpen a hard drug's MIC call."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score
from scipy.stats import wilcoxon
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
ALL=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]
CORE=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]   # broth-MIC available

ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mixed=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});mixed.index=mixed.index.astype(str);mixed=mixed[~mixed.index.duplicated()]
mic=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});meta.index=meta.index.astype(str);meta=meta[~meta.index.duplicated()]
idx=ext_det.index
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
X=C.to_family_matrix(ext_det,fam).to_numpy().astype(float)
serov=meta.reindex(idx)["serovar"].to_numpy()
mixed=mixed.reindex(idx); mic=mic.reindex(idx)

def okcls(y):
    yv=pd.Series(y).dropna().astype(int); return yv.sum()>=3 and (yv==0).sum()>=3 and len(set(yv))>1

# helper independent proba (mixed labels), LOSO by serovar, for all drugs -> features
def helper_proba(drug):
    y=mixed[drug].to_numpy();m=~pd.isna(y);pr=np.full(len(y),np.nan)
    for s in sorted(set(serov)):
        te=(serov==s)&m; tr=(serov!=s)&m
        if te.sum()<5 or not okcls(y[tr]): continue
        yv=y[tr].astype(int)
        sc=StandardScaler(with_mean=False).fit(X[tr]);A,B=sc.transform(X[tr]),sc.transform(X[te])
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yv);pr[np.where(te)[0]]=c.predict_proba(B)[:,1]
    return pr
H={d:helper_proba(d) for d in ALL}
print("helper probas built",flush=True)

def tune(p,y):
    ts=np.unique(np.quantile(p,np.linspace(.05,.95,40)));return max(ts,key=lambda t:f1_score(y,(p>=t).astype(int),zero_division=0))
def vf(y,pred):
    R=y==1;return (((pred==0)&R).sum()/max(R.sum(),1), f1_score(y,pred,zero_division=0))

cells=[]
for d in CORE:
    others=[o for o in ALL if o!=d]
    y=mic[d].to_numpy();m=~pd.isna(y)
    for s in sorted(set(serov)):
        te=(serov==s)&m; tr=(serov!=s)&m
        if te.sum()<8 or not okcls(y[tr]) or not okcls(y[te]): continue
        ytr=y[tr].astype(int);yte=y[te].astype(int)
        # independent
        sc=StandardScaler(with_mean=False).fit(X[tr]);A,B=sc.transform(X[tr]),sc.transform(X[te])
        ci=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,ytr)
        pi_tr=ci.predict_proba(A)[:,1];pi_te=ci.predict_proba(B)[:,1];ti=tune(pi_tr,ytr)
        vme_i,f1_i=vf(yte,(pi_te>=ti).astype(int))
        # chain: mechanism + helper proba of others
        Ptr=np.column_stack([np.nan_to_num(H[o][tr],nan=0.0) for o in others])
        Pte=np.column_stack([np.nan_to_num(H[o][te],nan=0.0) for o in others])
        Xtr2=np.hstack([X[tr],Ptr]);Xte2=np.hstack([X[te],Pte])
        sc2=StandardScaler(with_mean=False).fit(Xtr2);A2,B2=sc2.transform(Xtr2),sc2.transform(Xte2)
        cc=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A2,ytr)
        pc_tr=cc.predict_proba(A2)[:,1];pc_te=cc.predict_proba(B2)[:,1];tc=tune(pc_tr,ytr)
        vme_c,f1_c=vf(yte,(pc_te>=tc).astype(int))
        cells.append(dict(drug=d,serovar=s,n_te=int(te.sum()),n_R=int(yte.sum()),
                          F1_indep=round(f1_i,3),F1_chain=round(f1_c,3),dF1=round(f1_c-f1_i,3),
                          VME_indep=round(vme_i,3),VME_chain=round(vme_c,3),dVME=round(vme_c-vme_i,3)))
    print(f"{d} done",flush=True)

cd=pd.DataFrame(cells);cd.to_csv(f"{RESULTS}/coresistance_chain_ci.csv",index=False)
print("\n=== per-drug mean (broth-MIC, cross-serovar LOSO) ===")
print(cd.groupby("drug").agg(cells=("serovar","count"),F1_indep=("F1_indep","mean"),
      F1_chain=("F1_chain","mean"),dF1=("dF1","mean"),VME_indep=("VME_indep","mean"),
      VME_chain=("VME_chain","mean"),dVME=("dVME","mean")).round(3).to_string())
print(f"\n=== overall across {len(cd)} (serovar,drug) cells ===")
print(f"F1: indep {cd.F1_indep.mean():.3f} -> chain {cd.F1_chain.mean():.3f} (Δ{cd.dF1.mean():+.3f}), "
      f"chain thắng {int((cd.dF1>0).sum())}/{len(cd)}, Wilcoxon p={wilcoxon(cd.F1_chain,cd.F1_indep).pvalue:.4f}")
print(f"VME: indep {cd.VME_indep.mean():.3f} -> chain {cd.VME_chain.mean():.3f} (Δ{cd.dVME.mean():+.3f}), "
      f"Wilcoxon p={wilcoxon(cd.VME_chain,cd.VME_indep).pvalue:.4f}")
print("wrote coresistance_chain_ci.csv")
