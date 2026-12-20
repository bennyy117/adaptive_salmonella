"""Exp P: FIS (sulfonamide) deep dive -- why is it the consistent Achilles heel across every
experiment? Test hypotheses: (H1) sul gene detection/concordance is poor; (H2) in-distribution
is fine but cross-serovar/threshold fails; (H3) label noise (method). Reports sul<->FIS
concordance overall/per-serovar, rule vs ML, random-CV vs LOSO."""
import sys, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, roc_auc_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"

ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fdf=C.to_family_matrix(ext_det.reindex(ext_lab.index).fillna(0),fam_vocab)
sul=Fdf["sul"].to_numpy().astype(bool) if "sul" in Fdf.columns else np.zeros(len(Fdf),bool)
serov=ext_meta.reindex(ext_lab.index)["serovar"].to_numpy()

# --- H1: sul <-> FIS concordance (mixed + brothMIC) ---
def concord(y,carrier,tag):
    m=~np.isnan(y);yv=y[m].astype(int);c=carrier[m]
    R=yv==1;S=yv==0
    sens=(c&R).sum()/max(R.sum(),1)   # frac FIS-R carrying sul
    ppv=(c&R).sum()/max(c.sum(),1)     # frac sul-carriers that are FIS-R
    spec=((~c)&S).sum()/max(S.sum(),1)
    return dict(scope=tag,n=int(m.sum()),n_R=int(R.sum()),sul_in_R=round(sens,3),
                FISR_in_sulcarrier=round(ppv,3),noSul_in_S=round(spec,3))
rows=[]
rows.append(concord(ext_lab["FIS"].to_numpy(),sul,"external_mixed"))
try:
    bm=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});bm.index=bm.index.astype(str)
    yb=bm["FIS"].reindex(ext_lab.index).to_numpy()
    rows.append(concord(yb,sul,"external_brothMIC"))
except Exception as e: print("no brothMIC:",e)
print("=== H1: sul<->FIS concordance ===")
print(pd.DataFrame(rows).to_string(index=False),flush=True)

# per-serovar concordance (mixed)
y=ext_lab["FIS"].to_numpy();srows=[]
for s in sorted(set(serov)):
    i=(serov==s)&~np.isnan(y)
    if i.sum()<20: continue
    yy=y[i].astype(int);c=sul[i];R=yy==1
    srows.append(dict(serovar=s,n=int(i.sum()),FIS_R_rate=round(yy.mean(),3),
                      sul_in_R=round((c&R).sum()/max(R.sum(),1),3),
                      FISR_in_sul=round((c&R).sum()/max(c.sum(),1),3)))
print("\n=== per-serovar sul<->FIS (mixed labels) ===")
print(pd.DataFrame(srows).to_string(index=False))
pd.DataFrame(srows).to_csv(f"{RESULTS}/fis_serovar_concordance.csv",index=False)

# --- H2: in-distribution (random CV) vs LOSO, ML vs rule ---
F=Fdf.to_numpy().astype(float)
def randcv(X,y):
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(y));oofp=np.zeros(len(y))
    for tr,te in skf.split(X,y):
        sc=StandardScaler(with_mean=False).fit(X[tr]);A,B=sc.transform(X[tr]),sc.transform(X[te])
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,y[tr]);oofp[te]=c.predict_proba(B)[:,1]
        ptr=c.predict_proba(A)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(y[tr],(ptr>=t).astype(int),zero_division=0));oof[te]=(oofp[te]>=bt).astype(int)
    return f1_score(y,oof,zero_division=0),roc_auc_score(y,oofp)
m=~np.isnan(y);yv=y[m].astype(int);Xm=F[m];sm=serov[m];cm=sul[m]
f1r,aucr=randcv(Xm,yv)
# rule: sul present -> R
rule_f1=f1_score(yv,cm.astype(int),zero_division=0)
# LOSO mean
los=[]
for s in sorted(set(sm)):
    te=sm==s;tr=~te
    if te.sum()<10 or len(set(yv[te]))<2 or yv[tr].sum()<3: continue
    sc=StandardScaler(with_mean=False).fit(Xm[tr]);A,B=sc.transform(Xm[tr]),sc.transform(Xm[te])
    c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yv[tr]);p=c.predict_proba(B)[:,1]
    ptr=c.predict_proba(A)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(yv[tr],(ptr>=t).astype(int),zero_division=0))
    los.append(f1_score(yv[te],(p>=bt).astype(int),zero_division=0))
print(f"\n=== H2: FIS ML random-CV F1={f1r:.3f} AUC={aucr:.3f} | LOSO F1={np.mean(los):.3f} | rule(sul) F1={rule_f1:.3f} ===")
pd.DataFrame([dict(random_cv_f1=round(f1r,3),random_cv_auc=round(aucr,3),loso_f1=round(np.mean(los),3),rule_sul_f1=round(rule_f1,3))]).to_csv(f"{RESULTS}/fis_diagnosis.csv",index=False)
print("wrote fis_serovar_concordance.csv, fis_diagnosis.csv")
