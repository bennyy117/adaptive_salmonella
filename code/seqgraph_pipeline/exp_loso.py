"""Exp B (C7): per-serovar transfer breakdown with bootstrap CI + prevalence de-biasing.
Train family_multihot on Typhimurium, predict each external serovar. Report
sensitivity(=1-VME)/specificity(=1-ME) [prevalence-independent] with CI, and PPV/NPV
re-computed at a fixed clinical prevalence to counter BV-BRC sampling bias."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD)
import canon as C, harness as H
BASE=H.BASE; RESULTS="/Users/nloan/Downloads/salmonella/results"
RNG=np.random.RandomState(11); DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]
PREV=0.10  # assumed clinical prevalence for de-biased PPV/NPV

typh_det=pd.read_csv(f"{BASE}/features/determ_allele.csv",index_col=0)
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0)
typh_lab=pd.read_csv(f"{BASE}/features/labels.csv",index_col=0)
ext_lab =pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0)
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab);Fte=C.to_family_matrix(ext_det,fam_vocab)
Xtr=Ftr[fam_vocab].to_numpy().astype(float);Xte=Fte[fam_vocab].to_numpy().astype(float)

def train_pred(Xtr,ytr,Xte):
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr2,Xte2=sc.transform(Xtr),sc.transform(Xte)
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(ytr))
    for tr,va in skf.split(Xtr2,ytr):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2[tr],ytr[tr]);oof[va]=m.predict_proba(Xtr2[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(oof>=t).astype(int),zero_division=0))
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2,ytr)
    pr=clf.predict_proba(Xte2)[:,1];return pr,(pr>=bt).astype(int)

def sens_spec(y,pred):
    R=y==1;S=y==0
    sens=((pred==1)&R).sum()/max(R.sum(),1); spec=((pred==0)&S).sum()/max(S.sum(),1)
    return sens,spec
def ppv_npv(sens,spec,prev):
    tp=sens*prev; fp=(1-spec)*(1-prev); fn=(1-sens)*prev; tn=spec*(1-prev)
    ppv=tp/max(tp+fp,1e-9); npv=tn/max(tn+fn,1e-9); return ppv,npv

rows=[]
for drug in DRUGS:
    ytr=typh_lab[drug];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
    yte=ext_lab[drug];mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
    pr,pred=train_pred(Xtr[mtr],yv,Xte[mte])
    sv=ext_meta["serovar"].to_numpy()[mte]
    for s in sorted(set(sv))+["__ALL__"]:
        i=np.ones(len(yy),bool) if s=="__ALL__" else (sv==s)
        yi,pi,pri=yy[i],pred[i],pr[i]
        if i.sum()<10 or len(set(yi))<2:
            rows.append(dict(drug=drug,serovar=s,n=int(i.sum()),n_R=int(yi.sum()),
                             acc=round(accuracy_score(yi,pi),4),sens=np.nan,spec=np.nan,
                             auc=np.nan,ppv_prev10=np.nan,npv_prev10=np.nan));continue
        sens,spec=sens_spec(yi,pi)
        # bootstrap CI for sens/spec
        N=len(yi);bs=[];bp=[]
        for _ in range(1000):
            idx=RNG.randint(0,N,N);se,sp=sens_spec(yi[idx],pi[idx]);bs.append(se);bp.append(sp)
        ppv,npv=ppv_npv(sens,spec,PREV)
        rows.append(dict(drug=drug,serovar=s,n=int(i.sum()),n_R=int(yi.sum()),
                         acc=round(accuracy_score(yi,pi),4),
                         sens=round(sens,4),sens_lo=round(np.percentile(bs,2.5),4),sens_hi=round(np.percentile(bs,97.5),4),
                         spec=round(spec,4),spec_lo=round(np.percentile(bp,2.5),4),spec_hi=round(np.percentile(bp,97.5),4),
                         auc=round(roc_auc_score(yi,pri),4) if len(set(yi))>1 else np.nan,
                         ppv_prev10=round(ppv,4),npv_prev10=round(npv,4)))
    print(f"{drug} done",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/transfer_loso_prevalence.csv",index=False)
allrows=out[out.serovar=="__ALL__"]
print("\n=== overall per drug (sens/spec + PPV@10% prev) ===")
print(allrows[["drug","n","n_R","acc","sens","spec","auc","ppv_prev10","npv_prev10"]].to_string(index=False))
print(f"\nMEAN sens={allrows.sens.mean():.3f} spec={allrows.spec.mean():.3f} PPV@10%={allrows.ppv_prev10.mean():.3f}")
print("wrote transfer_loso_prevalence.csv")
