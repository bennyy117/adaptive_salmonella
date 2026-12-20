"""Per-serovar transfer breakdown: train family_multihot on Typhimurium, predict each
external serovar. Reports F1/balanced-acc/accuracy per serovar + overall, for direct
comparison to the paper's within-serovar '~95% accuracy'."""
import sys, numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, balanced_accuracy_score, accuracy_score, roc_auc_score
sys.path.insert(0,"/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad")
import canon as C, harness as H
BASE=H.BASE
typh_det=pd.read_csv(f"{BASE}/features/determ_allele.csv",index_col=0)
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab); Fte=C.to_family_matrix(ext_det,fam_vocab)
typh_lab=pd.read_csv(f"{BASE}/features/labels.csv",index_col=0)
ext_lab =pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0)
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]
Xtr_all=Ftr[fam_vocab].to_numpy().astype(float); Xte_all=Fte[fam_vocab].to_numpy().astype(float)
rows=[]; overall=[]
for drug in DRUGS:
    ytr=typh_lab[drug]; mtr=ytr.notna().to_numpy(); yv=ytr[mtr].astype(int).to_numpy()
    Xtr=Xtr_all[mtr]
    sc=StandardScaler(with_mean=False).fit(Xtr); Xtr2=sc.transform(Xtr)
    skf=StratifiedKFold(5,shuffle=True,random_state=0); oof=np.zeros(len(yv))
    for tr,va in skf.split(Xtr2,yv):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2[tr],yv[tr]); oof[va]=m.predict_proba(Xtr2[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.05,.95,40))); bt=max(ts,key=lambda t:f1_score(yv,(oof>=t).astype(int),zero_division=0))
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2,yv)
    yte=ext_lab[drug]; mte=yte.notna().to_numpy()
    pr=clf.predict_proba(sc.transform(Xte_all[mte]))[:,1]; pred=(pr>=bt).astype(int)
    yy=yte[mte].astype(int).to_numpy(); sv=ext_meta["serovar"].to_numpy()[mte]
    # overall
    overall.append(dict(drug=drug,n=len(yy),n_R=int(yy.sum()),acc=accuracy_score(yy,pred),
                        f1=f1_score(yy,pred,zero_division=0),bacc=balanced_accuracy_score(yy,pred),
                        auc=roc_auc_score(yy,pr) if len(set(yy))>1 else np.nan))
    for s in sorted(set(sv)):
        i=sv==s
        if i.sum()<10 or len(set(yy[i]))<2:
            acc=accuracy_score(yy[i],pred[i]); rows.append(dict(drug=drug,serovar=s,n=int(i.sum()),n_R=int(yy[i].sum()),acc=acc,f1=np.nan,bacc=np.nan)); continue
        rows.append(dict(drug=drug,serovar=s,n=int(i.sum()),n_R=int(yy[i].sum()),
                         acc=accuracy_score(yy[i],pred[i]),f1=f1_score(yy[i],pred[i],zero_division=0),
                         bacc=balanced_accuracy_score(yy[i],pred[i])))
ov=pd.DataFrame(overall); pd.DataFrame(rows).to_csv(f"{BASE}/serovar_breakdown.csv",index=False)
ov.to_csv(f"{BASE}/transfer_overall.csv",index=False)
print("=== OVERALL Typh->external transfer (family features) ===")
print(ov.round(3).to_string(index=False))
print(f"\nMEAN over 7 drugs: acc={ov.acc.mean():.3f}  F1={ov.f1.mean():.3f}  bacc={ov.bacc.mean():.3f}  auc={ov.auc.mean():.3f}")
print("\n=== per-serovar accuracy (family features), pivot ===")
pv=pd.DataFrame(rows).pivot_table(index="serovar",columns="drug",values="acc")
print(pv.round(3).to_string())
print("\nmean per-serovar acc:", pv.mean(axis=1).round(3).to_dict())
