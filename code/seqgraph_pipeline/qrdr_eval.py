"""Stage 3b eval: do REAL QRDR point mutations (from sequence) predict fluoroquinolone
resistance (CIP/NAL), and transfer across serovars?  Contrast with the full determinant
set, and note the accessory presence/absence matrix cannot represent QRDR at all."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,"/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad")
import canon as C, harness as H
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score
BASE=H.BASE

ext_lab=pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0); ext_lab.index=ext_lab.index.astype(str)
ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_det=pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0); ext_det.index=ext_det.index.astype(str)
ext_det=ext_det[~ext_det.index.duplicated()]
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0); ext_meta.index=ext_meta.index.astype(str)
ext_meta=ext_meta[~ext_meta.index.duplicated()]
qrdr=pd.read_csv(f"{BASE}/external/external_qrdr.csv",index_col=0); qrdr.index=qrdr.index.astype(str)
qrdr=qrdr[~qrdr.index.duplicated()]

fam=C.to_family_matrix(ext_det)
idx=ext_lab.index
qmut=qrdr.reindex(idx)[["gyrA_83_mut","gyrA_87_mut","parC_80_mut","parC_84_mut"]].fillna(0.0)
pmqr=fam.reindex(idx)[[c for c in ["qnr","oqx","aac6Ib-cr"] if c in fam.columns]].fillna(0)
famX=fam.reindex(idx).fillna(0)

FS={
 "QRDR_seq_only": qmut,
 "QRDR_seq+PMQR": pd.concat([qmut,pmqr],axis=1),
 "all_determinant_families": famX,
}

def leave_serovar(X,y,serovar):
    """Hold out each serovar in turn (train on the other 7); score only genomes that
    actually received a prediction (serovars whose test fold has >=1 R and train has
    both classes)."""
    y=np.asarray(y); sv=np.asarray(serovar)
    oof_p=np.full(len(y),-1,int); oof_pr=np.full(len(y),np.nan)
    for s in np.unique(sv):
        te=sv==s; tr=~te
        if len(np.unique(y[tr]))<2 or len(np.unique(y[te]))<2: continue   # need both classes
        sc=StandardScaler(with_mean=False).fit(X[tr]); Xtr,Xte=sc.transform(X[tr]),sc.transform(X[te])
        skf=StratifiedKFold(5,shuffle=True,random_state=0); o=np.zeros(tr.sum())
        for a,b in skf.split(Xtr,y[tr]):
            m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr[a],y[tr][a]); o[b]=m.predict_proba(Xtr[b])[:,1]
        t=max(np.unique(np.quantile(o,np.linspace(.05,.95,40))),key=lambda z:f1_score(y[tr],(o>=z).astype(int),zero_division=0))
        clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,y[tr])
        pr=clf.predict_proba(Xte)[:,1]; oof_pr[te]=pr; oof_p[te]=(pr>=t).astype(int)
    scored=oof_p>=0
    return H.clin_metrics(y[scored],oof_p[scored],oof_pr[scored]) | {"n_scored":int(scored.sum())}

rows=[]
for drug in ["CIP","NAL"]:
    y=ext_lab[drug].reindex(idx); m=y.notna().to_numpy(); yv=y[m].astype(int).to_numpy()
    sv=ext_meta.reindex(idx)["serovar"].to_numpy()[m]
    for name,Xdf in FS.items():
        X=Xdf.to_numpy().astype(float)[m]
        rnd=H.eval_random(X,yv,"sparse")
        ls=leave_serovar(X,yv,sv)
        rows.append(dict(drug=drug,features=name,n_R=int(yv.sum()),n=len(yv),
            cv_f1=rnd["f1"][0],cv_auc=rnd.get("auc",(np.nan,))[0],cv_bacc=rnd["bacc"][0],cv_vme=rnd["vme"][0],
            lso_f1=ls["f1"],lso_auc=ls.get("auc",np.nan),lso_bacc=ls["bacc"],lso_vme=ls["vme"],lso_me=ls["me"]))
        print(f"{drug} {name:26s} CV_AUC={rnd.get('auc',(np.nan,))[0]:.3f} CV_F1={rnd['f1'][0]:.3f} | LSO_AUC={ls.get('auc',np.nan):.3f} LSO_F1={ls['f1']:.3f} VME={ls['vme']:.3f}",flush=True)

out=pd.DataFrame(rows); out.to_csv(f"{BASE}/qrdr_fluoroquinolone.csv",index=False)
print("\nwrote qrdr_fluoroquinolone.csv")
