"""NEW GAP: the 'dark matter' of AMR. Under gold-standard broth-MIC labels, quantify resistance
NOT explained by known determinants, then test whether the UNEXPLAINED resistance still carries a
genomic signal (novel mechanism / co-carriage) or is noise.

Per drug:
 (1) determinant-catalog sensitivity = frac(R genomes carrying >=1 known-causal determinant).
 (2) unexplained-R = R & determinant-negative; break down by serovar.
 (3) KEY test: among determinant-NEGATIVE genomes, predict R vs S using OTHER (non-causal)
     determinant families (5x5 CV AUC). AUC>0.5 => unexplained R has genomic signal (co-carried
     markers / candidate novel); AUC~0.5 => noise/label. Permutation null for significance."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(31)
CORE=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mic=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});meta.index=meta.index.astype(str);meta=meta[~meta.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fdf=C.to_family_matrix(ext_det,fam); serov=meta.reindex(Fdf.index)["serovar"]

def causal_carrier(drug):
    cols=[f for f in C.FAM_DRUG.get(drug,[]) if f in Fdf.columns]
    if not cols: return pd.Series(False,index=Fdf.index)
    return (Fdf[cols].sum(axis=1)>0)

rows=[]; sv_rows=[]
for d in CORE:
    y=mic[d].reindex(Fdf.index); m=y.notna(); yv=y[m].astype(int)
    carr=causal_carrier(d)[m]
    R=yv==1; S=yv==0
    n_R=int(R.sum())
    sens=float((carr&R).sum()/max(n_R,1))       # catalog sensitivity (explained fraction)
    unexpl=(R&~carr)                             # unexplained R
    ppv=float((carr&R).sum()/max(carr.sum(),1))
    # (3) dark-matter residual signal: among determinant-NEGATIVE genomes, predict R vs S with OTHER families
    neg=~carr
    ynr=yv[neg]
    other=[f for f in fam if f not in set(C.FAM_DRUG.get(d,[]))]
    Xn=Fdf.loc[m].loc[neg,other].to_numpy().astype(float)
    auc=np.nan; auc_p=np.nan
    if ynr.sum()>=10 and (ynr==0).sum()>=10:
        skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(ynr))
        yy=ynr.to_numpy()
        for tr,te in skf.split(Xn,yy):
            sc=StandardScaler(with_mean=False).fit(Xn[tr]);A,B=sc.transform(Xn[tr]),sc.transform(Xn[te])
            c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yy[tr]);oof[te]=c.predict_proba(B)[:,1]
        auc=roc_auc_score(yy,oof)
        # permutation null
        null=[]
        for _ in range(200):
            yp=RNG.permutation(yy);oo=np.zeros(len(yp))
            for tr,te in skf.split(Xn,yp):
                sc=StandardScaler(with_mean=False).fit(Xn[tr]);A,B=sc.transform(Xn[tr]),sc.transform(Xn[te])
                c=LogisticRegression(class_weight="balanced",max_iter=1000).fit(A,yp[tr]);oo[te]=c.predict_proba(B)[:,1]
            null.append(roc_auc_score(yp,oo))
        auc_p=float((np.array(null)>=auc).mean())
    rows.append(dict(drug=d,n_R=n_R,catalog_sens=round(sens,3),catalog_ppv=round(ppv,3),
                     n_unexplained_R=int(unexpl.sum()),
                     n_detneg=int(neg.sum()),detneg_R=int(ynr.sum()),
                     residual_AUC=round(auc,3) if auc==auc else np.nan,
                     residual_perm_p=round(auc_p,3) if auc_p==auc_p else np.nan))
    print(f"{d}: sens={sens:.2f} unexplR={int(unexpl.sum())}/{n_R} | det-neg residual AUC={auc if auc!=auc else round(auc,3)} p={auc_p}",flush=True)
    # per-serovar unexplained
    for s in sorted(serov[m].dropna().unique()):
        i=(serov[m]==s).to_numpy()
        rr=int((R.to_numpy()&i).sum()); ue=int((unexpl.to_numpy()&i).sum())
        if rr>=3: sv_rows.append(dict(drug=d,serovar=s,n_R=rr,unexplained=ue,frac_unexplained=round(ue/rr,3)))

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/darkmatter_summary.csv",index=False)
pd.DataFrame(sv_rows).to_csv(f"{RESULTS}/darkmatter_serovar.csv",index=False)
print("\n=== AMR dark matter (broth-MIC) ===")
print(out.to_string(index=False))
print(f"\nMean catalog sensitivity (explained fraction) = {out.catalog_sens.mean():.3f}")
print("Drugs where UNEXPLAINED R still has genomic signal (residual AUC>0.6 & p<0.05):")
sig=out[(out.residual_AUC>0.6)&(out.residual_perm_p<0.05)]
print(sig[["drug","n_unexplained_R","residual_AUC","residual_perm_p"]].to_string(index=False) if len(sig) else "  (none)")
print("wrote darkmatter_summary.csv, darkmatter_serovar.csv")
