"""NEW GAP — Co-resistance structure & its use for transportable prediction.
Both this thesis and You et al. predict each drug INDEPENDENTLY. But AMR determinants co-travel
(integrons/plasmids) -> cross-drug resistance is structured. Questions:
 (1) drug x drug co-resistance (phi); is the STRUCTURE stable across serovars (does it transfer)?
 (2) which determinant families co-occur (cassettes)?
 (3) does a classifier CHAIN (use other drugs' predicted resistance as features) beat INDEPENDENT
     per-drug models cross-serovar LOSO, especially for hard drugs (FIS/CHL/NAL)?"""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score, roc_auc_score
from scipy.stats import wilcoxon
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]

ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam_vocab=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
F=C.to_family_matrix(ext_det.reindex(ext_lab.index).fillna(0),fam_vocab)
serov=ext_meta.reindex(ext_lab.index)["serovar"].to_numpy()

# ---- (1) drug x drug co-resistance (phi = correlation of binary R) ----
L=ext_lab[DRUGS].astype(float)
phi=pd.DataFrame(index=DRUGS,columns=DRUGS,dtype=float)
for a in DRUGS:
    for b in DRUGS:
        if a==b: phi.loc[a,b]=1.0; continue
        d=L[[a,b]].dropna()
        if len(d)>30 and d[a].std()>0 and d[b].std()>0: phi.loc[a,b]=np.corrcoef(d[a],d[b])[0,1]
phi.to_csv(f"{RESULTS}/coresistance_phi.csv")
print("=== drug x drug co-resistance (phi) ===")
print(phi.round(2).to_string())

# structure stability across serovars: corr of per-serovar phi matrices vs overall
def phimat(idx):
    sub=L.loc[idx]; m=pd.DataFrame(index=DRUGS,columns=DRUGS,dtype=float)
    for a in DRUGS:
        for b in DRUGS:
            if a==b: m.loc[a,b]=1.0; continue
            d=sub[[a,b]].dropna()
            if len(d)>15 and d[a].std()>0 and d[b].std()>0: m.loc[a,b]=np.corrcoef(d[a],d[b])[0,1]
    return m
tri=np.triu_indices(len(DRUGS),1)
base=phi.to_numpy().astype(float)[tri]
stab=[]
for s in sorted(set(serov)):
    idx=ext_lab.index[serov==s]; m=phimat(idx).to_numpy().astype(float)[tri]
    ok=~np.isnan(base)&~np.isnan(m)
    if ok.sum()>=8: stab.append((s,round(np.corrcoef(base[ok],m[ok])[0,1],3)))
print("\n=== co-resistance structure stability across serovars (corr vs overall phi) ===")
print(dict(stab))

# ---- (2) determinant co-occurrence clusters (families that travel together) ----
Fb=F.to_numpy().astype(float); pres=Fb.mean(0)
keep=[i for i in range(len(fam_vocab)) if 0.02<pres[i]<0.98]
cor=np.corrcoef(Fb[:,keep].T)
fams=[fam_vocab[i] for i in keep]
pairs=[]
for i in range(len(fams)):
    for j in range(i+1,len(fams)):
        if cor[i,j]>0.6: pairs.append((fams[i],fams[j],round(cor[i,j],2)))
pairs.sort(key=lambda x:-x[2])
print("\n=== top co-occurring determinant families (r>0.6 = likely same cassette) ===")
for p in pairs[:15]: print("  ",p)
pd.DataFrame(pairs,columns=["famA","famB","r"]).to_csv(f"{RESULTS}/determinant_cooccurrence.csv",index=False)

# ---- (3) classifier chain vs independent, cross-serovar LOSO ----
Xfam=F.to_numpy().astype(float)
def loso_indep_proba(drug):
    """OOF-by-serovar predicted proba for a drug (independent model)."""
    y=ext_lab[drug];m=y.notna().to_numpy();proba=np.full(len(y),np.nan)
    for s in sorted(set(serov)):
        te=(serov==s)&m; tr=(serov!=s)&m
        if te.sum()<8 or yv_ok(y,tr)==False: continue
        yv=y[tr].astype(int).to_numpy()
        sc=StandardScaler(with_mean=False).fit(Xfam[tr]);A,B=sc.transform(Xfam[tr]),sc.transform(Xfam[te])
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yv);proba[np.where(te)[0]]=c.predict_proba(B)[:,1]
    return proba
def yv_ok(y,tr):
    yv=y[tr].dropna().astype(int); return yv.sum()>=3 and (yv==0).sum()>=3 and len(set(yv))>1

# stage 1: independent proba for all drugs
indep_proba={d:loso_indep_proba(d) for d in DRUGS}

def eval_mode(drug,use_chain):
    y=ext_lab[drug];m=y.notna().to_numpy()
    others=[d for d in DRUGS if d!=drug]
    f1s=[];aucs=[]
    for s in sorted(set(serov)):
        te=(serov==s)&m; tr=(serov!=s)&m
        if te.sum()<8 or not yv_ok(y,tr) or len(set(y[te].dropna().astype(int)))<2: continue
        ytr=y[tr].astype(int).to_numpy();yte=y[te].astype(int).to_numpy()
        Xtr=Xfam[tr];Xte=Xfam[te]
        if use_chain:
            # augment with other drugs' independent proba (no leak: proba from models excluding this serovar)
            Ptr=np.column_stack([np.nan_to_num(indep_proba[o][tr],nan=0.0) for o in others])
            Pte=np.column_stack([np.nan_to_num(indep_proba[o][te],nan=0.0) for o in others])
            Xtr=np.hstack([Xtr,Ptr]);Xte=np.hstack([Xte,Pte])
        sc=StandardScaler(with_mean=False).fit(Xtr);A,B=sc.transform(Xtr),sc.transform(Xte)
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,ytr);p=c.predict_proba(B)[:,1]
        ptr=c.predict_proba(A)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(ptr>=t).astype(int),zero_division=0))
        f1s.append(f1_score(yte,(p>=bt).astype(int),zero_division=0));aucs.append(roc_auc_score(yte,p))
    return np.mean(f1s) if f1s else np.nan,np.mean(aucs) if aucs else np.nan,len(f1s)

rows=[]
for d in DRUGS:
    fi,ai,n=eval_mode(d,False); fc,ac,_=eval_mode(d,True)
    rows.append(dict(drug=d,n_serovar=n,indep_F1=round(fi,3),chain_F1=round(fc,3),dF1=round(fc-fi,3),
                     indep_AUC=round(ai,3),chain_AUC=round(ac,3),dAUC=round(ac-ai,3)))
    print(f"{d}: indep F1={fi:.3f} chain F1={fc:.3f} (Δ{fc-fi:+.3f}) | AUC {ai:.3f}->{ac:.3f}",flush=True)
out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/coresistance_chain_vs_indep.csv",index=False)
d=out.dropna(subset=["dF1"])
print(f"\nchain vs indep: mean ΔF1={d.dF1.mean():+.3f}, wins {int((d.dF1>0).sum())}/{len(d)}",
      f"wilcoxon p={wilcoxon(d.chain_F1,d.indep_F1).pvalue:.3f}" if len(d)>=5 else "")
print("hard drugs (FIS/CHL/NAL/GEN):")
print(out[out.drug.isin(['FIS','CHL','NAL','GEN'])][['drug','indep_F1','chain_F1','dF1','dAUC']].to_string(index=False))
print("wrote coresistance_phi.csv, determinant_cooccurrence.csv, coresistance_chain_vs_indep.csv")
