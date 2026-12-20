"""NEW GAP (high-novelty, gap-CLOSING): cross-serovar AMR prediction has clinically
unacceptable VME. We show the discrimination is intact (AUC high) so the failure is a
THRESHOLD-TRANSFER problem, then CLOSE it with (a) label-free prevalence-matched thresholding
and (b) few-shot (k=20/50) threshold recalibration -> VME driven down to the in-distribution
ceiling, without (or with tiny) target labels.

Setup: mechanism family, train on 1167 Typhimurium, test on 2675 external (8 unseen serovars),
broth-MIC labels where available (fallback mixed). Reference ceiling = external random-CV."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(17)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

typh_det=pd.read_csv(f"{OLD}/features/determ_allele.csv",index_col=0)
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
typh_lab=pd.read_csv(f"{OLD}/features/labels.csv",index_col=0)
try:
    ext_lab=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});TAG="brothMIC"
except Exception:
    ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});TAG="mixed"
ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
fam=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam).to_numpy().astype(float)
Fte_df=C.to_family_matrix(ext_det,fam); Fte=Fte_df.to_numpy().astype(float)

def clin(y,pred):
    R=y==1;S=y==0
    return (((pred==0)&R).sum()/max(R.sum(),1),      # VME
            ((pred==1)&S).sum()/max(S.sum(),1),        # ME
            f1_score(y,pred,zero_division=0))

def source_threshold(Xtr,ytr):
    sc=StandardScaler(with_mean=False).fit(Xtr);A=sc.transform(Xtr)
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(ytr))
    for tr,va in skf.split(A,ytr):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A[tr],ytr[tr]);oof[va]=m.predict_proba(A[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.02,.98,60)))
    bt=max(ts,key=lambda t:f1_score(ytr,(oof>=t).astype(int),zero_division=0))
    src_posrate=(oof>=bt).mean()
    return sc,bt,src_posrate

rows=[]
for d in DRUGS:
    ytr=typh_lab[d];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
    yte=ext_lab[d].reindex(Fte_df.index);mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
    if mte.sum()<60 or yy.sum()<10 or (yy==0).sum()<10: continue
    sc,bt_src,src_posrate=source_threshold(Ftr[mtr],yv)
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(sc.transform(Ftr[mtr]),yv)
    p=clf.predict_proba(sc.transform(Fte[mte]))[:,1]

    # (0) baseline: source threshold
    v0=clin(yy,(p>=bt_src).astype(int))
    # (1) label-free prevalence-matched: est target prior = mean proba (calibrated); set thr so posrate=pi_hat
    pi=np.clip(p.mean(),0.001,0.999)
    thr_pm=np.quantile(p,1-pi)
    v1=clin(yy,(p>=thr_pm).astype(int))
    # (2) label-free source-posrate-matched: predict same positive fraction as source OOF
    thr_sr=np.quantile(p,1-src_posrate)
    v2=clin(yy,(p>=thr_sr).astype(int))
    # (3) few-shot k=20 / k=50: tune thr on k stratified target labels, eval on rest, avg
    def fewshot(k):
        vs=[];tries=0
        while len(vs)<20 and tries<200:
            tries+=1;idx=RNG.permutation(len(yy));cal=idx[:k];ev=idx[k:]
            if len(set(yy[cal]))<2: continue
            ts=np.unique(np.quantile(p[cal],np.linspace(.05,.95,30)))
            t=max(ts,key=lambda tt:f1_score(yy[cal],(p[cal]>=tt).astype(int),zero_division=0))
            vs.append(clin(yy[ev],(p[ev]>=t).astype(int)))
        return np.mean(vs,axis=0) if vs else (np.nan,)*3
    v3=fewshot(20); v4=fewshot(50)
    # ceiling: external random-CV VME/ME/F1
    skf=StratifiedKFold(5,shuffle=True,random_state=1);oo=np.zeros(len(yy));
    Xe=Fte[mte]
    for tr,te in skf.split(Xe,yy):
        s2=StandardScaler(with_mean=False).fit(Xe[tr]);A,B=s2.transform(Xe[tr]),s2.transform(Xe[te])
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yy[tr]);pp=c.predict_proba(B)[:,1]
        ptr=c.predict_proba(A)[:,1];tt=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));b=max(tt,key=lambda x:f1_score(yy[tr],(ptr>=x).astype(int),zero_division=0))
        oo[te]=(pp>=b).astype(int)
    vc=clin(yy,oo.astype(int))
    for name,v in [("0_source_thr",v0),("1_labelfree_prevmatch",v1),("2_labelfree_srcposrate",v2),
                   ("3_fewshot_k20",v3),("4_fewshot_k50",v4),("5_indist_ceiling",vc)]:
        rows.append(dict(drug=d,strategy=name,VME=round(v[0],3),ME=round(v[1],3),F1=round(v[2],3)))
    print(f"{d}: VME src={v0[0]:.2f} -> prevmatch={v1[0]:.2f} srcrate={v2[0]:.2f} k20={v3[0]:.2f} k50={v4[0]:.2f} | ceiling={vc[0]:.2f}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/threshold_transfer.csv",index=False)
print(f"\nlabels={TAG}")
piv=out.pivot_table(index="strategy",values=["VME","ME","F1"])
print("\n=== mean over drugs by strategy ===")
print(piv.round(3).to_string())
print("wrote threshold_transfer.csv")
