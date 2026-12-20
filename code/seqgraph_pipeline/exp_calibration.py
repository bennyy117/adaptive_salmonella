"""Exp N: cross-serovar CALIBRATION of the flagship transfer model. The thesis claims
calibration as a strength vs the paper -- here we test whether probabilities stay calibrated
OUT of serovar. Per drug: Brier + ECE(10-bin) of Typh->external probabilities; then few-shot
Platt recalibration on 50 target genomes -> does ECE drop? (clinically: how portable is calibration)."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import brier_score_loss
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(4)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

typh_det=pd.read_csv(f"{OLD}/features/determ_allele.csv",index_col=0)
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
typh_lab=pd.read_csv(f"{OLD}/features/labels.csv",index_col=0)
# clean MIC labels if available else mixed
try:
    ext_lab=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});lbltag="brothMIC"
except Exception:
    ext_lab=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});lbltag="mixed"
ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab).to_numpy().astype(float)
Fte_df=C.to_family_matrix(ext_det,fam_vocab); Fte=Fte_df.to_numpy().astype(float)

def ece(y,p,bins=10):
    e=0.0;n=len(y)
    for b in range(bins):
        lo,hi=b/bins,(b+1)/bins; m=(p>=lo)&(p<hi) if b<bins-1 else (p>=lo)&(p<=hi)
        if m.sum()==0: continue
        e+=abs(p[m].mean()-y[m].mean())*m.sum()/n
    return e

rows=[]
for d in DRUGS:
    if d not in typh_lab.columns or d not in ext_lab.columns: continue
    ytr=typh_lab[d];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
    yte=ext_lab[d].reindex(Fte_df.index);mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
    if mte.sum()<60 or yy.sum()<10 or (yy==0).sum()<10: continue
    sc=StandardScaler(with_mean=False).fit(Ftr[mtr]);Xtr=sc.transform(Ftr[mtr]);Xte=sc.transform(Fte[mte])
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,yv)
    p=clf.predict_proba(Xte)[:,1]
    brier=brier_score_loss(yy,p);e0=ece(yy,p)
    # few-shot Platt: fit on 50 random target, eval on rest
    N=len(yy);gains=[];briers2=[]
    tries=0
    while len(gains)<20 and tries<200:
        tries+=1
        idx=RNG.permutation(N);cal=idx[:50];ev=idx[50:]
        if len(set(yy[cal]))<2: continue
        lr=LogisticRegression(max_iter=1000).fit(np.log(np.clip(p[cal],1e-6,1-1e-6)).reshape(-1,1)-np.log(np.clip(1-p[cal],1e-6,1-1e-6)).reshape(-1,1),yy[cal])
        z=(np.log(np.clip(p[ev],1e-6,1-1e-6))-np.log(np.clip(1-p[ev],1e-6,1-1e-6))).reshape(-1,1)
        p2=lr.predict_proba(z)[:,1]
        gains.append(e0-ece(yy[ev],p2));briers2.append(brier_score_loss(yy[ev],p2))
    eafter=round(e0-np.mean(gains),4) if gains else np.nan
    rows.append(dict(drug=d,n=int(mte.sum()),R_rate=round(yy.mean(),3),
                     brier=round(brier,4),ECE_raw=round(e0,4),
                     ECE_after_platt50=eafter,
                     brier_after_platt50=round(np.mean(briers2),4) if briers2 else np.nan))
    print(f"{d}: Brier={brier:.3f} ECE={e0:.3f} -> after 50-shot Platt ECE={eafter}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/transfer_calibration.csv",index=False)
print(f"\nlabels={lbltag}")
print(f"MEAN raw ECE={out.ECE_raw.mean():.3f}, after 50-shot Platt={out.ECE_after_platt50.mean():.3f}")
print("wrote transfer_calibration.csv")
