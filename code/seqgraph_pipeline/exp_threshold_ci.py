"""Consolidate the threshold-transfer gap with STATISTICS. Per drug: hold out 50 stratified
target labels for few-shot recalibration, bootstrap the evaluation set (2000x) -> 95% CI on
VME/F1 for source-threshold vs few-shot, paired-bootstrap Δ + p. Plus per-(serovar,drug) VME
source-vs-fewshot with Wilcoxon across cells. Broth-MIC labels."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score
from scipy.stats import wilcoxon
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(23); NB=2000
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

typh_det=pd.read_csv(f"{OLD}/features/determ_allele.csv",index_col=0)
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
typh_lab=pd.read_csv(f"{OLD}/features/labels.csv",index_col=0)
ext_lab=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});ext_lab.index=ext_lab.index.astype(str);ext_lab=ext_lab[~ext_lab.index.duplicated()]
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
fam=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam).to_numpy().astype(float)
Fte_df=C.to_family_matrix(ext_det,fam); Fte=Fte_df.to_numpy().astype(float)

def vme_f1(y,pred):
    R=y==1; return (((pred==0)&R).sum()/max(R.sum(),1), f1_score(y,pred,zero_division=0))
def tune_thr(p,y):
    ts=np.unique(np.quantile(p,np.linspace(.05,.95,40)));return max(ts,key=lambda t:f1_score(y,(p>=t).astype(int),zero_division=0))

rows=[]; cell=[]
for d in DRUGS:
    ytr=typh_lab[d];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
    yte=ext_lab[d].reindex(Fte_df.index);mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
    if mte.sum()<80 or yy.sum()<15 or (yy==0).sum()<15: continue
    sc=StandardScaler(with_mean=False).fit(Ftr[mtr]);A=sc.transform(Ftr[mtr])
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(yv))
    for tr,va in skf.split(A,yv):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A[tr],yv[tr]);oof[va]=m.predict_proba(A[va])[:,1]
    bt_src=tune_thr(oof,yv)
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,yv)
    p=clf.predict_proba(sc.transform(Fte[mte]))[:,1]; sv=ext_meta.reindex(Fte_df.index)["serovar"].to_numpy()[mte]
    # hold out 50 stratified for few-shot
    posi=np.where(yy==1)[0];negi=np.where(yy==0)[0]
    RNG.shuffle(posi);RNG.shuffle(negi)
    ncp=min(25,len(posi)//2);ncn=50-ncp
    cal=np.concatenate([posi[:ncp],negi[:ncn]]);ev=np.array([i for i in range(len(yy)) if i not in set(cal)])
    bt_fs=tune_thr(p[cal],yy[cal])
    pe,ye=p[ev],yy[ev]
    # paired bootstrap on eval set
    dv=[];df=[];v_s=[];v_f=[];f_s=[];f_f=[]
    for _ in range(NB):
        idx=RNG.randint(0,len(ye),len(ye))
        vs,fs=vme_f1(ye[idx],(pe[idx]>=bt_src).astype(int))
        vf,ff=vme_f1(ye[idx],(pe[idx]>=bt_fs).astype(int))
        v_s.append(vs);v_f.append(vf);f_s.append(fs);f_f.append(ff);dv.append(vf-vs);df.append(ff-fs)
    def ci(a):a=np.array(a);return round(np.percentile(a,2.5),3),round(np.percentile(a,97.5),3)
    pval_v=2*min((np.array(dv)>=0).mean(),(np.array(dv)<=0).mean())
    pval_f=2*min((np.array(df)>=0).mean(),(np.array(df)<=0).mean())
    rows.append(dict(drug=d,n_eval=len(ev),
        VME_src=round(np.mean(v_s),3),VME_src_CI=ci(v_s),
        VME_fewshot=round(np.mean(v_f),3),VME_fs_CI=ci(v_f),
        dVME=round(np.mean(dv),3),dVME_CI=ci(dv),p_VME=round(min(pval_v,1),4),
        F1_src=round(np.mean(f_s),3),F1_fewshot=round(np.mean(f_f),3),
        dF1=round(np.mean(df),3),dF1_CI=ci(df),p_F1=round(min(pval_f,1),4)))
    print(f"{d}: VME {np.mean(v_s):.2f}->{np.mean(v_f):.2f} (Δ{np.mean(dv):+.2f} p={min(pval_v,1):.3f}) | F1 {np.mean(f_s):.2f}->{np.mean(f_f):.2f} (Δ{np.mean(df):+.2f} p={min(pval_f,1):.3f})",flush=True)
    # per-serovar cell: source vs few-shot(30 from that serovar)
    for s in sorted(set(sv)):
        i=np.where(sv==s)[0]
        if len(i)<20 or yy[i].sum()<4 or (yy[i]==0).sum()<4: continue
        pi=np.where(yy[i]==1)[0];ni=np.where(yy[i]==0)[0];RNG.shuffle(pi);RNG.shuffle(ni)
        kc=min(15,len(pi)//2);cc=np.concatenate([i[pi[:kc]],i[ni[:min(30-kc,len(ni))]]])
        ee=np.array([x for x in i if x not in set(cc)])
        if len(ee)<8 or len(set(yy[cc]))<2: continue
        bt=tune_thr(p[cc],yy[cc])
        vs,_=vme_f1(yy[ee],(p[ee]>=bt_src).astype(int)); vf,_=vme_f1(yy[ee],(p[ee]>=bt).astype(int))
        cell.append(dict(drug=d,serovar=s,VME_src=round(vs,3),VME_fewshot=round(vf,3)))

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/threshold_transfer_ci.csv",index=False)
cd=pd.DataFrame(cell);cd.to_csv(f"{RESULTS}/threshold_transfer_cells.csv",index=False)
print("\n=== per-drug (paired bootstrap, broth-MIC) ===")
print(out[["drug","VME_src","VME_fewshot","dVME","p_VME","F1_src","F1_fewshot","dF1","p_F1"]].to_string(index=False))
sig=out[out.p_VME<0.05]
print(f"\nVME giảm có ý nghĩa (p<0.05): {len(sig)}/{len(out)} thuốc")
if len(cd)>=6:
    w=wilcoxon(cd.VME_fewshot,cd.VME_src).pvalue
    print(f"\nPer-(serovar,drug) cells: {len(cd)}, mean VME {cd.VME_src.mean():.3f}->{cd.VME_fewshot.mean():.3f}, "
          f"few-shot thắng {int((cd.VME_fewshot<cd.VME_src).sum())}/{len(cd)}, Wilcoxon p={w:.4f}")
print("wrote threshold_transfer_ci.csv, threshold_transfer_cells.csv")
