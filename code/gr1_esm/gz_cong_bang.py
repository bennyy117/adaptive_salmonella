"""Doi chung cong bang cho ESM-2: 320 chieu tren 252 bo gen co the thiet, nen thu ridge manh hon
nhieu va thu giam chieu bang PCA. Neu ESM-2 van thua ba moc re tien thi ket luan dung vung."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0,'code/gr1_esm')
sys.stdout.reconfigure(encoding="utf-8"); pd.set_option('display.width',220)
import chay_gz as G
from pathlib import Path
out = Path('results/esm_qrdr_20270123')
ref, D = G.load_data(out)
D['profile']=D.apply(G.qrdr_profile,axis=1)
D['n_qrdr']=D.profile.map(lambda p:0 if p=='WT' else len(p.split('+')))
D=D[D.mic.notna()&D.serovar.notna()]; D['y']=np.log2(D.mic)
mu=D[D.n_qrdr>0]; keys=list(mu.index)
Y=mu.y.to_numpy(); SV=mu.serovar.to_numpy()
sub_of={k:[s for s in mu.profile[k].split('+')] for k in keys}
all_subs=sorted({s for v in sub_of.values() for s in v})
rare={s:sum(1 for k in keys if s in sub_of[k]) for s in all_subs}
g_sub=np.array([min(sub_of[k],key=lambda s:rare[s]) for k in keys])

import torch
from transformers import AutoTokenizer, AutoModel
tok=AutoTokenizer.from_pretrained(G.ESM_NAME); mdl=AutoModel.from_pretrained(G.ESM_NAME); mdl.eval()
cache={}
def emb(seq):
    if seq not in cache:
        with torch.no_grad(): cache[seq]=mdl(**tok(seq,return_tensors='pt')).last_hidden_state[0,1:-1].numpy()
    return cache[seq]
# V1 alpha=1.0 (ban tot nhat o phep bo thay the) va V1 alpha=0.0
Xn,Xm=[],[]
for k in keys:
    a,b=[],[]
    for gene in ['gyrA','parC']:
        s,pos=G.protein_dot_bien(ref,gene,mu[gene][k]) if False else (None,None)
    # dung lai ham trong chay_gz qua closure khong duoc, lam truc tiep:
    for gene in ['gyrA','parC']:
        snps=[x for x in (mu[gene][k] or '').split() if int(x[1:-1]) in G.TUI[gene]]
        if not snps: continue
        sq=list(ref[gene])
        ps=[]
        for x in snps:
            p=int(x[1:-1]); sq[p-1]=x[-1]; ps.append(p-1)
        h=emb(''.join(sq)); non=np.setdiff1d(np.arange(len(h)),ps)
        a.append(h[non].mean(0)); b.append(h[ps].mean(0))
    Xn.append(np.mean(a,0)); Xm.append(np.mean(b,0))
Xn=np.array(Xn); Xm=np.array(Xm)
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.decomposition import PCA
def cv(X,groups,alpha=1.0,npca=0):
    pred=np.full(len(Y),np.nan)
    for g in np.unique(groups):
        te=groups==g; tr=~te
        if tr.sum()<5 or len(np.unique(Y[tr]))<2: continue
        steps=[StandardScaler()]
        if npca: steps.append(PCA(n_components=min(npca,tr.sum()-1,X.shape[1])))
        steps.append(Ridge(alpha=alpha))
        m=make_pipeline(*steps).fit(X[tr],Y[tr]); pred[te]=m.predict(X[te])
    ok=np.isfinite(pred)
    return float(np.sqrt(((pred[ok]-Y[ok])**2).mean())) if ok.sum() else np.nan
print("=== ESM-2 V1, quet ridge alpha va PCA (RMSE log2, BO MOT THAY THE) ===")
rows=[]
for nm,X in [('V1_non(a=1)',Xn),('V1_mut(a=0)',Xm)]:
    for al in [1,10,100,1000,10000,100000]:
        rows.append(dict(dac_trung=nm,ridge=al,pca=0,rmse=cv(X,g_sub,al)))
    for np_ in [1,2,3,5,10]:
        rows.append(dict(dac_trung=nm,ridge=1,pca=np_,rmse=cv(X,g_sub,1,np_)))
R=pd.DataFrame(rows)
print(R.sort_values('rmse').head(16).to_string(index=False))
print(f"\n  ESM-2 TOT NHAT sau khi quet: {R.rmse.min():.3f}")
print("  moc: B1 luat dem 1.856 | B2 one-hot 1.975 | B3 BLOSUM62 2.021")
print(f"  ket luan: ESM-2 {'VAN THUA' if R.rmse.min()>1.856 else 'THANG'} moc tot nhat")
R.to_csv(out/'gz_cong_bang.csv',index=False)

print("\n=== GZ6: thay the parC cua sau bo gen chua giai thich duoc, co o bo gen NHAY khong ===")
lab=pd.read_csv('results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv',dtype=str).set_index('genome_id')
NAL=pd.to_numeric(lab.NAL,errors='coerce').reindex(D.index)
for s in ['T57S','S395N','A469S','T620A','H747P','S255T']:
    car=D.parC.fillna('').str.split().map(lambda l,s=s: s in l)
    n_s=int(((NAL==0)&car).sum()); n_r=int(((NAL==1)&car).sum())
    print(f"  parC {s:6s}: o bo gen NHAY NAL {n_s:5d}, o bo gen KHANG NAL {n_r:4d}"
          f"   -> gap {n_s/max(n_r,1):.0f} lan")
