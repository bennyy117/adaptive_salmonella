"""Exp C (C11): does the cross-serovar transfer conclusion hold across model families?
Repeat Typh->8-serovar transfer with LR / RandomForest / XGBoost, for
family_multihot vs seq_graph_embed. Report per-drug acc/F1/AUC + means."""
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from collections import defaultdict
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.manifold import SpectralEmbedding
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, balanced_accuracy_score, accuracy_score, roc_auc_score
from xgboost import XGBClassifier
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD)
import canon as C, harness as H
BASE=H.BASE; RESULTS="/Users/nloan/Downloads/salmonella/results"
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

typh_det=pd.read_csv(f"{BASE}/features/determ_allele.csv",index_col=0)
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0)
typh_lab=pd.read_csv(f"{BASE}/features/labels.csv",index_col=0)
ext_lab =pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab); Fte=C.to_family_matrix(ext_det,fam_vocab)

# seq-graph embedding (same as stats_ci)
def parse_amrprot():
    a2s={};cur=None;buf=[]
    for line in open(f"{BASE}/amrfinder_ref/AMRProt"):
        if line.startswith(">"):
            if cur and buf:a2s[cur]="".join(buf)
            p=line[1:].strip().split("|");cur=p[4] if len(p)>=6 else p[-1];buf=[]
        else:buf.append(line.strip())
    if cur and buf:a2s[cur]="".join(buf)
    f2s=defaultdict(list)
    for al,s in a2s.items():
        f=C.canon(al)
        if f:f2s[f].append(s)
    return f2s
f2s=parse_amrprot(); kmers=lambda s,k=3:" ".join(s[i:i+k] for i in range(len(s)-k+1))
rep_fams=[f for f in fam_vocab if f in f2s]; docs=[kmers(max(f2s[f],key=len)) for f in rep_fams]
Kmat=TfidfVectorizer(token_pattern=r"[^ ]+").fit_transform(docs)
Sim=cosine_similarity(Kmat);np.fill_diagonal(Sim,0);A=np.zeros_like(Sim)
for i in range(len(rep_fams)):
    nn=np.argsort(-Sim[i])[:6];A[i,nn]=Sim[i,nn]
A=np.maximum(A,A.T);d=min(24,len(rep_fams)-2)
emb=SpectralEmbedding(n_components=d,affinity="precomputed",random_state=0).fit_transform(A+1e-9)
fam_emb={f:emb[i] for i,f in enumerate(rep_fams)};noseq=[f for f in fam_vocab if f not in fam_emb]
def embed_matrix(Fmat):
    X=np.zeros((len(Fmat),d+len(noseq)),np.float32);Fv=Fmat[fam_vocab].to_numpy()
    for r in range(len(Fmat)):
        es=[fam_emb[fam_vocab[j]] for j in np.where(Fv[r]>0)[0] if fam_vocab[j] in fam_emb]
        if es:X[r,:d]=np.mean(es,axis=0)
        for j,f in enumerate(noseq):
            if Fmat.iloc[r][f]>0:X[r,d+j]=1
    return X
Xtr_emb,Xte_emb=embed_matrix(Ftr),embed_matrix(Fte)
Xtr_fam=Ftr[fam_vocab].to_numpy().astype(float);Xte_fam=Fte[fam_vocab].to_numpy().astype(float)

def make(model):
    if model=="LR": return LogisticRegression(class_weight="balanced",max_iter=2000)
    if model=="RF": return RandomForestClassifier(n_estimators=400,class_weight="balanced",n_jobs=-1,random_state=0)
    if model=="XGB":
        return XGBClassifier(n_estimators=400,max_depth=4,learning_rate=0.05,subsample=0.8,
                             colsample_bytree=0.8,eval_metric="logloss",n_jobs=-1,random_state=0)

def transfer(Xtr,ytr,Xte,yte,model):
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr2,Xte2=sc.transform(Xtr),sc.transform(Xte)
    if model=="XGB":
        spw=(ytr==0).sum()/max((ytr==1).sum(),1)
        clf=XGBClassifier(n_estimators=400,max_depth=4,learning_rate=0.05,subsample=0.8,
                          colsample_bytree=0.8,eval_metric="logloss",n_jobs=-1,random_state=0,
                          scale_pos_weight=spw)
    else:
        clf=make(model)
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(ytr))
    for tr,va in skf.split(Xtr2,ytr):
        c=make(model) if model!="XGB" else XGBClassifier(n_estimators=400,max_depth=4,learning_rate=0.05,
              subsample=0.8,colsample_bytree=0.8,eval_metric="logloss",n_jobs=-1,random_state=0,
              scale_pos_weight=(ytr[tr]==0).sum()/max((ytr[tr]==1).sum(),1))
        c.fit(Xtr2[tr],ytr[tr]);oof[va]=c.predict_proba(Xtr2[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.05,.95,40)))
    bt=max(ts,key=lambda t:f1_score(ytr,(oof>=t).astype(int),zero_division=0))
    clf.fit(Xtr2,ytr);pr=clf.predict_proba(Xte2)[:,1];pred=(pr>=bt).astype(int)
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),
                auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan)

rows=[]
for model in ["LR","RF","XGB"]:
    for name,Xtr,Xte in [("family_multihot",Xtr_fam,Xte_fam),("seq_graph_embed",Xtr_emb,Xte_emb)]:
        accs=[]
        for drug in DRUGS:
            ytr=typh_lab[drug];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
            yte=ext_lab[drug];mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
            m=transfer(Xtr[mtr],yv,Xte[mte],yy,model)
            rows.append(dict(model=model,rep=name,drug=drug,**{k:round(v,4) for k,v in m.items()}))
            accs.append(m)
        mm={k:np.nanmean([a[k] for a in accs]) for k in ["acc","f1","bacc","auc"]}
        print(f"{model:4s} {name:16s} MEAN acc={mm['acc']:.3f} f1={mm['f1']:.3f} auc={mm['auc']:.3f}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/transfer_model_robustness.csv",index=False)
print("\n=== mean over drugs by model x rep ===")
print(out.groupby(["model","rep"])[["acc","f1","auc"]].mean().round(3))
print("wrote transfer_model_robustness.csv")
