"""Exp D (C12): bipartite genome-determinant GNN for cross-serovar transfer.
Graph = genome nodes + family nodes; edges genome->family (carries) + family<->family
(sequence 3-mer kNN, so novel external alleles connect to known ones). Transductive:
external genome nodes included unlabeled. Per-drug 2-layer GraphSAGE, train on Typh nodes,
predict external. Honest test vs family_multihot (acc 0.925/AUC 0.961)."""
import sys, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore"); os.environ["KMP_DUPLICATE_LIB_OK"]="TRUE"
from collections import defaultdict
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
import torch, torch.nn as nn, torch.nn.functional as F
from torch_geometric.nn import SAGEConv
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD)
import canon as C, harness as H
BASE=H.BASE; RESULTS="/Users/nloan/Downloads/salmonella/results"
torch.manual_seed(0); np.random.seed(0)
DRUGS=["AMP","AUG","AXO","CHL","FIS","FOX","TET"]

typh_det=pd.read_csv(f"{BASE}/features/determ_allele.csv",index_col=0)
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0)
typh_lab=pd.read_csv(f"{BASE}/features/labels.csv",index_col=0)
ext_lab =pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab);Fte=C.to_family_matrix(ext_det,fam_vocab)
Xtr=Ftr[fam_vocab].to_numpy().astype(np.float32);Xte=Fte[fam_vocab].to_numpy().astype(np.float32)
nT,nE,nF=len(Xtr),len(Xte),len(fam_vocab)

# family-family similarity edges from AMRProt 3-mers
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
f2s=parse_amrprot();kmers=lambda s,k=3:" ".join(s[i:i+k] for i in range(len(s)-k+1))
rep=[f for f in fam_vocab if f in f2s]
Kmat=TfidfVectorizer(token_pattern=r"[^ ]+").fit_transform([kmers(max(f2s[f],key=len)) for f in rep])
Sim=cosine_similarity(Kmat);np.fill_diagonal(Sim,0)
fam_idx={f:i for i,f in enumerate(fam_vocab)}
ff_edges=[]
for i,fi in enumerate(rep):
    for j in np.argsort(-Sim[i])[:4]:
        if Sim[i,j]>0.2: ff_edges.append((fam_idx[fi],fam_idx[rep[j]]))

# node ids: 0..nT-1 typh, nT..nT+nE-1 ext, then families
GEN=nT+nE
def fam_node(k): return GEN+k
edges=[]
Xall=np.vstack([Xtr,Xte])
for g in range(GEN):
    for k in np.where(Xall[g]>0)[0]:
        edges.append((g,fam_node(k)));edges.append((fam_node(k),g))
for (a,b) in ff_edges:
    edges.append((fam_node(a),fam_node(b)));edges.append((fam_node(b),fam_node(a)))
edge_index=torch.tensor(np.array(edges).T,dtype=torch.long)

# node features: genomes = family multihot (dim nF); families = identity one-hot (dim nF)
feat=np.zeros((GEN+nF,nF),np.float32); feat[:GEN]=Xall
for k in range(nF): feat[fam_node(k),k]=1.0
x=torch.tensor(feat)

class SAGE(nn.Module):
    def __init__(s,ind,h=64,o=32):
        super().__init__();s.c1=SAGEConv(ind,h);s.c2=SAGEConv(h,o);s.lin=nn.Linear(o,1)
    def forward(s,x,ei):
        h=F.relu(s.c1(x,ei));h=F.dropout(h,0.3,training=s.training);h=s.c2(h,ei)
        return s.lin(h).squeeze(-1),h

rows=[]
for drug in DRUGS:
    ytr_raw=typh_lab[drug].to_numpy();ext_y=ext_lab[drug]
    lab_mask=~np.isnan(ytr_raw);ytr=np.nan_to_num(ytr_raw)
    mte=ext_y.notna().to_numpy();yy=ext_y[mte].astype(int).to_numpy()
    y=torch.tensor(np.concatenate([ytr,np.zeros(nE)]),dtype=torch.float32)
    tr_mask=torch.zeros(GEN,dtype=torch.bool);tr_mask[:nT]=torch.tensor(lab_mask)
    pos=np.nansum(ytr_raw);neg=int((ytr_raw==0).sum());pw=torch.tensor(neg/max(pos,1),dtype=torch.float32)
    model=SAGE(nF);opt=torch.optim.Adam(model.parameters(),lr=0.01,weight_decay=5e-4)
    for ep in range(200):
        model.train();opt.zero_grad();out,_=model(x,edge_index)
        loss=F.binary_cross_entropy_with_logits(out[:GEN][tr_mask],y[tr_mask],pos_weight=pw)
        loss.backward();opt.step()
    model.eval()
    with torch.no_grad():
        out,_=model(x,edge_index);prob=torch.sigmoid(out[:GEN]).numpy()
    # threshold via oof-ish: tune on labeled Typh train preds for F1
    ptr=prob[:nT][lab_mask];ytr_lab=ytr_raw[lab_mask].astype(int)
    ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)))
    bt=max(ts,key=lambda t:f1_score(ytr_lab,(ptr>=t).astype(int),zero_division=0))
    pe=prob[nT:][mte];pred=(pe>=bt).astype(int)
    m=dict(acc=accuracy_score(yy,pred),f1=f1_score(yy,pred,zero_division=0),
           bacc=balanced_accuracy_score(yy,pred),
           auc=roc_auc_score(yy,pe) if len(set(yy))>1 else np.nan)
    rows.append(dict(drug=drug,**{k:round(v,4) for k,v in m.items()}))
    print(f"{drug}: acc={m['acc']:.3f} f1={m['f1']:.3f} auc={m['auc']:.3f}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/transfer_bipartite_gnn.csv",index=False)
print(f"\nGNN MEAN acc={out.acc.mean():.3f} f1={out.f1.mean():.3f} auc={out.auc.mean():.3f}")
print("(compare family_multihot LR: acc 0.925 f1 0.740 auc 0.961)")
print("wrote transfer_bipartite_gnn.csv")
