"""Stage 3 centerpiece: cross-serovar transfer.
Train on 1167 Typhimurium -> test on 2675 non-Typhimurium (8 serovars).
Representations (all portable, mechanism-family level):
  family_multihot | seq_graph_embed | rule_lookup
Reference: within-external 5x5 CV (native ceiling).
Metrics: F1, balanced-acc, AUC, VME, ME."""
import re, json, sys, numpy as np, pandas as pd
from collections import defaultdict
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.manifold import SpectralEmbedding
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score
sys.path.insert(0, "/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad")
import canon as C, harness as H

BASE = H.BASE
DRUGS = ["AMP","AUG","AXO","CHL","FIS","FOX","TET","CIP","NAL","GEN"]

# ---- load determinants -> family matrices (shared vocab) ----
typh_det = pd.read_csv(f"{BASE}/features/determ_allele.csv", index_col=0)
ext_det  = pd.read_csv(f"{BASE}/external/external_determ.csv", index_col=0)
fam_vocab = sorted({f for c in list(typh_det.columns)+list(ext_det.columns)
                    for f in [C.canon(c)] if f})
Ftr = C.to_family_matrix(typh_det, fam_vocab)
Fte = C.to_family_matrix(ext_det,  fam_vocab)
print("family vocab:", len(fam_vocab), fam_vocab, flush=True)

typh_lab = pd.read_csv(f"{BASE}/features/labels.csv", index_col=0)
ext_lab  = pd.read_csv(f"{BASE}/external/external_labels.csv", index_col=0)
ext_meta = pd.read_csv(f"{BASE}/external/external_meta.csv", index_col=0)

# ---- family sequence-graph embedding ----
def parse_amrprot():
    a2s={}; f2s=defaultdict(list); cur=None; buf=[]
    def col(t): return C.canon(t)
    for line in open(f"{BASE}/amrfinder_ref/AMRProt"):
        if line.startswith(">"):
            if cur and buf:
                s="".join(buf); a2s[cur]=s
            p=line[1:].strip().split("|"); cur=p[4] if len(p)>=6 else p[-1]; buf=[]
        else: buf.append(line.strip())
    if cur and buf: a2s[cur]="".join(buf)
    for al,s in a2s.items():
        f=col(al)
        if f: f2s[f].append(s)
    return f2s
f2s = parse_amrprot()
def kmers(s,k=3): return " ".join(s[i:i+k] for i in range(len(s)-k+1))
rep_fams=[f for f in fam_vocab if f in f2s]
docs=[kmers(max(f2s[f],key=len)) for f in rep_fams]     # representative = longest allele in family
vec=TfidfVectorizer(token_pattern=r"[^ ]+"); Kmat=vec.fit_transform(docs)
Sim=cosine_similarity(Kmat); np.fill_diagonal(Sim,0)
A=np.zeros_like(Sim)
for i in range(len(rep_fams)):
    nn=np.argsort(-Sim[i])[:6]; A[i,nn]=Sim[i,nn]
A=np.maximum(A,A.T)
d=min(24,len(rep_fams)-2)
emb=SpectralEmbedding(n_components=d,affinity="precomputed",random_state=0).fit_transform(A+1e-9)
fam_emb={f:emb[i] for i,f in enumerate(rep_fams)}
print(f"seq-graph: {len(rep_fams)}/{len(fam_vocab)} families have sequence, emb dim {d}", flush=True)

def embed_matrix(Fmat):
    """genome -> mean embedding of families carried (families w/o seq -> appended one-hot)."""
    noseq=[f for f in fam_vocab if f not in fam_emb]
    X=np.zeros((len(Fmat), d+len(noseq)), np.float32)
    Fv=Fmat[fam_vocab].to_numpy()
    for r in range(len(Fmat)):
        car=[fam_vocab[j] for j in np.where(Fv[r]>0)[0]]
        es=[fam_emb[f] for f in car if f in fam_emb]
        if es: X[r,:d]=np.mean(es,axis=0)
        for j,f in enumerate(noseq):
            if Fmat.iloc[r][f]>0: X[r,d+j]=1
    return X

# ---- model: train on Typh, threshold via Typh oof, predict external ----
def transfer(Xtr, ytr, Xte, yte):
    sc=StandardScaler().fit(Xtr); Xtr2,Xte2=sc.transform(Xtr),sc.transform(Xte)
    # oof threshold on train
    skf=StratifiedKFold(5,shuffle=True,random_state=0); oof=np.zeros(len(ytr))
    for tr,va in skf.split(Xtr2,ytr):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2[tr],ytr[tr])
        oof[va]=m.predict_proba(Xtr2[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.05,.95,40))); bt,bf=.5,-1
    for t in ts:
        f=f1_score(ytr,(oof>=t).astype(int),zero_division=0)
        if f>bf: bf,bt=f,t
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr2,ytr)
    pr=clf.predict_proba(Xte2)[:,1]
    return H.clin_metrics(yte,(pr>=bt).astype(int),pr)

def rule_fam(Fsub, drug):
    cols=[f for f in C.FAM_DRUG.get(drug,[]) if f in Fsub.columns]
    if not cols: return np.zeros(len(Fsub),int)
    return (Fsub[cols].sum(axis=1)>0).astype(int).to_numpy()

Xtr_emb=embed_matrix(Ftr); Xte_emb=embed_matrix(Fte)
rows=[]
for drug in DRUGS:
    ytr=typh_lab[drug] if drug in typh_lab.columns else pd.Series(np.nan,index=Ftr.index)
    mtr=ytr.notna().to_numpy()
    yte=ext_lab[drug]; mte=yte.notna().to_numpy()
    if drug not in typh_lab.columns or mtr.sum()<20 or int(pd.Series(ytr[mtr]).sum())<5:
        # no Typh training labels (CIP/NAL/GEN) -> within-external CV only
        for name,X in [("family_multihot",Fte[fam_vocab].to_numpy().astype(float)),
                       ("seq_graph_embed",Xte_emb)]:
            r=H.eval_random(X[mte], yte[mte].astype(int).to_numpy(), "sparse")
            rows.append(dict(drug=drug,rep=name,mode="ext_cv",n_R=int(yte[mte].sum()),
                             f1=r["f1"][0],bacc=r["bacc"][0],auc=r.get("auc",(np.nan,))[0],
                             vme=r["vme"][0],me=r["me"][0]))
        rp=rule_fam(Fte.iloc[np.where(mte)[0]], drug)
        m=H.clin_metrics(yte[mte].astype(int).to_numpy(), rp)
        rows.append(dict(drug=drug,rep="rule_lookup",mode="ext_cv",n_R=int(yte[mte].sum()),
                         f1=m["f1"],bacc=m["bacc"],auc=np.nan,vme=m["vme"],me=m["me"]))
        print(f"{drug} (ext-cv only) done", flush=True)
        continue
    ytr_v=ytr[mtr].astype(int).to_numpy()
    # transfer for each representation
    for name in ["family_multihot","seq_graph_embed"]:
        if name=="family_multihot":
            Xtr=Ftr[fam_vocab].to_numpy().astype(float)[mtr]; Xte=Fte[fam_vocab].to_numpy().astype(float)[mte]
        else:
            Xtr=Xtr_emb[mtr]; Xte=Xte_emb[mte]
        m=transfer(Xtr,ytr_v,Xte,yte[mte].astype(int).to_numpy())
        rows.append(dict(drug=drug,rep=name,mode="typh->ext",n_R=int(yte[mte].sum()),
                         f1=m["f1"],bacc=m["bacc"],auc=m.get("auc",np.nan),vme=m["vme"],me=m["me"]))
    # rule lookup on external (mechanism ceiling)
    rp=rule_fam(Fte.iloc[np.where(mte)[0]], drug)
    m=H.clin_metrics(yte[mte].astype(int).to_numpy(), rp)
    rows.append(dict(drug=drug,rep="rule_lookup",mode="typh->ext",n_R=int(yte[mte].sum()),
                     f1=m["f1"],bacc=m["bacc"],auc=np.nan,vme=m["vme"],me=m["me"]))
    print(f"{drug} done", flush=True)

out=pd.DataFrame(rows); out.to_csv(f"{BASE}/cross_serovar.csv",index=False)
print("\n=== Typh -> external transfer (mean over drugs with training labels) ===")
sub=out[out["mode"]=="typh->ext"]
print(sub.groupby("rep")[["f1","bacc","auc","vme","me"]].mean().round(3))
print("\nwrote cross_serovar.csv")
