"""Exp I: sensitivity analysis with MIC/broth-dilution-only labels (gold standard).
Rebuild external phenotypes keeping only quantitative-MIC methods (Broth/Agar dilution/MIC),
majority vote per genome-drug. Then (1) measure label flips vs the original mixed-method labels,
(2) re-run Typh->external mechanism-family transfer with clean labels, (3) recompute per-serovar
NAL QRDR-independence -> does the Anatum/Newport 'unexplained' resistance shrink (= artifact)?"""
import sys, os, json, collections, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score, accuracy_score, roc_auc_score, balanced_accuracy_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
BASE=OLD; RESULTS="/Users/nloan/Downloads/salmonella/results"
PROV="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/prov_cache/genome_amr.json"
DRUGAB={"ampicillin":"AMP","amoxicillin/clavulanic acid":"AUG","ceftriaxone":"AXO",
        "chloramphenicol":"CHL","sulfisoxazole":"FIS","cefoxitin":"FOX","tetracycline":"TET",
        "ciprofloxacin":"CIP","nalidixic acid":"NAL","gentamicin":"GEN"}
MIC_METHODS={"Broth dilution","Agar dilution","MIC"}
DRUGS=list(dict.fromkeys(DRUGAB.values()))

recs=json.load(open(PROV))
# per genome-drug: collect phenotypes by method-class
byq=collections.defaultdict(list)   # MIC-quantitative
byall=collections.defaultdict(list)
for r in recs:
    ab=r.get("antibiotic"); ph=r.get("resistant_phenotype")
    if ab not in DRUGAB or ph not in ("Resistant","Susceptible"): continue
    key=(str(r["genome_id"]),DRUGAB[ab]); v=1 if ph=="Resistant" else 0
    byall[key].append(v)
    if (r.get("laboratory_typing_method") or "") in MIC_METHODS: byq[key].append(v)

def majority(vs): return int(round(np.mean(vs))) if vs else np.nan
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0,dtype={0:str}); ext_meta.index=ext_meta.index.astype(str); ext_meta=ext_meta[~ext_meta.index.duplicated()]
gids=list(ext_meta.index)
Lq=pd.DataFrame(index=gids,columns=DRUGS,dtype=float)   # MIC-only labels
La=pd.DataFrame(index=gids,columns=DRUGS,dtype=float)    # all-method labels (rebuilt, majority)
for g in gids:
    for d in DRUGS:
        Lq.loc[g,d]=majority(byq.get((g,d),[])); La.loc[g,d]=majority(byall.get((g,d),[]))
Lq.to_csv(f"{RESULTS}/external_labels_brothMIC.csv")

# ---- 1. label availability & flips vs original ----
orig=pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0,dtype={0:str}); orig.index=orig.index.astype(str); orig=orig[~orig.index.duplicated()]
rows=[]
for d in DRUGS:
    q=Lq[d]; o=orig[d] if d in orig.columns else pd.Series(np.nan,index=gids)
    both=q.notna()&o.notna()
    flips=int((q[both]!=o[both]).sum())
    rows.append(dict(drug=d,n_MIC_labeled=int(q.notna().sum()),n_orig=int(o.notna().sum()),
                     n_compared=int(both.sum()),flips=flips,
                     flip_rate=round(flips/max(int(both.sum()),1),3),
                     R_rate_MIC=round(q.mean(),3) if q.notna().any() else np.nan,
                     R_rate_orig=round(o.mean(),3) if o.notna().any() else np.nan))
flipdf=pd.DataFrame(rows); flipdf.to_csv(f"{RESULTS}/broth_label_flips.csv",index=False)
print("=== label flips: MIC-only vs original mixed-method ===")
print(flipdf.to_string(index=False),flush=True)

# ---- 2. transfer with clean MIC labels (mechanism family) ----
typh_det=pd.read_csv(f"{BASE}/features/determ_allele.csv",index_col=0)
ext_det =pd.read_csv(f"{BASE}/external/external_determ.csv",index_col=0,dtype={0:str}); ext_det.index=ext_det.index.astype(str); ext_det=ext_det[~ext_det.index.duplicated()]
typh_lab=pd.read_csv(f"{BASE}/features/labels.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab).to_numpy().astype(float)
Fte_df=C.to_family_matrix(ext_det,fam_vocab)
def transfer(Xtr,ytr,Xte,yte):
    sc=StandardScaler(with_mean=False).fit(Xtr);Xtr,Xte=sc.transform(Xtr),sc.transform(Xte)
    skf=StratifiedKFold(5,shuffle=True,random_state=0);oof=np.zeros(len(ytr))
    for tr,va in skf.split(Xtr,ytr):
        m=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr[tr],ytr[tr]);oof[va]=m.predict_proba(Xtr[va])[:,1]
    ts=np.unique(np.quantile(oof,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(ytr,(oof>=t).astype(int),zero_division=0))
    clf=LogisticRegression(class_weight="balanced",max_iter=2000).fit(Xtr,ytr);pr=clf.predict_proba(Xte)[:,1];pred=(pr>=bt).astype(int)
    R=yte==1;S=yte==0
    return dict(acc=accuracy_score(yte,pred),f1=f1_score(yte,pred,zero_division=0),
                bacc=balanced_accuracy_score(yte,pred),auc=roc_auc_score(yte,pr) if len(set(yte))>1 else np.nan,
                vme=((pred==0)&R).sum()/max(R.sum(),1),me=((pred==1)&S).sum()/max(S.sum(),1))
tr_rows=[]
for d in DRUGS:
    if d not in typh_lab.columns: continue
    ytr=typh_lab[d];mtr=ytr.notna().to_numpy();yv=ytr[mtr].astype(int).to_numpy()
    yte=Lq[d].reindex(Fte_df.index);mte=yte.notna().to_numpy();yy=yte[mte].astype(int).to_numpy()
    if mte.sum()<30 or yy.sum()<5 or (yy==0).sum()<5: continue
    m=transfer(Ftr[mtr],yv,Fte_df.to_numpy().astype(float)[mte],yy)
    tr_rows.append(dict(drug=d,n=int(mte.sum()),n_R=int(yy.sum()),**{k:round(v,4) for k,v in m.items()}))
trdf=pd.DataFrame(tr_rows); trdf.to_csv(f"{RESULTS}/transfer_brothMIC.csv",index=False)
print("\n=== transfer with MIC-only labels (mechanism family) ===")
print(trdf.to_string(index=False))
print(f"MEAN acc={trdf.acc.mean():.3f} f1={trdf.f1.mean():.3f} auc={trdf.auc.mean():.3f} vme={trdf.vme.mean():.3f}")

# ---- 3. per-serovar NAL QRDR-independence with MIC labels ----
qrdr=pd.read_csv(f"{BASE}/external/external_qrdr.csv",index_col=0,dtype={0:str}); qrdr.index=qrdr.index.astype(str)
merged=Lq[["NAL","CIP"]].join(qrdr[["any_QRDR_mut"]]).join(ext_meta[["serovar"]])
srows=[]
for sv in sorted(merged["serovar"].dropna().unique()):
    d=merged[(merged.serovar==sv)].dropna(subset=["NAL"])
    nalR=d[d.NAL==1]
    if len(nalR)<3: continue
    srows.append(dict(serovar=sv,n_NAL_R_MIC=len(nalR),
                      frac_gyrAparC_wt=round((nalR["any_QRDR_mut"]==0).mean(),3)))
sdf=pd.DataFrame(srows); sdf.to_csv(f"{RESULTS}/broth_nal_serovar.csv",index=False)
print("\n=== per-serovar NAL-R (MIC-only): fraction gyrA/parC-wildtype ===")
print("(compare mixed-method: Anatum 0.95, Newport 0.76)")
print(sdf.to_string(index=False))
print("\nwrote external_labels_brothMIC.csv, broth_label_flips.csv, transfer_brothMIC.csv, broth_nal_serovar.csv")
