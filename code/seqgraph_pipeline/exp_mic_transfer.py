"""Exp M: cross-serovar MIC prediction + essential agreement (extends C13 to transfer).
Train MIC regressor on Typhimurium (mic.csv, mechanism family features) -> predict external
broth-dilution MIC (from genome_amr measurement, mg/L) -> essential agreement (+/-1 two-fold
dilution) on UNSEEN serovars. Clinical, transportable, comparable to Nguyen 2019."""
import sys, os, json, re, collections, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.ensemble import RandomForestRegressor
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
SC="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(9)
PROV=f"{SC}/prov_cache/genome_amr.json"
DRUGAB={"ampicillin":"AMP","amoxicillin/clavulanic acid":"AUG","ceftriaxone":"AXO",
        "chloramphenicol":"CHL","sulfisoxazole":"FIS","cefoxitin":"FOX","tetracycline":"TET"}
DRUGS=list(DRUGAB.values())

# external broth MIC (median numeric measurement per genome-drug)
recs=json.load(open(PROV))
vals=collections.defaultdict(list)
for r in recs:
    ab=r.get("antibiotic")
    if ab not in DRUGAB or (r.get("laboratory_typing_method") or "")!="Broth dilution": continue
    mv=r.get("measurement")
    if mv in (None,"","NA"): continue
    try: x=float(re.sub(r"[<>=]","",str(mv)))
    except: continue
    if x>0: vals[(str(r["genome_id"]),DRUGAB[ab])].append(x)
ext_meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});ext_meta.index=ext_meta.index.astype(str);ext_meta=ext_meta[~ext_meta.index.duplicated()]
gids=list(ext_meta.index)
Mext=pd.DataFrame(index=gids,columns=DRUGS,dtype=float)
for (g,d),v in vals.items():
    if g in Mext.index: Mext.loc[g,d]=np.log2(np.median(v))

# features
typh_det=pd.read_csv(f"{OLD}/features/determ_allele.csv",index_col=0)
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mic=pd.read_csv(f"{OLD}/features/mic.csv",index_col=0)
fam_vocab=sorted({f for c in list(typh_det.columns)+list(ext_det.columns) for f in [C.canon(c)] if f})
Ftr=C.to_family_matrix(typh_det,fam_vocab).to_numpy().astype(float)
Fte_df=C.to_family_matrix(ext_det,fam_vocab)

def ea(y,p):
    e=p-y; return dict(EA=float((np.abs(e)<=1).mean()),exact=float((np.abs(e)<=0.5).mean()),
                       rmse=float(np.sqrt((e**2).mean())),bias=float(e.mean()))
rows=[];per_sv=[]
for d in DRUGS:
    ytr=np.log2(mic[d].astype(float)).to_numpy()
    m=RandomForestRegressor(n_estimators=400,n_jobs=-1,random_state=0).fit(Ftr,ytr)
    yte=Mext[d]; mte=yte.notna().to_numpy()
    if mte.sum()<30: continue
    Xte=Fte_df.to_numpy().astype(float)[mte]; yy=yte[mte].to_numpy()
    pred=m.predict(Xte)
    met=ea(yy,pred)
    # bootstrap CI on EA
    N=len(yy);bs=[]
    for _ in range(1000):
        idx=RNG.randint(0,N,N);bs.append((np.abs(pred[idx]-yy[idx])<=1).mean())
    rows.append(dict(drug=d,n=int(mte.sum()),EA=round(met["EA"],4),
                     EA_lo=round(np.percentile(bs,2.5),4),EA_hi=round(np.percentile(bs,97.5),4),
                     exact=round(met["exact"],4),rmse=round(met["rmse"],4),bias=round(met["bias"],4)))
    sv=ext_meta.reindex(Fte_df.index)["serovar"].to_numpy()[mte]
    for s in sorted(set(sv)):
        i=sv==s
        if i.sum()<10: continue
        per_sv.append(dict(drug=d,serovar=s,n=int(i.sum()),EA=round(float((np.abs(pred[i]-yy[i])<=1).mean()),3)))
    print(f"{d}: n={mte.sum()} EA={met['EA']:.3f}[{np.percentile(bs,2.5):.3f},{np.percentile(bs,97.5):.3f}] exact={met['exact']:.3f} rmse={met['rmse']:.3f}",flush=True)

out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/mic_transfer_essential_agreement.csv",index=False)
pd.DataFrame(per_sv).to_csv(f"{RESULTS}/mic_transfer_per_serovar.csv",index=False)
print(f"\nMEAN cross-serovar EA={out.EA.mean():.3f} (FDA/CLSI acceptance >=0.90)")
print("per-serovar EA range:",pd.DataFrame(per_sv).groupby('serovar')['EA'].mean().round(3).to_dict() if per_sv else "n/a")
print("wrote mic_transfer_essential_agreement.csv, mic_transfer_per_serovar.csv")
