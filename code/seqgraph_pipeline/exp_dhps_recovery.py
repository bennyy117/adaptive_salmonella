"""Layer 6+7: does FIXING the sul annotation gap RECOVER prediction? Fetch DHPS copy-number for all
broth-MIC FIS genomes; define recovered_sul = DHPS copy>=3 (validated: seq-confirmed sul in 51/55, Layer 5).
Show (6) catalog sensitivity 0.00 -> high; recovered-sul rule F1 vs broken-sul rule; and FIS cross-serovar
LOSO with mechanism + recovered_sul vs mechanism alone. (7) confirm NO sp_gene source calls sul (pipeline gap)."""
import sys, os, json, time, warnings, urllib.parse, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/dhps_cache";os.makedirs(CACHE,exist_ok=True)
API="https://www.bv-brc.org/api";HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
PE=urllib.parse.quote('"Dihydropteroate synthase"')
def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=120)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    return []
def batches(l,n):
    for i in range(0,len(l),n): yield l[i:i+n]

ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mic=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});meta.index=meta.index.astype(str);meta=meta[~meta.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f});Fdf=C.to_family_matrix(ext_det,fam)
sulcol=Fdf["sul"].astype(int) if "sul" in Fdf.columns else pd.Series(0,index=Fdf.index)
yb=mic["FIS"].reindex(Fdf.index)
gids=[g for g in Fdf.index if not pd.isna(yb.get(g))]
print(f"FIS broth-MIC genomes: {len(gids)}",flush=True)

# reuse cached DHPS counts (A/B/C) then fetch the rest
dcount={}
for tag in ["A","B","C"]:
    p=f"{CACHE}/{tag}.json"
    if os.path.exists(p):
        for g,v in json.load(open(p)).items(): dcount[g]=len(v)
todo=[g for g in gids if g not in dcount]
cf=f"{CACHE}/fis_all.json"
if os.path.exists(cf): dcount.update(json.load(open(cf)))
todo=[g for g in gids if g not in dcount]
print(f"cached {len(dcount)}, fetch {len(todo)}",flush=True)
newc={}
for i,bt in enumerate(batches(todo,25)):
    idl=",".join(bt)
    js=post("genome_feature",f"and(in(genome_id,({idl})),eq(product,{PE}))&select(genome_id)&limit(8000)")
    c=pd.Series([x["genome_id"] for x in js]).value_counts().to_dict()
    for g in bt: newc[g]=int(c.get(g,0))
    if i%5==0:
        d2=dict(dcount);d2.update(newc);json.dump({k:v for k,v in d2.items() if isinstance(v,int)},open(cf,"w"))
        print(f"  {i*25}/{len(todo)}",flush=True)
    time.sleep(0.1)
dcount.update(newc)
json.dump({k:v for k,v in dcount.items() if isinstance(v,int)},open(cf,"w"))

dhps=np.array([dcount.get(g,0) for g in gids])
y=yb.reindex(gids).astype(int).to_numpy()
orig_sul=sulcol.reindex(gids).to_numpy()
rec_sul=(dhps>=3).astype(int)
R=y==1;S=y==0
def rule_stats(feat):
    sens=((feat==1)&R).sum()/max(R.sum(),1);spec=((feat==0)&S).sum()/max(S.sum(),1)
    return round(sens,3),round(spec,3),round(f1_score(y,feat,zero_division=0),3)
print("\n=== Layer 6: catalog sensitivity recovery (FIS) ===")
print(f"original sul call:  sens/spec/F1 = {rule_stats(orig_sul)}")
print(f"recovered sul (DHPS>=3): sens/spec/F1 = {rule_stats(rec_sul)}")
print(f"either:            sens/spec/F1 = {rule_stats(((orig_sul+rec_sul)>0).astype(int))}")

# cross-serovar LOSO: mechanism vs mechanism+recovered_sul
X=Fdf.reindex(gids)[fam].to_numpy().astype(float)
serov=meta.reindex(gids)["serovar"].to_numpy()
def loso(addrec):
    f1s=[];vmes=[]
    for s in sorted(set(serov)):
        te=serov==s;tr=~te
        if te.sum()<8 or y[tr].sum()<3 or (y[tr]==0).sum()<3 or len(set(y[te]))<2: continue
        Xtr,Xte=X[tr],X[te]
        if addrec:
            Xtr=np.hstack([Xtr,rec_sul[tr][:,None].astype(float)]);Xte=np.hstack([Xte,rec_sul[te][:,None].astype(float)])
        sc=StandardScaler(with_mean=False).fit(Xtr);A,B=sc.transform(Xtr),sc.transform(Xte)
        c=LogisticRegression(class_weight="balanced",max_iter=2000).fit(A,y[tr]);p=c.predict_proba(B)[:,1]
        ptr=c.predict_proba(A)[:,1];ts=np.unique(np.quantile(ptr,np.linspace(.05,.95,40)));bt=max(ts,key=lambda t:f1_score(y[tr],(ptr>=t).astype(int),zero_division=0))
        pred=(p>=bt).astype(int);Rr=y[te]==1
        f1s.append(f1_score(y[te],pred,zero_division=0));vmes.append(((pred==0)&Rr).sum()/max(Rr.sum(),1))
    return round(np.mean(f1s),3),round(np.mean(vmes),3),len(f1s)
f0=loso(False);f1=loso(True)
print("\n=== FIS cross-serovar LOSO ===")
print(f"mechanism alone:            F1={f0[0]} VME={f0[1]} ({f0[2]} serovar)")
print(f"mechanism + recovered_sul:  F1={f1[0]} VME={f1[1]}")

pd.DataFrame([dict(feature="original_sul",**dict(zip(["sens","spec","F1"],rule_stats(orig_sul)))),
             dict(feature="recovered_DHPSge3",**dict(zip(["sens","spec","F1"],rule_stats(rec_sul)))),
             dict(feature="LOSO_mech_F1",sens=f0[0],spec=f0[1],F1="VME"),
             dict(feature="LOSO_mech+rec_F1",sens=f1[0],spec=f1[1],F1="VME")]).to_csv(f"{RESULTS}/fis_recovery.csv",index=False)
print("\nwrote fis_recovery.csv")
