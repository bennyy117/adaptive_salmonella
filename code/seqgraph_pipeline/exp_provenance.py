"""Exp H (C6): audit provenance of external AST labels (testing_standard, method,
measurement) and test the 'Anatum NAL-R is a phenotyping artifact' hypothesis.
Fetch genome_amr detail from BV-BRC; break NAL/CIP resistance down by method/standard/year;
compare Anatum/Newport (unexplained by QRDR+extended) vs QRDR-driven serovars."""
import sys, os, time, json, collections, warnings, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
BASE=OLD; RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/prov_cache"; os.makedirs(CACHE,exist_ok=True)
API="https://www.bv-brc.org/api"; HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}
DRUGAB={"ciprofloxacin":"CIP","nalidixic acid":"NAL","ampicillin":"AMP","tetracycline":"TET"}

def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=180)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    return []
def batches(l,n):
    for i in range(0,len(l),n): yield l[i:i+n]

ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0,dtype={0:str}); ext_meta.index=ext_meta.index.astype(str)
ext_meta=ext_meta[~ext_meta.index.duplicated()]
gids=list(ext_meta.index)
print("external genomes:",len(gids),flush=True)

cf=f"{CACHE}/genome_amr.json"
if os.path.exists(cf):
    recs=json.load(open(cf))
else:
    recs=[]
    for i,bt in enumerate(batches(gids,40)):
        idl=",".join(bt)
        js=post("genome_amr","in(genome_id,(%s))&select(genome_id,antibiotic,resistant_phenotype,"
                "testing_standard,laboratory_typing_method,measurement,measurement_unit,measurement_sign)&limit(20000)"%idl)
        recs+=js
        if i%5==0: print(f"  fetched {len(recs)} records ({i} batches)",flush=True)
    json.dump(recs,open(cf,"w"))
print("total genome_amr records:",len(recs),flush=True)

df=pd.DataFrame(recs)
df=df[df["antibiotic"].isin(DRUGAB.keys())].copy()
df["drug"]=df["antibiotic"].map(DRUGAB)
df["serovar"]=df["genome_id"].map(ext_meta["serovar"])
df["R"]=(df["resistant_phenotype"]=="Resistant").astype(int)
df["method"]=df["laboratory_typing_method"].fillna("(unknown)")
df["standard"]=df["testing_standard"].fillna("(unknown)")

# overall method/standard distribution
print("\n=== method distribution (NAL) ===")
nal=df[df.drug=="NAL"]
print(nal["method"].value_counts().to_dict())
print("standard:",nal["standard"].value_counts().to_dict())

# NAL-R rate by serovar x method
rows=[]
for drug in ["NAL","CIP"]:
    d=df[df.drug==drug]
    for sv in sorted(d["serovar"].dropna().unique()):
        s=d[d.serovar==sv]
        for meth in sorted(s["method"].unique()):
            sm=s[s.method==meth]
            if len(sm)<5: continue
            rows.append(dict(drug=drug,serovar=sv,method=meth,n=len(sm),
                             R_rate=round(sm["R"].mean(),3),
                             years=f"{int(sm['genome_id'].map(pd.to_numeric(ext_meta['year'],errors='coerce')).min() or 0)}" ))
prov=pd.DataFrame(rows)
prov.to_csv(f"{RESULTS}/label_provenance_audit.csv",index=False)
print("\n=== NAL/CIP R-rate by serovar x method (n>=5) ===")
print(prov.to_string(index=False))

# focus: Anatum & Newport NAL by method vs QRDR-driven (Kentucky/Enteritidis)
print("\n=== Anatum/Newport vs Kentucky/Enteritidis: NAL-R by method ===")
foc=df[(df.drug=="NAL")&(df.serovar.isin(["Anatum","Newport","Kentucky","Enteritidis"]))]
piv=foc.pivot_table(index="serovar",columns="method",values="R",aggfunc=["mean","count"])
print(piv.round(3).to_string())
print("\nwrote label_provenance_audit.csv")
