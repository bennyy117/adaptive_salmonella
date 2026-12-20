"""Exp F (C9): expand the QRDR panel beyond gyrA/parC -> gyrB, parE (target-site) plus
efflux regulators marR, acrR. Goal: explain the QRDR(gyrA/parC)-WILDTYPE nalidixic-acid
resistance found serovar-dependently in Anatum/Newport/Montevideo (SEQUENCE_GRAPH summary
sec 4b). Fetch protein sequences from BV-BRC; variant = non-consensus allele; for gyrB/parE
also locate differing residues to check QRDR clustering."""
import sys, os, time, json, collections, warnings, requests, urllib.parse, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
BASE=OLD; RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/qrdr_cache"
os.makedirs(CACHE,exist_ok=True)
API="https://www.bv-brc.org/api"; HD={"Accept":"application/json","Content-Type":"application/x-www-form-urlencoded"}

PRODUCTS={"gyrB":"DNA gyrase subunit B","parE":"DNA topoisomerase IV subunit B",
          "marR":"Multiple antibiotic resistance protein MarR",
          "acrR":"Transcriptional regulator of acrAB operon"}
QRDR_WINDOW={"gyrB":(420,475),"parE":(410,470)}  # 1-based approx QRDR region

def post(ep,body,tries=5):
    for t in range(tries):
        try:
            r=requests.post(f"{API}/{ep}/",data=body,headers=HD,timeout=180)
            if r.status_code==200: return r.json()
        except Exception: pass
        time.sleep(2+3*t)
    print("  !! fail",ep,flush=True); return []
def batches(l,n):
    for i in range(0,len(l),n): yield l[i:i+n]

ext_lab=pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0,dtype={0:str}); ext_lab.index=ext_lab.index.astype(str)
ext_meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0,dtype={0:str}); ext_meta.index=ext_meta.index.astype(str)
qrdr=pd.read_csv(f"{BASE}/external/external_qrdr.csv",index_col=0,dtype={0:str}); qrdr.index=qrdr.index.astype(str)
gids=list(ext_lab.index[ext_lab[["CIP","NAL"]].notna().any(axis=1)])
print("genomes needing extended QRDR:",len(gids),flush=True)

# ---- fetch md5 per gene, then sequences (cached) ----
def fetch_gene(gene,prod):
    cf=f"{CACHE}/{gene}.json"
    if os.path.exists(cf): return json.load(open(cf))
    pe=urllib.parse.quote('"%s"'%prod); g2md5={}; md5set=set()
    for bt in batches(gids,40):
        idl=",".join(bt)
        js=post("genome_feature","and(in(genome_id,(%s)),eq(product,%s))&select(genome_id,aa_sequence_md5)&limit(20000)"%(idl,pe))
        for x in js:
            m=x.get("aa_sequence_md5")
            if m: g2md5[x["genome_id"]]=m; md5set.add(m)
    md5seq={}
    for bt in batches(list(md5set),50):
        js=post("feature_sequence","in(md5,(%s))&select(md5,sequence)&limit(5000)"%",".join(bt))
        for x in js: md5seq[x["md5"]]=x["sequence"]
    data={"g2md5":g2md5,"md5seq":md5seq}
    json.dump(data,open(cf,"w"))
    print(f"  {gene}: {len(g2md5)} genomes, {len(md5seq)} unique seqs",flush=True)
    return data

genes={}
for gene,prod in PRODUCTS.items():
    genes[gene]=fetch_gene(gene,prod)

# ---- per gene: consensus + variant flag + (gyrB/parE) differing residues ----
feat=pd.DataFrame(index=gids)
detail={}
for gene,data in genes.items():
    g2md5=data["g2md5"]; md5seq=data["md5seq"]
    seqs=[md5seq[m] for m in g2md5.values() if m in md5seq]
    if not seqs:
        print(f"  {gene}: no seqs, skip",flush=True); continue
    cons=collections.Counter(seqs).most_common(1)[0][0]
    var=[]; nwin=[]
    for g in gids:
        m=g2md5.get(g); s=md5seq.get(m) if m else None
        if s is None: var.append(np.nan); nwin.append(np.nan); continue
        v=int(s!=cons); var.append(v)
        # count QRDR-window differences if same length
        if gene in QRDR_WINDOW and len(s)==len(cons):
            a,b=QRDR_WINDOW[gene]; d=sum(1 for i in range(a-1,min(b,len(s))) if s[i]!=cons[i]); nwin.append(d)
        else: nwin.append(np.nan)
    feat[f"{gene}_variant"]=var
    if gene in QRDR_WINDOW: feat[f"{gene}_qrdrwin_diffs"]=nwin
    detail[gene]=dict(consensus_len=len(cons),n_obs=int(np.nansum([x is not None for x in var])))
    print(f"  {gene}: consensus len {len(cons)}, variant fraction {np.nanmean(var):.3f} (n_obs={int(pd.Series(var).notna().sum())})",flush=True)

feat.to_csv(f"{RESULTS}/external_qrdr_extended.csv")

# ---- analysis: explain gyrA/parC-wildtype NAL/CIP resistance ----
qcol="any_QRDR_mut"
merged=feat.join(qrdr[[qcol]]).join(ext_lab[["CIP","NAL"]]).join(ext_meta[["serovar"]])
ext_feats=[c for c in feat.columns if c.endswith("_variant")]
merged["any_extended"]=merged[ext_feats].max(axis=1)

rows=[]
for drug in ["NAL","CIP"]:
    sub=merged.dropna(subset=[drug])
    # among gyrA/parC wild-type
    wt=sub[sub[qcol]==0]
    for scope,dfx in [("all",sub),("gyrA/parC-wildtype",wt)]:
        r=dfx[dfx[drug]==1];
        for featname in ext_feats+["any_extended"]:
            d=dfx.dropna(subset=[featname])
            if len(d)<20: continue
            rv=d[d[featname]==1][drug].mean(); rw=d[d[featname]==0][drug].mean()
            rows.append(dict(drug=drug,scope=scope,feature=featname,
                             n=len(d),n_var=int((d[featname]==1).sum()),
                             R_rate_variant=round(rv,3) if not np.isnan(rv) else np.nan,
                             R_rate_consensus=round(rw,3) if not np.isnan(rw) else np.nan))
pd.DataFrame(rows).to_csv(f"{RESULTS}/qrdr_extended_association.csv",index=False)
print("\n=== extended-mechanism association (R-rate by variant presence) ===")
print(pd.DataFrame(rows).to_string(index=False))

# ---- per-serovar: NAL-R that is gyrA/parC-wildtype, explained by extended? ----
srows=[]
for sv in sorted(merged["serovar"].dropna().unique()):
    d=merged[(merged.serovar==sv)].dropna(subset=["NAL"])
    nalR=d[d.NAL==1];
    if len(nalR)<5: continue
    wtR=nalR[nalR[qcol]==0]  # NAL-R but gyrA/parC wildtype (the "unexplained")
    expl=wtR.dropna(subset=["any_extended"])
    srows.append(dict(serovar=sv,n_NAL_R=len(nalR),
                      frac_gyrAparC_wt_amongR=round((nalR[qcol]==0).mean(),3),
                      n_unexplained=len(wtR),
                      frac_unexplained_with_extended=round(expl["any_extended"].mean(),3) if len(expl) else np.nan))
pd.DataFrame(srows).to_csv(f"{RESULTS}/qrdr_extended_serovar.csv",index=False)
print("\n=== per-serovar: NAL-R gyrA/parC-wildtype explained by gyrB/parE/efflux? ===")
print(pd.DataFrame(srows).to_string(index=False))
print("\nwrote external_qrdr_extended.csv, qrdr_extended_association.csv, qrdr_extended_serovar.csv")
