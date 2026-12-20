"""Build protein FASTA of DHPS sequences for AMRFinderPlus --protein test.
Groups: A=hidden (FIS-R, sul-not-called), S=susceptible (folP control), C=sul-called (pos control).
Headers: {genome}|{group}|{copy}. Run current AMRFinder on this -> does it call sul where
the 2019 BV-BRC sp_gene snapshot did not?"""
import sys, os, json, time, urllib.parse, requests, warnings
warnings.filterwarnings("ignore")
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
import pandas as pd
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/dhps_cache"
OUT="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/amr_test";os.makedirs(OUT,exist_ok=True)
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

seqA=json.load(open(f"{CACHE}/seq_A_unexpl.json"))
seqS=json.load(open(f"{CACHE}/seq_S_susc.json"))

# fetch C (sul-called) DHPS seqs
mic=pd.read_csv("/Users/nloan/Downloads/salmonella/results/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
mixed=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});mixed.index=mixed.index.astype(str);mixed=mixed[~mixed.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f});Fdf=C.to_family_matrix(ext_det,fam)
sul=Fdf["sul"] if "sul" in Fdf.columns else pd.Series(0,index=Fdf.index)
import numpy as np
Cc=[g for g in Fdf.index if mixed["FIS"].get(g)==1 and sul.get(g,0)==1]
Cc=list(np.random.RandomState(0).choice(Cc,min(20,len(Cc)),replace=False))
cf=f"{CACHE}/seq_C_pos.json"
if os.path.exists(cf): seqC=json.load(open(cf))
else:
    g2md5={};md5set=set()
    for bt in batches(Cc,30):
        js=post("genome_feature",f"and(in(genome_id,({','.join(bt)})),eq(product,{PE}))&select(genome_id,aa_sequence_md5)&limit(5000)")
        for x in js:
            m=x.get("aa_sequence_md5")
            if m: g2md5.setdefault(x["genome_id"],[]).append(m);md5set.add(m)
    md5seq={}
    for bt in batches(list(md5set),50):
        for x in post("feature_sequence","in(md5,(%s))&select(md5,sequence)&limit(5000)"%",".join(bt)): md5seq[x["md5"]]=x["sequence"]
    seqC={g:[md5seq[m] for m in ms if m in md5seq] for g,ms in g2md5.items()}
    json.dump(seqC,open(cf,"w"))
print(f"C pos-control genomes with DHPS: {len(seqC)}",flush=True)

fa=f"{OUT}/dhps_proteins.faa"
n=0
with open(fa,"w") as fh:
    for grp,d in [("hidden",seqA),("susceptible",seqS),("sulpos",seqC)]:
        for g,seqs in d.items():
            for i,s in enumerate(seqs):
                if s and len(s)>50:
                    fh.write(f">{g}|{grp}|{i}\n{s}\n");n+=1
print(f"wrote {fa} with {n} protein records",flush=True)
