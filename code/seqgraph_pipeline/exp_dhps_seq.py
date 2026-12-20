"""Final confirmation: are the extra DHPS copies in unexplained FIS-R genomes actually acquired sul
(sul1/2/3) rather than folP paralogs? Fetch DHPS protein sequences for unexplained-R genomes, compare
(protein 4-mer cosine) to (a) sul references from AMRProt and (b) native folP consensus (modal DHPS in
susceptibles). If genomes carry a DHPS copy matching sul >> folP, acquired sul is confirmed present."""
import sys, os, json, time, warnings, urllib.parse, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"; RNG=np.random.RandomState(7)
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

# --- sul references from AMRProt ---
def parse_sul():
    refs={}; cur=None; buf=[]
    for line in open(f"{OLD}/amrfinder_ref/AMRProt"):
        if line.startswith(">"):
            if cur and buf and C.canon(cur)=="sul": refs[cur]="".join(buf)
            p=line[1:].strip().split("|"); cur=p[4] if len(p)>=6 else p[-1]; buf=[]
        else: buf.append(line.strip())
    if cur and buf and C.canon(cur)=="sul": refs[cur]="".join(buf)
    return refs
sul_refs=parse_sul()
print("sul references:",list(sul_refs.keys()),flush=True)

# --- groups ---
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mic=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f});Fdf=C.to_family_matrix(ext_det,fam)
sul=Fdf["sul"] if "sul" in Fdf.columns else pd.Series(0,index=Fdf.index); yb=mic["FIS"].reindex(Fdf.index)
A=[g for g in Fdf.index if yb.get(g)==1 and sul.get(g,0)==0]                 # unexplained FIS-R
S=[g for g in Fdf.index if yb.get(g)==0 and sul.get(g,0)==0]; S=list(RNG.choice(S,40,replace=False))  # susceptibles -> folP

def fetch_dhps_seqs(gids,tag):
    cf=f"{CACHE}/seq_{tag}.json"
    if os.path.exists(cf): return json.load(open(cf))
    g2md5={}; md5set=set()
    for bt in batches(gids,30):
        idl=",".join(bt)
        js=post("genome_feature",f"and(in(genome_id,({idl})),eq(product,{PE}))&select(genome_id,aa_sequence_md5,aa_length)&limit(5000)")
        for x in js:
            m=x.get("aa_sequence_md5")
            if m: g2md5.setdefault(x["genome_id"],[]).append(m); md5set.add(m)
    md5seq={}
    for bt in batches(list(md5set),50):
        js=post("feature_sequence","in(md5,(%s))&select(md5,sequence)&limit(5000)"%",".join(bt))
        for x in js: md5seq[x["md5"]]=x["sequence"]
    out={g:[md5seq[m] for m in ms if m in md5seq] for g,ms in g2md5.items()}
    json.dump(out,open(cf,"w")); print(f"  [{tag}] {len(out)} genomes, {len(md5seq)} uniq seqs",flush=True)
    return out
seqA=fetch_dhps_seqs(A,"A_unexpl"); seqS=fetch_dhps_seqs(S,"S_susc")

# folP consensus = modal DHPS among susceptibles
import collections
allS=[s for v in seqS.values() for s in v]
folP=collections.Counter(allS).most_common(1)[0][0]
print(f"folP consensus len={len(folP)}; sul ref lens={[len(s) for s in sul_refs.values()]}",flush=True)

# 4-mer cosine similarity model
def km(s,k=4): return " ".join(s[i:i+k] for i in range(len(s)-k+1))
refnames=["folP"]+list(sul_refs.keys()); refseqs=[folP]+list(sul_refs.values())
vec=TfidfVectorizer(token_pattern=r"[^ ]+").fit([km(s) for s in refseqs])
refmat=vec.transform([km(s) for s in refseqs])

def classify(seq):
    v=vec.transform([km(seq)]); sims=cosine_similarity(v,refmat)[0]
    j=int(np.argmax(sims)); return refnames[j], round(float(sims[j]),3), round(float(sims[0]),3)  # best, bestsim, folP sim

rows=[]; genome_has_sul=0
for g in A:
    labs=[classify(s) for s in seqA.get(g,[])]
    sul_like=[l for l in labs if l[0]!="folP" and l[1]>=0.5]
    if sul_like: genome_has_sul+=1
    rows.append(dict(genome=g,n_dhps=len(labs),copies=";".join(f"{l[0]}({l[1]})" for l in labs),
                     has_sul_like=bool(sul_like)))
det=pd.DataFrame(rows); det.to_csv(f"{RESULTS}/fis_dhps_seqclass.csv",index=False)
print(f"\n=== DHPS copy classification in {len(A)} unexplained FIS-R genomes ===")
print(f"genomes with >=1 sul-like DHPS copy: {genome_has_sul}/{len([g for g in A if seqA.get(g)])} "
      f"(of those with fetched seq)")
# breakdown of which sul
allcls=[classify(s) for g in A for s in seqA.get(g,[])]
bc=collections.Counter(l[0] for l in allcls if l[1]>=0.5)
print("DHPS copy best-match distribution (sim>=0.5):",dict(bc))
print("wrote fis_dhps_seqclass.csv")
