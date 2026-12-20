"""Layers 10/11/13 — stress-test & extend the dark-matter arc.
 (10) TEST (not assume) the pESI hypothesis: per-serovar determinant co-occurrence profile of the
      hidden-sul genomes. pESI cargo ~ tet(A)+aadA1+dfrA14+sul1(+blaCTX-M-65). Layer-9 showed
      dfrA/aadA=0 overall -> verify per serovar, revise claim honestly.
 (11) Resolve the DHPS baseline=2 in susceptibles: classify the native DHPS copies (folP vs paralog).
 (13) Temporal epidemiology: are hidden-sul genomes recent (emergence signature)?"""
import sys, os, json, collections, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from scipy.stats import mannwhitneyu
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/dhps_cache"

dcount=json.load(open(f"{CACHE}/fis_all.json"))
for tag in ["A","B","C"]:
    p=f"{CACHE}/{tag}.json"
    if os.path.exists(p):
        for g,v in json.load(open(p)).items(): dcount.setdefault(g,len(v))
dcount={g:(v if isinstance(v,int) else len(v)) for g,v in dcount.items()}

meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});meta.index=meta.index.astype(str);meta=meta[~meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f});Fdf=C.to_family_matrix(ext_det,fam)
sulcalled=Fdf["sul"] if "sul" in Fdf.columns else pd.Series(0,index=Fdf.index)
allhi=[g for g in dcount if dcount[g]>=3 and g in Fdf.index]
rec=[g for g in allhi if sulcalled.get(g,0)==0]   # HIDDEN = DHPS>=3 AND sul NOT called
print(f"DHPS>=3 total={len(allhi)}; of which sul-CALLED={len(allhi)-len(rec)}, HIDDEN(sul-not-called)={len(rec)}",flush=True)
print(f"-> DHPS>=3 predicts sul presence: {round((len(allhi)-len(rec))/max(len(allhi),1),3)} already-called + rest hidden",flush=True)

# --- Layer 10: per-serovar cargo profile ---
cargo=["tet","aadA","dfrA","aph","floR","qac","blaCTX-M","blaCMY","sul","ant"]
cargo=[c for c in cargo if c in Fdf.columns]
sv=meta["serovar"].reindex(rec)
print("\n=== Layer 10: hidden-sul cargo co-occurrence by serovar (pESI test) ===")
rows=[]
for s in sorted(sv.dropna().unique()):
    gg=[g for g in rec if meta["serovar"].get(g)==s]
    if len(gg)<3: continue
    prof={c:round(Fdf.loc[gg,c].mean(),2) for c in cargo}
    rows.append(dict(serovar=s,n=len(gg),**prof))
prof=pd.DataFrame(rows); print(prof.to_string(index=False))
prof.to_csv(f"{RESULTS}/darkmatter_layer10_cargo.csv",index=False)
print("pESI cargo classic = tet(A)+aadA1+dfrA14+sul1(+blaCTX-M-65). Judge per serovar above.")

# --- Layer 11: resolve baseline DHPS in susceptibles ---
print("\n=== Layer 11: native DHPS baseline (susceptible genomes) ===")
try:
    seqS=json.load(open(f"{CACHE}/seq_S_susc.json"))
    allS=[s for v in seqS.values() for s in v]
    uniq=collections.Counter(allS)
    # sul refs + folP
    def parse_sul():
        refs={};cur=None;buf=[]
        for line in open(f"{OLD}/amrfinder_ref/AMRProt"):
            if line.startswith(">"):
                if cur and buf and C.canon(cur)=="sul": refs[cur]="".join(buf)
                p=line[1:].strip().split("|");cur=p[4] if len(p)>=6 else p[-1];buf=[]
            else:buf.append(line.strip())
        if cur and buf and C.canon(cur)=="sul": refs[cur]="".join(buf)
        return refs
    sr=parse_sul()
    km=lambda s,k=4:" ".join(s[i:i+k] for i in range(len(s)-k+1))
    names=list(sr.keys()); refseqs=list(sr.values())
    vec=TfidfVectorizer(token_pattern=r"[^ ]+").fit([km(s) for s in refseqs]+[km(s) for s in uniq])
    rm=vec.transform([km(s) for s in refseqs])
    for seq,ct in uniq.most_common(6):
        sim=cosine_similarity(vec.transform([km(seq)]),rm)[0]
        best=names[int(np.argmax(sim))]; bs=round(float(np.max(sim)),2)
        print(f"  len={len(seq)} n={ct}: best sul-ref match={best}({bs}) -> {'sul-like' if bs>=0.5 else 'native folP/paralog'}")
except Exception as e: print("  (seqS cache missing)",e)

# --- Layer 13: temporal ---
print("\n=== Layer 13: temporal emergence of hidden-sul ===")
yr=pd.to_numeric(meta["year"],errors="coerce")
allfis=[g for g in dcount if g in Fdf.index]
recset=set(rec)
yr_rec=yr.reindex(rec).dropna(); yr_non=yr.reindex([g for g in allfis if g not in recset]).dropna()
print(f"hidden-sul median year={yr_rec.median():.0f} (IQR {yr_rec.quantile(.25):.0f}-{yr_rec.quantile(.75):.0f}) "
      f"vs others median={yr_non.median():.0f}; MWU p={mannwhitneyu(yr_rec,yr_non).pvalue:.2e}")
for s in ["Infantis","Heidelberg","Newport"]:
    gg=[g for g in rec if meta["serovar"].get(g)==s]; yy=yr.reindex(gg).dropna()
    if len(yy): print(f"  {s} hidden-sul: n={len(yy)} year {int(yy.min())}-{int(yy.max())}, median {int(yy.median())}")
print("\nwrote darkmatter_layer10_cargo.csv")
