"""Deep-dive: is the FIS 'dark matter' a DETECTION gap (acquired sul present but annotated generically
as 'Dihydropteroate synthase') or a truly novel/chromosomal mechanism? Native Salmonella folP = 1 DHPS
copy; extra DHPS copies almost certainly = acquired sul (sul1/2/3 are alternative DHPS). Compare DHPS
copy-number distributions across: (A) unexplained FIS-R (broth-MIC R, no sul called), (B) FIS-S no sul
(neg control), (C) FIS-R WITH sul called (pos control)."""
import sys, os, json, time, warnings, urllib.parse, requests, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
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

ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
mic=pd.read_csv(f"{RESULTS}/external_labels_brothMIC.csv",index_col=0,dtype={0:str});mic.index=mic.index.astype(str);mic=mic[~mic.index.duplicated()]
mixed=pd.read_csv(f"{OLD}/external/external_labels.csv",index_col=0,dtype={0:str});mixed.index=mixed.index.astype(str);mixed=mixed[~mixed.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f})
Fdf=C.to_family_matrix(ext_det,fam); sul=Fdf["sul"] if "sul" in Fdf.columns else pd.Series(0,index=Fdf.index)
yb=mic["FIS"].reindex(Fdf.index); ym=mixed["FIS"].reindex(Fdf.index)

A=[g for g in Fdf.index if yb.get(g)==1 and sul.get(g,0)==0]                      # unexplained FIS-R
B=[g for g in Fdf.index if yb.get(g)==0 and sul.get(g,0)==0]                      # FIS-S, no sul (neg ctrl)
Cc=[g for g in Fdf.index if ym.get(g)==1 and sul.get(g,0)==1]                     # FIS-R WITH sul (pos ctrl)
B=list(RNG.choice(B,min(100,len(B)),replace=False)); Cc=list(RNG.choice(Cc,min(100,len(Cc)),replace=False))
print(f"A unexplained-R={len(A)}  B S-noSul={len(B)}  C R-withSul={len(Cc)}",flush=True)

def dhps_count(gids,tag):
    cf=f"{CACHE}/{tag}.json"
    if os.path.exists(cf): return json.load(open(cf))
    out={}
    for i,g in enumerate(gids):
        js=post("genome_feature",f"and(eq(genome_id,{g}),eq(product,{PE}))&select(patric_id,aa_length)&limit(50)")
        out[g]=[x.get("aa_length") for x in js]
        if i%20==0: print(f"  [{tag}] {i}/{len(gids)}",flush=True)
        time.sleep(0.1)
    json.dump(out,open(cf,"w")); return out

dA=dhps_count(A,"A");dB=dhps_count(B,"B");dC=dhps_count(Cc,"C")
def summ(d):
    cnts=[len(v) for v in d.values()]
    return dict(n=len(cnts),mean_copies=round(np.mean(cnts),2),median=int(np.median(cnts)),
                pct_ge2=round(np.mean([c>=2 for c in cnts]),3),pct_ge3=round(np.mean([c>=3 for c in cnts]),3))
rows=[dict(group="A_unexplained_FIS_R",**summ(dA)),
      dict(group="B_FIS_S_noSul(neg)",**summ(dB)),
      dict(group="C_FIS_R_withSul(pos)",**summ(dC))]
out=pd.DataFrame(rows);out.to_csv(f"{RESULTS}/fis_dhps_copynumber.csv",index=False)
print("\n=== DHPS (dihydropteroate synthase) copy number by group ===")
print(out.to_string(index=False))
# interpretation
from scipy.stats import mannwhitneyu
cA=[len(v) for v in dA.values()];cB=[len(v) for v in dB.values()];cC=[len(v) for v in dC.values()]
print(f"\nA vs B (unexplained-R vs S): MWU p={mannwhitneyu(cA,cB).pvalue:.2e}")
print(f"A vs C (unexplained-R vs sul-positive): MWU p={mannwhitneyu(cA,cC).pvalue:.2e}")
print("wrote fis_dhps_copynumber.csv")
