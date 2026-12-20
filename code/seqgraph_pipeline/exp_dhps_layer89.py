"""Layers 8+9 of the dark-matter arc.
 (8) MIC dose-response: do recovered-sul (DHPS copy>=3) genomes have higher FIS MIC than DHPS<3?
     And does DHPS copy number correlate with MIC magnitude? (functional confirmation)
 (9) HGT/integron signature: is the hidden sul co-located with class-1 integron cassette markers
     (dfrA/aadA/qac/tet), and is it clonally/serovar-distributed?"""
import sys, os, json, re, collections, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from scipy.stats import mannwhitneyu, spearmanr
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
sys.path.insert(0,OLD); import canon as C
RESULTS="/Users/nloan/Downloads/salmonella/results"
CACHE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/dhps_cache"
PROV="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/1785cce0-b28d-4dc3-8c7f-253a090711ad/scratchpad/prov_cache/genome_amr.json"

# DHPS counts (from Layer 6 cache)
dcount=json.load(open(f"{CACHE}/fis_all.json"))
for tag in ["A","B","C"]:
    p=f"{CACHE}/{tag}.json"
    if os.path.exists(p):
        for g,v in json.load(open(p)).items(): dcount.setdefault(g,len(v))
dcount={g:(v if isinstance(v,int) else len(v)) for g,v in dcount.items()}

# FIS broth MIC (log2 mg/L, median per genome)
recs=json.load(open(PROV)); vals=collections.defaultdict(list)
for r in recs:
    if r.get("antibiotic")=="sulfisoxazole" and (r.get("laboratory_typing_method") or "")=="Broth dilution":
        mv=r.get("measurement")
        if mv in (None,"","NA"): continue
        try: x=float(re.sub(r"[<>=]","",str(mv)))
        except: continue
        if x>0: vals[str(r["genome_id"])].append(x)
mic={g:np.log2(np.median(v)) for g,v in vals.items()}

meta=pd.read_csv(f"{OLD}/external/external_meta.csv",index_col=0,dtype={0:str});meta.index=meta.index.astype(str);meta=meta[~meta.index.duplicated()]
ext_det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str});ext_det.index=ext_det.index.astype(str);ext_det=ext_det[~ext_det.index.duplicated()]
fam=sorted({f for c in ext_det.columns for f in [C.canon(c)] if f});Fdf=C.to_family_matrix(ext_det,fam)

g=[x for x in dcount if x in mic]
dh=np.array([dcount[x] for x in g]); mc=np.array([mic[x] for x in g])
rec=dh>=3
print(f"genomes with DHPS count + FIS MIC: {len(g)}",flush=True)

# --- Layer 8: dose-response ---
print("\n=== Layer 8: MIC dose-response ===")
print(f"FIS MIC (log2) recovered-sul(DHPS>=3) median={np.median(mc[rec]):.1f} (n={rec.sum()}) vs "
      f"DHPS<3 median={np.median(mc[~rec]):.1f} (n={(~rec).sum()})")
print(f"  Mann-Whitney p={mannwhitneyu(mc[rec],mc[~rec]).pvalue:.2e}")
rho,pp=spearmanr(dh,mc)
print(f"  Spearman DHPS copy vs MIC: rho={rho:.3f} p={pp:.2e}")
# per-copy mean MIC
tab=pd.DataFrame({"copies":dh,"mic":mc}).groupby("copies")["mic"].agg(["mean","count"]).round(2)
print("  mean log2-MIC by DHPS copy number:\n",tab.to_string())

# --- Layer 9: integron/HGT signature ---
print("\n=== Layer 9: integron cassette co-occurrence & serovar spread ===")
markers=["dfrA","aadA","qac","tet","sul"]
recg=[x for x in g if dcount[x]>=3]
rows=[]
for mk in markers:
    if mk in Fdf.columns:
        car=Fdf[mk].reindex(recg).fillna(0).astype(int)
        rows.append(dict(cassette_marker=mk,frac_in_recovered_sul=round(car.mean(),3)))
print(pd.DataFrame(rows).to_string(index=False))
sv=meta["serovar"].reindex(recg)
print("\nrecovered-sul (hidden integron) genomes by serovar:")
print(sv.value_counts().to_string())
# serovar enrichment: frac recovered among FIS-tested per serovar
allsv=meta["serovar"].reindex(g)
enr=pd.DataFrame({"serovar":allsv.values,"rec":rec}).groupby("serovar")["rec"].agg(["mean","sum","count"]).round(3)
print("\nfrac recovered-sul among FIS-tested, by serovar:\n",enr.to_string())
pd.DataFrame({"genome":g,"dhps":dh,"mic_log2":mc,"recovered":rec,"serovar":allsv.values}).to_csv(f"{RESULTS}/fis_dhps_layer89.csv",index=False)
print("\nwrote fis_dhps_layer89.csv")
