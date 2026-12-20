"""Exp Q: validate the anchor-based QRDR extraction (C9 caveat) against BV-BRC's independent
NDARO point-mutation calls. External NDARO reports gene-level gyrA/parC when a QRDR mutation is
present. Compare my sequence-anchor mutant calls vs BV-BRC presence -> concordance validates extraction."""
import sys, numpy as np, pandas as pd
OLD="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
RESULTS="/Users/nloan/Downloads/salmonella/results"
res=pd.read_csv(f"{OLD}/external/external_qrdr_residues.csv",index_col=0,dtype={0:str}); res.index=res.index.astype(str)
det=pd.read_csv(f"{OLD}/external/external_determ.csv",index_col=0,dtype={0:str}); det.index=det.index.astype(str); det=det[~det.index.duplicated()]
WT={"gyrA_83":"S","gyrA_87":"D","parC_80":"S","parC_84":"E"}

def mycall(cols):
    sub=res[cols]; obs=sub.notna().any(axis=1)
    mut=pd.Series(False,index=res.index)
    for c in cols:
        mut=mut | ((res[c].notna())&(res[c].astype(str)!=WT[c]))
    return mut, obs   # mutant flag, and whether we observed sequence

rows=[]
for gene,cols in [("gyrA",["gyrA_83","gyrA_87"]),("parC",["parC_80","parC_84"])]:
    mymut,obs=mycall(cols)
    bv=det[gene].reindex(res.index).fillna(0).astype(float)>0 if gene in det.columns else pd.Series(False,index=res.index)
    idx=obs & bv.notna()
    a=mymut[idx]; b=bv[idx]
    agree=(a==b).mean()
    both=(a&b).sum(); myonly=(a&~b).sum(); bvonly=(~a&b).sum(); neither=(~a&~b).sum()
    # treat BV-BRC as reference
    sens=both/max((b).sum(),1); spec=neither/max((~b).sum(),1)
    rows.append(dict(gene=gene,n_with_seq=int(idx.sum()),
                     concordance=round(agree,3),
                     both_mut=int(both),my_only=int(myonly),bvbrc_only=int(bvonly),neither=int(neither),
                     sens_vs_bvbrc=round(sens,3),spec_vs_bvbrc=round(spec,3),
                     cohen_kappa=round((agree-((a.mean()*b.mean())+((1-a.mean())*(1-b.mean()))))/(1-((a.mean()*b.mean())+((1-a.mean())*(1-b.mean())))+1e-9),3)))
    print(f"{gene}: concordance {agree:.3f}, both {both}, my-only {myonly}, bvbrc-only {bvonly}, "
          f"sens {sens:.3f} spec {spec:.3f}",flush=True)
out=pd.DataFrame(rows); out.to_csv(f"{RESULTS}/qrdr_extraction_validation.csv",index=False)
print("\n=== QRDR extraction validation vs BV-BRC NDARO ===")
print(out.to_string(index=False))
print("wrote qrdr_extraction_validation.csv")
