"""Freeze the fluoroquinolone / QRDR story: association, per-serovar mechanism attribution,
and the honest cross-serovar transfer picture."""
import pandas as pd, numpy as np
from sklearn.metrics import roc_auc_score
BASE="/private/tmp/claude-501/-Users-nloan-Downloads-salmonella/30fb805d-3c60-412b-8d68-8b02464b475d/scratchpad"
lab=pd.read_csv(f"{BASE}/external/external_labels.csv",index_col=0); lab.index=lab.index.astype(str); lab=lab[~lab.index.duplicated()]
meta=pd.read_csv(f"{BASE}/external/external_meta.csv",index_col=0); meta.index=meta.index.astype(str); meta=meta[~meta.index.duplicated()]
q=pd.read_csv(f"{BASE}/external/external_qrdr.csv",index_col=0); q.index=q.index.astype(str); q=q[~q.index.duplicated()]
idx=lab.index; q=q.reindex(idx); sv=meta.reindex(idx)["serovar"]
mut=q["any_QRDR_mut"].fillna(0)

rows=[]
for drug in ["NAL","CIP"]:
    y=lab[drug]; m=y.notna()
    for s in sorted(sv.dropna().unique()):
        g=m&(sv==s); yy=y[g].astype(int); mm=mut[g]
        R=int(yy.sum()); n=int(g.sum())
        rows.append(dict(drug=drug,serovar=s,n=n,R=R,
            R_with_QRDRmut=int(((yy==1)&(mm==1)).sum()),
            R_wildtype=int(((yy==1)&(mm==0)).sum()),
            frac_R_explained_by_QRDR=(((yy==1)&(mm==1)).sum()/R) if R else np.nan))
tab=pd.DataFrame(rows); tab.to_csv(f"{BASE}/qrdr_serovar_mechanism.csv",index=False)
print("=== per-serovar QRDR mechanism attribution (fraction of R explained by a QRDR mutation) ===")
piv=tab.pivot_table(index="serovar",columns="drug",values="frac_R_explained_by_QRDR")
print(piv.round(2).to_string())

# overall association + necessity
print("\n=== association (any QRDR mutation) ===")
for drug in ["NAL","CIP"]:
    y=lab[drug]; m=y.notna(); d=pd.DataFrame({"y":y[m].astype(int),"mut":mut[m]})
    print(f"{drug}: R-rate  QRDR-mut={d[d.mut==1].y.mean():.2f}  wild-type={d[d.mut==0].y.mean():.2f} | "
          f"single-feature AUC={roc_auc_score(d.y,d.mut):.3f}  (n={len(d)}, R={int(d.y.sum())})")
print("\nwrote qrdr_serovar_mechanism.csv")
