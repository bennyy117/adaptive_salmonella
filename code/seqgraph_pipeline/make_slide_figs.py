"""Generate result figures for the sequence-graph / cross-serovar slide deck."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Arial","font.size":13,"axes.spines.top":False,"axes.spines.right":False})
R="/Users/nloan/Downloads/salmonella/results"
OUT="/Users/nloan/Downloads/salmonella/figures"; import os; os.makedirs(OUT,exist_ok=True)
BLUE="#2F6DB5"; ORANGE="#E08214"; GREEN="#2E8B57"; GREY="#8A8A8A"; RED="#C0392B"

# ---- Fig 1: cross-serovar transfer per drug (accuracy + AUC) ----
ov=pd.read_csv(f"{R}/seqgraph_transfer_overall.csv")
fig,ax=plt.subplots(figsize=(10,4.3))
x=np.arange(len(ov)); w=0.38
ax.bar(x-w/2,ov["acc"],w,label="Accuracy",color=BLUE)
ax.bar(x+w/2,ov["auc"],w,label="AUC",color=ORANGE)
ax.axhline(0.95,ls="--",lw=1,color=GREY)
ax.set_xticks(x); ax.set_xticklabels(ov["drug"]); ax.set_ylim(0.5,1.12); ax.set_ylabel("score")
ax.set_title("Typhimurium → 8 unseen serovars (2,662 genomes): transfer per drug\n(dashed line = paper ~0.95, measured in-serovar)",fontsize=12.5,weight="bold")
for i,(a,u) in enumerate(zip(ov["acc"],ov["auc"])):
    ax.text(i-w/2,a+0.006,f"{a:.2f}",ha="center",fontsize=8); ax.text(i+w/2,u+0.006,f"{u:.2f}",ha="center",fontsize=8)
ax.legend(loc="upper left",frameon=False,ncol=2,fontsize=11); fig.tight_layout(); fig.savefig(f"{OUT}/af_transfer_perdrug.png",dpi=170); plt.close(fig)

# ---- Fig 2: per-serovar accuracy heatmap ----
bd=pd.read_csv(f"{R}/seqgraph_serovar_breakdown.csv")
piv=bd.pivot_table(index="serovar",columns="drug",values="acc")
piv=piv[["AMP","AUG","AXO","CHL","FIS","FOX","TET"]]
fig,ax=plt.subplots(figsize=(9,4.6))
im=ax.imshow(piv.values,cmap="RdYlGn",vmin=0.6,vmax=1.0,aspect="auto")
ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels(piv.columns)
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(piv.index)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v=piv.values[i,j]
        if not np.isnan(v): ax.text(j,i,f"{v:.2f}",ha="center",va="center",fontsize=9,color="black")
ax.set_title("Per-serovar transfer accuracy (mechanism features)",fontsize=13,weight="bold")
fig.colorbar(im,ax=ax,shrink=0.8,label="accuracy"); fig.tight_layout(); fig.savefig(f"{OUT}/af_serovar_heatmap.png",dpi=170); plt.close(fig)

# ---- Fig 3: Stage-1 robustness (random vs blocked F1) ----
s1=pd.read_csv(f"{R}/seqgraph_stage1_baselines.csv")
g=s1.groupby("features")[["rnd_f1","blk_f1"]].mean().reindex(["presence","determ_allele","rule_lookup"])
labels={"presence":"Gene presence/absence\n(paper's representation)","determ_allele":"Allele/mechanism\n(this work)","rule_lookup":"Rule-based\n(mechanism ceiling)"}
fig,ax=plt.subplots(figsize=(9,4.3))
x=np.arange(len(g)); w=0.38
ax.bar(x-w/2,g["rnd_f1"],w,label="random CV",color=GREY)
ax.bar(x+w/2,g["blk_f1"],w,label="lineage-blocked CV",color=BLUE)
for i,(r,b) in enumerate(zip(g["rnd_f1"],g["blk_f1"])):
    ax.text(i-w/2,r+0.012,f"{r:.2f}",ha="center",fontsize=9); ax.text(i+w/2,b+0.012,f"{b:.2f}",ha="center",fontsize=9)
    ax.annotate(f"drop {r-b:.2f}",(i,max(r,b)+0.075),ha="center",fontsize=9.5,color=RED,weight="bold")
ax.set_xticks(x); ax.set_xticklabels([labels[k] for k in g.index],fontsize=10); ax.set_ylim(0,1.22); ax.set_ylabel("mean F1 (7 drugs)")
ax.set_title("Robustness to population structure: mechanism features drop less",fontsize=13,weight="bold")
ax.legend(loc="upper center",frameon=False,ncol=2,fontsize=10.5); fig.tight_layout(); fig.savefig(f"{OUT}/af_stage1_robustness.png",dpi=170); plt.close(fig)

# ---- Fig 4: QRDR fluoroquinolone (association + per-serovar attribution) ----
mech=pd.read_csv(f"{R}/seqgraph_qrdr_serovar_mechanism.csv")
nal=mech[mech.drug=="NAL"].set_index("serovar")["frac_R_explained_by_QRDR"].dropna().sort_values(ascending=False)
fig,axes=plt.subplots(1,2,figsize=(11,4.3))
ax=axes[0]
ax.bar(["QRDR mutant","wild-type"],[0.97,0.09],color=[RED,GREY]); ax.set_ylim(0,1.05); ax.set_ylabel("NAL resistance rate")
ax.text(0,0.99,"0.97",ha="center"); ax.text(1,0.11,"0.09",ha="center")
ax.set_title("NAL resistance vs QRDR mutation\n(sequence-only; AUC 0.75)",fontsize=12,weight="bold")
ax=axes[1]
ax.barh(nal.index[::-1],nal.values[::-1],color=[GREEN if v>=0.5 else ORANGE for v in nal.values[::-1]])
for i,v in enumerate(nal.values[::-1]): ax.text(v+0.01,i,f"{v:.2f}",va="center",fontsize=9)
ax.set_xlim(0,1.05); ax.set_xlabel("fraction of NAL-R explained by QRDR")
ax.set_title("Mechanism heterogeneity across serovars\n(QRDR-driven vs QRDR-independent)",fontsize=12,weight="bold")
fig.tight_layout(); fig.savefig(f"{OUT}/af_qrdr.png",dpi=170); plt.close(fig)

print("saved 4 figures to",OUT)
for f in ["af_transfer_perdrug","af_serovar_heatmap","af_stage1_robustness","af_qrdr"]:
    print("  ",f+".png")
