"""New figures for the audit report deck (operating-point + dark-matter story)."""
import numpy as np, pandas as pd, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"Arial","font.size":12,"axes.spines.top":False,"axes.spines.right":False})
R="/Users/nloan/Downloads/salmonella/results"; OUT="/Users/nloan/Downloads/salmonella/figures"; os.makedirs(OUT,exist_ok=True)
BLUE="#2F6DB5";ORANGE="#E08214";GREEN="#2E8B57";GREY="#8A8A8A";RED="#C0392B";PURPLE="#6A4C93"

# ===== Fig A: representation comparison (full-data, cross-serovar LOSO) =====
pg=pd.read_csv(f"{R}/loso_pangenome_vs_mechanism_FULL.csv")
km=pd.read_csv(f"{R}/loso_kmer_vs_mechanism_FULL.csv")
mech_f1=pg[pg.rep=="mechanism_family"].f1.mean(); mech_auc=pg[pg.rep=="mechanism_family"].auc.mean()
pan_f1=pg[pg.rep=="pangenome_PGFam"].f1.mean(); pan_auc=pg[pg.rep=="pangenome_PGFam"].auc.mean()
km_f1=km[km.rep=="kmer_reffree"].f1.mean(); km_auc=km[km.rep=="kmer_reffree"].auc.mean()
fig,ax=plt.subplots(figsize=(9.5,4.6))
reps=["mechanism\n(curated, 31-dim)","k-mer FracMinHash\n(reference-free)","pan-genome PGFam\n(reference-free)"]
f1s=[mech_f1,km_f1,pan_f1]; aucs=[mech_auc,km_auc,pan_auc]
x=np.arange(3);w=0.38
ax.bar(x-w/2,f1s,w,label="F1",color=BLUE); ax.bar(x+w/2,aucs,w,label="AUC",color=ORANGE)
for i,(a,u) in enumerate(zip(f1s,aucs)):
    ax.text(i-w/2,a+0.008,f"{a:.2f}",ha="center",fontsize=9); ax.text(i+w/2,u+0.008,f"{u:.2f}",ha="center",fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(reps); ax.set_ylim(0,1.05); ax.set_ylabel("cross-serovar LOSO score")
ax.set_title("Representation matters: curated mechanism features win (full external, 2,662 genomes)",fontsize=12.5,weight="bold")
ax.legend(frameon=False,ncol=2,loc="upper right")
ax.set_xlabel("mechanism > k-mer  ΔF1 +0.12 (p=0.001)      mechanism >> pan-genome  ΔF1 +0.15 (p=2.6e-5)",
             fontsize=10,color=GREY,labelpad=10)
fig.tight_layout(); fig.savefig(f"{OUT}/nf_representation.png",dpi=170); plt.close(fig)

# ===== Fig B: operating-point is the bottleneck =====
tg=pd.read_csv(f"{R}/temporal_generalization.csv")
tm=tg.groupby("mode")[["auc","f1","vme"]].mean()
th=pd.read_csv(f"{R}/threshold_transfer.csv").set_index("strategy")
fisrow=pd.read_csv(f"{R}/threshold_transfer_ci.csv").set_index("drug")
fig,axes=plt.subplots(1,2,figsize=(11.5,4.6))
# left: temporal — AUC stays, F1/VME collapse
ax=axes[0]; modes=["random_cv","future"]; lab=["in-distribution","train-old→predict-new"]
xx=np.arange(2);w=0.26
aucs=[tm.loc[m,"auc"] for m in modes]; f1s=[tm.loc[m,"f1"] for m in modes]; vmes=[tm.loc[m,"vme"] for m in modes]
ax.bar(xx-w,aucs,w,label="AUC",color=ORANGE)
ax.bar(xx,f1s,w,label="F1",color=BLUE)
ax.bar(xx+w,vmes,w,label="VME (↓ better)",color=RED)
for i in range(2):
    ax.text(i-w,aucs[i]+0.02,f"{aucs[i]:.2f}",ha="center",fontsize=8.5)
    ax.text(i,f1s[i]+0.02,f"{f1s[i]:.2f}",ha="center",fontsize=8.5)
    ax.text(i+w,vmes[i]+0.02,f"{vmes[i]:.2f}",ha="center",fontsize=8.5)
ax.set_xticks(xx); ax.set_xticklabels(lab,fontsize=10); ax.set_ylim(0,1.2)
ax.set_title("Cross-domain failure = operating-point,\nnot discrimination (AUC stays, F1↓ VME↑)",fontsize=11.5,weight="bold")
ax.legend(frameon=False,fontsize=9,ncol=3,loc="upper center",columnspacing=1.0,handletextpad=0.4)
# right: FIS threshold-transfer recovers VME
ax=axes[1]
cats=["source\nthreshold","few-shot\n(50 labels)","in-dist\nceiling"]
vme=[fisrow.loc["FIS","VME_src"],fisrow.loc["FIS","VME_fewshot"],0.16]
f1=[fisrow.loc["FIS","F1_src"],fisrow.loc["FIS","F1_fewshot"],0.72]
xx=np.arange(3);w=0.38
ax.bar(xx-w/2,vme,w,label="VME (↓)",color=RED); ax.bar(xx+w/2,f1,w,label="F1 (↑)",color=BLUE)
for i,(v,f) in enumerate(zip(vme,f1)):
    ax.text(i-w/2,v+0.02,f"{v:.2f}",ha="center",fontsize=9); ax.text(i+w/2,f+0.02,f"{f:.2f}",ha="center",fontsize=9)
ax.set_xticks(xx); ax.set_xticklabels(cats,fontsize=10); ax.set_ylim(0,1.2)
ax.set_title("FIS: 50 target labels close the gap\n(VME 0.90→0.26, p<0.001)",fontsize=11.5,weight="bold")
ax.legend(frameon=False,fontsize=9,ncol=2,loc="upper center",columnspacing=1.2,handletextpad=0.4)
fig.tight_layout(); fig.savefig(f"{OUT}/nf_operating_point.png",dpi=170); plt.close(fig)

# ===== Fig C: AMR dark matter =====
dm=pd.read_csv(f"{R}/darkmatter_summary.csv").set_index("drug")
dh=pd.read_csv(f"{R}/fis_dhps_copynumber.csv").set_index("group")
fig,axes=plt.subplots(1,3,figsize=(13.5,4.3))
# panel 1: catalog sensitivity per drug
ax=axes[0]; order=["AUG","FOX","TET","CHL","AMP","AXO","FIS"]
vals=[dm.loc[d,"catalog_sens"] for d in order]
cols=[GREEN if v>0.9 else RED for v in vals]
ax.bar(order,vals,color=cols)
for i,v in enumerate(vals): ax.text(i,v+0.02,f"{v:.2f}",ha="center",fontsize=9)
ax.set_ylim(0,1.08); ax.set_ylabel("fraction of R explained\nby known determinant")
ax.set_title("Determinants explain 96-100%\n(6/7 drugs); FIS = 0",fontsize=11,weight="bold")
# panel 2: DHPS copy number by group
ax=axes[1]
grp=["B_FIS_S_noSul(neg)","A_unexplained_FIS_R","C_FIS_R_withSul(pos)"]
labg=["FIS-S\n(control)","FIS-R\nunexplained","FIS-R\nsul-called"]
mc=[dh.loc[g,"mean_copies"] for g in grp]
ax.bar(labg,mc,color=[GREY,RED,GREEN])
for i,v in enumerate(mc): ax.text(i,v+0.1,f"{v:.1f}",ha="center",fontsize=9)
ax.axhline(2,ls="--",lw=1,color=GREY); ax.set_ylabel("mean DHPS copies/genome")
ax.set_title("Hidden sul = extra DHPS copies\n(p=2.5e-19)",fontsize=11,weight="bold")
# panel 3: AMRFinderPlus 2026 recovery
ax=axes[2]
cats=["2019 catalog\n(BV-BRC/NDARO)","AMRFinderPlus\n2026"]
rec=[0.0,0.93]
ax.bar(cats,rec,color=[RED,GREEN])
for i,v in enumerate(rec): ax.text(i,v+0.02,f"{v:.0%}",ha="center",fontsize=10)
ax.set_ylim(0,1.08); ax.set_ylabel("hidden FIS-R genomes\nwith sul detected")
ax.set_title("Current tool recovers it\n(51/55, 100% identity)",fontsize=11,weight="bold")
fig.suptitle("The 'dark matter' of AMR is a catalog artifact, not new biology",fontsize=13,weight="bold",y=1.02)
fig.tight_layout(); fig.savefig(f"{OUT}/nf_darkmatter.png",dpi=170,bbox_inches="tight"); plt.close(fig)

# ===== Fig D: AST-method label artifact =====
fl=pd.read_csv(f"{R}/broth_label_flips.csv").set_index("drug")
fig,axes=plt.subplots(1,2,figsize=(11.5,4.3))
ax=axes[0]
drugs=["NAL","GEN","CHL","TET","FIS","AMP"]
rm=[fl.loc[d,"R_rate_MIC"] for d in drugs]; ro=[fl.loc[d,"R_rate_orig"] for d in drugs]
xx=np.arange(len(drugs));w=0.38
ax.bar(xx-w/2,ro,w,label="mixed-method labels",color=ORANGE); ax.bar(xx+w/2,rm,w,label="broth-MIC (gold std)",color=BLUE)
ax.set_xticks(xx); ax.set_xticklabels(drugs); ax.set_ylabel("resistance rate"); ax.set_ylim(0,0.45)
ax.set_title("Mixed-method labels inflate resistance\n(NAL/GEN/CHL x2-3)",fontsize=11.5,weight="bold")
ax.legend(frameon=False,fontsize=9)
# right: Anatum NAL / Kentucky CIP by method
ax=axes[1]
groups=["Anatum NAL","Kentucky CIP"]
broth=[0.016,0.00]; other=[0.19,0.81]
xx=np.arange(2);w=0.38
ax.bar(xx-w/2,other,w,label="disk / unknown method",color=RED); ax.bar(xx+w/2,broth,w,label="broth-dilution MIC",color=BLUE)
for i,(o,b) in enumerate(zip(other,broth)):
    ax.text(i-w/2,o+0.02,f"{o:.2f}",ha="center",fontsize=9); ax.text(i+w/2,b+0.02,f"{b:.2f}",ha="center",fontsize=9)
ax.set_xticks(xx); ax.set_xticklabels(groups); ax.set_ylim(0,1.0); ax.set_ylabel("resistance rate")
ax.set_title("'Mystery' resistance vanishes under MIC\n(method artifact)",fontsize=11.5,weight="bold")
ax.legend(frameon=False,fontsize=9,loc="upper right")
fig.tight_layout(); fig.savefig(f"{OUT}/nf_artifact.png",dpi=170); plt.close(fig)

print("saved 4 new figures: nf_representation, nf_operating_point, nf_darkmatter, nf_artifact")
