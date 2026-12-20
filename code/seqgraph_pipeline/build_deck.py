"""Build slides/27_cross_serovar.pptx matching the existing single-direction template
(16:9, Arial, blank layout; title 40/bold, header 30/bold, body 22 bullets)."""
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from PIL import Image

FIG="/Users/nloan/Downloads/salmonella/figures"
OUT="/Users/nloan/Downloads/salmonella/slides/27_cross_serovar.pptx"
BLACK=RGBColor(0,0,0); GREY=RGBColor(0x5A,0x5A,0x5A)
STUDY="Antibiotic-aware Adaptive Feature Fusion for Salmonella Antimicrobial Resistance Prediction"

prs=Presentation(); prs.slide_width=Inches(13.333); prs.slide_height=Inches(7.5)
BLANK=prs.slide_layouts[6]

def tb(slide,l,t,w,h):
    b=slide.shapes.add_textbox(Inches(l),Inches(t),Inches(w),Inches(h)); b.text_frame.word_wrap=True; return b
def setrun(p,text,size,bold=False,color=BLACK):
    r=p.add_run(); r.text=text; f=r.font; f.name="Arial"; f.size=Pt(size); f.bold=bold; f.color.rgb=color; return r

def title_slide(title,subtitle):
    s=prs.slides.add_slide(BLANK)
    setrun(tb(s,0.9,2.4,11.5,2.0).text_frame.paragraphs[0],title,40,True,BLACK)
    setrun(tb(s,0.9,4.2,11.5,1.2).text_frame.paragraphs[0],subtitle,20,False,GREY)
    setrun(tb(s,0.9,6.4,11.5,0.8).text_frame.paragraphs[0],STUDY,16,False,GREY)

def content_slide(header,bullets):
    s=prs.slides.add_slide(BLANK)
    setrun(tb(s,0.7,0.5,12.0,1.0).text_frame.paragraphs[0],header,30,True,BLACK)
    tf=tb(s,0.9,1.8,11.5,5.0).text_frame
    for i,bl in enumerate(bullets):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph()
        p.space_after=Pt(14)
        setrun(p,"•  "+bl,22,False,BLACK)

def result_slide(header,img,caption):
    s=prs.slides.add_slide(BLANK)
    setrun(tb(s,0.7,0.4,12.0,0.9).text_frame.paragraphs[0],header,30,True,BLACK)
    iw,ih=Image.open(img).size; ar=ih/iw
    w=Inches(11.5); h=Emu(int(w*ar))
    if h>Inches(4.7): h=Inches(4.7); w=Emu(int(h/ar))
    left=Inches(0.9)+ (Inches(11.5)-w)//2
    s.shapes.add_picture(img,left,Inches(1.55),width=w,height=h)
    setrun(tb(s,0.9,6.75,11.5,0.55).text_frame.paragraphs[0],caption,13,False,GREY)

# ---- 0 title ----
title_slide("Sequence Graphs & Cross-Serovar Transfer",
            "Allele/mechanism sequence features that generalize to unseen Salmonella serovars  (Direction AF)")
# ---- 1 context ----
content_slide("Context",[
 "Baseline: You et al., Engineering 2025 — ~95% accuracy, but only WITHIN a single serovar.",
 "The 1,167 study genomes are ALL serovar Typhimurium and ~97–99% one clonal lineage.",
 "Prior graph attempts (Direction AE) used gene presence/absence and hit a parity ceiling.",
 "Open question the paper never tested: does the model generalize to OTHER serovars?"])
# ---- 2 objective ----
content_slide("Objective",[
 "Move from gene presence/absence to allele/mechanism SEQUENCE features.",
 "Build an AMR-determinant sequence-similarity graph (nodes = alleles, edges = protein similarity).",
 "Test cross-serovar transfer: train on Typhimurium, predict unseen serovars.",
 "Report clinical error rates (VME/ME) under population-aware evaluation (Q1 standard)."])
# ---- 3 data & method ----
content_slide("Data & Method",[
 "Internal: 1,167 Typhimurium; 7 drugs; allele determinants from NARMS AMRFinderPlus.",
 "External (BV-BRC): 2,662 non-Typhimurium genomes, 8 serovars, real AST + NDARO determinants.",
 "Representations: gene-family multi-hot, sequence-graph embedding, rule-based lookup.",
 "QRDR: downloaded real gyrA/parC protein sequences; read codons S83/D87, S80/E84.",
 "Evaluation: random 5×5 CV, sub-lineage-blocked CV, and Typhimurium → external transfer."])
# ---- 4 metrics ----
content_slide("Evaluation Metrics",[
 "F1 (primary for imbalance), balanced accuracy, AUC.",
 "Clinical: Very Major Error (called S when truly R) and Major Error (called R when truly S).",
 "Both random and population-blocked CV (Hu et al. 2024; Cao et al. 2025).",
 "Comparators: gene presence/absence and rule-based ResFinder/AMRFinder-style lookup."])
# ---- 5-8 results ----
result_slide("Results (1/4): Cross-serovar transfer","%s/af_transfer_perdrug.png"%FIG,
 "Train Typhimurium → test 8 unseen serovars (2,662 genomes): mean accuracy 0.926, AUC 0.962.")
result_slide("Results (2/4): Per-serovar consistency","%s/af_serovar_heatmap.png"%FIG,
 "Transfer accuracy 0.87–0.97 across all 8 serovars (weakest FIS/CHL, strongest FOX/AXO/TET).")
result_slide("Results (3/4): Robustness to population structure","%s/af_stage1_robustness.png"%FIG,
 "Allele/mechanism features drop far less under lineage-blocked CV; VME 0.170 → 0.126.")
result_slide("Results (4/4): Fluoroquinolone QRDR mutations","%s/af_qrdr.png"%FIG,
 "QRDR mutations (sequence-only, invisible to gene presence/absence) are necessary for resistance; transfer bounded by mechanism heterogeneity.")
# ---- 9 key findings ----
content_slide("Key Findings",[
 "Mechanism/allele features transfer to unseen serovars (0.926 acc / 0.962 AUC) — the paper's accessory-genome representation cannot.",
 "They are more lineage-robust: very-major-error 0.170 → 0.126 under blocked CV.",
 "QRDR point mutations are necessary for fluoroquinolone resistance (NAL R-rate 0.97 vs 0.09).",
 "The sequence graph groups mechanisms (blaCMY↔blaFOX) and harmonizes allele names across databases."])
# ---- 10 limitations ----
content_slide("Limitations / Current Issues",[
 "Determinant features derive from AMRFinderPlus → partial curation circularity.",
 "No reference-free k-mer/unitig baseline yet (Q1-mandated comparator).",
 "Presence/absence non-transfer shown qualitatively, not yet quantified (PGFam).",
 "No bootstrap CIs / significance tests on transfer results.",
 "External AST is a convenience sample (label noise, sampling bias) → metrics likely optimistic.",
 "Graph embedding does not improve accuracy (honest negative)."])
# ---- 11 future work ----
content_slide("Future Work",[
 "Add k-mer/unitig baseline + portable pan-genome (PGFam) contrast.",
 "Bootstrap confidence intervals and paired significance tests on all tables.",
 "MIC regression with essential agreement (±1 dilution) using existing MIC data.",
 "Audit external label provenance; de-bias serovar sampling; leave-one-serovar-out with CIs.",
 "Extend QRDR panel (gyrB, parE, efflux regulators, PMQR) and validate extraction.",
 "Integrate into thesis (Chapter 4 methods + Chapter 5 RQ) and notebook code/28."])
# ---- 12 conclusion ----
content_slide("Conclusion",[
 "Representation matters more than the model.",
 "Sequence / mechanism features give serovar-transportable, clinically-scored AMR prediction.",
 "This is an honest improvement over the baseline on the axis that matters — generalization — not a bigger in-distribution number."])

prs.save(OUT)
print("saved",OUT,"with",len(prs.slides.__iter__.__self__._sldIdLst),"slides")
