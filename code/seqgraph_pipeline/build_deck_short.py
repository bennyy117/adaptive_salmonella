"""Short version (~8 slides) of the cross-serovar deck, same template."""
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from PIL import Image
FIG="/Users/nloan/Downloads/salmonella/figures"
OUT="/Users/nloan/Downloads/salmonella/slides/27_cross_serovar_short.pptx"
BLACK=RGBColor(0,0,0); GREY=RGBColor(0x5A,0x5A,0x5A)
STUDY="Antibiotic-aware Adaptive Feature Fusion for Salmonella Antimicrobial Resistance Prediction"
prs=Presentation(); prs.slide_width=Inches(13.333); prs.slide_height=Inches(7.5); BLANK=prs.slide_layouts[6]
def tb(s,l,t,w,h):
    b=s.shapes.add_textbox(Inches(l),Inches(t),Inches(w),Inches(h)); b.text_frame.word_wrap=True; return b
def run(p,text,size,bold=False,color=BLACK):
    r=p.add_run(); r.text=text; f=r.font; f.name="Arial"; f.size=Pt(size); f.bold=bold; f.color.rgb=color
def title_slide(t,sub):
    s=prs.slides.add_slide(BLANK)
    run(tb(s,0.9,2.4,11.5,2.0).text_frame.paragraphs[0],t,40,True)
    run(tb(s,0.9,4.2,11.5,1.2).text_frame.paragraphs[0],sub,20,False,GREY)
    run(tb(s,0.9,6.4,11.5,0.8).text_frame.paragraphs[0],STUDY,16,False,GREY)
def content(h,bullets):
    s=prs.slides.add_slide(BLANK)
    run(tb(s,0.7,0.5,12.0,1.0).text_frame.paragraphs[0],h,30,True)
    tf=tb(s,0.9,1.8,11.5,5.0).text_frame
    for i,b in enumerate(bullets):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph(); p.space_after=Pt(12); run(p,"•  "+b,22)
def result(h,img,cap):
    s=prs.slides.add_slide(BLANK)
    run(tb(s,0.7,0.4,12.0,0.9).text_frame.paragraphs[0],h,30,True)
    iw,ih=Image.open(img).size; ar=ih/iw; w=Inches(11.5); hh=Emu(int(w*ar))
    if hh>Inches(4.7): hh=Inches(4.7); w=Emu(int(hh/ar))
    s.shapes.add_picture(img,Inches(0.9)+(Inches(11.5)-w)//2,Inches(1.55),width=w,height=hh)
    run(tb(s,0.9,6.75,11.5,0.55).text_frame.paragraphs[0],cap,13,False,GREY)

title_slide("Sequence Graphs & Cross-Serovar Transfer",
            "Mechanism/allele sequence features that generalize to unseen Salmonella serovars")
content("Context & Objective",[
 "Baseline (You et al. 2025): ~95% accuracy, but only within ONE serovar (all 1,167 genomes = Typhimurium).",
 "Move from gene presence/absence to allele/mechanism SEQUENCE features + a determinant sequence graph.",
 "Key test the paper never did: train on Typhimurium, predict UNSEEN serovars.",
 "Score with clinical error rates (VME/ME) under population-aware CV (Q1 standard)."])
content("Data & Method",[
 "Internal: 1,167 Typhimurium, 7 drugs, AMRFinderPlus determinants.",
 "External (BV-BRC): 2,662 non-Typhimurium genomes, 8 serovars, real AST.",
 "QRDR: downloaded real gyrA/parC sequences; read codons S83/D87, S80/E84.",
 "Compared vs gene presence/absence and rule-based (ResFinder/AMRFinder) lookup."])
result("Result 1: Cross-serovar transfer","%s/af_transfer_perdrug.png"%FIG,
 "Train Typhimurium → test 8 unseen serovars (2,662 genomes): mean accuracy 0.926, AUC 0.962.")
result("Result 2: More robust than presence/absence","%s/af_stage1_robustness.png"%FIG,
 "Under lineage-blocked CV, mechanism features drop far less; very-major-error 0.170 → 0.126.")
result("Result 3: Fluoroquinolone QRDR (sequence-only)","%s/af_qrdr.png"%FIG,
 "QRDR mutations are necessary for resistance (NAL 0.97 vs 0.09); transfer bounded by mechanism heterogeneity.")
content("Findings & Limitations",[
 "WIN: mechanism/sequence features transfer to unseen serovars — the paper's representation cannot.",
 "QRDR point mutations (invisible to gene presence/absence) are necessary for fluoroquinolone resistance.",
 "Honest negative: the graph embedding does not raise accuracy (its value = mechanism grouping + name harmonization).",
 "Limits: features rely on AMRFinderPlus (partial circularity); external AST is a convenience sample; no k-mer baseline / CIs yet."])
content("Conclusion & Future Work",[
 "Representation matters more than the model: sequence/mechanism features give serovar-transportable, clinically-scored prediction.",
 "An honest improvement on the axis that matters — generalization — not a bigger in-distribution number.",
 "Next: k-mer/pan-genome baseline + bootstrap CIs, MIC regression (±1 dilution), de-bias serovar sampling, integrate into thesis."])

prs.save(OUT); print("saved",OUT,"—",len(prs.slides._sldIdLst),"slides")
