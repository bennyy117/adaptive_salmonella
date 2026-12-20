"""Short deck (8 slides) using the REAL final_slide.pptx theme (master banner + fonts).
Strategy: open final_slide.pptx, capture its title/content layouts + logo, remove existing
slides, then add new slides on those layouts so they inherit the banner/theme."""
import io, copy
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from PIL import Image

SRC="/Users/nloan/Downloads/salmonella/final_slide.pptx"
OUT="/Users/nloan/Downloads/salmonella/slides/27_cross_serovar_final.pptx"
FIG="/Users/nloan/Downloads/salmonella/figures"
WHITE=RGBColor(0xFF,0xFF,0xFF); DARK=RGBColor(0x14,0x1C,0x2A); GREY=RGBColor(0x5A,0x5A,0x5A)
STUDY="Antibiotic-aware Adaptive Feature Fusion for Salmonella Antimicrobial Resistance Prediction"

prs=Presentation(SRC)
title_layout=prs.slides[0].slide_layout
content_layout=prs.slides[2].slide_layout
# grab the logo image bytes from the cover slide
logo_blob=None
for sh in prs.slides[0].shapes:
    if sh.shape_type==13:
        logo_blob=sh.image.blob; break
# remove all existing slides (keep masters/layouts/theme); drop rels too to avoid corruption
sldIdLst=prs.slides._sldIdLst
for sld in list(sldIdLst):
    rId=sld.get(qn('r:id'))
    try: prs.part.drop_rel(rId)
    except Exception: pass
    sldIdLst.remove(sld)

def run(p,text,size,bold=False,color=DARK):
    r=p.add_run(); r.text=text; f=r.font; f.name="Arial"; f.size=Pt(size); f.bold=bold; f.color.rgb=color
def tbox(s,l,t,w,h):
    b=s.shapes.add_textbox(Inches(l),Inches(t),Inches(w),Inches(h)); b.text_frame.word_wrap=True; return b
def header(s,text,size=27):
    run(tbox(s,0.6,-0.1,12.1,0.9).text_frame.paragraphs[0],text,size,True,WHITE)

def title_slide(t,sub):
    s=prs.slides.add_slide(title_layout)
    if logo_blob: s.shapes.add_picture(io.BytesIO(logo_blob),Inches(0.4),Inches(0.3),height=Inches(1.3))
    run(tbox(s,0.8,2.6,11.6,1.6).text_frame.paragraphs[0],t,34,True,DARK)
    run(tbox(s,0.8,4.2,11.6,1.2).text_frame.paragraphs[0],sub,20,False,GREY)
    run(tbox(s,0.8,6.5,11.6,0.7).text_frame.paragraphs[0],STUDY,15,False,GREY)

def content(h,bullets,size=22):
    s=prs.slides.add_slide(content_layout); header(s,h)
    tf=tbox(s,0.7,1.4,11.9,5.4).text_frame
    for i,b in enumerate(bullets):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph(); p.space_after=Pt(11); run(p,"•  "+b,size,False,DARK)

def result(h,img,cap):
    s=prs.slides.add_slide(content_layout); header(s,h)
    iw,ih=Image.open(img).size; ar=ih/iw; w=Inches(11.4); hh=Emu(int(w*ar))
    if hh>Inches(4.6): hh=Inches(4.6); w=Emu(int(hh/ar))
    s.shapes.add_picture(img,Inches(0.6)+(Inches(12.1)-w)//2,Inches(1.35),width=w,height=hh)
    run(tbox(s,0.7,6.65,11.9,0.6).text_frame.paragraphs[0],cap,13,False,GREY)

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
 "Train Typhimurium -> test 8 unseen serovars (2,662 genomes): mean accuracy 0.926, AUC 0.962.")
result("Result 2: More robust than presence/absence","%s/af_stage1_robustness.png"%FIG,
 "Under lineage-blocked CV, mechanism features drop far less; very-major-error 0.170 -> 0.126.")
result("Result 3: Fluoroquinolone QRDR (sequence-only)","%s/af_qrdr.png"%FIG,
 "QRDR mutations are necessary for resistance (NAL 0.97 vs 0.09); transfer bounded by mechanism heterogeneity.")
content("Findings & Limitations",[
 "WIN: mechanism/sequence features transfer to unseen serovars - the paper's representation cannot.",
 "QRDR point mutations (invisible to gene presence/absence) are necessary for fluoroquinolone resistance.",
 "Honest negative: the graph embedding does not raise accuracy (value = mechanism grouping + name harmonization).",
 "Limits: features rely on AMRFinderPlus (partial circularity); external AST is a convenience sample; no k-mer baseline / CIs yet."])
content("Conclusion & Future Work",[
 "Representation matters more than the model: sequence/mechanism features give serovar-transportable, clinically-scored prediction.",
 "An honest improvement on the axis that matters - generalization - not a bigger in-distribution number.",
 "Next: k-mer/pan-genome baseline + bootstrap CIs, MIC regression (+/-1 dilution), de-bias sampling, integrate into thesis."])

prs.save(OUT); print("saved",OUT,"-",len(prs.slides._sldIdLst),"slides; logo:",logo_blob is not None)
