"""Audit report deck using the OLD template (final_slide.pptx theme: banner/logo/fonts).
Covers the transportability audit: representation, operating-point bottleneck, AMR dark matter,
AST-method label artifact, honest negatives, Q1 framing."""
import io
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.enum.text import MSO_ANCHOR
from PIL import Image

SRC="/Users/nloan/Downloads/salmonella/final_slide.pptx"
OUT="/Users/nloan/Downloads/salmonella/slides/28_audit_report.pptx"
FIG="/Users/nloan/Downloads/salmonella/figures"
WHITE=RGBColor(0xFF,0xFF,0xFF); DARK=RGBColor(0x14,0x1C,0x2A); GREY=RGBColor(0x5A,0x5A,0x5A)
STUDY="A rigorous transportability audit of Salmonella AMR machine learning"

prs=Presentation(SRC)
title_layout=prs.slides[0].slide_layout
content_layout=prs.slides[2].slide_layout
logo_blob=None
for sh in prs.slides[0].shapes:
    if sh.shape_type==13: logo_blob=sh.image.blob; break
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
def header(s,text,size=26):
    b=tbox(s,0.6,0.0,12.1,0.82); b.text_frame.vertical_anchor=MSO_ANCHOR.MIDDLE
    run(b.text_frame.paragraphs[0],text,size,True,WHITE)
def title_slide(t,sub):
    s=prs.slides.add_slide(title_layout)
    if logo_blob: s.shapes.add_picture(io.BytesIO(logo_blob),Inches(0.4),Inches(0.3),height=Inches(1.3))
    run(tbox(s,0.8,2.6,11.6,1.8).text_frame.paragraphs[0],t,32,True,DARK)
    run(tbox(s,0.8,4.4,11.6,1.2).text_frame.paragraphs[0],sub,19,False,GREY)
    run(tbox(s,0.8,6.5,11.6,0.7).text_frame.paragraphs[0],STUDY,15,False,GREY)
def content(h,bullets,size=19):
    s=prs.slides.add_slide(content_layout); header(s,h)
    tf=tbox(s,0.7,1.7,11.9,4.4).text_frame
    for i,b in enumerate(bullets):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph(); p.space_after=Pt(8)
        bold=b.startswith("*"); run(p,("   "+b[1:] if bold else "•  "+b),size,bold,DARK)
def result(h,img,cap):
    s=prs.slides.add_slide(content_layout); header(s,h)
    iw,ih=Image.open(img).size; ar=ih/iw; w=Inches(11.6); hh=Emu(int(w*ar))
    if hh>Inches(4.15): hh=Inches(4.15); w=Emu(int(hh/ar))
    s.shapes.add_picture(img,Inches(0.6)+(Inches(12.1)-w)//2,Inches(1.7),width=w,height=hh)
    run(tbox(s,0.7,6.05,11.9,0.6).text_frame.paragraphs[0],cap,13,False,GREY)

title_slide("When does AMR machine learning add value, and why is most\n\"unexplained\" resistance an artifact?",
            "Transportability, operating-point calibration, and a forensic audit of the AMR 'dark matter'")

content("Context & research question",[
 "Baseline (You et al. 2025): ~95% accuracy, but within ONE serovar (all 1,167 genomes = Typhimurium).",
 "Prior warnings (Hu 2024; Cao 2025): population structure confounds AMR-ML; random-split accuracy is saturated.",
 "*Questions this audit answers:",
 "   (1) Which genome representation transfers to UNSEEN serovars?",
 "   (2) Why do models fail out-of-distribution: discrimination or decision threshold?",
 "   (3) How much resistance is truly unexplained by known determinants (the 'dark matter')?"])

content("Data & methodology",[
 "Internal: 1,167 Typhimurium; External: 2,662 non-Typhimurium across 8 serovars (BV-BRC), real AST.",
 "Gold-standard labels: broth-dilution MIC; representations: curated mechanism, reference-free k-mer (FracMinHash), pan-genome (PGFam).",
 "Evaluation: leave-one-serovar-out, clinical error rates (VME/ME), bootstrap CIs, paired/permutation tests.",
 "Determinant calling cross-checked with current AMRFinderPlus (DB 2026-08).",
 "*Honest discipline: every apparent gain re-tested under clean labels + statistics; over-claims retracted."])

result("Result 1: Representation matters most (cross-serovar, full data)","%s/nf_representation.png"%FIG,
 "Curated mechanism features are the best transportable representation, significantly beating reference-free k-mer (ΔF1 +0.12, p=0.001) and pan-genome (ΔF1 +0.15, p=2.6e-5). k-mer remains a strong reference-free alternative.")

result("Result 2: Cross-domain failure is an OPERATING-POINT problem","%s/nf_operating_point.png"%FIG,
 "Out of serovar/time, AUC (ranking) stays high but F1 collapses and VME explodes. The decision threshold does not transfer. 50 target labels recalibrate it: FIS VME 0.90→0.26 (p<0.001). Discrimination is intact; calibration is the bottleneck.")

result("Result 3: The AMR 'dark matter' is a catalog artifact, not new biology","%s/nf_darkmatter.png"%FIG,
 "Known determinants explain 96-100% of resistance for 6/7 drugs. The sole exception (sulfonamide) is hidden sul: extra DHPS copies (p=2.5e-19), sequence-confirmed, MIC dose-response. Fully recovered by current AMRFinderPlus (51/55, 100% identity).")

result("Result 4: Mixed AST methods inflate resistance labels","%s/nf_artifact.png"%FIG,
 "Convenience labels mixing disk/unknown methods inflate resistance 2-3x (NAL/GEN/CHL). 'Mystery' resistance (Anatum NAL, Kentucky CIP) vanishes under broth-MIC: a concrete, fixable source of AMR-ML irreproducibility.")

content("Honest negatives (what did NOT work)",[
 "Graph models (GAT embedding + bipartite GNN) do not beat simple mechanism multi-hot (proven over multiple architectures).",
 "Co-resistance 'classifier chain' gains vanish under clean labels + statistics (null; p=0.82). Earlier gain was label-noise.",
 "Few-shot recalibration is significant only where a real gap exists (FIS); can even hurt an already-calibrated drug (AXO).",
 "These negatives are reported, not hidden. They sharpen where ML genuinely helps."])

content("Conclusions & contribution",[
 "*Three transportable messages:",
 "   (1) Representation > model: curated mechanism features generalize across serovars; coarse pan-genome collapses.",
 "   (2) Transportable AMR is bottlenecked at the operating-point (calibration), not discrimination. Cheaply fixable.",
 "   (3) Most 'unexplained' resistance = catalog/label artifact (hidden sul, mixed-method labels), recoverable with current tools.",
 "Contribution: a rigorous, honest audit that tells the field when AMR-ML adds value and how to avoid artifactual conclusions.",
 "Limitations: internal cohort is single-serovar; external is a convenience sample (characterized, not eliminated)."])

prs.save(OUT); print("saved",OUT,"-",len(prs.slides._sldIdLst),"slides; logo:",logo_blob is not None)
