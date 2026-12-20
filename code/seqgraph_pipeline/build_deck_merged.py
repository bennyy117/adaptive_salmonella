"""FINAL merged deck = slide 27 (cross-serovar transfer / QRDR / robustness) + slide 28
(representation / operating-point / dark matter / artifact / negatives). One coherent story.
Uses the OLD template theme (final_slide.pptx) and the approved layout (title centred in banner,
caption lifted above footer, fixed figures)."""
import io
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.enum.text import MSO_ANCHOR
from PIL import Image

SRC="/Users/nloan/Downloads/salmonella/final_slide.pptx"
OUT="/Users/nloan/Downloads/salmonella/slides/FINAL_merged_27_28.pptx"
FIG="/Users/nloan/Downloads/salmonella/figures"
WHITE=RGBColor(0xFF,0xFF,0xFF); DARK=RGBColor(0x14,0x1C,0x2A); GREY=RGBColor(0x5A,0x5A,0x5A)
STUDY="Salmonella AMR prediction: cross-serovar transfer + a rigorous transportability audit"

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
    run(tbox(s,0.8,2.5,11.6,1.9).text_frame.paragraphs[0],t,30,True,DARK)
    run(tbox(s,0.8,4.5,11.6,1.2).text_frame.paragraphs[0],sub,18,False,GREY)
    run(tbox(s,0.8,6.5,11.6,0.7).text_frame.paragraphs[0],STUDY,15,False,GREY)
def content(h,bullets,size=23):
    s=prs.slides.add_slide(content_layout); header(s,h)
    tf=tbox(s,0.8,1.9,11.7,4.4).text_frame
    for i,b in enumerate(bullets):
        p=tf.paragraphs[0] if i==0 else tf.add_paragraph(); p.space_after=Pt(16)
        bold=b.startswith("*"); run(p,("   "+b[1:] if bold else "•  "+b),size,bold,DARK)
def result(h,img,cap):
    s=prs.slides.add_slide(content_layout); header(s,h)
    iw,ih=Image.open(img).size; ar=ih/iw; w=Inches(11.6); hh=Emu(int(w*ar))
    if hh>Inches(4.15): hh=Inches(4.15); w=Emu(int(hh/ar))
    s.shapes.add_picture(img,Inches(0.6)+(Inches(12.1)-w)//2,Inches(1.7),width=w,height=hh)
    run(tbox(s,0.7,6.05,11.9,0.6).text_frame.paragraphs[0],cap,13,False,GREY)

# ---------- PART A: cross-serovar transfer (old slide 27) ----------
title_slide("Cross-serovar transfer + a rigorous audit:\nwhen does AMR machine learning add value?",
            "Serovar-transportable prediction, honestly stress-tested")

content("Research gap (You et al. 2025)",[
 "~95% accuracy, but 1 serovar + 1 random split",
 "Gene presence/absence misses point mutations",
 "Accuracy & labels never audited"])

content("Data & method",[
 "Train: 1,167 Typhimurium.  Test: 2,662 genomes, 8 unseen serovars",
 "Gold-standard broth-MIC labels",
 "Leave-one-serovar-out, clinical VME/ME",
 "Bootstrap CI + paired / permutation tests"])

result("Result 1: Transfer to 8 unseen serovars","%s/af_transfer_perdrug.png"%FIG,
 "Typhimurium to 8 unseen serovars (2,662 genomes): mean accuracy 0.93, AUC 0.96.")

result("Result 2: Consistent across every serovar","%s/af_serovar_heatmap.png"%FIG,
 "Per-serovar accuracy 0.74 to 1.00 across all 8 serovars and 7 drugs.")

result("Result 3: Robust to population structure","%s/af_stage1_robustness.png"%FIG,
 "Lineage-blocked CV: mechanism features drop far less than gene presence/absence.")

result("Result 4: Fluoroquinolones need SEQUENCE","%s/af_qrdr.png"%FIG,
 "QRDR mutation necessary for resistance: NAL-R 0.97 (mutant) vs 0.09 (wild-type).")

# ---------- PART B: the audit (old slide 28) ----------
result("Result 5: Representation matters most","%s/nf_representation.png"%FIG,
 "Mechanism > k-mer (p=0.001) > pan-genome (p=2.6e-5), full external data.")

result("Result 6: Failure is an OPERATING-POINT problem","%s/nf_operating_point.png"%FIG,
 "AUC stays high, F1/VME collapse: threshold problem. 50 labels fix it (FIS VME 0.90 to 0.26).")

result("Result 7: The AMR 'dark matter' is an artifact","%s/nf_darkmatter.png"%FIG,
 "6/7 drugs explained 96 to 100%; hidden sul recovered by current AMRFinderPlus (51/55).")

result("Result 8: Mixed AST methods inflate labels","%s/nf_artifact.png"%FIG,
 "Mixed-method labels inflate resistance 2 to 3 times; 'mystery' resistance vanishes under broth-MIC.")

content("Honest negatives",[
 "Graph models: no gain over simple features",
 "Co-resistance chain: null under clean labels",
 "Few-shot: helps only where a real gap exists"])

content("Conclusions",[
 "Transportable to 8 unseen serovars (VME/ME)",
 "Representation > model",
 "Failure = operating-point, fixable with ~50 labels",
 "'Dark matter' = catalog / label artifact"])

content("Next steps",[
 "Broaden & de-bias data + independent validation cohort",
 "Re-call determinants with current AMRFinderPlus",
 "Full MIC regression + essential agreement",
 "Few-shot recalibration as a deployment recipe",
 "Expand mutational panel (gyrB / parE / efflux)",
 "Write up as a methods / audit paper"])

prs.save(OUT); print("saved",OUT,"-",len(prs.slides._sldIdLst),"slides; logo:",logo_blob is not None)
