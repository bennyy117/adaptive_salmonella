"""Append EXACTLY ONE slide (detailed methodology of You et al. 2025, cleaned figure, no connector
dots/dashes), then move it to position 7 (after 'Phương pháp'). Clean append — other slides untouched."""
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR
from PIL import Image

DECK = "/Users/nloan/Downloads/salmonella/slides/29_dataset_overview.pptx"
IMG = "/Users/nloan/Downloads/salmonella/figures/paper_method_detail.png"
WHITE = RGBColor(0xFF, 0xFF, 0xFF); DARK = RGBColor(0x14, 0x1C, 0x2A); GREY = RGBColor(0x5A, 0x5A, 0x5A)
POS = 6  # 0-based target index -> 7th slide

prs = Presentation(DECK)
content_layout = prs.slides[5].slide_layout  # existing content slide layout (Blank Slide, with banner)

def run(p, text, size, bold=False, color=DARK):
    r = p.add_run(); r.text = text; f = r.font
    f.name = "Arial"; f.size = Pt(size); f.bold = bold; f.color.rgb = color
def tbox(s, l, t, w, h):
    b = s.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    b.text_frame.word_wrap = True; return b
def header(s, text, size=20):
    b = tbox(s, 0.6, 0.0, 12.1, 0.82); b.text_frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    run(b.text_frame.paragraphs[0], text, size, True, WHITE)

s = prs.slides.add_slide(content_layout)
header(s, "Bài báo gốc: chi tiết phương pháp (RPNN, SARPLLM, lượng tử)")
iw, ih = Image.open(IMG).size; ar = ih / iw
w = Inches(12.4); hh = Emu(int(w * ar))
if hh > Inches(4.6):
    hh = Inches(4.6); w = Emu(int(hh / ar))
s.shapes.add_picture(IMG, Inches(0.45) + (Inches(12.43) - w) // 2, Inches(1.3), width=w, height=hh)
cap = tbox(s, 0.6, 6.05, 12.1, 1.3).text_frame
run(cap.paragraphs[0],
    "RPNN: 2 lớp Transformer encoder, 4 head, FFN 32, batch 32, 30 epoch, AdamW lr 0.001.", 12, False, DARK)
run(cap.add_paragraph(),
    "SARPLLM: Qwen2 với LoRA (rank 32, 4 epoch, lr 1e-5).  QSMOTEN: SWAP test lượng tử oversample lớp kháng.",
    12, False, DARK)
run(cap.add_paragraph(), "Nguồn: phụ lục bài báo (mmc1.docx), mục S1 đến S7.", 11, False, DARK)

lst = prs.slides._sldIdLst
new = list(lst)[-1]; lst.remove(new); lst.insert(POS, new)
prs.save(DECK)

print("slides:", len(lst))
for i, sl in enumerate(prs.slides):
    t = next((sh.text_frame.text.split(chr(10))[0] for sh in sl.shapes
              if sh.has_text_frame and sh.text_frame.text.strip()), "")
    print(f"  {i+1}. {t[:55]}")
