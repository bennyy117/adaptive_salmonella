"""Dataset-description deck using the OLD template (final_slide.pptx theme: banner/logo/Arial).
Content = BAO_CAO_DATASET_va_BAI_BAO_GOC.md: 1167 internal + BV-BRC external, meaning of '>200k rows',
and the You et al. 2025 baseline summary. Vietnamese, matching the repo's VN result summaries."""
import io
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.enum.text import MSO_ANCHOR

SRC = "/Users/nloan/Downloads/salmonella/final_slide.pptx"
OUT = "/Users/nloan/Downloads/salmonella/slides/29_dataset_overview.pptx"
WHITE = RGBColor(0xFF, 0xFF, 0xFF); DARK = RGBColor(0x14, 0x1C, 0x2A); GREY = RGBColor(0x5A, 0x5A, 0x5A)
STUDY = "Mô tả dữ liệu — AMR Salmonella (1167 Typhimurium + BV-BRC)"

prs = Presentation(SRC)
title_layout = prs.slides[0].slide_layout
content_layout = prs.slides[2].slide_layout
logo_blob = None
for sh in prs.slides[0].shapes:
    if sh.shape_type == 13:
        logo_blob = sh.image.blob; break
sldIdLst = prs.slides._sldIdLst
for sld in list(sldIdLst):
    rId = sld.get(qn('r:id'))
    try: prs.part.drop_rel(rId)
    except Exception: pass
    sldIdLst.remove(sld)

def run(p, text, size, bold=False, color=DARK):
    r = p.add_run(); r.text = text; f = r.font
    f.name = "Arial"; f.size = Pt(size); f.bold = bold; f.color.rgb = color
def tbox(s, l, t, w, h):
    b = s.shapes.add_textbox(Inches(l), Inches(t), Inches(w), Inches(h))
    b.text_frame.word_wrap = True; return b
def header(s, text, size=26):
    b = tbox(s, 0.6, 0.0, 12.1, 0.82); b.text_frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    run(b.text_frame.paragraphs[0], text, size, True, WHITE)
def title_slide(t, sub):
    s = prs.slides.add_slide(title_layout)
    if logo_blob: s.shapes.add_picture(io.BytesIO(logo_blob), Inches(0.4), Inches(0.3), height=Inches(1.3))
    run(tbox(s, 0.8, 2.6, 11.6, 1.8).text_frame.paragraphs[0], t, 32, True, DARK)
    run(tbox(s, 0.8, 4.4, 11.6, 1.2).text_frame.paragraphs[0], sub, 18, False, GREY)
    run(tbox(s, 0.8, 6.5, 11.6, 0.7).text_frame.paragraphs[0], STUDY, 15, False, GREY)
def content(h, bullets, size=18):
    s = prs.slides.add_slide(content_layout); header(s, h)
    tf = tbox(s, 0.7, 1.6, 11.9, 4.9).text_frame
    for i, b in enumerate(bullets):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph(); p.space_after = Pt(9)
        bold = b.startswith("*")
        run(p, ("   " + b[1:] if bold else "•  " + b), size, bold, DARK)

# ---------- SLIDES ----------
title_slide("Dữ liệu & bài báo gốc\nDự đoán kháng kháng sinh ở Salmonella",
            "1167 genome nội bộ + BV-BRC (external) · ý nghĩa '>200.000 hàng' · tóm tắt baseline You et al. 2025")

content("Hai nguồn dữ liệu", [
    "Nội bộ (train): 1167 S. Typhimurium — từ repo bài báo gốc 2025.",
    "Ngoài (validation): 2675 genome, 8 serovar khác — BV-BRC qua API.",
    "Nội bộ: 5 kháng sinh gốc (AMP, AUG, AXO, CHL, FOX); nhãn mất cân bằng (R 6,1–17,1%).",
    "Ngoài: thêm 5 thuốc; GIỮ tần suất kháng thật (không cân bằng nhân tạo).",
    "*Ý tưởng: train 1 serovar → test serovar chưa thấy ⇒ đo tổng quát hóa thật, chống rò rỉ clonal."])

content("Dataset nội bộ — 1167 Salmonella Typhimurium", [
    "50 'paper-ready markers' — bảng gene baseline do nhóm tác giả 2025 chọn.",
    "Accessory gene matrix: 1167 × 18125 (nhị phân, Roary) — tín hiệu dự đoán mạnh nhất.",
    "Core-SNP matrix: 126.087 vị trí SNP × 1167 genome — dựng cây phát sinh loài.",
    "Nhãn S/R, mất cân bằng mạnh (tỉ lệ kháng chỉ 6–17%).",
    "*Gần như MỘT DÒNG (near-clonal ~97%, Jaccard 0.76) ⇒ phải split leave-lineage-out để tránh rò rỉ."])

content("Dataset ngoài — BV-BRC", [
    "BV-BRC = CSDL bộ gen vi khuẩn công khai (kế thừa PATRIC), truy vấn qua API REST.",
    "2675 genome, 8 serovar non-Typhimurium; giữ tần suất kháng thật.",
    "genome_amr → nhãn S/R + MIC broth-dilution (mg/L).",
    "sp_gene (NDARO) → determinant AMR (AMRFinderPlus); pgfam → đặc trưng; MLST → nhóm split.",
    "*Không cần dữ liệu reads thô — lấy trực tiếp qua API."])

content("'Hơn 200.000 hàng' nghĩa là gì?", [
    "Là bảng kiểu hình AMR dạng DÀI (long-format), KHÔNG phải '200.000 genome'.",
    "1 dòng = 1 phép đo = (genome × kháng sinh × phương pháp/chuẩn × kết luận R/S).",
    "Số thật — BV-BRC genome_amr, Salmonella enterica (taxon 590): 283.729 bản ghi (184.597 'Resistant').",
    "Nhiều vì: nhiều genome × nhiều thuốc × nhiều method/chuẩn (CLSI/EUCAST) × nhiều lần đo.",
    "*~283 nghìn dòng đo thô ⇒ gộp về ~2675 genome (bảng rộng, 1 nhãn S/R mỗi cặp genome–thuốc)."])

content("Bài báo gốc — You et al. 2025 (phương pháp)", [
    "You, Tan, Jiang, Zhang. Engineering 2025, 48(5):174–184. DOI 10.1016/j.eng.2025.01.013.",
    "① Chọn đặc trưng 2 bước: Chi-square → CMIM (conditional mutual information maximization).",
    "② SARPLLM: fine-tune mô hình ngôn ngữ lớn Qwen2 + LoRA (phần 'Large Language Model').",
    "③ QSMOTEN: tăng cường dữ liệu kiểu SMOTE 'lượng tử' để cân bằng lớp kháng (phần 'Quantum').",
    "④ Nền tảng dự đoán online + Knowledge Graph gene–kháng thuốc."])

content("Bài báo gốc — kết quả & lưu ý", [
    "Headline: độ chính xác (accuracy) ~95% trên 5 kháng sinh.",
    "*Lưu ý: accuracy là metric DỄ trên dữ liệu mất cân bằng —",
    "   mô hình đoán 'toàn nhạy' đã đạt 83–94% ⇒ F1 / balanced-acc / AUC mới đáng tin.",
    "Dùng split ngẫu nhiên đơn; chưa kiểm soát rõ rò rỉ cấu trúc quần thể (near-clonal).",
    "*Khóa luận: cùng dataset nhưng kiểm định chặt hơn (5×5 CV + t-test, split theo dòng/MLST, QRDR thật)",
    "   → accuracy TB 0,9855, F1 0,886–0,971 (vượt bài gốc trên chính metric của họ, lại nghiêm hơn)."])

content("Tóm tắt một dòng", [
    "1167 = genome Typhimurium (train): accessory 1167×18125 + core-SNP 126.087×1167, R chỉ 6–17%.",
    "BV-BRC = nguồn ngoài (2675 genome, 8 serovar), giữ tần suất kháng thật.",
    ">200.000 hàng = bảng AMR long-format của Salmonella (~283.729 dòng) ⇒ gộp về ~2675 genome.",
    "Bài báo gốc = chi²+CMIM → LLM (Qwen2+LoRA) + QSMOTEN (lượng tử) + platform; ~95% accuracy (lenient)."])

prs.save(OUT)
print("wrote", OUT, "slides:", len(prs.slides._sldIdLst))
