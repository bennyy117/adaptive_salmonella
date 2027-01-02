from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE
import docx
from docx.shared import Pt as DocPt, RGBColor as DocRGB

ROOT = Path(__file__).resolve().parents[2]
TEMPLATE = Path(r"C:\Users\naryl\Downloads\[HUST] - BLUE PPT TEMPLATE 2026 - 16x9.pptx")
ARCH = ROOT / "submission_final_unimic/figures_arch"
B3 = ROOT / "results/ban_thao_3_unimic"
OUT_PPTX = ROOT / "submission_final_unimic/Slide_Bao_cao_Cuoi_ky_UniMIC_ESM2.pptx"
OUT_SCRIPT_MD = ROOT / "submission_final_unimic/Script_Thuyet_trinh_GR2_UniMIC_ESM2.md"
OUT_SCRIPT_DOCX = ROOT / "submission_final_unimic/Script_Thuyet_trinh_GR2_UniMIC_ESM2.docx"

NAVY = RGBColor(0x00, 0x33, 0x66)
CRIMSON = RGBColor(0xB8, 0x1D, 0x24)
DARK = RGBColor(0x00, 0x00, 0x00)
MUTED = RGBColor(0x00, 0x00, 0x00)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SUBTLE_BG = RGBColor(0xF8, 0xFA, 0xFC)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
FONT = "Calibri"


# xóa một slide khỏi bài trình chiếu theo chỉ số
def delete_slide(prs, idx):
    rId = prs.slides._sldIdLst[idx].rId
    prs.part.drop_rel(rId)
    del prs.slides._sldIdLst[idx]


# xóa các khung giữ chỗ thừa trên slide trừ số trang
def clean_placeholders(slide):
    for sh in list(slide.shapes):
        if sh.is_placeholder and sh.placeholder_format.idx not in (12,):
            sp = sh._element
            sp.getparent().remove(sp)


# thực hiện xử lý cho hàm set header
def set_header(slide, title_text):
    clean_placeholders(slide)
    tb = slide.shapes.add_textbox(Inches(0.42), Inches(0.08), Inches(12.50), Inches(0.56))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = title_text
    r.font.name = FONT
    r.font.size = Pt(22)
    r.font.bold = True
    r.font.color.rgb = WHITE


# thêm slide nội dung nền trắng theo mẫu chuẩn
def add_slide(prs, title_text, notes_list, script_text):
    sl = prs.slides.add_slide(prs.slide_layouts[1])
    set_header(sl, title_text)
    sl.notes_slide.notes_text_frame.text = script_text
    notes_list.append((len(prs.slides), title_text, script_text))
    return sl


# thêm danh sách gạch đầu dòng vào vị trí chỉ định trên slide
def add_bullets(sl, x, y, w, h, items, font_pt=22, space_after=11):
    font_pt = max(font_pt, 21)
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        if isinstance(item, tuple):
            lead, rest = item
            r1 = p.add_run()
            r1.text = f"• {lead}: "
            r1.font.name = FONT; r1.font.size = Pt(font_pt); r1.font.bold = True; r1.font.color.rgb = NAVY
            r2 = p.add_run()
            r2.text = rest
            r2.font.name = FONT; r2.font.size = Pt(font_pt); r2.font.color.rgb = DARK
        else:
            r = p.add_run()
            r.text = f"• {item}"
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


# thêm thành phần add panel vào tài liệu đầu ra
def add_panel(sl, x, y, w, h, title, lines, accent=NAVY, font_pt=22, v_center=False):
    font_pt = max(font_pt, 21)
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE if v_center else MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.02); tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02); tf.margin_bottom = Inches(0.02)
    p0 = tf.paragraphs[0]; p0.space_after = Pt(12)
    r0 = p0.add_run(); r0.text = title
    r0.font.name = FONT; r0.font.size = Pt(max(font_pt + 3, 25)); r0.font.bold = True; r0.font.color.rgb = accent

    for idx, ln in enumerate(lines):
        p = tf.add_paragraph()
        p.space_before = Pt(2 if idx == 0 else 0)
        p.space_after = Pt(10)
        r = p.add_run(); r.text = ln
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


# thêm thành phần add kpi box vào tài liệu đầu ra
def add_kpi_box(sl, x, y, w, h, big_num, label, accent=NAVY):
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.TOP
    p0 = tf.paragraphs[0]; p0.space_after = Pt(4)
    r0 = p0.add_run(); r0.text = big_num
    r0.font.name = FONT; r0.font.size = Pt(34); r0.font.bold = True; r0.font.color.rgb = accent
    p1 = tf.add_paragraph()
    r1 = p1.add_run(); r1.text = label
    r1.font.name = FONT; r1.font.size = Pt(21); r1.font.color.rgb = DARK


# thêm bảng dữ liệu định dạng chuẩn vào slide
def add_table(sl, x, y, w, h, headers, rows, font_pt=20, col_widths=None, hi_row_fn=None):
    font_pt = max(font_pt, 20)
    ts = sl.shapes.add_table(len(rows) + 1, len(headers), Inches(x), Inches(y), Inches(w), Inches(h))
    tbl = ts.table
    if col_widths:
        for ci, cw in enumerate(col_widths):
            tbl.columns[ci].width = Inches(cw)
    for ci, htxt in enumerate(headers):
        cell = tbl.cell(0, ci)
        cell.fill.solid(); cell.fill.fore_color.rgb = NAVY
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = cell.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
        r = p.add_run(); r.text = htxt
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.bold = True; r.font.color.rgb = WHITE
    for ri, row in enumerate(rows):
        is_hi = hi_row_fn(row) if hi_row_fn else False
        bg = SUBTLE_BG if (is_hi or ri % 2 == 1) else WHITE
        for ci, val in enumerate(row):
            cell = tbl.cell(ri + 1, ci)
            cell.fill.solid(); cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
            r = p.add_run(); r.text = str(val)
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.bold = is_hi
            r.font.color.rgb = NAVY if (is_hi and ci == 0) else DARK
    return ts


# chèn hình ảnh tự động co giãn vừa khung giữ nguyên tỷ lệ
def add_pic_fit(sl, img_path, x, y, max_w, max_h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = min(max_w / iw, max_h / ih)
    w, h = iw * ratio, ih * ratio
    cx = x + (max_w - w) / 2.0
    cy = y + (max_h - h) / 2.0
    return sl.shapes.add_picture(str(img_path), Inches(cx), Inches(cy), Inches(w), Inches(h))


# trích xuất logo bìa và xóa các slide mẫu ban đầu của tệp trình chiếu
def reset_template_and_extract_cover_logo(prs, logo_out: Path):
    if not logo_out.exists():
        for sh in prs.slides[2].shapes:
            if sh.shape_type == 13:
                logo_out.write_bytes(sh.image.blob)
                break
    for idx in reversed(range(len(prs.slides))):
        delete_slide(prs, idx)


# lưu kết quả đầu ra cho phần save speaker scripts
def save_speaker_scripts(notes_list):
    md_lines = [
        "# KỊCH BẢN THUYẾT TRÌNH CUỐI KỲ GR2: UniMIC-ESM2",
        "",
        "Sinh viên: Nguyễn Bích Loan (20235966, Global ICT, SoICT, HUST)",
        "Giảng viên hướng dẫn: TS. Nguyễn Hồng Quang",
        f"Thời lượng dự kiến: 12 đến 15 phút ({len(notes_list)} slide)",
        "",
    ]
    for snum, title, script in notes_list:
        md_lines.append(f"## Slide {snum}: {title}")
        md_lines.append("")
        md_lines.append(script)
        md_lines.append("")
    OUT_SCRIPT_MD.write_text("\n".join(md_lines), encoding="utf-8")

    doc = docx.Document()
    h = doc.add_heading("KỊCH BẢN THUYẾT TRÌNH CUỐI KỲ GR2: UniMIC-ESM2", level=0)
    for run in h.runs:
        run.font.color.rgb = DocRGB(0x00, 0x33, 0x66)
    p_meta = doc.add_paragraph(
        "Sinh viên: Nguyễn Bích Loan (20235966, Global ICT, SoICT, HUST)\n"
        "Giảng viên hướng dẫn: TS. Nguyễn Hồng Quang\n"
        f"Thời lượng dự kiến: 12 đến 15 phút ({len(notes_list)} slide)"
    )
    for run in p_meta.runs:
        run.font.size = DocPt(11)

    for snum, title, script in notes_list:
        sh = doc.add_heading(f"Slide {snum}: {title}", level=2)
        for run in sh.runs:
            run.font.color.rgb = DocRGB(0x00, 0x33, 0x66)
        p = doc.add_paragraph(script)
        p.paragraph_format.space_after = DocPt(8)
        for run in p.runs:
            run.font.size = DocPt(11.5)
    doc.save(str(OUT_SCRIPT_DOCX))
    print(f"Saved Speaker Script: {OUT_SCRIPT_MD} & {OUT_SCRIPT_DOCX}")


# tạo toàn bộ bài trình chiếu báo cáo cuối kỳ
def build_deck():
    prs = Presentation(str(TEMPLATE))
    logo_path = ARCH / "hust_logo_cover.png"
    reset_template_and_extract_cover_logo(prs, logo_path)
    notes_list = []

    sl0 = prs.slides.add_slide(prs.slide_layouts[0])
    clean_placeholders(sl0)
    if logo_path.exists():
        sl0.shapes.add_picture(str(logo_path), Inches(0.42), Inches(0.36), Inches(3.47), Inches(1.04))
    tb1 = sl0.shapes.add_textbox(Inches(0.45), Inches(1.75), Inches(8.6), Inches(2.1))
    tf1 = tb1.text_frame; tf1.word_wrap = True
    r = tf1.paragraphs[0].add_run()
    r.text = "UniMIC-ESM2:\nDrug-Catalog-Free Conformal MIC Prediction\nAcross Bacterial Orders and Continents"
    r.font.name = FONT; r.font.size = Pt(29); r.font.bold = True; r.font.color.rgb = CRIMSON

    tb2 = sl0.shapes.add_textbox(Inches(0.45), Inches(4.15), Inches(8.6), Inches(2.5))
    tf2 = tb2.text_frame; tf2.word_wrap = True
    for i, (txt, bld, col) in enumerate([
        ("GRADUATION RESEARCH II | FINAL DEFENSE", True, NAVY),
        ("Student: Nguyen Bich Loan (20235966), Global ICT, SoICT, HUST", False, DARK),
        ("Supervisor: Dr. Nguyen Hong Quang, Dept. of Computer Engineering", False, DARK),
        ("GitHub: https://github.com/bennyy117/adaptive_salmonella", False, MUTED),
    ]):
        p = tf2.paragraphs[0] if i == 0 else tf2.add_paragraph()
        p.space_after = Pt(8)
        rr = p.add_run(); rr.text = txt
        rr.font.name = FONT; rr.font.size = Pt(20); rr.font.bold = bld; rr.font.color.rgb = col
    s0_script = (
        "Kính chào thầy cô trong hội đồng. Em là Nguyễn Bích Loan, sinh viên chương trình Global ICT, "
        "Trường Công nghệ Thông tin và Truyền thông, Đại học Bách khoa Hà Nội. Hôm nay em xin trình bày "
        "kết quả đề tài Graduation Research II dưới sự hướng dẫn của TS. Nguyễn Hồng Quang: hệ thống "
        "UniMIC-ESM2 dự báo nồng độ ức chế tối thiểu MIC kèm khoảng tin cậy Conformal, không dùng bảng tra "
        "gen kháng thuốc thủ công, và đã được kiểm chứng xuyên qua nhiều bộ vi khuẩn và nhiều châu lục."
    )
    sl0.notes_slide.notes_text_frame.text = s0_script
    notes_list.append((1, "Title Slide", s0_script))

    sl = add_slide(
        prs, "Executive Summary at a Glance", notes_list,
        "Slide này tóm tắt nhanh bốn con số quan trọng nhất của toàn bộ nghiên cứu. Chúng em kiểm thử mù trên "
        "26.780 mẫu MIC nuôi cấy pha loãng ngoài phòng thí nghiệm, trải dài 4.503 bộ gen, 5 chi và 3 bộ vi khuẩn. "
        "Trên 10 serovar Salmonella hoàn toàn chưa thấy, tỉ lệ bỏ sót ca kháng nguy hiểm VME chỉ còn 2,12%, thấp hơn "
        "20 đến 23 lần so với cây quyết định không gán trọng số. Mô đun tách gen lõi không giám sát đạt độ chính xác "
        "tuyệt đối 225 trên 225 mà không dùng nhãn. Và toàn bộ 104 phép kiểm toán tự động đều khớp hoàn toàn trên CPU laptop."
    )
    add_kpi_box(sl, 0.45, 1.15, 3.00, 1.55, "26,780 MICs", "4,503 genomes\n5 genera, 3 orders", NAVY)
    add_kpi_box(sl, 3.65, 1.15, 2.95, 1.55, "2.12% VME", "20 to 23x lower\nthan fair trees", CRIMSON)
    add_kpi_box(sl, 6.80, 1.15, 2.95, 1.55, "225 / 225", "100% core precision\n0% target labels", NAVY)
    add_kpi_box(sl, 9.95, 1.15, 2.95, 1.55, "104 / 104", "Automated CPU audit\n~20s laptop run", NAVY)
    add_bullets(sl, 0.45, 3.15, 12.4, 3.4, [
        ("Problem", "Culture AST takes 24 to 72 hours; binary ML drops censored MICs and fails across hospitals."),
        ("Method", "5 core modules (ESM-2 graph, SelfCoreDecouple, AdaptiveTransfer, SelfTau, Conformal) + QRDR/Porin."),
        ("Rigor", "10 preregistered experimental phases: 96 locked tests (64 passed, 32 failed vs 23.55 expected)."),
        ("Positioning", "Honest clinical triage & surveillance tool (defer uncertain cases to culture AST)."),
    ], font_pt=20, space_after=12)

    sl = add_slide(
        prs, "1. Clinical Problem: Why Censored MIC & Uncertainty Matter", notes_list,
        "Về mặt lâm sàng, xét nghiệm kháng sinh đồ nuôi cấy mất từ 24 đến 72 giờ, khiến bác sĩ phải dùng kháng sinh "
        "theo kinh nghiệm trong lúc chờ đợi. Khi chuyển sang dự báo từ bộ gen, có hai thách thức lớn. Thứ nhất, máy xét "
        "nghiệm thực tế thường cho kết quả bị kiểm duyệt kiểu nhỏ hơn hoặc lớn hơn ngưỡng, chiếm tới 91% dữ liệu ở bệnh viện. "
        "Thứ hai, hai loại sai sót có hậu quả rất khác nhau: bỏ sót ca kháng thuốc VME đe dọa tính mạng bệnh nhân. Vì vậy, "
        "hệ thống cần xuất ra khoảng tin cậy 90% để chỉ kết luận chắc chắn với ca an toàn và chuyển ca giáp ranh đi nuôi cấy."
    )
    add_panel(sl, 0.45, 1.15, 6.05, 5.25, "Clinical Reality", [
        "• AMR links to 4.95M deaths/year (Lancet 2022).",
        "• Culture AST takes 24 to 72 hours.",
        "• Hospital panels censor up to 91% of MICs.",
        "• Binary S/R drops dilution steps and bounds.",
    ], accent=NAVY, font_pt=23)
    add_panel(sl, 6.80, 1.15, 6.05, 5.25, "Why Conformal Uncertainty", [
        "• VME (True R called S) risks treatment failure.",
        "• FDA standalone bar: VME <= 1.5%, EA >= 90%.",
        "• Output: MIC distribution + 90% Conformal set.",
        "• Clear safe S; defer uncertain cases to culture.",
    ], accent=CRIMSON, font_pt=23)

    sl = add_slide(
        prs, "Baseline Critique: You et al. (Engineering, 2025) vs. UniMIC-ESM2", notes_list,
        "Đề tài của em cải tiến trực tiếp trên bài báo gốc SARPLLM của You và cộng sự đăng trên tạp chí Engineering năm 2025. "
        "Bài gốc dùng chọn lọc đặc trưng toàn cục và fine-tune mô hình ngôn ngữ lớn Qwen2 trên 1.167 bộ gen thuộc duy nhất "
        "một serovar Salmonella để phân loại nhị phân S và R. So với bài gốc, UniMIC-ESM2 khắc phục năm điểm nghẽn: "
        "dự báo phân phối MIC kiểm duyệt kèm khoảng tin cậy, mở rộng lên 26.780 mẫu MIC qua 5 chi và 3 bộ vi khuẩn, bỏ hoàn "
        "toàn bảng tra gen thuốc thủ công, xử lý dịch chuyển lục địa và thời gian, đồng thời chạy rất nhẹ trên CPU laptop."
    )
    add_table(sl, 0.42, 1.15, 12.48, 5.25,
              ["Aspect", "You et al. (Engineering 2025)", "UniMIC-ESM2 (This Thesis)"],
              [
                  ["Target", "Binary S/R only (no MIC)", "Censored MIC dist + 90% Conformal set"],
                  ["Scope", "1,167 genomes, 1 serovar", "26,780 blind MICs, 5 genera, 3 orders"],
                  ["Encoding", "Global chi2+CMIM + Qwen2 LoRA", "Frozen ESM-2 150M graph (0 drug tables)"],
                  ["Novel Genes", "Not tested on unseen families", "4/5 unseen families (LOFO); 0.920 order 2"],
                  ["Hardware", "Heavy GPU fine-tuning", "Laptop CPU (~0.004s/drug), 104/104 audit"],
              ], font_pt=20, col_widths=[2.15, 4.95, 5.38], hi_row_fn=lambda r: False)

    sl = add_slide(
        prs, "2. System Architecture Overview (7 Modular Blocks)", notes_list,
        "Bây giờ em xin trình bày kiến trúc UniMIC-ESM2 qua ba sơ đồ tách lớp rõ ràng. Ở mức tổng quan gồm 7 khối: "
        "Khối 1 làm sạch dữ liệu WGS và MIC; Khối 2 xây dựng đồ thị tương đồng protein bằng ESM-2 150M đóng băng; "
        "Khối 3 là SelfCoreDecouple tự động cắt liên kết sai từ gen lõi không cần nhãn; Khối 4 là nhánh mở rộng đột biến "
        "điểm QRDR và mất porin; Khối 5 hồi quy MIC kiểm duyệt kết hợp AdaptiveTransfer và SelfTau; Khối 6 hiệu chuẩn "
        "Conformal có trọng số; và Khối 7 kiểm thử mù chống rò rỉ dữ liệu."
    )
    add_pic_fit(sl, ARCH / "01_arch_overview_en.png", 0.35, 0.95, 12.62, 5.75)

    sl = add_slide(
        prs, "2A. Stage 1 Architecture: Features, Core Decoupling & QRDR/Porin", notes_list,
        "Đi sâu vào Giai đoạn 1 trích xuất đặc trưng gồm ba luồng song song. Luồng A đưa 669 chuỗi protein RefSeq qua "
        "ESM-2 150M đóng băng, tâm hóa chỉ trên tập train để tránh rò rỉ, rồi dựng đồ thị cosine từ 0,85 trở lên và chuẩn hóa bậc. "
        "Luồng B là điểm nhấn quan trọng: trên bộ gen chưa gán nhãn của loài đích, SelfCoreDecouple gom các cụm protein giống "
        "nhau từ 0,97 và xuất hiện ở ít nhất 80% số chủng để đánh dấu gen lõi, sau đó cắt đứt cạnh nối chéo giữa gen lõi và gen "
        "phụ kiện trước khi gộp cực đại max-pool. Luồng C trích xuất 8 bit đột biến điểm gyrA, parC và mất kênh porin rồi nối vào ma trận cuối."
    )
    add_pic_fit(sl, ARCH / "02_arch_stage1_en.png", 0.35, 0.95, 12.62, 5.75)

    sl = add_slide(
        prs, "2B. Stage 2 Architecture: Censored MIC Model & Weighted Conformal", notes_list,
        "Tiếp theo là Giai đoạn 2 gồm mô hình hóa và hiệu chuẩn độ bất định. Ở nửa trên, ma trận đặc trưng đi qua "
        "AdaptiveTransfer dùng cross-validation lồng 3 fold ngay trong tập train để tự chọn giữ hay tắt tiên nghiệm từ Salmonella. "
        "Hàm mất mát NLL kiểm duyệt xử lý đồng thời cả ba loại nhãn bằng, nhỏ hơn bằng và lớn hơn, kết hợp tiên nghiệm giãn cách "
        "SelfTau rồi tối ưu bằng L-BFGS-B với đạo hàm giải tích chính xác. Ở nửa dưới, điểm dự báo và phân phối xác suất được "
        "đưa sang không gian tiên lượng để ước lượng tỉ số mật độ, điều tiết bằng chia đôi đảm bảo kích thước mẫu hiệu dụng Kish "
        "ít nhất 15%, từ đó xuất ra khoảng tin cậy 90% và quyết định lâm sàng."
    )
    add_pic_fit(sl, ARCH / "03_arch_stage2_en.png", 0.35, 0.95, 12.62, 5.75)

    sl = add_slide(
        prs, "Key Innovation 1 & 2: ESM-2 HomGraph & SelfCoreDecouple", notes_list,
        "Slide này làm rõ hai cải tiến cốt lõi ở tầng biểu diễn. Thứ nhất, dùng max-pooling trên đồ thị ESM-2 thay vì lấy trung "
        "bình giúp bảo toàn trọn vẹn tín hiệu của gen kháng lạ khi một họ gen chưa từng gặp xuất hiện, nhờ đó chuyển giao thành công "
        "4 trên 5 họ gen bị che hoàn toàn. Thứ hai, khi chuyển từ Salmonella sang E. coli, gen lõi blaEC có mặt ở 95,5% chủng "
        "E. coli lại giống tới 95% với gen plasmid blaCMY-2, gây báo động giả hàng loạt. SelfCoreDecouple tự phát hiện và cắt cạnh "
        "chéo với độ chính xác 225 trên 225 qua 4 chi và 3 bộ vi khuẩn mà không cần bất kỳ nhãn MIC nào."
    )
    add_panel(sl, 0.45, 1.15, 6.05, 5.25, "ESM-2 150M HomGraph", [
        "• Frozen 640-d embeddings, zero drug catalogs.",
        "• Train-only centering removes anisotropy.",
        "• Max-pool keeps signal of novel alleles.",
        "• Transfers 4 / 5 unseen families (LOFO) vs 0 / 5.",
    ], accent=NAVY, font_pt=23)
    add_panel(sl, 6.80, 1.15, 6.05, 5.25, "SelfCoreDecouple (0% Labels)", [
        "• E. coli core blaEC (95.5%) mimics blaCMY-2.",
        "• Clusters cos >= 0.97 & prevalence >= 80%.",
        "• Cuts Core <-> Accessory edges; keeps column.",
        "• 225 / 225 (100%) precision across 3 orders.",
    ], accent=CRIMSON, font_pt=23)

    sl = add_slide(
        prs, "Key Innovation 3 & 4: AdaptiveTransfer & SelfTau", notes_list,
        "Ở tầng mô hình hóa, hai cải tiến giúp vượt qua dịch chuyển giữa các bệnh viện và các loài. AdaptiveTransfer dùng kiểm "
        "chứng chéo lồng 3 fold ngay trong tập huấn luyện đích: với thuốc dùng chung cơ chế như gentamicin trên K. pneumoniae, "
        "nó giữ tiên nghiệm mạnh; ngược lại với cefoxitin nơi cơ chế chuyển sang carbapenemase, nó tự tắt tiên nghiệm tới 90% số "
        "lần để học đúng blaKPC, blaNDM-1 và blaOXA-48. Trong khi đó, SelfTau neo khoảng cách giữa các ngưỡng MIC bị khuyết về "
        "1 logit mỗi bậc pha loãng hai lần, chữa dứt điểm lỗi sụp đổ ngưỡng khi đổi máy xét nghiệm giữa các châu lục."
    )
    add_panel(sl, 0.45, 1.15, 6.05, 5.25, "AdaptiveTransfer (Nested CV)", [
        "• Empirical Bayes prior centered at Salmonella.",
        "• Inner 3-fold CV selects (alpha0, lam0) blindly.",
        "• K. pn. GEN: keeps strong prior (lam0 = 5.60).",
        "• K. pn. FOX: turns off prior 90% to learn KPC/NDM.",
    ], accent=NAVY, font_pt=23)
    add_panel(sl, 6.80, 1.15, 6.05, 5.25, "SelfTau (Source-Free Cutpoints)", [
        "• Narrow hospital panels leave empty MIC bins.",
        "• Standard MLE collapses gaps to -13.85 nats.",
        "• Anchors spacing to 1 logit/step (lam_d = 2.0).",
        "• Beats source-anchored SalTau on 4 continents.",
    ], accent=CRIMSON, font_pt=23)

    sl = add_slide(
        prs, "Key Innovation 5 & Extension: w_prog_ess & QRDR/Porin", notes_list,
        "Hai mảnh ghép cuối cùng giải quyết dịch chuyển phân bố và đột biến điểm. Dưới dịch chuyển lục địa, độ phủ Conformal "
        "không trọng số tụt xuống còn 76,48%. Mô đun w_prog_ess ước lượng tỉ số mật độ trong không gian tiên lượng gọn gàng và "
        "dùng thuật toán chia đôi ép sàn Kish ESS tối thiểu 15%, kéo độ phủ về chuẩn 90,50% mà không đụng vào nhãn test. Song "
        "song đó, nhánh mở rộng QRDR và Porin trích 8 đặc trưng không giám sát từ gyrA, parC, OmpF và OmpC, giúp tăng mạnh độ "
        "chính xác cho nhóm fluoroquinolone và dữ liệu theo thời gian."
    )
    add_panel(sl, 0.45, 1.15, 6.05, 5.25, "Weighted Conformal (w_prog_ess)", [
        "• Density ratio in prognostic space [eta, P].",
        "• Uses 0% target test labels.",
        "• 60-step bisection enforces Kish ESS >= 15%.",
        "• Restores 4-continent coverage: 76.5% -> 90.5%.",
    ], accent=NAVY, font_pt=23)
    add_panel(sl, 6.80, 1.15, 6.05, 5.25, "Modular QRDR & Porin Extension", [
        "• 8 unsupervised features: gyrA, parC, OmpF/C.",
        "• gyrA_S83 enriches CIP-R 149x in E. coli.",
        "• Future E. coli (2013 to 2022): +0.404 nats LL.",
        "• Few-shot E. coli CIP: 0.00% VME, 0.992 AUROC.",
    ], accent=CRIMSON, font_pt=23)

    sl = add_slide(
        prs, "3A. Data Sources & All 5 Data Types Used", notes_list,
        "Trước khi đi vào kết quả, slide này trình bày rõ tất cả năm loại dữ liệu dùng trong hệ thống và nguồn gốc công khai "
        "của từng loại. Toàn bộ bộ gen, bảng đo MIC nuôi cấy pha loãng, siêu dữ liệu địa lý năm thu thập và chuỗi 4 họ protein "
        "PGFam đều được trích trực tiếp từ cơ sở dữ liệu công khai BV-BRC (PATRIC, đăng trên Nucleic Acids Research 2023). "
        "Danh sách 669 protein kháng thuốc và chuỗi axit amin FASTA được lấy tự động từ NCBI NDARO và RefSeq, hoàn toàn không dùng "
        "bảng tra nối gen với thuốc. Cuối cùng, mô hình ESM-2 150M tiền huấn luyện trên UniRef50 của Meta AI chỉ dùng một lần để biến "
        "669 chuỗi protein thành ma trận 669 nhân 640, còn mã NCBI BioSample dùng để loại bỏ trùng lặp toàn cục và chia tách mù tuyệt đối."
    )
    add_table(sl, 0.42, 1.08, 12.48, 4.45,
              ["Data Type", "Source / Origin", "Format & Scale", "Role in Pipeline"],
              [
                  ["1. Broth MICs", "BV-BRC (genome_amr)", "16,650 train + 26,780 blind (mg/L)", "Censored targets (j, k in {=, <=, >})"],
                  ["2. Gene Matrix", "NCBI NDARO / BV-BRC", "X_raw in {0,1}^(N x 669)", "Automated RefSeq WP_* presence"],
                  ["3. Protein FASTA", "NCBI RefSeq + ESM-2", "669 sequences -> 669 x 640", "Frozen ESM-2 150M graph & core cut"],
                  ["4. PGFam Seqs", "BV-BRC (4 PGFams)", "gyrA, parC, ompF, ompC -> N x 8", "Optional unsupervised QRDR/Porin"],
                  ["5. Metadata", "BV-BRC & BioSample", "Serovar, Continent, Year, ID", "Dedup & blind splits only (0 features)"],
              ], font_pt=20, col_widths=[2.35, 2.95, 3.65, 3.53], hi_row_fn=lambda r: False)
    add_bullets(sl, 0.45, 5.65, 12.4, 0.95, [
        ("Strict Hygiene", "100% Laboratory Method, 100% mg/L, 0% Disk Diffusion, 0% manual gene-to-drug tables, 0 BioSample duplicates."),
    ], font_pt=20, space_after=4)

    sl = add_slide(
        prs, "3B. Concrete Real Data Examples (BV-BRC & RefSeq)", notes_list,
        "Để hội đồng hình dung trực quan dữ liệu thật trông như thế nào, slide này trích nguyên bản năm ví dụ thật trực tiếp từ tập dữ liệu "
        "BV-BRC và RefSeq của dự án. Với nhãn MIC pha loãng, ta có đủ cả ba dạng: đo chính xác bằng 4 mg/L ở chủng 562.144621, bị chặn trên "
        "lớn hơn 32 mg/L trên máy Sensititre ở Mỹ, và bị chặn dưới nhỏ hơn bằng 4 mg/L ở Đan Mạch. Ma trận gen là các cột nhị phân 0 và 1 theo "
        "mã RefSeq như blaEC-15 hay blaCMY-2; chuỗi FASTA là chuỗi axit amin thô đưa qua ESM-2 ra vector 640 chiều; nhánh QRDR đối chiếu thẳng "
        "motif HPHGDSAVYD so với đột biến S83L; còn siêu dữ liệu BioSample, quốc gia và năm chỉ dùng để loại bỏ trùng lặp và chia tập mù."
    )
    add_table(sl, 0.42, 1.08, 12.48, 5.45,
              ["Data Type", "Actual Record from Dataset", "Encoded Representation"],
              [
                  ["1. Broth MICs", "562.144621 | FOX | = 4.0 mg/L\n562.546600 | NAL | > 32 (USA)\n562.141307 | NAL | <= 4 (Denmark)", "j=2, k=0 (exact =)\nj=5, k=2 (right >)\nj=2, k=1 (left <=)"],
                  ["2. Gene Matrix", "Isolate 562.12961: blaEC-15=1,\nblaCMY-2=0 (across 669 RefSeq IDs)", "X_raw[i] = [0, 1, ..., 0]\nin {0,1}^669"],
                  ["3. Protein FASTA", ">WP_000018321.1\nMSHIQRETSCSRPRLNSNLDADLY...", "ESM-2 150M -> e_u in R^640\n(cached, SHA-256 verified)"],
                  ["4. PGFam Seqs", "gyrA: HPHGDSAVYD (wild-type)\nvs HPHGDLAVYD (S83L); ompF 362 aa", "X_qp = [0,0,0,0,0,0,0,0]\nvs gyrA_S83 = 1 (N x 8)"],
                  ["5. Metadata", "SAMN03177624 | USA | 2011\nSAMEA104205900 | Denmark | 2016", "Global dedup (0 dups) &\nNA <-> EU / temporal splits"],
              ], font_pt=20, col_widths=[2.35, 5.85, 4.28], hi_row_fn=lambda r: False)

    sl = add_slide(
        prs, "3C. Multi-Order Cohorts & 7-Layer Anti-Leakage", notes_list,
        "Slide này liệt kê chi tiết quy mô từng tập dữ liệu theo ba bộ vi khuẩn khác nhau. Tập huấn luyện nguồn gồm 1.677 bộ gen "
        "Salmonella với 16.650 mẫu MIC. Tập kiểm thử mù bên ngoài gồm 4.503 bộ gen và 26.780 mẫu MIC trải dài trên 10 serovar "
        "Salmonella mới, E. coli xuyên lục địa và theo thời gian, K. pneumoniae đa kháng, A. baumannii CRAB bộ thứ hai và "
        "P. aeruginosa bộ thứ ba. Mọi bước tiền xử lý, tâm hóa đồ thị, chọn siêu tham số và hiệu chuẩn Conformal đều tuân thủ 7 lớp chống rò rỉ."
    )
    add_table(sl, 0.42, 1.08, 12.48, 4.35,
              ["Cohort (Role)", "Order", "Genomes", "MICs", "Exact", "Stress Test"],
              [
                  ["S. enterica (Train)", "Enterobacterales", "1,677", "16,650", "N/A", "Source serovars + OOF cal"],
                  ["S. enterica (Blind)", "Enterobacterales", "1,663", "14,683", "9,854", "10 unseen serovars, LOFO"],
                  ["E. coli (Blind)", "Enterobacterales", "600", "3,522", "1,394", "NA <-> EU, 2013 to 2022"],
                  ["K. pneumoniae", "Enterobacterales", "600", "2,405", "375", "97.3% non US, SEA shift"],
                  ["A. baumannii CRAB", "Moraxellales", "600", "3,170", "828", "WHO Priority 1, 6 drugs"],
                  ["P. aeruginosa", "Pseudomonadales", "500", "3,000", "1,490", "3rd order, 78.8% non US"],
                  ["Total Blind", "3 Orders, 5 Genera", "4,503*", "26,780", "13,941", "669 proteins, 0 BioSample dups"],
              ], font_pt=20, col_widths=[2.65, 2.30, 1.35, 1.30, 1.25, 3.63], hi_row_fn=lambda r: "Total" in r[0])
    add_bullets(sl, 0.45, 5.60, 12.4, 1.0, [
        ("7-Layer Anti-Leakage", "0 BioSample overlap, disjoint serovars/continents/years, train-only centering, nested 3-fold CV, 5-fold OOF conformal."),
    ], font_pt=20, space_after=4)

    sl = add_slide(
        prs, "Training Convergence: Real L-BFGS-B Optimization", notes_list,
        "Biểu đồ này ghi lại đường cong hội tụ thực tế của bộ tối ưu L-BFGS-B trên dữ liệu thật A. baumannii imipenem. "
        "Cả hàm mất mát huấn luyện lẫn kiểm định đều giảm trơn tru và hội tụ nhanh trong vòng 15 đến 35 bước lặp, "
        "trong khi chuẩn đạo hàm giải tích giảm nhanh xuống dưới ngưỡng dừng."
    )
    add_pic_fit(sl, ARCH / "plot_loss_lbfgs.png", 0.35, 1.00, 12.62, 5.55)

    sl = add_slide(
        prs, "Hyperparameter Stability: Wide Flat Sensitivity Plateaus", notes_list,
        "Slide này chứng minh các siêu tham số mặc định không hề bị chọn theo cảm tính hay ăn khớp tập test. "
        "SelfCoreDecouple cho kết quả chính xác 100% giống hệt nhau trên cả 5 điểm lưới, còn SelfTau và w_prog_ess "
        "đều nằm giữa vùng cao nguyên phẳng rộng gấp 7 đến 16 lần."
    )
    add_pic_fit(sl, ARCH / "plot_sensitivity_plateaus.png", 0.35, 1.00, 12.62, 5.55)

    sl = add_slide(
        prs, "4. Result 1: Catalog-Free Salmonella & LOFO Transfer", notes_list,
        "Bước sang phần kết quả thực nghiệm. Trước hết, trên 10 serovar Salmonella hoàn toàn chưa thấy với 14.683 mẫu MIC, "
        "UniMIC-ESM2 không dùng bảng tra gen thuốc đạt tỉ lệ VME chỉ 2,12%, tức 46 ca sót trên 2.172 ca kháng, tương ứng độ nhạy "
        "ca kháng 97,88% đồng thời vẫn loại trừ chắc chắn 83,05% ca nhạy cảm. Độ phủ Conformal đạt 91,51%, AUROC đạt 0,9847 và "
        "log-likelihood đạt -0,9606 nats. Đặc biệt ở bài kiểm tra che hoàn toàn cả họ gen LOFO, mô hình chuyển giao thành công "
        "4 trên 5 họ gen trong khi 3-mer và mô hình rời rạc chỉ đạt 0 trên 5."
    )
    add_pic_fit(sl, ARCH / "slide_chart_1_sal_lofo.png", 0.30, 1.05, 8.15, 5.45)
    add_panel(sl, 8.65, 1.05, 4.30, 5.45, "10 Unseen Serovars", [
        "• VME: 2.12% (46 / 2,172)",
        "• Resistant sens: 97.88%",
        "• Clear S calls: 83.05%",
        "• S/R AUROC: 0.9847",
        "• Coverage: 91.51%",
        "• Held-out LL: -0.9606 nats",
        "• LOFO: 4 / 5 unseen families",
    ], accent=NAVY, font_pt=21, v_center=True)

    sl = add_slide(
        prs, "Result 1B: Fair Unweighted ML Decomposition", notes_list,
        "Để đối chứng công bằng nhất với các mô hình học máy cổ điển, chúng em loại bỏ hoàn toàn trọng số lớp gây lệch xác suất "
        "trên GBDT, Random Forest và MLP, thậm chí đưa chính đặc trưng đồ thị ESM-2 của chúng em vào cho GBDT. Kết quả tách bạch "
        "rất rõ: đồ thị ESM-2 tự nó giúp GBDT tăng 7,1 điểm phần trăm AUROC. Tuy nhiên, nếu thiếu mô hình hồi quy kiểm duyệt và "
        "cận trên Conformal, các mô hình cây không trọng số bị vọt VME lên tới 41,7% đến 49,4%, bỏ sót khoảng 1.000 ca kháng thuốc. "
        "UniMIC-ESM2 vừa giảm VME từ 20 đến 23 lần, vừa thắng có ý nghĩa thống kê toàn bộ 5 đối thủ về log-likelihood."
    )
    add_pic_fit(sl, ARCH / "slide_chart_2_fair_ml.png", 0.30, 1.05, 8.15, 5.45)
    add_panel(sl, 8.65, 1.05, 4.30, 5.45, "Graph vs. Head", [
        "• ESM-2 boosts fair GBDT AUROC by +7.1 pp.",
        "• Unweighted trees suffer 41.7% to 49.4% VME.",
        "• UniMIC cuts VME 20 to 23x and beats all 5 baselines on LL (p <= 0.021).",
    ], accent=CRIMSON, font_pt=21, v_center=True)

    sl = add_slide(
        prs, "Result 2 & 3: SelfCoreDecouple & Cross-Genus Few-Shot", notes_list,
        "Khi chuyển sang các chi vi khuẩn khác là E. coli và K. pneumoniae, SelfCoreDecouple lập tức giải cứu dự báo không cần "
        "nhãn trên E. coli: số ca kết luận chắc chắn với cefoxitin tăng 15 lần từ 5,2% lên 77,5%, và với amoxicillin/clavulanate "
        "tăng 195 lần từ 0,3% lên 50,8%. Khi có thêm ít mẫu gán nhãn từ 20 đến 50 chủng đích, AdaptiveTransfer giảm VME trên "
        "K. pneumoniae đa kháng gấp 10 lần ngay tại 20 mẫu (từ 33,8% xuống 3,3%) và không hề gặp hiện tượng chuyển giao âm."
    )
    add_pic_fit(sl, ARCH / "slide_chart_3_core_fewshot.png", 0.32, 1.00, 12.68, 4.55)
    add_bullets(sl, 0.45, 5.65, 12.4, 0.95, [
        ("Takeaway", "225/225 (100%) core precision across 4 genera & 3 orders; K. pn. FOX shuts off prior 90% to learn blaKPC/NDM-1/OXA-48."),
    ], font_pt=20, space_after=4)

    sl = add_slide(
        prs, "Result 4: Four Real Cross-Continent Shifts & Vitek Causal Test", notes_list,
        "Ở kịch bản triển khai xuyên lục địa giữa Bắc Mỹ, Châu Âu và Đông Nam Á, mô hình không điều chuẩn ngưỡng bị sụp đổ "
        "nặng tới -13,85 nats trên thuốc nalidixic acid và độ phủ Conformal tụt xuống 76,48%. Nhờ kết hợp SelfTau và w_prog_ess, "
        "log-likelihood trên nalidixic acid tăng vọt +11,85 nats, trung bình 4 chiều lục địa tăng từ -2,289 lên -1,355 nats, vượt "
        "cả phiên bản dùng ngưỡng Salmonella, còn độ phủ Conformal hồi phục chuẩn lên 90,50%. Phép thử nhân quả thu hẹp khung đo "
        "theo chuẩn máy Vitek khẳng định SelfTau thắng tuyệt đối 6 trên 6 kháng sinh."
    )
    add_pic_fit(sl, ARCH / "slide_chart_4_continent.png", 0.30, 1.05, 8.15, 5.45)
    add_panel(sl, 8.65, 1.05, 4.30, 5.45, "4-Continent Rescue", [
        "• EU->NA NAL: +11.85 nats (-13.85 -> -2.00).",
        "• 4-continent LL: -1.355 (beats SalTau).",
        "• Coverage: 76.5% -> 90.5%.",
        "• Vitek causal test: 6 / 6 wins (+8.6 pp EA).",
    ], accent=NAVY, font_pt=21, v_center=True)

    sl = add_slide(
        prs, "Result 5: Multi-Order (CRAB6, Paer6), Temporal & QRDR/Porin", notes_list,
        "Ở thử nghiệm mở rộng đa bộ vi khuẩn và theo thời gian, chúng em chứng minh hệ thống mở rộng tốt sang hai bộ vi khuẩn xa hơn và biến đổi theo "
        "thời gian. Với nhánh QRDR và Porin trên E. coli tương lai giai đoạn 2013 đến 2022, mọi độ đo đều tăng đồng loạt: "
        "log-likelihood tăng +0,404 nats, EA tăng lên 84,3% và VME ciprofloxacin giảm về đúng 0,00%. Trên bộ vi khuẩn thứ hai "
        "A. baumannii CRAB gồm 6 thuốc, UniMIC đứng số 1 về log-likelihood (-0,9061) với AUROC carbapenem 0,9045. Trên bộ vi "
        "khuẩn thứ ba P. aeruginosa, UniMIC đứng số 1 cả về log-likelihood lẫn AUROC, thắng tuyệt đối 30 trên 30 trước GBDT."
    )
    add_pic_fit(sl, ARCH / "slide_chart_5_multiorder.png", 0.30, 1.05, 8.15, 5.45)
    add_panel(sl, 8.65, 1.05, 4.30, 5.45, "Order 2, 3 & Time", [
        "• Future E. coli + QRDR: +0.404 nats, 0% CIP VME.",
        "• Abau6 CRAB (Order 2): #1 LL, 89.9% Cov, 0.905 carb AUROC.",
        "• Paer6 (Order 3): #1 LL, 30 / 30 wins vs GBDT.",
    ], accent=NAVY, font_pt=21, v_center=True)

    sl = add_slide(
        prs, "Statistical Verification: Paired Bootstrap & Wilcoxon Tests", notes_list,
        "Mọi khẳng định vượt trội đều được kiểm định thống kê chặt chẽ bằng paired Bootstrap 2.000 lần lặp và kiểm định "
        "Wilcoxon hai phía trên từng cặp đơn vị đánh giá. Như bảng tóm tắt cho thấy, khoảng tin cậy 95% đều dương rõ rệt và "
        "giá trị p rất nhỏ trên cả Salmonella, chuyển giao liên chi, mở rộng QRDR và hai bộ vi khuẩn Order 2, Order 3."
    )
    add_table(sl, 0.42, 1.15, 12.48, 5.25,
              ["Benchmark (Held-out LL)", "Baseline", "Wins", "Mean dLL", "Wilcoxon p"],
              [
                  ["Sal10 Unseen Serovars", "GBDT_Fair (unweighted)", "60 / 70+", "+0.281", "2.94e-8"],
                  ["Sal10 Unseen Serovars", "GBDT_on_ESM2_HomGraph", "47 / 70", "+0.114", "1.66e-2"],
                  ["Cross-Genus Few-Shot", "GBDT_on_ESM2_HomGraph", "16 / 16", "+0.443", "2.41e-17"],
                  ["E. coli @100 + QRDR", "UniMIC_CDS_Only", "26 / 30", "+0.036", "1.40e-5"],
                  ["Abau6 CRAB (Order 2)", "GBDT_Fair / GBDT_ESM2", "26 to 29 / 30", "+0.169 to 0.234", "<= 4.71e-7"],
                  ["Paer6 (Order 3)", "GBDT_Fair / GBDT_ESM2", "30 / 30", "+0.415 to 0.495", "1.86e-9"],
              ], font_pt=20, col_widths=[3.25, 3.55, 1.75, 2.05, 1.88], hi_row_fn=lambda r: "Order 3" in r[0])

    sl = add_slide(
        prs, "5. Honest Limits, Clinical SOP & Future Work", notes_list,
        "Cuối cùng, chúng em trình bày thẳng thắn những giới hạn thực tế của hệ thống. Theo chuẩn FDA cho thiết bị xét nghiệm "
        "độc lập, VME phải dưới 1,5% và EA đạt ít nhất 90% trên mọi thuốc. Vì các cơ chế ngoài vùng mã hóa như đột biến promoter "
        "hay bơm đẩy điều hòa ở P. aeruginosa vẫn tạo trần sinh học, UniMIC-ESM2 được định vị trung thực là công cụ giám sát bộ "
        "gen và phân tầng rủi ro lâm sàng. Quy trình triển khai khuyến nghị gồm tách lõi không nhãn tại bệnh viện, hiệu chuẩn "
        "lại sau mỗi 50 chủng mới và chuyển các ca giáp ranh đi nuôi cấy. Hướng mở rộng tiếp theo là mã hóa vùng promoter, "
        "dự báo kháng sinh mới với ChemBERTa-2 và kiểm chứng tiến cứu tại bệnh viện."
    )
    add_panel(sl, 0.45, 1.15, 6.05, 5.25, "Transparent Boundaries", [
        "• Clinical triage tool, not standalone FDA AST.",
        "• Non-CDS regulation caps Paer AUROC at 0.755.",
        "• Abau6 ties RF_Fair on LL (p = 0.792).",
        "• Full ledger: 64 passed, 32 failed / 96 tests.",
    ], accent=CRIMSON, font_pt=23)
    add_panel(sl, 6.80, 1.15, 6.05, 5.25, "Hospital SOP & Next Steps", [
        "• SOP: unlabeled core cut + 50-isolate recal.",
        "• Next 1: Promoter & efflux motif encoders.",
        "• Next 2: Zero-shot novel drugs (ChemBERTa-2).",
        "• Next 3: Nanopore rapid triage (< 6 hours).",
        "• Next 4: Prospective Vietnam hospital study.",
    ], accent=NAVY, font_pt=23)

    sl_end = prs.slides.add_slide(prs.slide_layouts[10])
    clean_placeholders(sl_end)
    tb = sl_end.shapes.add_textbox(Inches(5.2), Inches(2.25), Inches(7.6), Inches(3.5))
    tf = tb.text_frame; tf.word_wrap = True
    r0 = tf.paragraphs[0].add_run(); r0.text = "THANK YOU!"
    r0.font.name = FONT; r0.font.size = Pt(46); r0.font.bold = True; r0.font.color.rgb = CRIMSON
    p1 = tf.add_paragraph(); p1.space_before = Pt(18)
    r1 = p1.add_run(); r1.text = "Questions & Discussion"
    r1.font.name = FONT; r1.font.size = Pt(28); r1.font.bold = True; r1.font.color.rgb = NAVY
    p2 = tf.add_paragraph(); p2.space_before = Pt(16)
    r2 = p2.add_run(); r2.text = "Code & 104/104 Audit: https://github.com/bennyy117/adaptive_salmonella"
    r2.font.name = FONT; r2.font.size = Pt(20); r2.font.color.rgb = DARK
    end_script = (
        "Phần trình bày của em đến đây là kết thúc. Em xin trân trọng cảm ơn thầy cô đã lắng nghe và "
        "rất mong nhận được câu hỏi cũng như góp ý từ hội đồng ạ."
    )
    sl_end.notes_slide.notes_text_frame.text = end_script
    notes_list.append((len(prs.slides), "Thank You & Q&A", end_script))

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    save_speaker_scripts(notes_list)
    print(f"Saved Minimalist Final Presentation: {OUT_PPTX} ({len(prs.slides)} slides)")


if __name__ == "__main__":
    build_deck()
