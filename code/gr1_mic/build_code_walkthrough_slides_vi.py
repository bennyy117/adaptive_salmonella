import re
from pathlib import Path
from PIL import Image
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

ROOT = Path(__file__).resolve().parents[2]
TEMPLATE = Path(r"C:\Users\naryl\Downloads\[HUST] - BLUE PPT TEMPLATE 2026 - 16x9.pptx")
ARCH = ROOT / "submission_final_unimic/figures_arch"
B3 = ROOT / "results/ban_thao_3_unimic"
OUT_PPTX = ROOT / "submission_final_unimic/Slide_Mo_ta_Ma_nguon_UniMIC_ESM2_VI.pptx"

NAVY = RGBColor(0x00, 0x33, 0x66)
CRIMSON = RGBColor(0xB8, 0x1D, 0x24)
TEAL = RGBColor(0x00, 0x7D, 0x74)
DARK = RGBColor(0x11, 0x18, 0x27)
MUTED = RGBColor(0x47, 0x55, 0x69)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SOFT_BG = RGBColor(0xF5, 0xF8, 0xFC)
TEAL_BG = RGBColor(0xED, 0xFA, 0xF8)
WARN_BG = RGBColor(0xFE, 0xF2, 0xF2)
BORDER = RGBColor(0x94, 0xA3, 0xB8)

KW_COL = RGBColor(0x00, 0x33, 0x99)
CMT_COL = RGBColor(0x4B, 0x55, 0x63)
STR_COL = RGBColor(0x04, 0x6C, 0x4E)
NUM_COL = RGBColor(0x9A, 0x34, 0x12)
FONT = "Calibri"
MONO = "Consolas"

PY_KWS = {
    "def", "return", "for", "in", "if", "else", "elif", "import", "from", "as",
    "not", "and", "or", "is", "None", "True", "False", "assert", "raise", "class",
    "continue", "break", "with", "try", "except", "pass", "yield", "lambda",
}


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


# trích xuất các dòng mã nguồn sạch bỏ dòng trống và chuỗi tài liệu
def extract_code(rel_path: str, start: int, end: int) -> list:
    lines = (ROOT / rel_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    out = []
    in_doc = False
    for i, ln in enumerate(lines[start - 1:end]):
        st = ln.strip()
        if not st:
            continue
        if st.startswith('"""') or st.startswith("'''"):
            if st.count('"""') == 2 or st.count("'''") == 2:
                continue
            in_doc = not in_doc
            continue
        if in_doc:
            continue
        out.append((start + i, ln))
    return out


# thêm slide chuyển phần theo mẫu đại học bách khoa hà nội
def add_section(prs, num_str, title_str, subtitle_str):
    sl = prs.slides.add_slide(prs.slide_layouts[5])
    clean_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(5.15), Inches(1.65), Inches(7.80), Inches(4.8))
    tf = tb.text_frame; tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run(); r0.text = num_str
    r0.font.name = FONT; r0.font.size = Pt(24); r0.font.bold = True; r0.font.color.rgb = TEAL
    p1 = tf.add_paragraph(); p1.space_before = Pt(12)
    r1 = p1.add_run(); r1.text = title_str
    r1.font.name = FONT; r1.font.size = Pt(34); r1.font.bold = True; r1.font.color.rgb = CRIMSON
    p2 = tf.add_paragraph(); p2.space_before = Pt(16)
    r2 = p2.add_run(); r2.text = subtitle_str
    r2.font.name = FONT; r2.font.size = Pt(21); r2.font.color.rgb = DARK
    return sl


# thêm slide nội dung nền trắng theo mẫu chuẩn
def add_slide(prs, title_text):
    sl = prs.slides.add_slide(prs.slide_layouts[1])
    clean_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(0.38), Inches(0.06), Inches(12.55), Inches(0.58))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    r = p.add_run(); r.text = title_text
    r.font.name = FONT; r.font.size = Pt(22); r.font.bold = True; r.font.color.rgb = WHITE
    return sl


# thêm danh sách gạch đầu dòng vào vị trí chỉ định trên slide
def add_bullets(sl, x, y, w, h, items, font_pt=20, space_after=8):
    font_pt = max(font_pt, 20)
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        if isinstance(item, tuple):
            lead, rest = item
            r1 = p.add_run(); r1.text = f"▪ {lead}: "
            r1.font.name = FONT; r1.font.size = Pt(font_pt); r1.font.bold = True; r1.font.color.rgb = NAVY
            r2 = p.add_run(); r2.text = rest
            r2.font.name = FONT; r2.font.size = Pt(font_pt); r2.font.color.rgb = DARK
        else:
            r = p.add_run(); r.text = f"▪ {item}"
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


# thêm khung thẻ tóm tắt có tiêu đề và nội dung trên slide
def add_card(sl, x, y, w, h, header, lines, fill=SOFT_BG, accent=NAVY, font_pt=20):
    font_pt = max(font_pt, 20)
    rect = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    rect.adjustments[0] = 0.04
    rect.fill.solid(); rect.fill.fore_color.rgb = fill
    rect.line.color.rgb = accent; rect.line.width = Pt(1.5)
    tf = rect.text_frame; tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.16); tf.margin_right = Inches(0.14)
    tf.margin_top = Inches(0.12); tf.margin_bottom = Inches(0.08)
    p0 = tf.paragraphs[0]; p0.space_after = Pt(5)
    r0 = p0.add_run(); r0.text = header
    r0.font.name = FONT; r0.font.size = Pt(max(font_pt, 21)); r0.font.bold = True; r0.font.color.rgb = accent
    for ln in lines:
        p = tf.add_paragraph(); p.space_after = Pt(4)
        r = p.add_run(); r.text = ln
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return rect


# thêm bảng dữ liệu định dạng chuẩn vào slide
def add_table(sl, x, y, w, h, headers, rows, font_pt=20, col_widths=None):
    font_pt = max(font_pt, 20)
    ts = sl.shapes.add_table(len(rows) + 1, len(headers), Inches(x), Inches(y), Inches(w), Inches(h))
    tbl = ts.table
    if col_widths:
        for ci, cw in enumerate(col_widths):
            tbl.columns[ci].width = Inches(cw)
    for ci, htxt in enumerate(headers):
        c = tbl.cell(0, ci)
        c.fill.solid(); c.fill.fore_color.rgb = NAVY
        c.vertical_anchor = MSO_ANCHOR.MIDDLE
        p = c.text_frame.paragraphs[0]
        p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
        r = p.add_run(); r.text = htxt
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.bold = True; r.font.color.rgb = WHITE
    for ri, row in enumerate(rows):
        bg = WHITE if ri % 2 == 0 else SOFT_BG
        for ci, val in enumerate(row):
            c = tbl.cell(ri + 1, ci)
            c.fill.solid(); c.fill.fore_color.rgb = bg
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
            r = p.add_run(); r.text = str(val)
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return ts


# chèn hình ảnh tự động co giãn vừa khung giữ nguyên tỷ lệ
def add_pic_fit(sl, img_path, x, y, max_w, max_h):
    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = min(max_w / iw, max_h / ih)
    w, h = iw * ratio, ih * ratio
    return sl.shapes.add_picture(str(img_path), Inches(x + (max_w - w) / 2), Inches(y + (max_h - h) / 2), Inches(w), Inches(h))


# tô màu cú pháp một dòng mã python trên nền trắng
def _emit_highlighted_line(p, line_no: int, code_str: str, font_pt: int = 20):
    rn = p.add_run()
    rn.text = f"{line_no:3d} | "
    rn.font.name = MONO; rn.font.size = Pt(font_pt); rn.font.color.rgb = MUTED

    code_part, cmt_part = code_str, ""
    if "#" in code_str:
        in_s, qch = False, ""
        for idx, ch in enumerate(code_str):
            if ch in ("'", '"') and (idx == 0 or code_str[idx - 1] != "\\"):
                if not in_s:
                    in_s, qch = True, ch
                elif ch == qch:
                    in_s = False
            elif ch == "#" and not in_s:
                code_part, cmt_part = code_str[:idx], code_str[idx:]
                break

    tokens = re.findall(r'\"[^\"]*\"|\'[^\']*\'|[A-Za-z_][A-Za-z0-9_]*|\d+\.?\d*|\s+|[^\s\w]', code_part)
    for tok in tokens:
        rt = p.add_run()
        rt.text = tok
        rt.font.name = MONO
        rt.font.size = Pt(font_pt)
        if tok in PY_KWS:
            rt.font.bold = True; rt.font.color.rgb = KW_COL
        elif (tok.startswith('"') and tok.endswith('"')) or (tok.startswith("'") and tok.endswith("'")):
            rt.font.color.rgb = STR_COL
        elif re.fullmatch(r'\d+\.?\d*', tok):
            rt.font.color.rgb = NUM_COL
        else:
            rt.font.color.rgb = DARK

    if cmt_part:
        rc = p.add_run()
        rc.text = cmt_part
        rc.font.name = MONO; rc.font.size = Pt(font_pt); rc.font.italic = True; rc.font.color.rgb = CMT_COL


# tạo khung hiển thị mã nguồn nền trắng cỡ chữ lớn có tô màu cú pháp
def add_code_box_white(sl, x, y, w, h, file_badge: str, numbered_lines: list, font_pt=20):
    font_pt = max(font_pt, 20)
    box = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    box.adjustments[0] = 0.03
    box.fill.solid(); box.fill.fore_color.rgb = WHITE
    box.line.color.rgb = BORDER; box.line.width = Pt(1.5)
    tf = box.text_frame; tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.18); tf.margin_right = Inches(0.14)
    tf.margin_top = Inches(0.12); tf.margin_bottom = Inches(0.10)

    p0 = tf.paragraphs[0]; p0.space_after = Pt(6)
    p0.alignment = PP_ALIGN.LEFT
    r0 = p0.add_run(); r0.text = f"Tệp mã nguồn: {file_badge}"
    r0.font.name = FONT; r0.font.size = Pt(20); r0.font.bold = True; r0.font.color.rgb = CRIMSON

    for lno, txt in numbered_lines:
        p = tf.add_paragraph(); p.space_after = Pt(0)
        p.alignment = PP_ALIGN.LEFT
        clean_txt = re.sub(r' {3,}#', '  #', txt.replace("\t", "  "))
        _emit_highlighted_line(p, lno, clean_txt, font_pt=font_pt)
    return box


# tạo chuỗi slide mã nguồn nền trắng kèm slide giải thích từng dòng
def add_code_and_explain_slides(prs, title_prefix: str, file_badge: str,
                                code_lines: list, explanations: list,
                                chunk_size: int = 13):
    chunks, cur, vlines = [], [], 0
    max_vlines = 13
    for item in code_lines:
        txt_c = re.sub(r' {3,}#', '  #', item[1].replace("\t", "  "))
        need = 1 + max(0, (len(txt_c) + 6 - 1) // 80)
        if cur and (vlines + need > max_vlines or len(cur) >= 13):
            chunks.append(cur)
            cur, vlines = [item], need
        else:
            cur.append(item)
            vlines += need
    if cur:
        if len(chunks) >= 1 and len(cur) <= 3:
            prev_v = sum(1 + max(0, (len(re.sub(r' {3,}#', '  #', x[1].replace('\t', '  '))) + 5) // 80) for x in chunks[-1])
            if prev_v + vlines <= 14:
                chunks[-1].extend(cur)
                cur = []
        if cur:
            chunks.append(cur)
    for ci, ch in enumerate(chunks, 1):
        suffix = f" ({ci}/{len(chunks)})" if len(chunks) > 1 else ""
        sl = add_slide(prs, f"{title_prefix} — Mã nguồn{suffix}")
        add_code_box_white(sl, 0.35, 0.92, 12.62, 5.72, file_badge, ch, font_pt=20)
    exp_chunks = [explanations[i:i + 4] for i in range(0, len(explanations), 4)]
    for ei, ech in enumerate(exp_chunks, 1):
        suffix = f" ({ei}/{len(exp_chunks)})" if len(exp_chunks) > 1 else ""
        sl = add_slide(prs, f"{title_prefix} — Giải thích chi tiết mã nguồn{suffix}")
        add_bullets(sl, 0.45, 1.05, 12.45, 5.55, ech, font_pt=20, space_after=11)


# tạo toàn bộ bài trình chiếu mô tả mã nguồn tiếng việt
def build_walkthrough():
    prs = Presentation(str(TEMPLATE))
    logo_path = ARCH / "hust_logo_cover.png"
    if not logo_path.exists():
        for sh in prs.slides[2].shapes:
            if sh.shape_type == 13:
                logo_path.write_bytes(sh.image.blob)
                break
    for idx in reversed(range(len(prs.slides))):
        delete_slide(prs, idx)

    sl = add_slide(prs, "MÔ TẢ MÃ NGUỒN UniMIC-ESM2 — THÔNG TIN & LIÊN KẾT BẮT BUỘC")
    add_card(sl, 0.38, 0.92, 12.56, 1.25, "Đề tài: UniMIC-ESM2 — Dự báo MIC có khoảng tin cậy Conformal xuyên bộ vi khuẩn & châu lục", [
        "SV: Nguyễn Bích Loan (20235966 • Global ICT, SoICT, HUST)  |  GVHD: TS. Nguyễn Hồng Quang  |  Học phần: GR1 (2026)",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)
    add_bullets(sl, 0.42, 2.28, 12.50, 4.35, [
        ("Link mã nguồn nhóm (GitHub)", "https://github.com/bennyy117/adaptive_salmonella  (mã nguồn chính trong code/gr1_mic/)"),
        ("Link các Dataset sử dụng", "BV-BRC/PATRIC (https://www.bv-brc.org/) • NCBI RefSeq/NDARO (https://www.ncbi.nlm.nih.gov/pathogens/refgene/) • Bài gốc You et al. 2025 (https://doi.org/10.1016/j.eng.2025.01.013)"),
        ("Link mã nguồn & mô hình tham khảo", "ESM-2 150M (https://huggingface.co/facebook/esm2_t30_150M_UR50D) • ChemBERTa-2 (https://huggingface.co/DeepChem/ChemBERTa-77M-MTR) • SciPy/Scikit-learn/PyTorch"),
        ("Công cụ AI hỗ trợ tạo mã nguồn", "Antigravity (Google Gemini) hỗ trợ viết khung mã Python, sinh script kiểm toán tự động (soat_ban_thao_3.py: 104/104 khớp) & kiểm chứng đạo hàm giải tích (<10⁻⁶)."),
    ], font_pt=20, space_after=8)

    sl = add_slide(prs, "PHẦN 1 — 1.1. Tổng quan toàn bộ Dataset (5 Chi • 3 Bộ • 26.780 MIC mù)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Tập dữ liệu", "Bộ vi khuẩn", "Số bộ gen", "Tổng MIC", "Đọc '='", "Số ca Kháng"],
              [
                  ["Salmonella Train (Nguồn)", "Enterobacterales", "1.677", "16.650", "—", "10 thuốc nguồn"],
                  ["Salmonella Test (10 sv mới)", "Enterobacterales", "1.663", "14.683", "9.854", "2.172"],
                  ["E. coli (Xuyên chi/châu lục)", "Enterobacterales", "600", "3.522", "1.394", "965"],
                  ["K. pneumoniae (97,3% ngoài Mỹ)", "Enterobacterales", "600", "2.405", "375", "1.422"],
                  ["A. baumannii CRAB (6 thuốc)", "Moraxellales", "600", "3.170", "828", "2.216"],
                  ["P. aeruginosa (Bộ thứ 3)", "Pseudomonadales", "500", "3.000", "1.490", "1.660"],
                  ["TỔNG KIỂM ĐỊNH MÙ", "3 Bộ / 5 Chi", "4.503*", "26.780", "13.941", "8.435"],
              ], font_pt=20, col_widths=[3.65, 2.35, 1.55, 1.55, 1.45, 2.07])

    sl = add_slide(prs, "1.2. Tiêu chuẩn vệ sinh dữ liệu bắt buộc (100% Thực nghiệm Lab)")
    add_bullets(sl, 0.45, 1.05, 12.45, 5.45, [
        ("100,0% Laboratory Method", "Loại bỏ toàn bộ nhãn dự đoán máy tính (Computational Method) trên BV-BRC."),
        ("100,0% đơn vị mg/L & 0% Disk diffusion", "Chỉ giữ phép đo pha loãng vi lượng canh thang (Broth microdilution) chuẩn vàng."),
        ("0 trùng lặp BioSample", "Mỗi mẫu bệnh phẩm (BioSample accession) xuất hiện tối đa 1 lần trên toàn bộ 4.503 bộ gen ngoài."),
        ("Vũ trụ 669 protein RefSeq (NDARO)", "Mở rộng nhất quán: 179 (Salmonella) → 362 (+E. coli, K. pn.) → 492 (+Abau) → 669 (+Abau6, Paer6)."),
        ("Tự động kiểm toán 100%", "Mọi tệp dữ liệu sạch được kiểm tra tự động trong soat_ban_thao_3.py (không sót nhãn lỗi)."),
    ], font_pt=20, space_after=12)

    sl = add_slide(prs, "1.3. Định dạng tệp MIC sạch (*.csv) & Ví dụ dòng dữ liệu thật")
    add_bullets(sl, 0.42, 0.98, 12.5, 2.25, [
        ("Đường dẫn mẫu", "results/mic_q1_hbe_extensions_20270306/hbe_abau6_mic_sach.csv (3.170 dòng × 30 cột)."),
        ("Các cột cốt lõi", "genome_id (str), antibiotic (str), evidence ('Laboratory Method'), measurement_sign ('=', '<=', '>'), measurement_value (float mg/L), measurement_unit ('mg/L')."),
    ], font_pt=20, space_after=8)
    add_table(sl, 0.38, 3.32, 12.55, 3.15,
              ["genome_id", "antibiotic", "sign", "value", "log2_MIC", "kind (mã hóa)"],
              [
                  ["470.1328", "gentamicin", ">", "8.0", "3.0", "2 (kiểm duyệt phải)"],
                  ["470.2268", "imipenem", "=", "16.0", "4.0", "0 (đọc chính xác)"],
                  ["562.12961", "cefoxitin", "=", "4.0", "2.0", "0 (đọc chính xác)"],
                  ["562.10412", "nalidixic acid", "<=", "4.0", "2.0", "1 (kiểm duyệt trái)"],
              ], font_pt=20, col_widths=[2.0, 2.4, 1.1, 1.3, 1.65, 4.10])

    sl = add_slide(prs, "1.4. Định dạng tệp chú giải protein NDARO (*.csv) & Chuỗi FASTA")
    add_bullets(sl, 0.42, 0.98, 12.5, 2.3, [
        ("Tệp sp_gene_ndaro.csv", "Ánh xạ (genome_id → source_id RefSeq WP_*) — KHÔNG dùng bảng ánh xạ gene–thuốc thủ công!"),
        ("Tệp *.fasta", "Chứa chuỗi axit amin thô của 669 protein RefSeq duy nhất để đưa qua mô hình đóng băng ESM-2 150M."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.40, 3.38, 12.52, 3.15, "Ví dụ thực tế từ hbe_abau6_sp_gene_ndaro.csv & ndaro_proteins.fasta", [
        "CSV dòng 0: genome_id='470.2268' | source='NDARO' | source_id='WP_000018329.1' | product='Class D beta-lactamase => OXA-23'",
        "FASTA:      >WP_000018329.1",
        "            MNKYFTCYVVASLFLSGCTVQHNLINETPSQIVQGHNQVIHQYFDEKNTSGVLVIQTDKKINLY...",
        "→ Chuyển thành ma trận nhị phân X_raw ∈ {0, 1}^(N × 669) và từ điển chuỗi seq_dict[source_id] (độ dài L_u).",
    ], fill=WHITE, accent=NAVY, font_pt=20)

    sl = add_slide(prs, "1.5. Định dạng tệp nhúng ESM-2 (*.npy/*.npz) & Đặc trưng QRDR/Porin")
    add_table(sl, 0.38, 1.02, 12.55, 5.45,
              ["Tên tệp lưu trữ", "Định dạng", "Kích thước (Shape)", "Kiểu (dtype)", "Nội dung & Vai trò"],
              [
                  ["esm2_150m_mean_real.npy", "NumPy .npy", "(669, 640)", "float32", "Nhúng trung bình ESM-2 150M thật"],
                  ["esm2_150m_mean_shuf.npy", "NumPy .npy", "(669, 640)", "float32", "Đối chứng âm xáo trộn AA (MD5)"],
                  ["esm2_res_real.npz", "Nén .npz", "179 khóa × (L_p, 480)", "float16", "Nhúng từng axit amin (đợt HAV)"],
                  ["hbe_cg_qrdr_porin_features.csv", "CSV bảng", "(1200, 13)", "int64", "8 cờ nhị phân gyrA/parC/OmpF/OmpC"],
                  ["provenance_*.json", "JSON", "Hash SHA-256", "utf-8", "Khóa dấu vân tay toàn bộ nhúng"],
              ], font_pt=20, col_widths=[3.75, 1.65, 2.35, 1.45, 3.35])

    sl = add_slide(prs, "1.6. Ví dụ cụ thể tệp đặc trưng nhiễm sắc thể QRDR & Porin (HBE)")
    add_table(sl, 0.38, 1.05, 12.55, 3.70,
              ["genome_id", "species", "gyrA_S83", "gyrA_D87", "parC_S80", "ompF_loss", "ompC_loss"],
              [
                  ["562.12961", "E. coli (Nhạy CIP)", "0", "0", "0", "0", "0"],
                  ["562.14802", "E. coli (Kháng CIP)", "1", "1", "1", "0", "0"],
                  ["573.11204", "K. pn. (Đa kháng)", "1", "0", "1", "1", "0"],
              ], font_pt=20, col_widths=[1.85, 2.95, 1.55, 1.55, 1.55, 1.55, 1.55])
    add_card(sl, 0.38, 4.95, 12.55, 1.55, "Xác thực sinh học thô (0% khớp mô hình):", [
        "▪ Chỉ riêng 1 đột biến gyrA_S83 làm tỷ lệ kháng ciprofloxacin tăng 149× ở E. coli (0,5% → 74,5%) và đạt 99,8% (452/453) ở K. pneumoniae!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "1.7. Chiến lược chia tập Train / Calibration / Test (5 Kịch bản độc lập)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Kịch bản kiểm định", "Tập Train / Adapt", "Tập Calibration", "Tập Test Mù", "Rào chống rò rỉ"],
              [
                  ["1. Salmonella 10 sv mới", "1.677 chủng nguồn", "Tách riêng từ nguồn", "1.663 chủng (10 sv mới)", "0 serovar trùng"],
                  ["2. Xuyên chi (Few-shot)", "n ∈ {20,50,100,200}", "5-fold OOF trong Train", "Phần còn lại (5 splits)", "Nested 3-fold CV"],
                  ["3. 4 hướng Châu lục", "n ≤ 100 ở châu lục A", "5-fold OOF châu lục A", "Toàn bộ châu lục B", "Độc lập địa lý 100%"],
                  ["4. Xuyên bộ (Order 2 & 3)", "100 mẫu đích / 5 splits", "5-fold OOF trong 100", "500/400 mẫu còn lại", "0 mẫu trùng lặp"],
                  ["5. Trượt thời gian", "Năm cũ (≤2016/12/10)", "OOF trong năm cũ", "Năm tương lai (2011–22)", "Đúng chiều nhân quả"],
              ], font_pt=20, col_widths=[2.85, 2.55, 2.45, 2.50, 2.27])

    sl = add_slide(prs, "1.8. Quy tắc ánh xạ giá trị MIC sang lưới log2 và mã hóa Censoring")
    add_bullets(sl, 0.42, 1.02, 12.5, 5.45, [
        ("Lưới pha loãng 2× (muc)", "muc = np.arange(floor(min_log2), ceil(max_log2) + 1.5, 1.0) → vector K mức tăng đều 1 bước log2."),
        ("Chỉ số j_i ∈ {0, ..., K−1}", "Làm tròn log2(measurement_value) và ánh xạ vị trí trên lưới muc bằng np.searchsorted."),
        ("Mã loại kiểm duyệt kind_i", "kind = 0 nếu '=' (đọc chính xác); kind = 1 nếu '<=' hoặc '<' (kiểm duyệt trái); kind = 2 nếu '>' hoặc '>=' (kiểm duyệt phải)."),
        ("Ràng buộc biên phải an toàn", "Với kind == 2, ép j_i = min(j_i, K − 2) để xác suất P(Y > j_i) = 1 − σ(τ_{j_i} − η_i) luôn dương hợp lệ."),
        ("Tầm quan trọng thực tế", "Trên A. baumannii (HBC), 91% bản ghi bị kiểm duyệt; mã hóa này giữ lại 100% dữ liệu thay vì vứt bỏ!"),
    ], font_pt=20, space_after=10)

    sl = add_slide(prs, "PHẦN 2 — 2.0. Sơ đồ Kiến trúc Tổng thể Hệ thống UniMIC-ESM2 (7 Khối)")
    add_pic_fit(sl, ARCH / "arch_overall.png", 0.30, 0.94, 12.72, 5.70)

    sl = add_slide(prs, "2.0B. Hợp đồng kích thước Vector / Ma trận xuyên suốt 7 Khối")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Khối", "Đầu vào (Shape / dtype)", "Đầu ra (Shape / dtype)", "Tệp Python thực thi"],
              [
                  ["B1. Dữ liệu", "CSV thô BV-BRC + FASTA", "X_raw (N×669, f64), j, kind (N, i64)", "hbe_chay.py / hax_lay_du_lieu.py"],
                  ["B2. ESM-2 Graph", "669 chuỗi AA, tr_prot_idx", "E (669×640), A_hom (669×P_tr), d^(-1/2)", "haw_trich_scale.py / hav_models.py"],
                  ["B3. SelfCore", "E (669×640), X_unlab (N_u×669)", "is_core (669, bool), A_dec, X̃ (N×P_ft)", "haz_chay.py"],
                  ["B4. QRDR/Porin", "4 PGFam AA (gyrA/parC/Omp)", "X_qp (N×8, i64) → ghép X_ft", "hbe_lay_du_lieu.py / hbe_chay.py"],
                  ["B5. Ordinal+Tau", "X_tr (N_tr×P_ft), j, kind, w", "β (P_ft,), τ (K−1,), η (N,), P (N×K)", "hau_cross_attn.py / hba_chay.py"],
                  ["B6. Conformal", "φ=[η, P] (N×(K+1)), scores", "w^β, q1, q2, U (N,), C_90, chac (N,)", "conformal_trong_so.py / haw_conformal.py"],
              ], font_pt=20, col_widths=[2.25, 3.35, 3.72, 3.30])

    sl = add_slide(prs, "KHỐI 1 (B1): Thu thập, Làm sạch Dữ liệu & Các khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b1_input_dataset.png", 0.45, 0.96, 12.40, 5.65)

    sl = add_slide(prs, "KHỐI 1: Vai trò, Định dạng Input/Output & Ví dụ cụ thể")
    add_bullets(sl, 0.42, 1.00, 12.50, 3.25, [
        ("Vai trò", "Biến bảng dữ liệu phòng thí nghiệm thô từ BV-BRC thành ma trận nhị phân protein X_raw và bộ ba nhãn MIC có kiểm duyệt (j, kind, khang) tuyệt đối không trùng BioSample."),
        ("Input", "Danh sách sp_dfs (chú giải NDARO), gids_all (danh sách N mã bộ gen), all_accs (669 mã RefSeq WP_*), mảng log2 MIC thô t_vals."),
        ("Output", "Ma trận X_raw ∈ {0, 1}^(N × 669) (float64), lưới muc ∈ R^K, chỉ số j ∈ {0..K−1}^N, loại kiểm duyệt kind ∈ {0,1,2}^N."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.35, 12.50, 2.20, "Ví dụ Input → Output thực tế (A. baumannii 600 bộ gen, thuốc imipenem):", [
        "Input : 5.741 dòng sp_gene_ndaro + 600 genome_id + t_vals ∈ [−2.0, 5.0] (mg/L từ 0,25 đến 32).",
        "Output: X_raw.shape = (600, 669) (trung bình ~9,5 ô bằng 1/dòng); muc = [−2, −1, 0, 1, 2, 3, 4, 5, 6] (K = 9 mức).",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 1 (build_protein_matrix & make_grid)", "code/gr1_mic/hbe_chay.py (dòng 72–88)",
        extract_code("code/gr1_mic/hbe_chay.py", 72, 88),
        [
            ("Dòng 72–76", "Khởi tạo từ điển tra cứu nhanh idx_map (669 mã RefSeq → cột 0..668) và g2r (N bộ gen → hàng 0..N−1), cấp phát ma trận X toàn 0 kích thước (N, 669)."),
            ("Dòng 77–81", "Duyệt qua từng bảng chú giải NDARO, lọc đúng các cặp (genome_id, source_id) hợp lệ và gán X[hàng, cột] = 1.0 rồi trả về DataFrame chuẩn."),
            ("Dòng 84–88", "Hàm make_grid_from_obs xây lưới mức log2(MIC) tăng đều 1 bước (bậc pha loãng gấp đôi 2×), cộng thêm 1 mức biên trên để bảo đảm kiểm duyệt phải ('>') hợp lệ."),
        ], chunk_size=10
    )

    sl = add_slide(prs, "KHỐI 2 (B2): Đồ thị tương đồng ESM-2 150M & Các khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b2_esm2_homgraph.png", 0.35, 0.96, 12.60, 5.65)

    sl = add_slide(prs, "KHỐI 2: Vai trò, Kích thước Ma trận & Ví dụ số cụ thể")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.15, [
        ("Vai trò", "Loại bỏ 100% bảng ánh xạ gene–thuốc thủ công; dùng hình học nhúng protein đóng băng ESM-2 150M để lan truyền tín hiệu sang họ gene kháng mới chưa từng học (4/5 họ LOFO)."),
        ("Chuỗi biến đổi kích thước", "FASTA (669 chuỗi, dài L_u) → ESM-2 H_u (L_u × 640) → Mean-pool E (669 × 640) → Centered Cosine C (669 × P_tr) → Toán tử A_hom (669 × P_tr) → Max-pool X̃ (N × P_tr)."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.22, 12.50, 2.35, "Ví dụ số thực tế (Họ gene mới cmlA1 chưa từng có trong tập huấn luyện):", [
        "Input : Chủng test mang cmlA1 (chỉ số u=142, không có trong tập train); tập train có floR (cột v=19, bậc d_v = 2,85).",
        "Tính  : Centered cosine C[cmlA1, floR] = 0,950 ≥ τ_hom = 0,85 → A_hom[142, 19] = 0,950.",
        "Output: X̃[i, 19] = (1 / √2,85) × 0,950 = 0,563 → kích hoạt trọng số dương của floR dù cmlA1 bị xóa sạch khỏi train!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "KHỐI 2: Thuật toán & Công thức Toán học ESM-2 HomGraph")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Bước 1 — Nhúng đóng băng", "e_u = (1 / L_u) Σ_{ℓ=1..L_u} ESM2_150M(s_u)[ℓ, :] ∈ R^640 (bỏ 2 token <cls> và <eos>, chạy torch.no_grad())."),
        ("Bước 2 — Tâm hóa thuần tập Train (chống rò rỉ)", "μ_tr = (1 / P_tr) Σ_{v ∈ I_tr} e_v  →  ê_u = (e_u − μ_tr) / max(||e_u − μ_tr||_2, 10⁻¹²)."),
        ("Bước 3 — Đồ thị ngưỡng cosine", "C_{u,v} = ê_u^T ê_v;  A_hom[u,v] = C_{u,v} nếu C_{u,v} ≥ 0,85, bằng 0 nếu ngược lại; ép tự vòng A_hom[v,v] = 1,0."),
        ("Bước 4 — Chuẩn hóa bậc & Max-pooling", "d_v = max(Σ_{u ∈ I_tr} A_hom[u,v], 1);   X̃[i, v] = d_v^(−1/2) · max_{u ∈ P_i} A_hom[u, v]."),
        ("Tại sao chọn Max-pool thay Mean-pool?", "Mean-pool chia cho số biến thể alen làm loãng tín hiệu gene kháng; Max-pool bảo toàn trọn vẹn mức kích hoạt mạnh nhất."),
    ], font_pt=20, space_after=10)

    add_code_and_explain_slides(
        prs, "KHỐI 2A (encode_mean_esm2)", "code/gr1_mic/haw_trich_scale.py (dòng 45–57)",
        extract_code("code/gr1_mic/haw_trich_scale.py", 45, 57),
        [
            ("Dòng 45–50", "Gom từng batch chuỗi axit amin, token hóa không cắt cụt (truncation=False nhờ RoPE) và suy luận ESM-2 150M đóng băng lấy last_hidden_state (B, T, 640)."),
            ("Dòng 51–57", "Cắt đúng đoạn out[bi, 1:1+L, :] (loại <cls> và <eos>) rồi mean-pool theo trục chiều dài → vector 640 chiều lưu vào means."),
        ], chunk_size=11
    )

    add_code_and_explain_slides(
        prs, "KHỐI 2B (fit_homology_operator_esm2)", "code/gr1_mic/hav_models.py (dòng 386–400)",
        extract_code("code/gr1_mic/hav_models.py", 386, 400),
        [
            ("Dòng 386–391", "Tính trung bình mu CHỈ trên E[tr_prot_idx] (protein tập train) để khử dị hướng transformer mà 0% rò rỉ tập test."),
            ("Dòng 392–395", "Tính cosine tâm hóa C = En @ En[tr_prot_idx].T (P_all × P_tr), cắt ngưỡng tau = 0.85 và ép cạnh tự vòng 1.0."),
            ("Dòng 396–400", "Tính bậc nút deg trên khối train-train A_tt và hệ số chuẩn bậc inv_sqrt_deg = 1 / sqrt(deg)."),
        ], chunk_size=11
    )

    add_code_and_explain_slides(
        prs, "KHỐI 2C (apply_homology_max_pool)", "code/gr1_mic/hav_models.py (dòng 438–449)",
        extract_code("code/gr1_mic/hav_models.py", 438, 449),
        [
            ("Dòng 438–441", "Đưa ma trận X_bin_all về dạng Boolean rồi nén trùng bằng np.unique(..., return_inverse=True) để tăng tốc gấp 5–10×."),
            ("Dòng 442–449", "Với từng hồ sơ protein duy nhất, lấy cực đại theo cột A_hom[p_idx].max(axis=0) * inv_sqrt_deg rồi trải ngược về (N, P_tr)."),
        ], chunk_size=11
    )

    sl = add_slide(prs, "KHỐI 3 (B3): Tách Lõi–Phụ kiện SelfCoreDecouple & Các khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b3_selfcore.png", 0.35, 0.96, 12.60, 5.65)

    sl = add_slide(prs, "KHỐI 3: Vai trò, Kích thước Input/Output & Ví dụ số thực tế")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.05, [
        ("Bài toán sinh học", "Gene lõi nhiễm sắc thể blaEC có ở 95,5% E. coli (thường ngủ im) nhưng giống 94–96% với gene plasmid kháng thuốc blaCMY-2 → gây báo động giả hàng loạt."),
        ("Input (0% nhãn!)", "Nhúng E ∈ R^(669×640), ma trận protein KHÔNG NHÃN loài đích X_unlab ∈ {0,1}^(N_u×669), toán tử A_hom (669×P_tr)."),
        ("Output", "Mặt nạ Boolean is_core ∈ {True, False}^669 và toán tử đã cắt cạnh chéo A_dec ∈ R^(669×P_tr) + inv_d mới."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.15, 12.50, 2.40, "Ví dụ số thực tế trên 600 bộ gen E. coli (không dùng 1 nhãn MIC nào):", [
        "▪ Cụm chặt cos ≥ 0,97 quanh blaEC-15 gom đúng 10 biến thể blaEC → tần suất hợp nhất = 573/600 = 95,5% ≥ 80% → is_core = True.",
        "▪ Plasmid blaCMY-2 có tần suất 49/600 = 8,2% < 80% → is_core = False. Mismatch = True → cắt A_dec[blaEC-15, blaCMY-2] = 0,0!",
        "▪ Kết quả tổng 4 chi & 3 bộ: 225 / 225 = 100,0% chính xác gene lõi, 0 báo động giả carbapenemase; cứu E. coli FOX ×15 & AUG ×195!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "KHỐI 3: Thuật toán & Công thức SelfCoreDecouple")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Bước 1 — Lọc protein hiện diện", "pres = {u : ∃ i sao cho X_unlab[i, u] = 1} — chỉ xét các protein thực sự có mặt trong loài đích."),
        ("Bước 2 — Ma trận cosine nội loài", "C = Ê Ê^T với Ê chuẩn hóa L2 sau khi trừ trung bình trên tập pres (không cần bất kỳ loài nguồn nào!)."),
        ("Bước 3 — Gom cụm alen chặt (τ_tight = 0,97)", "Với mỗi protein u ∈ pres, tìm lân cận chặt N_tight(u) = {w ∈ pres : C[u, w] ≥ 0,97}."),
        ("Bước 4 — Ngưỡng phổ biến loài (p_core = 0,80)", "Đánh dấu is_core[u] = True nếu tỷ lệ bộ gen mang ít nhất 1 thành viên trong N_tight(u) ≥ 0,80."),
        ("Bước 5 — Cắt cạnh chéo Lõi ↔ Phụ kiện", "A_dec[u, v] = 0 nếu is_core[u] ≠ is_core[tr_prot_idx[v]]. KHÔNG xóa cột lõi — vẫn giữ để học nếu loài đích có nhãn!"),
    ], font_pt=20, space_after=10)

    add_code_and_explain_slides(
        prs, "KHỐI 3A (compute_self_core_mask)", "code/gr1_mic/haz_chay.py (dòng 38–54)",
        extract_code("code/gr1_mic/haz_chay.py", 38, 54),
        [
            ("Dòng 38–46", "Nhận đúng 2 dữ liệu không nhãn (E_all, X_unlab) cùng 2 ngưỡng mặc định khóa trước tau_tight=0.97, p_core=0.80; tìm tập protein hiện diện pres."),
            ("Dòng 47–54", "Tâm hóa E trên tập pres, tính ma trận cosine C = En @ En.T; gom cụm chặt cl (cos ≥ 0,97) và đánh dấu is_core[u] = True nếu tần suất hợp nhất ≥ 0,80."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 3B (decouple_homology_operator)", "code/gr1_mic/haz_chay.py (dòng 57–67)",
        extract_code("code/gr1_mic/haz_chay.py", 57, 67),
        [
            ("Dòng 57–64", "Tính ma trận bất tương đồng mismatch = (is_core[:, None] != core_col[None, :]) kích thước (P_all, P_tr); đếm n_cut và gán A_new[mismatch] = 0.0."),
            ("Dòng 65–67", "Tính lại bậc nút deg và hệ số chuẩn bậc inv_d = 1 / sqrt(deg) sau khi cắt cạnh chéo Lõi ↔ Phụ kiện."),
        ], chunk_size=13
    )

    sl = add_slide(prs, "KHỐI 4 (B4): Mô-đun mở rộng QRDR & Porin + Các khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b4_qrdr_porin.png", 0.35, 0.96, 12.60, 5.65)

    sl = add_slide(prs, "KHỐI 4: Vai trò, Kích thước Input/Output & Ví dụ số thực tế")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.15, [
        ("Vai trò", "Bổ sung 2 cơ chế kháng nhiễm sắc thể không nằm trong kho gene mắc phải NDARO: đột biến điểm vùng QRDR (gyrA, parC) và mất/đứt gãy kênh màng ngoài Porin (OmpF, OmpC)."),
        ("Input (0% nhãn)", "Chuỗi axit amin & chiều dài aa_length của 4 họ PGFam phổ quát (PGF_03272313, PGF_00057270, PGF_00027887, PGF_05544637)."),
        ("Output", "Ma trận nhị phân X_qp ∈ {0, 1}^(N × 8), ghép nối ngang vào đầu tuyến tính X_ft = [X̃_sal, X̃_new, X_qp]."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.22, 12.50, 2.35, "Ví dụ trích xuất thực tế (E. coli 562.14802 — Kháng mạnh Ciprofloxacin):", [
        "Input : Chuỗi gyrA chứa motif '...HPHGDLAVYI...' (vị trí S83→L, D87→I); parC chứa '...HPHGDLACYE...' (S80→L); ompF dài 362 aa.",
        "Output: X_qp = [gyrA_S83=1, gyrA_D87=1, gyrA_dbl=1, parC_S80=1, parC_E84=0, ompF_loss=0, ompC_loss=0, dual_loss=0].",
        "Hiệu quả HBE: Trượt thời gian E. coli 2013–22 nhảy +0,404 nats LL, EA +4,34 đpt, hạ CIP VME xuống 0,00%!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 4 (parse_qrdr & Porin loss)", "code/gr1_mic/hbe_lay_du_lieu.py (dòng 104–114 & 130–134)",
        extract_code("code/gr1_mic/hbe_lay_du_lieu.py", 104, 114) + extract_code("code/gr1_mic/hbe_lay_du_lieu.py", 130, 134),
        [
            ("Dòng 104–114", "Hàm parse_qrdr tìm motif bảo tồn tuyệt đối HPHGD[X1]..[Y/F][X2] — vị trí X1 ứng với S83 (gyrA) / S80 (parC) và X2 ứng với D87 / E84."),
            ("Dòng 130–134", "Kiểm tra mất/đứt gãy porin không giám sát: nếu chiều dài lớn nhất < 85% trung vị loài (med_len) thì gán cờ mất porin = 1."),
        ], chunk_size=11
    )

    sl = add_slide(prs, "KHỐI 5 (B5): Hồi quy MIC Kiểm duyệt, AdaptiveTransfer & SelfTau")
    add_pic_fit(sl, ARCH / "crop_b5_adaptive_selftau.png", 0.35, 0.96, 12.60, 5.65)

    sl = add_slide(prs, "KHỐI 5: Vai trò, Kích thước Input/Output & Tham số tối ưu")
    add_bullets(sl, 0.42, 1.00, 12.50, 3.20, [
        ("Vai trò", "Mô hình hóa toàn bộ phân phối xác suất K bậc MIC có kiểm duyệt (Exact/Left/Right), chống chuyển giao âm (AdaptiveTransfer) và chống sập ngưỡng panel hẹp (SelfTau)."),
        ("Input", "X_tr ∈ R^(N_tr × P_ft), nhãn (j, kind) ∈ Z^N_tr, trọng số cân bằng lớp w ∈ R^N_tr, tiên nghiệm β_sal ∈ R^P_sal."),
        ("Output", "Vector trọng số β̂ ∈ R^P_ft, tham số ngưỡng τ̂_params ∈ R^(K−1), điểm rủi ro η = X β̂ ∈ R^N, ma trận xác suất P̂ ∈ [0,1]^(N×K)."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.30, 12.50, 2.25, "Ví dụ số cụ thể đầu ra Khối 5 (E. coli 562.12961, thuốc cefoxitin K=7 bậc 1..64 mg/L):", [
        "Input : X̃_i (1 × 138), β̂ (138,), τ̂ = [−3,12; −0,95; 1,42; 2,89; 4,15; 5,32] (6 ngưỡng tăng chặt).",
        "Output: η_i = −0,18 → P̂_i = [0,04; 0,28; 0,49; 0,14; 0,03; 0,01; 0,01] (tổng = 1,00; đỉnh tại 4 mg/L khớp MIC thật!).",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "KHỐI 5A: Công thức Logit tích lũy có kiểm duyệt & Softplus")
    add_bullets(sl, 0.42, 1.00, 12.50, 5.50, [
        ("Tham số hóa ngưỡng tăng chặt", "τ_0 tự do;   τ_k = τ_0 + Σ_{m=1..k} softplus(r_m)   với softplus(r) = ln(1 + e^r) > 0 → luôn đảm bảo τ_0 < τ_1 < ... < τ_{K−2}."),
        ("Xác suất tích lũy", "S_{i,k} = P(Y_i ≤ k | x_i) = σ(τ_k − η_i),   với η_i = x_i^T β và quy ước biên S_{i,−1} = 0, S_{i,K−1} = 1."),
        ("Xác suất quan sát p_i theo 3 loại kiểm duyệt", "Exact (kind=0): p_i = S_{i,j} − S_{i,j−1}  |  Left (≤, kind=1): p_i = S_{i,j}  |  Right (>, kind=2): p_i = 1 − S_{i,j}."),
        ("Hàm mất mát cân bằng lớp", "L_NLL(β, θ_τ) = − Σ_{i=1..N} w_i ln max(p_i, 10⁻¹⁵), với w_i = N / (2 N_{y_i}) ngăn lớp đa số đè bẹp ca kháng."),
        ("Đạo hàm giải tích chính xác", "∂ℓ_i/∂η_i = (w_i/p_i)(S'_{i,j} − S'_{i,j−1}) cho exact; kiểm chứng sai phân hữu hạn < 10⁻⁶ ở cổng G0a/G0b!"),
    ], font_pt=20, space_after=10)

    sl = add_slide(prs, "KHỐI 5B: Công thức AdaptiveTransfer & SelfTau")
    add_card(sl, 0.40, 1.02, 6.12, 5.45, "AdaptiveTransfer (Chống chuyển giao âm)", [
        "• Phạt Empirical Bayes trên trọng số β:",
        "  R_tr(β) = (λ_0 / 2) ||β_sal − α_0 β̂_sal||² + (1/2) ||β_new||²",
        "• Chọn (α_0, λ_0) từ lưới 4 ứng viên:",
        "  {(0, 1), (1, 0.5), (1, 2.0), (1, 8.0)}",
        "• Chọn thuần bằng Nested 3-fold CV bên trong X_tr (0% nhìn tập test!).",
        "• Tự tắt tiên nghiệm 90% trên K. pn. FOX để học blaKPC/blaNDM-1/blaOXA-48.",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)
    add_card(sl, 6.80, 1.02, 6.12, 5.45, "SelfTau (Chống sập ngưỡng thẻ máy)", [
        "• Phạt khoảng cách ngưỡng (0% loài nguồn):",
        "  R_SelfTau(θ_τ) = (0,05/2) τ_0² + (λ_δ/2) Σ_{m≥1} (r_m − r̄_1)²",
        "• Hằng số hình học: r̄_1 = ln(e − 1) ≈ 0,5413",
        "  → softplus(r̄_1) = 1,0 logit / bậc pha loãng 2×!",
        "• Mặc định khóa trước: λ_δ = 2,0.",
        "• Cứu EU→NA NAL +11,85 nats & thắng 6/6 thuốc cắt bỏ thẻ Vitek!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 5A (_censored_nll_and_grad — Softplus & Exact)", "code/gr1_mic/hau_cross_attn.py (dòng 15–24 & 39–50)",
        extract_code("code/gr1_mic/hau_cross_attn.py", 15, 24) + extract_code("code/gr1_mic/hau_cross_attn.py", 39, 50),
        [
            ("Dòng 15–24", "Giải mã tau_params thành ngưỡng tăng chặt tau bằng softplus ổn định số học và tích lũy np.cumsum(sp)."),
            ("Dòng 39–50", "Nhánh đọc chính xác (kind == 0): p0 = max(s_hi − s_lo, 1e-15) và đạo hàm giải tích d_eta = (w0/p0)*(ds_hi − ds_lo)."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5B (_censored_nll_and_grad — Left/Right & Chain Rule)", "code/gr1_mic/hau_cross_attn.py (dòng 59–69 & 89–95)",
        extract_code("code/gr1_mic/hau_cross_attn.py", 59, 69) + extract_code("code/gr1_mic/hau_cross_attn.py", 89, 95),
        [
            ("Dòng 59–69", "Nhánh kiểm duyệt trái (kind == 1, '≤'): pL = S[jL], đạo hàm d_eta = +(wL/pL)*ds_hi (tương tự nhánh phải kind == 2 ở dòng 74–88)."),
            ("Dòng 89–95", "Tổng âm log-hợp-lý nll = −Σ w*log(p), áp dụng quy tắc dây chuyền ngược từ d_tau về d_tp."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5C (SelfTau & L-BFGS-B fit)", "code/gr1_mic/hba_chay.py (dòng 41–44 & 65–83)",
        extract_code("code/gr1_mic/hba_chay.py", 41, 44) + extract_code("code/gr1_mic/hba_chay.py", 65, 83),
        [
            ("Dòng 41–44", "SelfTau thả lỏng τ_0 (lực phạt 0,05) và neo mọi bước giãn cách r_m về R_BAR_UNIT = ln(e−1) với lực phạt 2,0."),
            ("Dòng 65–83", "Hàm mục tiêu fg(th) ghép NLL kiểm duyệt + phạt Empirical Bayes + phạt SelfTau; gọi L-BFGS-B (jac=True) hội tụ ~0,004s CPU."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5D (AdaptiveTransfer — Nested 3-fold CV)", "code/gr1_mic/hba_chay.py (dòng 134–156)",
        extract_code("code/gr1_mic/hba_chay.py", 134, 156),
        [
            ("Dòng 134–152", "Thử 4 ứng viên (a0, l0) ∈ {(0,1), (1,0.5), (1,2), (1,8)} trên 3 fold lồng hoàn toàn bên trong X_tr (0% chạm test)."),
            ("Dòng 154–156", "Chọn cặp (a0_b, l0_b) đạt LL nội bộ cao nhất rồi khớp bản cuối trên toàn bộ X_tr (dòng 157–161)."),
        ], chunk_size=13
    )

    sl = add_slide(prs, "KHỐI 6 (B6): Hiệu chuẩn Conformal w_prog_ess & Các khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b6_conformal_wprog.png", 0.35, 0.96, 12.60, 5.65)

    sl = add_slide(prs, "KHỐI 6: Vai trò, Kích thước Input/Output & Ví dụ số cụ thể")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.15, [
        ("Vai trò", "Biến xác suất P̂ thành khoảng tin cậy 90% có bảo đảm hữu hạn mẫu dưới dịch phân bố (Covariate shift) và cận trên U_i giúp gọi chắc ca nhạy (chặn VME)."),
        ("Input (0% nhãn test)", "Điểm hiệu chuẩn (diem1, diem2) ∈ R^n_cal, đặc trưng tiên lượng φ_hc ∈ R^(n_cal×(K+1)), φ_te ∈ R^(n_te×(K+1)), α = 0,10, ρ_min = 0,15."),
        ("Output", "Trọng số dịu w^β, ngưỡng q1, q2 ∈ R^n_te, cận trên U ∈ Z^n_te, tập dự báo C_90 (mặt nạ n_te × K), cờ gọi chắc chac ∈ {0,1}^n_te."),
    ], font_pt=20, space_after=8)
    add_card(sl, 0.42, 4.22, 12.50, 2.35, "Ví dụ số thực tế (Hiệu chuẩn 4 châu lục — thuốc Nalidixic acid EU → NA):", [
        "Không trọng số : Độ phủ sập còn 16,3% (4 châu lục trung bình 76,48%).",
        "Trọng số thô   : Kish ESS tụt xuống ~0,02 (vài mẫu chiếm hết phiếu bầu) → khoảng vô cực!",
        "w_prog_ess     : Nén về φ=[η, P] + chia đôi ép β sao cho ESS ≥ 15% → cứu độ phủ NAL 16,3% → 99,9% (4 châu lục 90,50%)!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "KHỐI 6: Công thức Toán học Conformal có trọng số & Kish ESS")
    add_bullets(sl, 0.42, 1.00, 12.50, 5.50, [
        ("Điểm không tương hợp (Nonconformity Scores)", "1 phía (chặn VME): s^(1)_c = Σ_{k > j_c} P̂_{c,k};   2 phía (tập C_90): s^(2)_c = 1 − P̂_{c, j_c}."),
        ("Không gian tiên lượng thấp chiều", "φ_i = [η_i, P̂_{i,0}, ..., P̂_{i,K−1}] ∈ R^(K+1), chuẩn hóa Z-score đối xứng trên [Φ_cal; Φ_te]."),
        ("Tỉ số mật độ OOF", "Huấn luyện Logistic 5-fold phân biệt tập test (y=1) vs hiệu chuẩn (y=0) → w(φ) = [d̂/(1−d̂)] · (n_cal / n_te)."),
        ("Cỡ mẫu hiệu dụng Kish & Chia đôi", "ESS(w^β) = (Σ w_c^β)² / Σ (w_c^(2β)). Dùng 60 bước chia đôi tìm β ∈ (0, 1] lớn nhất thỏa ESS(w^β)/n_cal ≥ 0,15."),
        ("Phân vị trọng số (Tibshirani et al., NeurIPS 2019)", "Đặt khối lượng w_t^β tại +∞ và w_c^β tại s_c; chọn q_{1−α}(t) = phân vị 90% → C_90(t) = {k : P̂_{t,k} ≥ 1 − q_2(t)}."),
    ], font_pt=20, space_after=10)

    add_code_and_explain_slides(
        prs, "KHỐI 6A (conformal_trong_so.py)", "code/gr1_mic/conformal_trong_so.py (dòng 6–30)",
        extract_code("code/gr1_mic/conformal_trong_so.py", 6, 30),
        [
            ("Dòng 6–18", "ti_so_mat_do chạy LogisticRegression 5-fold OOF trên [Xtr; Xte] rồi tính tỉ số mật độ r = (d/(1−d))*(n_tr/n_te)."),
            ("Dòng 21–30", "nguong_co_trong_so cộng khối lượng điểm test w_te ở vô cực lấy phân vị 90% (và co_hieu_dung ở dòng 33–37 tính Kish ESS = (Σ w)² / Σ(w²))."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 6B (dieu_tiet_ess — Chia đôi Kish ESS ≥ 15%)", "code/gr1_mic/haw_conformal.py (dòng 33–45)",
        extract_code("code/gr1_mic/haw_conformal.py", 33, 45),
        [
            ("Dòng 33–39", "Khi ESS < rho_min (0,15), chạy 60 bước chia đôi trên [0, 1] → nghiệm đạt sai số < 10⁻⁶."),
            ("Dòng 40–45", "Dịch cả log_wc và log_wt cùng hằng số scale = beta * max(log_wc) trước exp() → chống tràn số và giữ nguyên tỷ số (w_c/w_t)^β."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "KHỐI 6C (oof_conformal_bundle_safe — OOF 5-fold)", "code/gr1_mic/hba_chay.py (dòng 178–192)",
        extract_code("code/gr1_mic/hba_chay.py", 178, 192),
        [
            ("Dòng 178–187", "Tính điểm hiệu chuẩn NGOÀI MẪU (OOF 5-fold) chỉ trên mẫu đọc chính xác (kind == 0) của fold giữ lại va."),
            ("Dòng 188–192", "Nếu tập đích có < 10 mẫu chính xác, tự động dự phòng an toàn về gói hiệu chuẩn của nguồn."),
        ], chunk_size=13
    )

    add_code_and_explain_slides(
        prs, "PHẦN 3 — 3.1. Cổng kiểm tra đạo hàm G0b (<10⁻⁶)", "code/gr1_mic/hba_chay.py (dòng 104–118)",
        extract_code("code/gr1_mic/hba_chay.py", 104, 118),
        [
            ("Dòng 104–118", "So sánh đạo hàm giải tích g với sai phân hữu hạn trung tâm gn tại ε = 10⁻⁶; cổng assert < 1e-6 bắt buộc vượt qua trước mọi thí nghiệm."),
        ], chunk_size=11
    )

    sl = add_slide(prs, "3.2. Đồ thị Hàm mất mát (Loss) & Hội tụ Gradient L-BFGS-B thực tế")
    add_pic_fit(sl, ARCH / "plot_loss_lbfgs.png", 0.32, 0.96, 12.68, 4.30)
    add_card(sl, 0.40, 5.32, 12.52, 1.25, "Nhận xét hội tụ thực tế (trên A. baumannii Imipenem — dữ liệu HBE):", [
        "▪ Mất mát Train & Val NLL giảm trơn tru và hội tụ trong 15–35 vòng lặp (không dao động, không overfitting); ||∇L||₂ giảm xuống < 10⁻² nhanh chóng.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "3.3. Chiến lược chọn & Fine-tune Hyper-parameter (Không rò rỉ Test)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Siêu tham số", "Giá trị", "Cách xác định (0% nhìn Test)", "Kiểm chứng độ nhạy (HBD)"],
              [
                  ["τ_hom (cạnh ESM-2)", "0,85", "Phân vị 99,5% xáo trộn AA train (<0,35)", "Bền vững, 4/5 họ LOFO"],
                  ["τ_tight, p_core", "0,97 • 0,80", "Khóa trước theo sinh học lõi (90–99%)", "5/5 điểm lưới giống hệt 4 số thập phân"],
                  ["(α₀, λ₀) Transfer", "Động / loài", "Nested 3-fold CV thuần trong X_tr", "Tự chọn 5,60 (GEN) & tắt 90% (FOX)"],
                  ["λ_δ (SelfTau)", "2,0", "Khóa trước ở đợt HBA", "Cao nguyên phẳng rộng 16× [0,5; 8,0]"],
                  ["ρ_min (Kish ESS)", "0,15", "Khóa trước ở đợt HAW", "Cao nguyên phẳng rộng 7× [0,05; 0,35]"],
              ], font_pt=20, col_widths=[2.55, 1.75, 4.10, 4.22])

    sl = add_slide(prs, "3.4. Đồ thị Cao nguyên Độ nhạy Siêu tham số (Bảng S2 & S3 — Đợt HBD)")
    add_pic_fit(sl, ARCH / "plot_sensitivity_plateaus.png", 0.32, 0.96, 12.68, 4.35)
    add_card(sl, 0.40, 5.36, 12.52, 1.22, "Bằng chứng chống Overfitting siêu tham số:", [
        "▪ Điểm mặc định khóa trước (chấm cam) nằm gọn giữa vùng phẳng rộng: SelfTau giữ LL ∈ [−1,381; −1,342] (dải 16×); w_prog_ess giữ phủ 90,27%–90,58% (dải 7×).",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)

    sl = add_slide(prs, "3.5. So sánh Huấn luyện với Đối chứng Học máy Công bằng (Đợt HBD)")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Vấn đề của cây quyết định truyền thống", "Khi huấn luyện GBDT/RF đa ngưỡng với class_weight='balanced' thì xác suất bị méo nặng (LL sụt >1,5 nats)."),
        ("Đối chứng công bằng (Fair ML)", "Bỏ class_weight (class_weight=None) cho GBDT_Fair, RF_Fair, MLP_Fair và thậm chí cấp cùng ma trận ESM-2 HomGraph cho GBDT_on_ESM2_HomGraph!"),
        ("Kết quả tách bạch 2 đóng góp", "Đồ thị ESM-2 giúp GBDT tăng AUROC thêm +7,1 đpt (0,912 → 0,982), NHƯNG cây không trọng số nổ VME lên 41,7%–49,4% (bỏ sót 906–1.073 ca kháng!)."),
        ("Ưu thế của UniMIC-ESM2", "Thắng cả 5 đối chứng công bằng về LL (Wilcoxon p = 2,94×10⁻⁸ đến 0,021) VÀ hạ VME xuống 2,12% (thấp hơn 20–23×)!"),
    ], font_pt=20, space_after=11)

    sl = add_slide(prs, "PHẦN 4 — KHỐI 7 (B7): Kiểm thử Mù, Độ đo & Chống Data Leakage")
    add_pic_fit(sl, ARCH / "crop_b7_eval_antileak.png", 0.45, 0.96, 12.40, 5.65)

    sl = add_slide(prs, "4.1. Quy trình từng bước đưa 1 mẫu mới vào quá trình Test")
    add_bullets(sl, 0.42, 1.00, 12.50, 5.50, [
        ("Bước 1 — Đọc bộ gen & trích protein", "Nhận bộ gen test i (0% trùng BioSample train) → tạo hàng X_te[i, :] ∈ {0,1}^669 + tùy chọn 8 cờ QRDR/Porin X_te_ex[i, :]."),
        ("Bước 2 — Chiếu qua đồ thị đã tách lõi", "Áp dụng A_dec (đã khóa từ train + SelfCoreDecouple không nhãn) bằng max-pooling → X_te_ft[i, :]."),
        ("Bước 3 — Suy luận phân phối MIC", "Tính điểm rủi ro η_te = X_te_ft @ β̂ → phân phối K mức P̂_te = predict_probs_from_eta(η_te, τ̂, K)."),
        ("Bước 4 — Tính ngưỡng Conformal", "Ghép φ_te = [η_te, P̂_te] → trọng số w_prog_ess (0% dùng nhãn test!) → cận trên U_i & tập tin cậy 90% C_90(i)."),
        ("Bước 5 — Đối chiếu nhãn thật mù", "Chỉ lúc này mới mở khóa nhãn thật (j_te, kind_te, khang_te) để tính 8 độ đo và kiểm định Bootstrap/Wilcoxon!"),
    ], font_pt=20, space_after=10)

    add_code_and_explain_slides(
        prs, "4.2. Mã nguồn suy luận & đánh giá (run_adaptive_with_extra)", "code/gr1_mic/hbe_chay.py (dòng 116–133)",
        extract_code("code/gr1_mic/hbe_chay.py", 116, 133),
        [
            ("Dòng 116–125", "Tạo gói hiệu chuẩn Conformal 5-fold OOF thuần trong X_ad — tập test X_te hoàn toàn bị cô lập."),
            ("Dòng 126–133", "Khớp mô hình cuối (bf, tf), suy luận phân phối P_te trên X_te_ft, đánh giá đầy đủ VME/EA/LL/Coverage và AUROC/F1."),
        ], chunk_size=11
    )

    add_code_and_explain_slides(
        prs, "4.3. Đánh giá Conformal & Kiểm định Bootstrap/Wilcoxon", "code/gr1_mic/haw_conformal.py (dòng 90–106) & hbe_chay.py (dòng 56–68)",
        extract_code("code/gr1_mic/haw_conformal.py", 90, 106) + extract_code("code/gr1_mic/hbe_chay.py", 56, 68),
        [
            ("Dòng 90–106", "Tính ngưỡng 1 phía q1 suy ra cận trên an toàn U và cờ gọi chắc nhạy; tính ngưỡng 2 phía q2 dựng tập C_90 trên mẫu chính xác."),
            ("Dòng 56–68", "Hàm bootstrap_wilcoxon tính khoảng tin cậy 95% (B = 2.000) và p-value Wilcoxon ghép cặp hai phía."),
        ], chunk_size=13
    )

    sl = add_slide(prs, "4.4. Công thức & Ý nghĩa 8 Độ đo Đánh giá Lâm sàng và Xác suất")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Độ đo", "Công thức định nghĩa", "Ý nghĩa lâm sàng & Mục tiêu"],
              [
                  ["VME (Bỏ sót kháng)", "Σ(chac=1 ∧ R=1) / Σ(R=1)", "Lỗi nguy hiểm nhất! Càng thấp càng tốt (UniMIC: 2,12%)"],
                  ["Clearance (Giải phóng S)", "Σ(chac=1 ∧ S=1) / Σ(S=1)", "Tỷ lệ ca nhạy được báo an toàn ngay (UniMIC: 83,05%)"],
                  ["LL (Censored Log-Lik)", "(1/N) Σ ln p_i(j_i, kind_i)", "Đo độ chuẩn cả phân phối có kiểm duyệt (càng gần 0 càng tốt)"],
                  ["EA (±1 bậc pha loãng)", "Tỷ lệ |ĵ_mode − j_true| ≤ 1", "Chuẩn vàng định lượng MIC trong sai số ±1 giếng 2×"],
                  ["Coverage & Width", "P(j_true ∈ C_90) & E[|C_90|]", "Độ phủ mục tiêu ≥ 90% với khoảng hẹp (~2,7 bậc trên Sal10)"],
                  ["AUROC & F1 (S/R)", "Diện tích ROC từ P(MIC ≥ R)", "Khả năng phân tách kháng/nhạy (Sal10: 0,9847; Abau6: 0,9018)"],
              ], font_pt=20, col_widths=[3.10, 3.80, 5.72])

    sl = add_slide(prs, "4.5. Chống Rò rỉ Dữ liệu (Data Leakage) — Tham khảo Ultralytics")
    add_card(sl, 0.40, 0.98, 12.52, 1.50, "Định nghĩa (https://www.ultralytics.com/vi/glossary/data-leakage):", [
        "Data Leakage xảy ra khi thông tin từ tập kiểm thử (hoặc dữ liệu tương lai) vô tình lọt vào bước tiền xử lý, chọn đặc trưng hoặc huấn luyện, làm điểm đánh giá cao giả tạo nhưng sụp đổ ngoài thực tế.",
    ], fill=WARN_BG, accent=CRIMSON, font_pt=20)
    add_bullets(sl, 0.42, 2.62, 12.50, 3.95, [
        ("Hai nhóm rò rỉ chính theo Ultralytics", "(1) Target Leakage (rò rỉ nhãn đích vào đặc trưng/siêu tham số) và (2) Train–Test Contamination (nhiễm chéo mẫu hoặc thống kê tiền xử lý giữa train và test)."),
        ("Rủi ro trong bài gốc You et al. (2025)", "Lọc gene χ² + CMIM có giám sát trên quy mô toàn bộ 1.167 mẫu + chia ngẫu nhiên trong 1 serovar gần vô tính → chủng anh em sinh đôi lọt cả train lẫn test!"),
        ("Nguyên tắc thiết kế của UniMIC-ESM2", "Chặn đồng thời cả 7 vector rò rỉ ngay từ kiến trúc mã nguồn & xác thực tự động bằng kiểm toán."),
    ], font_pt=20, space_after=10)

    sl = add_slide(prs, "4.6. Cơ chế Chống Data Leakage trong UniMIC-ESM2 (Lớp 1–4)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Vector rò rỉ", "Hàng rào kỹ thuật trong mã nguồn", "Vị trí mã nguồn kiểm chứng"],
              [
                  ["1. Trùng BioSample", "Khử trùng toàn cục 1 BioSample = 1 bộ gen trước khi tách tập (0 trùng trên 4.503 mẫu)", "hax/hbc/hbe_lay_du_lieu.py & soat_ban_thao_3.py"],
                  ["2. Nhiễm dòng vô tính", "Chia tách theo 10 serovar mới, khác chi, khác bộ vi khuẩn và khác châu lục", "hav_chay.py, haz_chay.py, hbe_chay.py"],
                  ["3. Rò rỉ tiền xử lý", "mu = E[tr_prot_idx].mean(0) CHỈ tính trên protein tập train; 0 lọc đặc trưng dùng nhãn!", "hav_models.py (dòng 386–400)"],
                  ["4. Rò rỉ chọn tham số", "Chọn (α₀, λ₀) bằng Nested 3-fold CV lồng trong X_tr; siêu tham số lõi khóa trước", "hba_chay.py (dòng 121–161) & PREREGISTRATION_*.md"],
              ], font_pt=20, col_widths=[2.65, 6.25, 3.72])

    sl = add_slide(prs, "4.7. Cơ chế Chống Data Leakage trong UniMIC-ESM2 (Lớp 5–7)")
    add_table(sl, 0.35, 1.00, 12.62, 4.30,
              ["Vector rò rỉ", "Hàng rào kỹ thuật trong mã nguồn", "Vị trí mã nguồn kiểm chứng"],
              [
                  ["5. Rò rỉ nhãn thích nghi", "SelfCoreDecouple, QRDR/Porin và w_prog_ess dùng 0% nhãn MIC tập đích", "haz_chay.py:38, hbe_lay_du_lieu.py:104, haw_conformal.py:12"],
                  ["6. Rò rỉ hiệu chuẩn Conformal", "Điểm hiệu chuẩn chỉ lấy ngoài mẫu (OOF 5-fold) hoặc tập hiệu chuẩn tách rời", "hba_chay.py (oof_conformal_bundle_safe)"],
                  ["7. Rò rỉ thời gian", "Tách đúng trục thời gian: Train năm cũ → Test năm tương lai (2011–2022)", "hbc_chay.py & hbe_chay.py (Phần 1B)"],
              ], font_pt=20, col_widths=[2.85, 5.85, 3.92])
    add_card(sl, 0.38, 5.42, 12.55, 1.15, "Bằng chứng khoa học chống gian lận số liệu (Anti p-hacking):", [
        "▪ 10 đợt chốt trước giả thuyết (HAV–HBE): 96 phép thử thật → 64 đạt, 32 trượt (rất sát kỳ vọng trượt 23,55); công bố công khai mọi kết quả âm!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_slide(prs, "4.8. Tổng hợp Kết quả Kiểm thử Mù & Kiểm toán Tự động 104/104")
    add_card(sl, 0.40, 1.00, 6.12, 5.45, "Kết quả Kiểm thử Mù (26.780 MIC)", [
        "• Salmonella 10 sv: VME 2,12%, AUROC 0,9847, LL −0,9606, phủ 91,51%, LOFO 4/5.",
        "• SelfCoreDecouple: 225/225 = 100% qua 4 chi & 3 bộ.",
        "• 4 Châu lục: LL −2,289 → −1,355; phủ 76,5% → 90,5%.",
        "• QRDR/Porin tương lai E. coli: +0,404 nats; CIP VME 0,00%.",
        "• Abau6 CRAB & Paer6 (Bộ 3): #1 LL & phủ 89,9–91,1%.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)
    add_card(sl, 6.80, 1.00, 6.12, 5.45, "Chạy lại Kiểm toán Tự động (~20s CPU)", [
        "Lệnh duy nhất tái lập kiểm toán:",
        "  python code/gr1_mic/soat_ban_thao_3.py",
        "Kết quả xác thực đầu ra:",
        "  • 12/12 bộ kiểm chứng độc lập XANH",
        "  • 96 phép thử HAV–HBE khớp sổ cái",
        "  • 104 / 104 tiêu chí: TAT CA KHOP!",
    ], fill=WHITE, accent=NAVY, font_pt=20)

    sl = prs.slides.add_slide(prs.slide_layouts[10])
    clean_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(5.15), Inches(2.10), Inches(7.70), Inches(3.8))
    tf = tb.text_frame; tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run(); r0.text = "XIN CẢM ƠN!"
    r0.font.name = FONT; r0.font.size = Pt(44); r0.font.bold = True; r0.font.color.rgb = CRIMSON
    p1 = tf.add_paragraph(); p1.space_before = Pt(16)
    r1 = p1.add_run(); r1.text = "Nguyễn Bích Loan (20235966) — Global ICT, SoICT, HUST"
    r1.font.name = FONT; r1.font.size = Pt(22); r1.font.bold = True; r1.font.color.rgb = NAVY
    p2 = tf.add_paragraph(); p2.space_before = Pt(14)
    r2 = p2.add_run(); r2.text = "Mã nguồn đầy đủ: https://github.com/bennyy117/adaptive_salmonella"
    r2.font.name = FONT; r2.font.size = Pt(20); r2.font.color.rgb = TEAL

    n_slides = len(prs.slides)
    min_pt = 999.0
    under_20 = []
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            if sh.has_text_frame:
                for p in sh.text_frame.paragraphs:
                    for r in p.runs:
                        if r.font.size is not None:
                            pt = r.font.size.pt
                            if pt < min_pt:
                                min_pt = pt
                            if pt < 20.0:
                                under_20.append((si, pt, r.text[:30]))
            if sh.has_table:
                for row in sh.table.rows:
                    for cell in row.cells:
                        for p in cell.text_frame.paragraphs:
                            for r in p.runs:
                                if r.font.size is not None:
                                    pt = r.font.size.pt
                                    if pt < min_pt:
                                        min_pt = pt
                                    if pt < 20.0:
                                        under_20.append((si, pt, r.text[:30]))

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f"Saved Code Walkthrough PPTX: {OUT_PPTX}")
    print(f"  Total slides: {n_slides} (Requirement: >= 80)")
    print(f"  Minimum font size across all runs: {min_pt:.1f}pt (Under 20pt count: {len(under_20)})")
    if under_20:
        print("  WARNING under 20pt:", under_20[:5])


if __name__ == "__main__":
    build_walkthrough()
