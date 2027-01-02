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
OUT_PPTX = ROOT / "submission_final_unimic/Slide_Mo_ta_Ma_nguon_UniMIC_ESM2_VI.pptx"

NAVY = RGBColor(0x00, 0x33, 0x66)
CRIMSON = RGBColor(0xB8, 0x1D, 0x24)
DARK = RGBColor(0x00, 0x00, 0x00)
MUTED = RGBColor(0x00, 0x00, 0x00)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SUBTLE_BG = RGBColor(0xF8, 0xFA, 0xFC)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)

KW_COL = RGBColor(0x00, 0x33, 0x99)
CMT_COL = RGBColor(0x00, 0x00, 0x00)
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
def add_bullets(sl, x, y, w, h, items, font_pt=21, space_after=10):
    font_pt = max(font_pt, 21)
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        if isinstance(item, tuple):
            lead, rest = item
            r1 = p.add_run(); r1.text = f"• {lead}: "
            r1.font.name = FONT; r1.font.size = Pt(font_pt); r1.font.bold = True; r1.font.color.rgb = NAVY
            r2 = p.add_run(); r2.text = rest
            r2.font.name = FONT; r2.font.size = Pt(font_pt); r2.font.color.rgb = DARK
        else:
            r = p.add_run(); r.text = f"• {item}"
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


# thêm thành phần add panel vào tài liệu đầu ra
def add_panel(sl, x, y, w, h, header, lines, accent=NAVY, font_pt=21):
    font_pt = max(font_pt, 21)
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.02); tf.margin_right = Inches(0.04)
    tf.margin_top = Inches(0.02); tf.margin_bottom = Inches(0.02)
    p0 = tf.paragraphs[0]; p0.space_after = Pt(8)
    r0 = p0.add_run(); r0.text = header
    r0.font.name = FONT; r0.font.size = Pt(max(font_pt + 2, 23)); r0.font.bold = True; r0.font.color.rgb = accent

    for idx, ln in enumerate(lines):
        p = tf.add_paragraph()
        p.space_before = Pt(2 if idx == 0 else 0)
        p.space_after = Pt(5)
        r = p.add_run(); r.text = ln
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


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
        bg = WHITE if ri % 2 == 0 else SUBTLE_BG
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
    return sl.shapes.add_picture(str(img_path), Inches(x + (max_w - w) / 2.0), Inches(y + (max_h - h) / 2.0), Inches(w), Inches(h))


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
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.06); tf.margin_right = Inches(0.06)
    tf.margin_top = Inches(0.04); tf.margin_bottom = Inches(0.04)

    p0 = tf.paragraphs[0]; p0.space_after = Pt(8)
    p0.alignment = PP_ALIGN.LEFT
    r0 = p0.add_run(); r0.text = f"Tệp mã nguồn: {file_badge}"
    r0.font.name = FONT; r0.font.size = Pt(21); r0.font.bold = True; r0.font.color.rgb = CRIMSON

    for lno, txt in numbered_lines:
        p = tf.add_paragraph(); p.space_after = Pt(0)
        p.alignment = PP_ALIGN.LEFT
        clean_txt = re.sub(r' {3,}#', '  #', txt.replace("\t", "  "))
        _emit_highlighted_line(p, lno, clean_txt, font_pt=font_pt)
    return tb


# tạo chuỗi slide mã nguồn nền trắng kèm slide giải thích từng dòng
def add_code_and_explain_slides(prs, title_prefix: str, file_badge: str,
                                code_lines: list, explanations: list):
    chunks, cur, vlines = [], [], 0
    max_vlines = 14
    for item in code_lines:
        txt_c = re.sub(r' {3,}#', '  #', item[1].replace("\t", "  "))
        need = 1 + max(0, (len(txt_c) + 6 - 1) // 84)
        if cur and (vlines + need > max_vlines or len(cur) >= 14):
            chunks.append(cur)
            cur, vlines = [item], need
        else:
            cur.append(item)
            vlines += need
    if cur:
        if len(chunks) >= 1 and len(cur) <= 2:
            prev_v = sum(1 + max(0, (len(re.sub(r' {3,}#', '  #', x[1].replace('\t', '  '))) + 5) // 84) for x in chunks[-1])
            if prev_v + vlines <= 14:
                chunks[-1].extend(cur)
                cur = []
        if cur:
            chunks.append(cur)
    for ci, ch in enumerate(chunks, 1):
        suffix = f" ({ci}/{len(chunks)})" if len(chunks) > 1 else ""
        sl = add_slide(prs, f"{title_prefix}: Mã nguồn{suffix}")
        add_code_box_white(sl, 0.35, 0.92, 12.62, 5.72, file_badge, ch, font_pt=20)
    exp_chunks = [explanations[i:i + 4] for i in range(0, len(explanations), 4)]
    for ei, ech in enumerate(exp_chunks, 1):
        suffix = f" ({ei}/{len(exp_chunks)})" if len(exp_chunks) > 1 else ""
        sl = add_slide(prs, f"{title_prefix}: Giải thích mã nguồn{suffix}")
        add_bullets(sl, 0.45, 1.08, 12.45, 5.50, ech, font_pt=20, space_after=12)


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

    sl_cov = prs.slides.add_slide(prs.slide_layouts[0])
    clean_placeholders(sl_cov)
    if logo_path.exists():
        sl_cov.shapes.add_picture(str(logo_path), Inches(0.42), Inches(0.36), Inches(3.47), Inches(1.04))
    tbc1 = sl_cov.shapes.add_textbox(Inches(0.45), Inches(1.75), Inches(8.6), Inches(2.15))
    tfc1 = tbc1.text_frame; tfc1.word_wrap = True
    rc = tfc1.paragraphs[0].add_run()
    rc.text = "MÔ TẢ CHI TIẾT MÃ NGUỒN\nUniMIC-ESM2:\nDự báo MIC có khoảng tin cậy Conformal"
    rc.font.name = FONT; rc.font.size = Pt(29); rc.font.bold = True; rc.font.color.rgb = CRIMSON

    tbc2 = sl_cov.shapes.add_textbox(Inches(0.45), Inches(4.15), Inches(8.6), Inches(2.5))
    tfc2 = tbc2.text_frame; tfc2.word_wrap = True
    for i, (txt, bld, col) in enumerate([
        ("GRADUATION RESEARCH II (GR2) | MÔ TẢ MÃ NGUỒN", True, NAVY),
        ("Sinh viên: Nguyễn Bích Loan (20235966), Global ICT, SoICT, HUST", False, DARK),
        ("Giảng viên hướng dẫn: TS. Nguyễn Hồng Quang, Kỹ thuật Máy tính", False, DARK),
        ("GitHub: https://github.com/bennyy117/adaptive_salmonella", False, DARK),
    ]):
        p = tfc2.paragraphs[0] if i == 0 else tfc2.add_paragraph()
        p.space_after = Pt(8)
        rr = p.add_run(); rr.text = txt
        rr.font.name = FONT; rr.font.size = Pt(20); rr.font.bold = bld; rr.font.color.rgb = col

    sl = add_slide(prs, "THÔNG TIN & LIÊN KẾT BẮT BUỘC (MÃ NGUỒN, DATASET & AI)")
    add_bullets(sl, 0.45, 1.15, 12.45, 5.35, [
        ("Link mã nguồn (GitHub)", "https://github.com/bennyy117/adaptive_salmonella (thư mục chính code/gr2_mic/)"),
        ("Link Dataset sử dụng", "BV-BRC (https://www.bv-brc.org/) | NCBI RefSeq/NDARO (https://www.ncbi.nlm.nih.gov/pathogens/refgene/) | You et al. 2025 (https://doi.org/10.1016/j.eng.2025.01.013)"),
        ("Link mã nguồn & mô hình tham khảo", "ESM-2 150M (https://huggingface.co/facebook/esm2_t30_150M_UR50D) | ChemBERTa-2 (https://huggingface.co/DeepChem/ChemBERTa-77M-MTR) | SciPy, Scikit-learn, PyTorch"),
        ("Công cụ AI hỗ trợ", "Claude (Anthropic) và Antigravity (Google Gemini) hỗ trợ viết mã nguồn."),
    ], font_pt=22, space_after=16)

    sl = add_slide(prs, "PHẦN 1: Tổng quan toàn bộ Dataset (5 Chi, 3 Bộ, 26.780 MIC mù)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Tập dữ liệu", "Bộ vi khuẩn", "Số bộ gen", "Tổng MIC", "Đo '='", "Số ca Kháng"],
              [
                  ["Salmonella Train (Nguồn)", "Enterobacterales", "1.677", "16.650", "N/A", "10 thuốc nguồn"],
                  ["Salmonella Test (10 sv mới)", "Enterobacterales", "1.663", "14.683", "9.854", "2.172"],
                  ["E. coli (Xuyên chi/châu lục)", "Enterobacterales", "600", "3.522", "1.394", "965"],
                  ["K. pneumoniae (97,3% ngoài Mỹ)", "Enterobacterales", "600", "2.405", "375", "1.422"],
                  ["A. baumannii CRAB (6 thuốc)", "Moraxellales", "600", "3.170", "828", "2.216"],
                  ["P. aeruginosa (Bộ thứ 3)", "Pseudomonadales", "500", "3.000", "1.490", "1.660"],
                  ["TỔNG KIỂM THỬ MÙ", "3 Bộ / 5 Chi", "4.503*", "26.780", "13.941", "8.435"],
              ], font_pt=20, col_widths=[3.65, 2.35, 1.55, 1.55, 1.45, 2.07])

    sl = add_slide(prs, "1.2. Tiêu chuẩn làm sạch dữ liệu bắt buộc (100% Thực nghiệm Lab)")
    add_bullets(sl, 0.45, 1.10, 12.45, 5.35, [
        ("100% Laboratory Method", "Loại bỏ hoàn toàn các nhãn suy đoán bằng máy tính trên BV-BRC."),
        ("100% mg/L và 0% Disk diffusion", "Chỉ giữ phép đo nuôi cấy pha loãng chuẩn phòng thí nghiệm (đơn vị mg/L)."),
        ("0 trùng lặp BioSample", "Mỗi mã BioSample chỉ xuất hiện tối đa 1 lần trong 4.503 bộ gen kiểm thử."),
        ("669 protein RefSeq duy nhất", "Mở rộng dần theo từng tập loài: 179 (Sal) -> 362 (+EC/KP) -> 492 (+Abau) -> 669 (+Abau6/Paer6)."),
        ("Kiểm toán tự động", "Mọi tệp dữ liệu sạch đều được đối chiếu tự động trong soat_ban_thao_3.py."),
    ], font_pt=20, space_after=14)

    sl = add_slide(prs, "1.3. Định dạng tệp MIC sạch (*.csv) và Ví dụ thực tế")
    add_bullets(sl, 0.42, 1.00, 12.5, 2.10, [
        ("Tệp mẫu", "results/mic_q1_hbe_extensions_20270306/hbe_abau6_mic_sach.csv (3.170 dòng x 30 cột)."),
        ("Cột chính", "genome_id, antibiotic, evidence, measurement_sign ('=', '<=', '>'), measurement_value (mg/L)."),
    ], font_pt=20, space_after=8)
    add_table(sl, 0.38, 3.25, 12.55, 3.20,
              ["genome_id", "antibiotic", "sign", "value", "log2_MIC", "kind (mã hóa)"],
              [
                  ["470.1328", "gentamicin", ">", "8.0", "3.0", "2 (kiểm duyệt phải)"],
                  ["470.2268", "imipenem", "=", "16.0", "4.0", "0 (đo chính xác)"],
                  ["562.12961", "cefoxitin", "=", "4.0", "2.0", "0 (đo chính xác)"],
                  ["562.10412", "nalidixic acid", "<=", "4.0", "2.0", "1 (kiểm duyệt trái)"],
              ], font_pt=20, col_widths=[2.0, 2.4, 1.1, 1.3, 1.65, 4.10])

    sl = add_slide(prs, "1.4. Định dạng tệp chú giải protein NDARO (*.csv) và FASTA")
    add_bullets(sl, 0.42, 1.00, 12.5, 2.15, [
        ("Tệp sp_gene_ndaro.csv", "Ghi nhận cặp (genome_id, source_id RefSeq WP_*). Không dùng bảng tra gen kháng thuốc thủ công."),
        ("Tệp *.fasta", "Chứa 669 chuỗi axit amin thô để đưa vào mô hình ESM-2 150M đóng băng."),
    ], font_pt=20, space_after=10)
    add_panel(sl, 0.40, 3.32, 12.52, 3.20, "Ví dụ thật từ hbe_abau6_sp_gene_ndaro.csv và ndaro_proteins.fasta", [
        "CSV:   genome_id='470.2268' | source='NDARO' | source_id='WP_000018329.1' | product='OXA-23'",
        "FASTA: >WP_000018329.1",
        "       MNKYFTCYVVASLFLSGCTVQHNLINETPSQIVQGHNQVIHQYFDEKNTSGVLVIQTDKKINLY...",
        "Đầu ra: Ma trận nhị phân X_raw (N x 669) và từ điển chuỗi seq_dict[source_id].",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "1.5. Định dạng tệp vector đặc trưng ESM-2 (*.npy/*.npz) và QRDR/Porin")
    add_table(sl, 0.38, 1.02, 12.55, 5.45,
              ["Tên tệp", "Định dạng", "Kích thước (Shape)", "Kiểu", "Vai trò"],
              [
                  ["esm2_150m_mean_real.npy", "NumPy .npy", "(669, 640)", "float32", "Vector đặc trưng trung bình ESM-2 150M"],
                  ["esm2_150m_mean_shuf.npy", "NumPy .npy", "(669, 640)", "float32", "Đối chứng âm (xáo trộn axit amin)"],
                  ["esm2_res_real.npz", "Nén .npz", "179 khóa x (L_p, 480)", "float16", "Vector đặc trưng từng axit amin"],
                  ["hbe_cg_qrdr_porin_features.csv", "CSV bảng", "(1200, 13)", "int64", "8 bit đột biến gyrA, parC, Omp"],
                  ["provenance_*.json", "JSON", "Mã băm SHA-256", "utf-8", "Kiểm tra tính toàn vẹn tệp đặc trưng"],
              ], font_pt=20, col_widths=[3.75, 1.65, 2.35, 1.35, 3.45])

    sl = add_slide(prs, "1.6. Chiến lược chia tập Train, Calibration và Test (5 Kịch bản)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Kịch bản", "Tập Train / Adapt", "Tập Calibration", "Tập Test Mù", "Rào chống rò rỉ"],
              [
                  ["1. Salmonella 10 sv", "1.677 chủng nguồn", "Tách riêng nguồn", "1.663 chủng (10 sv mới)", "0 serovar trùng"],
                  ["2. Xuyên chi Few-shot", "n in {20,50,100,200}", "5-fold OOF nội bộ", "Phần còn lại (5 lần chia)", "Nested 3-fold CV"],
                  ["3. 4 chiều Châu lục", "n <= 100 châu lục A", "5-fold OOF lục địa A", "Toàn bộ châu lục B", "Độc lập địa lý"],
                  ["4. Xuyên bộ (2 & 3)", "100 mẫu đích / 5 lần", "5-fold OOF trong 100", "500 hoặc 400 mẫu còn", "0 mẫu trùng lặp"],
                  ["5. Theo thời gian", "Năm cũ (<=2016/12/10)", "OOF trong năm cũ", "Tương lai (2011..22)", "Đúng chiều thời gian"],
              ], font_pt=20, col_widths=[2.85, 2.55, 2.45, 2.50, 2.27])

    sl = add_slide(prs, "1.7. Quy tắc ánh xạ MIC sang lưới log2 và mã hóa Censoring")
    add_bullets(sl, 0.42, 1.05, 12.5, 5.40, [
        ("Lưới pha loãng 2x (muc)", "muc = np.arange(floor(min_log2), ceil(max_log2) + 1.5, 1.0) gồm K bậc tăng đều 1 bước log2."),
        ("Chỉ số bậc j_i", "Làm tròn log2(value) và tìm vị trí trên lưới muc bằng np.searchsorted."),
        ("Mã kiểm duyệt kind_i", "0: đo chính xác '=' | 1: kiểm duyệt trái '<=' hoặc '<' | 2: kiểm duyệt phải '>' hoặc '>='."),
        ("Ràng buộc biên phải", "Với kind == 2, giới hạn j_i = min(j_i, K - 2) để P(Y > j_i) = 1 - sigma(tau_{j_i} - eta_i) luôn dương."),
        ("Ý nghĩa thực tế", "Giữ lại 100% mẫu bị kiểm duyệt (chiếm tới 91% ở A. baumannii) thay vì loại bỏ."),
    ], font_pt=20, space_after=12)

    sl = add_slide(prs, "PHẦN 2: 2.0A. Sơ đồ Kiến trúc Tổng thể UniMIC-ESM2 (7 Khối)")
    add_pic_fit(sl, ARCH / "01_arch_overview_vi.png", 0.30, 0.94, 12.72, 5.75)

    sl = add_slide(prs, "2.0B. Sơ đồ Kiến trúc Giai đoạn 1: Đặc trưng, Tách lõi & QRDR")
    add_pic_fit(sl, ARCH / "02_arch_stage1_vi.png", 0.30, 0.94, 12.72, 5.75)

    sl = add_slide(prs, "2.0C. Sơ đồ Kiến trúc Giai đoạn 2: Hồi quy MIC & Conformal")
    add_pic_fit(sl, ARCH / "03_arch_stage2_vi.png", 0.30, 0.94, 12.72, 5.75)

    sl = add_slide(prs, "2.0D. Quy cách kích thước Vector và Ma trận xuyên suốt 7 Khối")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Khối", "Đầu vào (Shape / dtype)", "Đầu ra (Shape / dtype)", "Tệp Python chính"],
              [
                  ["B1. Dữ liệu", "CSV thô BV-BRC + FASTA", "X_raw (N x 669, f64), j, kind (N,)", "hbe_chay.py"],
                  ["B2. ESM-2 Graph", "669 chuỗi AA, tr_prot_idx", "E (669 x 640), A_hom (669 x P_tr)", "haw_trich_scale.py / hav_models.py"],
                  ["B3. SelfCore", "E (669 x 640), X_unlab", "is_core (669,), A_dec, X_tilde", "haz_chay.py"],
                  ["B4. QRDR/Porin", "4 PGFam AA (gyrA/parC/Omp)", "X_qp (N x 8, i64) -> nối X_ft", "hbe_lay_du_lieu.py"],
                  ["B5. Ordinal+Tau", "X_tr (N_tr x P_ft), j, kind, w", "beta (P_ft,), tau (K-1,), eta, P", "hau_cross_attn.py / hba_chay.py"],
                  ["B6. Conformal", "phi=[eta, P] (N x (K+1))", "w^beta, q1, q2, U (N,), C_90", "conformal_trong_so.py / haw_conformal.py"],
              ], font_pt=20, col_widths=[2.25, 3.35, 3.72, 3.30])

    sl = add_slide(prs, "KHỐI 1 (B1): Sơ đồ chi tiết Tiền xử lý Dữ liệu & Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b1_input_dataset.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 1: Vai trò, Định dạng Input/Output & Ví dụ thực tế")
    add_bullets(sl, 0.42, 1.00, 12.50, 3.15, [
        ("Vai trò", "Chuyển bảng BV-BRC thô thành ma trận protein X_raw và nhãn MIC kiểm duyệt (j, kind) không trùng BioSample."),
        ("Input", "Danh sách sp_dfs (NDARO), gids_all (N mã bộ gen), all_accs (669 mã RefSeq), mảng log2 MIC t_vals."),
        ("Output", "X_raw trong {0, 1}^(N x 669), lưới muc (K,), chỉ số j (N,), loại kiểm duyệt kind trong {0, 1, 2}^N."),
    ], font_pt=20, space_after=9)
    add_panel(sl, 0.42, 4.30, 12.50, 2.20, "Ví dụ thật (A. baumannii 600 bộ gen, thuốc imipenem)", [
        "Input : 5.741 dòng sp_gene_ndaro + 600 genome_id + t_vals từ -2,0 đến 5,0 (0,25 đến 32 mg/L).",
        "Output: X_raw.shape = (600, 669) (~9,5 ô bằng 1 mỗi hàng); muc = [-2, -1, 0, 1, 2, 3, 4, 5, 6] (K = 9).",
    ], accent=NAVY, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 1 (build_protein_matrix)", "code/gr2_mic/hbe_chay.py (dòng 72 đến 81)",
        extract_code("code/gr2_mic/hbe_chay.py", 72, 81),
        [
            ("Dòng 72 đến 76", "Tạo từ điển tra cứu idx_map (669 protein -> cột) và g2r (N bộ gen -> hàng), khởi tạo ma trận X toàn 0 kích thước (N, 669)."),
            ("Dòng 77 đến 81", "Duyệt bảng chú giải NDARO, gán X[hàng, cột] = 1.0 cho mỗi protein xuất hiện và trả về DataFrame chuẩn."),
            ("Hàm make_grid_from_obs (dòng 84 đến 88)", "Dựng lưới log2(MIC) tăng đều 1 bước từ min đến max + 1.0 để bảo đảm biên kiểm duyệt phải ('>') luôn hợp lệ.")
        ]
    )

    sl = add_slide(prs, "KHỐI 2 (B2): Sơ đồ chi tiết ESM-2 150M HomGraph & Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b2_esm2_homgraph.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 2: Vai trò, Kích thước Ma trận & Ví dụ số cụ thể")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.05, [
        ("Vai trò", "Bỏ hoàn toàn bảng tra gen kháng thuốc thủ công; dùng đồ thị ESM-2 150M để chuyển giao sang họ gen mới chưa học (4/5 LOFO)."),
        ("Chuỗi kích thước", "FASTA (669 chuỗi) -> E (669 x 640) -> Cosine tâm hóa C (669 x P_tr) -> A_hom (669 x P_tr) -> X_tilde (N x P_tr)."),
    ], font_pt=20, space_after=10)
    add_panel(sl, 0.42, 4.18, 12.50, 2.35, "Ví dụ thật (Họ gen mới cmlA1 chưa từng xuất hiện trong tập train)", [
        "Input : Chủng test mang cmlA1 (chỉ số u=142); tập train có floR (cột v=19, bậc đỉnh d_v = 2,85).",
        "Tính  : Cosine sau tâm hóa C[cmlA1, floR] = 0,950 >= 0,85 -> A_hom[142, 19] = 0,950.",
        "Output: X_tilde[i, 19] = (1 / sqrt(2,85)) x 0,950 = 0,563 -> kích hoạt đúng trọng số kháng của floR!",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "KHỐI 2: Thuật toán & Công thức ESM-2 HomGraph")
    add_bullets(sl, 0.42, 1.05, 12.50, 5.40, [
        ("Bước 1: Trích xuất đặc trưng đóng băng", "e_u = trung bình các vector axit amin từ ESM-2 150M (bỏ <cls>, <eos>, chạy torch.no_grad())."),
        ("Bước 2: Tâm hóa chỉ trên tập Train", "mu_tr = trung bình e_v trên protein train; chuẩn hóa L2 vector (e_u - mu_tr) để khử lệch hướng (anisotropy)."),
        ("Bước 3: Dựng đồ thị cosine", "C_{u,v} = e_hat_u^T e_hat_v; giữ cạnh >= 0,85 trong A_hom và gán cạnh tự nối A_hom[v, v] = 1,0."),
        ("Bước 4: Max-pooling chuẩn hóa bậc", "d_v = max(tổng cột v trên train, 1); X_tilde[i, v] = d_v^(-1/2) * max_{u in P_i} A_hom[u, v]."),
        ("Lý do dùng Max-pool", "Giữ trọn tín hiệu mạnh nhất từ protein tương đồng gần nhất, không bị pha loãng bởi số lượng gen."),
    ], font_pt=20, space_after=11)

    add_code_and_explain_slides(
        prs, "KHỐI 2A (encode_mean_esm2)", "code/gr2_mic/haw_trich_scale.py (dòng 46 đến 56)",
        extract_code("code/gr2_mic/haw_trich_scale.py", 46, 56),
        [
            ("Dòng 46 đến 50", "Gom batch chuỗi axit amin, token hóa không cắt cụt nhờ RoPE và chạy ESM-2 150M lấy last_hidden_state (B, T, 640)."),
            ("Dòng 51 đến 56", "Cắt đúng phần axit amin out[bi, 1:1+L, :] rồi lấy trung bình theo chiều dài chuỗi -> vector 640 chiều."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 2B (fit_homology_operator_esm2)", "code/gr2_mic/hav_models.py (dòng 386 đến 397)",
        extract_code("code/gr2_mic/hav_models.py", 386, 397),
        [
            ("Dòng 386 đến 391", "Tính vector trung bình mu CHỈ trên E[tr_prot_idx] (protein tập train) nhằm chống rò rỉ dữ liệu test."),
            ("Dòng 392 đến 395", "Tính ma trận cosine C (P_all x P_tr), giữ các cạnh >= 0,85 và gán cạnh tự nối bằng 1,0."),
            ("Dòng 396 đến 400", "Tính bậc đỉnh deg trên tập train và hệ số chuẩn hóa inv_sqrt_deg = 1 / sqrt(deg)."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 2C (apply_homology_max_pool)", "code/gr2_mic/hav_models.py (dòng 438 đến 449)",
        extract_code("code/gr2_mic/hav_models.py", 438, 449),
        [
            ("Dòng 438 đến 441", "Chuyển X_bin_all sang Boolean và gộp các dòng giống nhau bằng np.unique để tăng tốc 5 đến 10 lần."),
            ("Dòng 442 đến 449", "Với mỗi tổ hợp protein duy nhất, tính cực đại A_hom[p_idx].max(axis=0) * inv_sqrt_deg rồi ánh xạ ngược về (N, P_tr)."),
        ]
    )

    sl = add_slide(prs, "KHỐI 3 (B3): Sơ đồ chi tiết SelfCoreDecouple & Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b3_selfcore.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 3: Vai trò, Kích thước Input/Output & Ví dụ thực tế")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.00, [
        ("Vấn đề sinh học", "Gen lõi blaEC có mặt ở 95,5% E. coli (thường không gây kháng) nhưng giống 95% với plasmid blaCMY-2 -> báo động giả."),
        ("Input (0% nhãn)", "E (669 x 640), ma trận protein chưa gán nhãn của loài đích X_unlab (N_u x 669), ma trận đồ thị A_hom."),
        ("Output", "Mảng đánh dấu Boolean is_core (669,) và ma trận đồ thị đã cắt cạnh chéo A_dec (669 x P_tr)."),
    ], font_pt=20, space_after=8)
    add_panel(sl, 0.42, 4.10, 12.50, 2.45, "Ví dụ thật trên 600 bộ gen E. coli (không dùng nhãn MIC)", [
        "Cụm chặt cos >= 0,97 quanh blaEC-15 gom đúng 10 alen blaEC -> xuất hiện ở 573/600 = 95,5% >= 80% -> is_core = True.",
        "Plasmid blaCMY-2 chỉ xuất hiện ở 49/600 = 8,2% < 80% -> is_core = False -> cắt A_dec[blaEC-15, blaCMY-2] = 0,0.",
        "Tổng kết 4 chi, 3 bộ: chính xác 225/225 = 100%, 0 báo động giả carbapenemase; cứu E. coli FOX 15x và AUG 195x.",
    ], accent=CRIMSON, font_pt=20)

    sl = add_slide(prs, "KHỐI 3: Thuật toán & Công thức SelfCoreDecouple")
    add_bullets(sl, 0.42, 1.05, 12.50, 5.40, [
        ("Bước 1: Lọc protein hiện diện", "Chỉ xét tập pres gồm các protein xuất hiện ít nhất 1 lần trong tập bộ gen của loài đích."),
        ("Bước 2: Tính cosine nội loài", "Tâm hóa và chuẩn hóa L2 các vector đặc trưng trên tập pres, rồi tính ma trận cosine C."),
        ("Bước 3: Gom cụm chặt (0,97)", "Với mỗi protein u, gom nhóm lân cận chặt N_tight(u) gồm mọi protein có cosine >= 0,97 với u."),
        ("Bước 4: Đánh dấu gen lõi (80%)", "Gán is_core[u] = True nếu tỷ lệ bộ gen mang ít nhất 1 protein trong N_tight(u) đạt >= 80%."),
        ("Bước 5: Cắt cạnh nối chéo", "Đặt A_dec[u, v] = 0 khi is_core[u] khác is_core[v]. Giữ nguyên cột lõi để vẫn học được khi có nhãn đích."),
    ], font_pt=20, space_after=11)

    add_code_and_explain_slides(
        prs, "KHỐI 3A (compute_self_core_mask)", "code/gr2_mic/haz_chay.py (dòng 38 đến 52)",
        extract_code("code/gr2_mic/haz_chay.py", 38, 52),
        [
            ("Dòng 38 đến 46", "Nhận đúng 2 đầu vào không nhãn (E_all, X_unlab) và 2 ngưỡng cố định tau_tight=0.97, p_core=0.80; lọc tập pres."),
            ("Dòng 47 đến 54", "Tính cosine nội loài C = En @ En.T; gom cụm chặt cl (cos >= 0,97) và đánh dấu is_core[u] = True nếu tần suất >= 0,80."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 3B (decouple_homology_operator)", "code/gr2_mic/haz_chay.py (dòng 57 đến 67)",
        extract_code("code/gr2_mic/haz_chay.py", 57, 67),
        [
            ("Dòng 57 đến 64", "Tạo mảng đánh dấu các cặp cạnh nối chéo giữa lõi và phụ kiện mismatch = (is_core[:, None] != core_col[None, :]) rồi gán A_new[mismatch] = 0.0."),
            ("Dòng 65 đến 67", "Tính lại bậc đỉnh deg và hệ số chuẩn hóa inv_d = 1 / sqrt(deg) sau khi cắt cạnh chéo."),
        ]
    )

    sl = add_slide(prs, "KHỐI 4 (B4): Sơ đồ chi tiết QRDR & Porin + Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b4_qrdr_porin.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 4: Vai trò, Kích thước Input/Output & Ví dụ thực tế")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.05, [
        ("Vai trò", "Bổ sung 2 cơ chế nhiễm sắc thể ngoài NDARO: đột biến điểm vùng QRDR (gyrA, parC) và mất kênh màng ngoài Porin."),
        ("Input (0% nhãn)", "Chuỗi axit amin và độ dài của 4 họ PGFam phổ biến (gyrA, parC, ompF/ompK35, ompC/ompK36)."),
        ("Output", "Ma trận nhị phân X_qp (N x 8), ghép ngang trực tiếp vào ma trận đặc trưng X_ft = [X_tilde, X_qp]."),
    ], font_pt=20, space_after=8)
    add_panel(sl, 0.42, 4.18, 12.50, 2.35, "Ví dụ thật (E. coli 562.14802 kháng mạnh Ciprofloxacin)", [
        "Input : gyrA chứa motif '...HPHGDLAVYI...' (S83->L, D87->I); parC chứa '...HPHGDLACYE...' (S80->L); porin bình thường.",
        "Output: X_qp = [gyrA_S83=1, gyrA_D87=1, gyrA_dbl=1, parC_S80=1, parC_E84=0, ompF=0, ompC=0, dual=0].",
        "Kết quả thực tế: E. coli tương lai (2013 đến 2022) tăng +0,404 nats LL, EA tăng +4,34 điểm phần trăm, CIP VME về 0,00%.",
    ], accent=NAVY, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 4 (parse_qrdr & Porin loss)", "code/gr2_mic/hbe_lay_du_lieu.py (dòng 104 đến 112 & 131 đến 133)",
        extract_code("code/gr2_mic/hbe_lay_du_lieu.py", 104, 112) + extract_code("code/gr2_mic/hbe_lay_du_lieu.py", 131, 133),
        [
            ("Dòng 104 đến 114", "Hàm parse_qrdr tìm motif bảo tồn HPHGD[X1]..[Y/F][X2]: X1 ứng với S83 (gyrA) hoặc S80 (parC), X2 ứng với D87 hoặc E84."),
            ("Dòng 130 đến 134", "Đánh dấu mất hoặc cụt porin không giám sát khi chiều dài lớn nhất nhỏ hơn 85% trung vị loài (med_len)."),
        ]
    )

    sl = add_slide(prs, "KHỐI 5 (B5): Sơ đồ chi tiết Hồi quy MIC Kiểm duyệt & Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b5_adaptive_selftau.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 5: Vai trò, Kích thước Input/Output & Ví dụ số")
    add_bullets(sl, 0.42, 1.00, 12.50, 3.10, [
        ("Vai trò", "Dự báo phân phối xác suất trên K bậc MIC kiểm duyệt (=, <=, >), chống chuyển giao âm và chống sụp đổ ngưỡng thẻ máy."),
        ("Input", "X_tr (N_tr x P_ft), nhãn (j, kind), trọng số cân bằng lớp w (N_tr,), tiên nghiệm beta_sal (P_sal,)."),
        ("Output", "Trọng số beta (P_ft,), tham số ngưỡng tau (K-1,), điểm rủi ro eta (N,), xác suất P (N x K)."),
    ], font_pt=20, space_after=8)
    add_panel(sl, 0.42, 4.25, 12.50, 2.25, "Ví dụ thật (E. coli 562.12961, thuốc cefoxitin K = 7 bậc từ 1 đến 64 mg/L)", [
        "Input : X_tilde_i (1 x 138), beta (138,), tau = [-3,12; -0,95; 1,42; 2,89; 4,15; 5,32] (6 ngưỡng tăng chặt).",
        "Output: eta_i = -0,18 -> P_i = [0,04; 0,28; 0,49; 0,14; 0,03; 0,01; 0,01] (đỉnh 4 mg/L khớp MIC thật!).",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "KHỐI 5A: Công thức Logit tích lũy có kiểm duyệt & Softplus")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Ngưỡng tăng chặt", "tau_k = tau_0 + tổng_{m=1..k} softplus(r_m) với softplus(r) = ln(1 + e^r) > 0."),
        ("Xác suất tích lũy", "S_{i,k} = P(Y_i <= k | x_i) = sigma(tau_k - eta_i), với eta_i = x_i^T beta."),
        ("3 loại quan sát", "Exact (kind=0): p_i = S_{i,j} - S_{i,j-1} | Left (kind=1): p_i = S_{i,j} | Right (kind=2): p_i = 1 - S_{i,j}."),
        ("Hàm mất mát cân bằng", "L_NLL = - tổng w_i ln max(p_i, 1e-15), với w_i = N / (2 N_{y_i}) để tránh bỏ sót nhóm kháng thuốc ít mẫu."),
        ("Đạo hàm giải tích", "Cung cấp trực tiếp cho L-BFGS-B; sai số so với sai phân hữu hạn < 1e-6 tại kiểm tra tự động G0a/G0b."),
    ], font_pt=20, space_after=11)

    sl = add_slide(prs, "KHỐI 5B: Công thức AdaptiveTransfer & SelfTau")
    add_panel(sl, 0.40, 1.05, 6.12, 5.40, "AdaptiveTransfer (Chống chuyển giao âm)", [
        "• Phạt Empirical Bayes trên beta:",
        "  (lam_0 / 2) ||beta_sal - a_0 beta_hat||^2 + 0.5 ||beta_new||^2",
        "• 4 ứng viên: (0,1), (1,0.5), (1,2), (1,8).",
        "• Chọn bằng Nested 3-fold CV trong X_tr.",
        "• Tự tắt tiên nghiệm 90% trên K. pn. FOX",
        "  để học blaKPC, blaNDM-1, blaOXA-48.",
    ], accent=NAVY, font_pt=20)
    add_panel(sl, 6.80, 1.05, 6.12, 5.40, "SelfTau (Chống sụp đổ ngưỡng thẻ máy)", [
        "• Phạt giãn cách ngưỡng (0% loài nguồn):",
        "  0.025 tau_0^2 + (lam_d / 2) sum (r_m - r_bar)^2",
        "• Hằng số r_bar = ln(e - 1) ~ 0,5413",
        "  -> softplus(r_bar) = 1,0 logit / bậc 2x.",
        "• Giá trị mặc định cố định: lam_d = 2,0.",
        "• Cứu EU->NA NAL +11,85 nats & thắng 6/6 Vitek.",
    ], accent=CRIMSON, font_pt=20)

    add_code_and_explain_slides(
        prs, "KHỐI 5A (_censored_nll_and_grad: Softplus & Exact)", "code/gr2_mic/hau_cross_attn.py (dòng 15 đến 24 & 39 đến 50)",
        extract_code("code/gr2_mic/hau_cross_attn.py", 15, 24) + extract_code("code/gr2_mic/hau_cross_attn.py", 39, 50),
        [
            ("Dòng 15 đến 24", "Biến đổi tau_params thành dãy ngưỡng tăng chặt tau bằng softplus ổn định số học và np.cumsum(sp)."),
            ("Dòng 39 đến 50", "Nhánh đo chính xác (kind == 0): tính xác suất p0 = max(s_hi - s_lo, 1e-15) và đạo hàm d_eta."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5B (_censored_nll_and_grad: Left/Right & Chain)", "code/gr2_mic/hau_cross_attn.py (dòng 60 đến 67 & 90 đến 95)",
        extract_code("code/gr2_mic/hau_cross_attn.py", 60, 67) + extract_code("code/gr2_mic/hau_cross_attn.py", 90, 95),
        [
            ("Dòng 59 đến 69", "Nhánh kiểm duyệt trái (kind == 1): pL = S[jL], đạo hàm d_eta = +(wL/pL)*ds_hi (tương tự nhánh phải ở dòng 74 đến 88)."),
            ("Dòng 89 đến 95", "Tổng hợp nll = -sum(w * log(p)) và lan truyền ngược theo quy tắc đạo hàm hợp từ d_tau về d_tp."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5C (SelfTau & L-BFGS-B fit)", "code/gr2_mic/hba_chay.py (dòng 41 đến 44 & 65 đến 83)",
        extract_code("code/gr2_mic/hba_chay.py", 41, 44) + extract_code("code/gr2_mic/hba_chay.py", 65, 83),
        [
            ("Dòng 41 đến 44", "SelfTau thả lỏng tau_0 (phạt 0,05) và kéo mọi bước r_m về R_BAR_UNIT = ln(e-1) với hệ số phạt 2,0."),
            ("Dòng 65 đến 83", "Hàm mục tiêu fg(th) kết hợp NLL + Empirical Bayes + SelfTau; gọi L-BFGS-B (jac=True) chạy ~0,004s trên CPU."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 5D (AdaptiveTransfer: Nested 3-fold CV)", "code/gr2_mic/hba_chay.py (dòng 134 đến 156)",
        extract_code("code/gr2_mic/hba_chay.py", 134, 156),
        [
            ("Dòng 134 đến 152", "Thử 4 cặp ứng viên (a0, l0) trên 3 fold lồng hoàn toàn trong tập X_tr (tuyệt đối không chạm tập test)."),
            ("Dòng 154 đến 156", "Chọn cặp (a0_b, l0_b) có LL nội bộ cao nhất rồi huấn luyện mô hình cuối trên toàn X_tr (dòng 157 đến 161)."),
        ]
    )

    sl = add_slide(prs, "KHỐI 6 (B6): Sơ đồ chi tiết Conformal w_prog_ess & Khối lân cận")
    add_pic_fit(sl, ARCH / "crop_b6_conformal_wprog.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "KHỐI 6: Vai trò, Kích thước Input/Output & Ví dụ thực tế")
    add_bullets(sl, 0.42, 0.98, 12.50, 3.05, [
        ("Vai trò", "Chuyển phân phối P thành khoảng tin cậy 90% đảm bảo độ phủ khi phân bố dữ liệu dịch chuyển và cận trên U chặn VME."),
        ("Input (0% nhãn test)", "Điểm hiệu chuẩn (diem1, diem2), đặc trưng tiên lượng phi_hc (n_cal x (K+1)), phi_te (n_te x (K+1)), alpha=0,10, rho_min=0,15."),
        ("Output", "Trọng số đã làm mềm w^beta, ngưỡng q1, q2, cận trên U (n_te,), tập C_90 (n_te x K), nhãn gọi chắc nhạy cảm S."),
    ], font_pt=20, space_after=8)
    add_panel(sl, 0.42, 4.18, 12.50, 2.35, "Ví dụ thật (Hiệu chuẩn 4 châu lục, thuốc Nalidixic acid EU -> NA)", [
        "Không trọng số: Độ phủ tụt còn 16,3% (trung bình 4 châu lục chỉ 76,48%).",
        "Trọng số thô  : Kish ESS tụt còn ~0,02 -> khoảng dự báo phình ra vô cực.",
        "w_prog_ess    : Nén về phi=[eta, P] và ép sàn ESS >= 15% -> cứu độ phủ NAL 16,3% -> 99,9% (4 châu lục 90,50%).",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "KHỐI 6: Công thức Conformal có trọng số & Kish ESS")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Điểm bất tương hợp", "1 phía (chặn VME): s^(1)_c = sum_{k > j_c} P_{c,k} | 2 phía (tập C_90): s^(2)_c = 1 - P_{c, j_c}."),
        ("Không gian tiên lượng", "phi_i = [eta_i, P_{i,0}, ..., P_{i,K-1}] trong R^(K+1), chuẩn hóa Z-score đối xứng trên [Phi_cal; Phi_te]."),
        ("Tỉ số mật độ OOF", "Hồi quy Logistic 5-fold phân biệt tập test và tập hiệu chuẩn -> w(phi) = [d/(1-d)] * (n_cal / n_te)."),
        ("Chia đôi Kish ESS", "ESS(w^beta) = (sum w_c^beta)^2 / sum w_c^(2 beta). 60 bước chia đôi tìm beta lớn nhất sao cho ESS/n_cal >= 0,15."),
        ("Phân vị có trọng số", "Đặt khối lượng w_t^beta ở +vô cực để lấy phân vị 90% q_2(t) -> C_90(t) = {k : P_{t,k} >= 1 - q_2(t)}."),
    ], font_pt=20, space_after=11)

    add_code_and_explain_slides(
        prs, "KHỐI 6A (conformal_trong_so.py)", "code/gr2_mic/conformal_trong_so.py (dòng 6 đến 30)",
        extract_code("code/gr2_mic/conformal_trong_so.py", 6, 30),
        [
            ("Dòng 6 đến 18", "ti_so_mat_do chạy LogisticRegression 5-fold OOF trên [Xtr; Xte] để tính tỉ số mật độ r = (d/(1-d))*(n_tr/n_te)."),
            ("Dòng 21 đến 30", "nguong_co_trong_so cộng trọng số điểm test w_te ở vô cực lấy phân vị 90% (và co_hieu_dung ở dòng 33 đến 37 tính Kish ESS)."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 6B (dieu_tiet_ess: Chia đôi Kish ESS >= 15%)", "code/gr2_mic/haw_conformal.py (dòng 33 đến 45)",
        extract_code("code/gr2_mic/haw_conformal.py", 33, 45),
        [
            ("Dòng 33 đến 39", "Khi ESS < rho_min (0,15), chạy 60 bước chia đôi trên [0, 1] giúp nghiệm hội tụ dưới 1e-6."),
            ("Dòng 40 đến 45", "Dịch cả log_wc và log_wt cùng hằng số scale = beta * max(log_wc) trước exp() để tránh tràn số và giữ nguyên tỷ số."),
        ]
    )

    add_code_and_explain_slides(
        prs, "KHỐI 6C (oof_conformal_bundle_safe: OOF 5-fold)", "code/gr2_mic/hba_chay.py (dòng 179 đến 191)",
        extract_code("code/gr2_mic/hba_chay.py", 179, 191),
        [
            ("Dòng 179 đến 187", "Tính điểm hiệu chuẩn ngoài mẫu (5-fold OOF) chỉ trên các mẫu đo chính xác (kind == 0) của fold kiểm định va."),
            ("Dòng 188 đến 191", "Nếu tập đích có ít hơn 10 mẫu đo chính xác, tự động quay về gói hiệu chuẩn an toàn của tập nguồn."),
        ]
    )

    add_code_and_explain_slides(
        prs, "PHẦN 3: 3.1. Kiểm tra đạo hàm giải tích (< 1e-6)", "code/gr2_mic/hba_chay.py (dòng 105 đến 115)",
        extract_code("code/gr2_mic/hba_chay.py", 105, 115),
        [
            ("Dòng 105 đến 115", "Đối chiếu đạo hàm giải tích g với sai phân hữu hạn trung tâm gn tại eps = 1e-6; bắt buộc đạt assert < 1e-6 trước khi chạy thử nghiệm."),
        ]
    )

    sl = add_slide(prs, "3.2. Đồ thị Hàm mất mát (Loss) & Hội tụ L-BFGS-B thực tế")
    add_pic_fit(sl, ARCH / "plot_loss_lbfgs.png", 0.32, 0.96, 12.68, 4.35)
    add_panel(sl, 0.40, 5.38, 12.52, 1.18, "Nhận xét hội tụ thực tế (A. baumannii Imipenem)", [
        "Hàm mất mát trên tập Train và tập Validation giảm trơn tru, hội tụ trong 15 đến 35 bước lặp (không overfitting); chuẩn đạo hàm ||grad L||_2 giảm nhanh.",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "3.3. Chiến lược chọn & Fine-tune Hyper-parameter (0% rò rỉ Test)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Siêu tham số", "Giá trị", "Cách chọn (0% nhìn Test)", "Kiểm chứng độ nhạy"],
              [
                  ["tau_hom (ESM-2)", "0,85", "Phân vị 99,5% xáo trộn AA train (<0,35)", "Bền vững, 4/5 họ LOFO"],
                  ["tau_tight, p_core", "0,97 | 0,80", "Cố định trước theo sinh học gen lõi", "5/5 điểm lưới trùng 4 chữ số"],
                  ["(a0, lam0) Transfer", "Động / loài", "Nested 3-fold CV thuần trong X_tr", "5,60 (GEN) và tắt 90% (FOX)"],
                  ["lam_d (SelfTau)", "2,0", "Cố định trước khi chạy thử nghiệm", "Cao nguyên phẳng rộng 16x"],
                  ["rho_min (Kish ESS)", "0,15", "Cố định trước khi chạy thử nghiệm", "Cao nguyên phẳng rộng 7x"],
              ], font_pt=20, col_widths=[2.55, 1.75, 4.10, 4.22])

    sl = add_slide(prs, "3.4. Đồ thị Cao nguyên Độ nhạy Siêu tham số")
    add_pic_fit(sl, ARCH / "plot_sensitivity_plateaus.png", 0.32, 0.96, 12.68, 4.35)
    add_panel(sl, 0.40, 5.38, 12.52, 1.18, "Bằng chứng chống Overfitting siêu tham số", [
        "Giá trị mặc định nằm giữa vùng phẳng rộng: SelfTau giữ LL trong [-1,381; -1,342] (16x); w_prog_ess giữ độ phủ 90,27% đến 90,58% (7x).",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "3.5. So sánh với Đối chứng Học máy Công bằng (Không trọng số lớp)")
    add_bullets(sl, 0.42, 1.05, 12.50, 5.40, [
        ("Vấn đề của cây truyền thống", "Dùng class_weight='balanced' cho GBDT/RF làm méo xác suất nặng (LL tụt hơn 1,5 nats)."),
        ("Đối chứng công bằng (Fair ML)", "Tắt class_weight (None) cho GBDT_Fair, RF_Fair, MLP_Fair và cấp chính đồ thị ESM-2 cho GBDT_on_ESM2_HomGraph."),
        ("Tách bạch 2 đóng góp", "Đồ thị ESM-2 giúp GBDT tăng AUROC +7,1 điểm phần trăm (0,912 -> 0,982), nhưng cây không trọng số bị vọt VME lên 41,7% đến 49,4%."),
        ("Ưu thế UniMIC-ESM2", "Thắng cả 5 đối thủ về LL (p = 2,94e-8 đến 0,021) VÀ hạ VME xuống 2,12% (giảm 20 đến 23 lần)."),
    ], font_pt=20, space_after=12)

    sl = add_slide(prs, "PHẦN 4: KHỐI 7 (B7) Sơ đồ Kiểm thử Mù & Chống Data Leakage")
    add_pic_fit(sl, ARCH / "crop_b7_eval_antileak.png", 0.35, 1.25, 12.62, 5.10)

    sl = add_slide(prs, "4.1. Quy trình từng bước đưa 1 mẫu mới vào quá trình Test")
    add_bullets(sl, 0.42, 1.02, 12.50, 5.45, [
        ("Bước 1: Đọc bộ gen", "Nhận bộ gen test i (0 trùng BioSample train) -> tạo hàng X_te[i, :] (669,) và tùy chọn 8 bit QRDR/Porin."),
        ("Bước 2: Chiếu qua đồ thị tách lõi", "Áp dụng A_dec (đã chốt từ train và SelfCoreDecouple không nhãn) bằng max-pooling -> X_te_ft[i, :]."),
        ("Bước 3: Suy luận phân phối MIC", "Tính eta_te = X_te_ft @ beta -> phân phối K bậc P_te = predict_probs_from_eta(eta_te, tau, K)."),
        ("Bước 4: Tính ngưỡng Conformal", "Ghép phi_te = [eta_te, P_te] -> trọng số w_prog_ess (0% nhãn test) -> cận trên U_i và tập C_90(i)."),
        ("Bước 5: Đối chiếu nhãn thật mù", "Chỉ lúc này mới mở nhãn thật (j_te, kind_te, khang_te) để tính 8 độ đo và kiểm định Bootstrap/Wilcoxon."),
    ], font_pt=20, space_after=10)

    add_code_and_explain_slides(
        prs, "4.2. Suy luận & đánh giá (run_adaptive_with_extra)", "code/gr2_mic/hbe_chay.py (dòng 116 đến 133)",
        extract_code("code/gr2_mic/hbe_chay.py", 116, 133),
        [
            ("Dòng 116 đến 125", "Tạo gói hiệu chuẩn Conformal 5-fold OOF hoàn toàn bên trong X_ad, tách biệt tuyệt đối khỏi tập test X_te."),
            ("Dòng 126 đến 133", "Huấn luyện mô hình cuối (bf, tf), suy luận phân phối P_te trên X_te_ft, tính VME, EA, LL, Coverage, AUROC và F1."),
        ]
    )

    add_code_and_explain_slides(
        prs, "4.3. Conformal & Bootstrap/Wilcoxon", "code/gr2_mic/haw_conformal.py (91..101) & hbe_chay.py (56..66)",
        extract_code("code/gr2_mic/haw_conformal.py", 91, 101) + extract_code("code/gr2_mic/hbe_chay.py", 56, 66),
        [
            ("Dòng 91 đến 101", "Tính ngưỡng 1 phía q1 suy ra cận trên U và nhãn gọi chắc S; tính ngưỡng 2 phía q2 dựng tập C_90 trên mẫu đo chính xác."),
            ("Dòng 56 đến 66", "Hàm bootstrap_wilcoxon tính khoảng tin cậy 95% (B = 2.000) và p-value Wilcoxon ghép cặp hai phía."),
        ]
    )

    sl = add_slide(prs, "4.4. Công thức & Ý nghĩa 8 Độ đo Lâm sàng và Xác suất")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Độ đo", "Công thức định nghĩa", "Ý nghĩa lâm sàng & Mục tiêu"],
              [
                  ["VME (Bỏ sót kháng)", "sum(chac=1 & R=1) / sum(R=1)", "Lỗi nguy hiểm nhất; càng thấp càng tốt (UniMIC: 2,12%)"],
                  ["Clearance (Gọi chắc S)", "sum(chac=1 & S=1) / sum(S=1)", "Tỷ lệ ca nhạy được báo an toàn ngay (UniMIC: 83,05%)"],
                  ["LL (Censored Log-Lik)", "(1/N) sum ln p_i(j_i, kind_i)", "Chất lượng dự báo phân phối kiểm duyệt (càng gần 0 càng tốt)"],
                  ["EA (+/- 1 bậc 2x)", "Tỷ lệ |j_mode - j_true| <= 1", "Độ khớp định lượng MIC trong sai số +/- 1 bậc nồng độ"],
                  ["Coverage & Width", "P(j_true in C_90) & E[|C_90|]", "Độ phủ mục tiêu >= 90% với khoảng hẹp (~2,7 bậc)"],
                  ["AUROC & F1 (S/R)", "Diện tích ROC từ P(MIC >= R)", "Khả năng phân tách kháng/nhạy (Sal10: 0,9847)"],
              ], font_pt=20, col_widths=[3.10, 3.80, 5.72])

    sl = add_slide(prs, "4.5. Chống Data Leakage (Tham khảo Ultralytics)")
    add_panel(sl, 0.40, 1.00, 12.52, 1.50, "Định nghĩa (https://www.ultralytics.com/vi/glossary/data-leakage)", [
        "Data Leakage xảy ra khi thông tin từ tập kiểm thử hoặc tương lai lọt vào tiền xử lý hay huấn luyện, làm điểm số cao giả tạo nhưng thất bại khi triển khai.",
    ], accent=CRIMSON, font_pt=20)
    add_bullets(sl, 0.42, 2.68, 12.50, 3.85, [
        ("Hai nhóm chính", "(1) Target Leakage (rò rỉ nhãn vào đặc trưng/siêu tham số) và (2) Train-Test Contamination (nhiễm chéo mẫu/thống kê)."),
        ("Rủi ro ở bài gốc You et al. (2025)", "Lọc gen chi2 + CMIM trên toàn bộ 1.167 mẫu và chia ngẫu nhiên trong 1 serovar gần như giống hệt nhau."),
        ("Nguyên tắc UniMIC-ESM2", "Chặn đồng thời cả 7 đường rò rỉ ngay từ kiến trúc mã nguồn và kiểm toán tự động."),
    ], font_pt=20, space_after=11)

    sl = add_slide(prs, "4.6. Cơ chế Chống Data Leakage trong UniMIC-ESM2 (Lớp 1 đến 4)")
    add_table(sl, 0.35, 1.00, 12.62, 5.45,
              ["Nguồn rò rỉ", "Hàng rào kỹ thuật trong mã nguồn", "Tệp mã nguồn kiểm chứng"],
              [
                  ["1. Trùng BioSample", "Loại bỏ trùng lặp toàn cục: 1 BioSample = 1 bộ gen (0 trùng trên 4.503 mẫu)", "hax/hbc/hbe_lay_du_lieu.py"],
                  ["2. Trùng dòng vi khuẩn", "Tách theo 10 serovar mới, khác chi, khác bộ và khác châu lục", "hav_chay.py, haz_chay.py, hbe_chay.py"],
                  ["3. Rò rỉ tiền xử lý", "mu = E[tr_prot_idx].mean(0) CHỈ tính trên train; 0 lọc đặc trưng dùng nhãn", "hav_models.py (dòng 386 đến 400)"],
                  ["4. Rò rỉ siêu tham số", "Chọn (a0, lam0) bằng Nested 3-fold CV trong X_tr; mặc định cố định trước", "hba_chay.py (dòng 121 đến 161)"],
              ], font_pt=20, col_widths=[2.65, 6.25, 3.72])

    sl = add_slide(prs, "4.7. Cơ chế Chống Data Leakage trong UniMIC-ESM2 (Lớp 5 đến 7)")
    add_table(sl, 0.35, 1.00, 12.62, 4.25,
              ["Nguồn rò rỉ", "Hàng rào kỹ thuật trong mã nguồn", "Tệp mã nguồn kiểm chứng"],
              [
                  ["5. Rò rỉ nhãn thích nghi", "SelfCoreDecouple, QRDR/Porin và w_prog_ess dùng 0% nhãn MIC của loài đích", "haz_chay.py:38, haw_conformal.py:12"],
                  ["6. Rò rỉ hiệu chuẩn", "Điểm Conformal chỉ tính ngoài mẫu (5-fold OOF) hoặc trên tập tách riêng", "hba_chay.py (dòng 164 đến 192)"],
                  ["7. Rò rỉ thời gian", "Tách đúng chiều thời gian: Train năm cũ -> Test năm tương lai", "hbc_chay.py & hbe_chay.py"],
              ], font_pt=20, col_widths=[2.85, 5.85, 3.92])
    add_panel(sl, 0.38, 5.42, 12.55, 1.15, "Chống gian lận số liệu (Anti p-hacking)", [
        "10 giai đoạn chốt trước giả thuyết: 96 phép thử thật -> 64 đạt, 32 trượt (rất sát kỳ vọng 23,55); công khai mọi kết quả âm.",
    ], accent=NAVY, font_pt=20)

    sl = add_slide(prs, "4.8. Tổng hợp Kết quả Kiểm thử Mù & Kiểm toán Tự động 104/104")
    add_panel(sl, 0.40, 1.02, 6.12, 5.40, "Kết quả Kiểm thử Mù (26.780 MIC)", [
        "• Sal10: VME 2,12%, AUROC 0,9847, LL -0,9606,",
        "  độ phủ 91,51%, LOFO 4/5 họ gen mới.",
        "• SelfCoreDecouple: 225/225 = 100% (4 chi, 3 bộ).",
        "• 4 Châu lục: LL -2,289 -> -1,355; phủ 90,5%.",
        "• QRDR/Porin tương lai: +0,404 nats; CIP VME 0%.",
        "• Abau6 & Paer6 (Bộ 3): #1 LL, phủ 89,9 đến 91,1%.",
    ], accent=NAVY, font_pt=20)
    add_panel(sl, 6.80, 1.02, 6.12, 5.40, "Tái lập Kiểm toán Tự động (~20s CPU)", [
        "Lệnh duy nhất chạy toàn bộ kiểm toán:",
        "  python code/gr2_mic/soat_ban_thao_3.py",
        "",
        "Đầu ra xác thực:",
        "• 12/12 bộ kiểm chứng độc lập ĐẠT",
        "• 96 phép thử chốt trước khớp sổ cái",
        "• 104 / 104 tiêu chí: TAT CA KHOP!",
    ], accent=CRIMSON, font_pt=20)

    sl = prs.slides.add_slide(prs.slide_layouts[10])
    clean_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(5.15), Inches(2.15), Inches(7.70), Inches(3.8))
    tf = tb.text_frame; tf.word_wrap = True
    r0 = tf.paragraphs[0].add_run(); r0.text = "XIN CẢM ƠN!"
    r0.font.name = FONT; r0.font.size = Pt(44); r0.font.bold = True; r0.font.color.rgb = CRIMSON
    p1 = tf.add_paragraph(); p1.space_before = Pt(16)
    r1 = p1.add_run(); r1.text = "Nguyễn Bích Loan (20235966) | Global ICT, SoICT, HUST"
    r1.font.name = FONT; r1.font.size = Pt(22); r1.font.bold = True; r1.font.color.rgb = NAVY
    p2 = tf.add_paragraph(); p2.space_before = Pt(14)
    r2 = p2.add_run(); r2.text = "Mã nguồn: https://github.com/bennyy117/adaptive_salmonella"
    r2.font.name = FONT; r2.font.size = Pt(20); r2.font.color.rgb = DARK

    n_slides = len(prs.slides)
    min_pt = 999.0
    under_20 = []
    em_en = 0
    for si, s in enumerate(prs.slides, 1):
        for sh in s.shapes:
            if sh.has_text_frame:
                for p in sh.text_frame.paragraphs:
                    for r in p.runs:
                        em_en += r.text.count("\u2014") + r.text.count("\u2013")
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
                                em_en += r.text.count("\u2014") + r.text.count("\u2013")
                                if r.font.size is not None:
                                    pt = r.font.size.pt
                                    if pt < min_pt:
                                        min_pt = pt
                                    if pt < 20.0:
                                        under_20.append((si, pt, r.text[:30]))

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f"Saved Minimalist Code Walkthrough PPTX: {OUT_PPTX}")
    print(f"  Total slides: {n_slides} (Requirement: 80 <= N < 90)")
    print(f"  Minimum font size: {min_pt:.1f}pt (Under 20pt: {len(under_20)}) | Em/En dashes: {em_en}")


if __name__ == "__main__":
    build_walkthrough()
