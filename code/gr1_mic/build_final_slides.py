from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE

ROOT = Path(__file__).resolve().parents[2]
TEMPLATE = Path(r"C:\Users\naryl\Downloads\[HUST] - BLUE PPT TEMPLATE 2026 - 16x9.pptx")
ARCH = ROOT / "submission_final_unimic/figures_arch"
B3 = ROOT / "results/ban_thao_3_unimic"
OUT_PPTX = ROOT / "submission_final_unimic/Slide_Bao_cao_Cuoi_ky_UniMIC_ESM2.pptx"

NAVY = RGBColor(0x00, 0x33, 0x66)
CRIMSON = RGBColor(0xB8, 0x1D, 0x24)
TEAL = RGBColor(0x00, 0x7D, 0x74)
DARK = RGBColor(0x1A, 0x24, 0x33)
MUTED = RGBColor(0x47, 0x55, 0x69)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
SOFT_BG = RGBColor(0xF4, 0xF8, 0xFC)
TEAL_BG = RGBColor(0xED, 0xFA, 0xF8)
WARN_BG = RGBColor(0xFE, 0xF2, 0xF2)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
FONT = "Calibri"


# xóa một slide khỏi bài trình chiếu theo chỉ số
def delete_slide(prs, idx):
    rId = prs.slides._sldIdLst[idx].rId
    prs.part.drop_rel(rId)
    del prs.slides._sldIdLst[idx]


# xóa các khung giữ chỗ thừa trên slide trừ số trang
def clean_non_number_placeholders(slide):
    for sh in list(slide.shapes):
        if sh.is_placeholder and sh.placeholder_format.idx not in (12,):
            sp = sh._element
            sp.getparent().remove(sp)


# tạo tiêu đề chữ trắng trên thanh đầu trang slide
def set_slide_header(slide, title_text):
    clean_non_number_placeholders(slide)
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


# thêm slide chuyển mục theo mẫu đại học bách khoa hà nội
def add_section_slide(prs, num_str, title_str, subtitle_str):
    sl = prs.slides.add_slide(prs.slide_layouts[5])
    clean_non_number_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(5.15), Inches(1.85), Inches(7.75), Inches(4.5))
    tf = tb.text_frame
    tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run()
    r0.text = num_str
    r0.font.name = FONT
    r0.font.size = Pt(24)
    r0.font.bold = True
    r0.font.color.rgb = TEAL

    p1 = tf.add_paragraph()
    p1.space_before = Pt(12)
    r1 = p1.add_run()
    r1.text = title_str
    r1.font.name = FONT
    r1.font.size = Pt(36)
    r1.font.bold = True
    r1.font.color.rgb = CRIMSON

    p2 = tf.add_paragraph()
    p2.space_before = Pt(16)
    r2 = p2.add_run()
    r2.text = subtitle_str
    r2.font.name = FONT
    r2.font.size = Pt(21)
    r2.font.color.rgb = DARK
    return sl


# thêm slide nội dung nền trắng theo mẫu chuẩn
def add_content_slide(prs, title_text):
    sl = prs.slides.add_slide(prs.slide_layouts[1])
    set_slide_header(sl, title_text)
    return sl


# thêm danh sách gạch đầu dòng vào vị trí chỉ định trên slide
def add_bullets(sl, x, y, w, h, items, font_pt=20, space_after=8):
    tb = sl.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    for i, item in enumerate(items):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.space_after = Pt(space_after)
        if isinstance(item, tuple):
            lead, rest = item
            r1 = p.add_run()
            r1.text = f"▪ {lead}: "
            r1.font.name = FONT; r1.font.size = Pt(font_pt); r1.font.bold = True; r1.font.color.rgb = NAVY
            r2 = p.add_run()
            r2.text = rest
            r2.font.name = FONT; r2.font.size = Pt(font_pt); r2.font.color.rgb = DARK
        else:
            r = p.add_run()
            r.text = f"▪ {item}"
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return tb


# thêm khung thẻ tóm tắt có tiêu đề và nội dung trên slide
def add_card(sl, x, y, w, h, header, body_lines, fill=SOFT_BG, accent=NAVY, font_pt=20):
    rect = sl.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    rect.adjustments[0] = 0.04
    rect.fill.solid(); rect.fill.fore_color.rgb = fill
    rect.line.color.rgb = accent; rect.line.width = Pt(1.5)
    tf = rect.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.TOP
    tf.margin_left = Inches(0.18); tf.margin_right = Inches(0.16)
    tf.margin_top = Inches(0.14); tf.margin_bottom = Inches(0.10)
    p0 = tf.paragraphs[0]
    p0.space_after = Pt(6)
    r0 = p0.add_run()
    r0.text = header
    r0.font.name = FONT; r0.font.size = Pt(max(font_pt, 20)); r0.font.bold = True; r0.font.color.rgb = accent
    for ln in body_lines:
        p = tf.add_paragraph()
        p.space_after = Pt(4)
        r = p.add_run()
        r.text = ln
        r.font.name = FONT; r.font.size = Pt(font_pt); r.font.color.rgb = DARK
    return rect


# thêm bảng dữ liệu định dạng chuẩn vào slide
def add_table(sl, x, y, w, h, headers, rows, font_pt=20, col_widths=None, hi_row_fn=None):
    tbl_shape = sl.shapes.add_table(len(rows) + 1, len(headers), Inches(x), Inches(y), Inches(w), Inches(h))
    tbl = tbl_shape.table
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
        bg = TEAL_BG if is_hi else (WHITE if ri % 2 == 0 else SOFT_BG)
        for ci, val in enumerate(row):
            cell = tbl.cell(ri + 1, ci)
            cell.fill.solid(); cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if ci == 0 else PP_ALIGN.CENTER
            r = p.add_run(); r.text = str(val)
            r.font.name = FONT; r.font.size = Pt(font_pt); r.font.bold = is_hi
            r.font.color.rgb = TEAL if (is_hi and ci == 0) else DARK
    return tbl_shape


# chèn hình ảnh tự động co giãn vừa khung giữ nguyên tỷ lệ
def add_pic_fit(sl, img_path, x, y, max_w, max_h):
    from PIL import Image
    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = min(max_w / iw, max_h / ih)
    w, h = iw * ratio, ih * ratio
    cx = x + (max_w - w) / 2
    cy = y + (max_h - h) / 2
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


# tạo slide bìa mở đầu theo mẫu đại học bách khoa hà nội
def add_hust_cover_slide(prs, logo_path: Path, title_text: str, subtitle_lines: list):
    sl = prs.slides.add_slide(prs.slide_layouts[0])
    clean_non_number_placeholders(sl)
    if logo_path.exists():
        sl.shapes.add_picture(str(logo_path), Inches(0.42), Inches(0.36), Inches(3.47), Inches(1.04))
    tb1 = sl.shapes.add_textbox(Inches(0.45), Inches(1.70), Inches(8.6), Inches(2.15))
    tf1 = tb1.text_frame; tf1.word_wrap = True
    p = tf1.paragraphs[0]
    r = p.add_run(); r.text = title_text
    r.font.name = FONT; r.font.size = Pt(31); r.font.bold = True; r.font.color.rgb = CRIMSON

    tb2 = sl.shapes.add_textbox(Inches(0.45), Inches(4.05), Inches(8.5), Inches(2.65))
    tf2 = tb2.text_frame; tf2.word_wrap = True
    for i, (txt, bld, col, sz) in enumerate(subtitle_lines):
        p = tf2.paragraphs[0] if i == 0 else tf2.add_paragraph()
        p.space_after = Pt(7)
        r = p.add_run(); r.text = txt
        r.font.name = FONT; r.font.size = Pt(sz); r.font.bold = bld; r.font.color.rgb = col
    return sl


# tạo toàn bộ bài trình chiếu báo cáo cuối kỳ
def build_deck():
    prs = Presentation(str(TEMPLATE))
    logo_path = ARCH / "hust_logo_cover.png"
    reset_template_and_extract_cover_logo(prs, logo_path)

    add_hust_cover_slide(
        prs, logo_path,
        "UniMIC-ESM2:\nDrug-Catalog-Free Conformal MIC Prediction Across Bacterial Orders and Continents",
        [
            ("GRADUATION RESEARCH II — FINAL PROJECT DEFENSE", True, NAVY, 21),
            ("Student: Nguyen Bich Loan (20235966) — Global ICT, SoICT, HUST", False, DARK, 20),
            ("Supervisor: Dr. Nguyen Hong Quang — Dept. of Computer Engineering", False, DARK, 20),
            ("GitHub: https://github.com/bennyy117/adaptive_salmonella", False, TEAL, 20),
        ],
    )

    sl = add_content_slide(prs, "Agenda & Executive Summary")
    add_bullets(sl, 0.45, 1.05, 6.2, 5.4, [
        ("1. Clinical Problem & Baseline Critique", "AMR urgency, censored MICs, and 5 bottlenecks of You et al. (Engineering 2025)."),
        ("2. UniMIC-ESM2 Architecture", "5 core modules + modular QRDR/Porin extension running on laptop CPU."),
        ("3. Multi-Order Data & Anti-Leakage", "26,780 blind external MICs across 5 genera & 3 bacterial orders; 0 BioSample overlap."),
        ("4. Experimental Results (HAV–HBE)", "96 preregistered tests, Fair ML decomposition, 4 continents, 3 orders, temporal shift."),
        ("5. Honest Limits & Clinical SOP", "Transparent boundaries vs. FDA AST and 50-isolate local recalibration."),
    ], font_pt=20, space_after=12)
    add_card(sl, 6.95, 1.10, 5.9, 5.2, "Key Headline Achievements", [
        "• 26,780 blind external broth-dilution MICs",
        "• 4,503 genomes • 5 genera • 3 bacterial orders",
        "• 2.12% VME (20–23× lower than fair trees)",
        "• 4/5 unseen gene-family transfer (LOFO)",
        "• 225/225 (100%) unsupervised core precision",
        "• 90.50% 4-continent coverage (from 76.48%)",
        "• +0.404 nats temporal gain via QRDR/Porin",
        "• 104/104 automated audit PASS in ~20s CPU",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "1. Clinical Motivation: Censored MICs & VME Safety")
    add_bullets(sl, 0.45, 1.05, 12.4, 2.8, [
        ("Global AMR Burden", "4.95M associated deaths/year (Lancet 2022); WHO Priority-1 Gram-negatives dominate ICU mortality."),
        ("Culture AST Bottleneck", "Broth microdilution takes 24–72 hours; WGS enables rapid genome-to-MIC prediction."),
        ("Censored Laboratory Data", "Commercial panels (Vitek/Sensititre) censor up to 91% of clinical MICs (≤ c or > c)."),
    ], font_pt=20, space_after=10)
    add_card(sl, 0.45, 4.05, 6.0, 2.45, "Very Major Error (VME) — Highest Clinical Risk", [
        "• True Resistant (R) misclassified as Susceptible (S).",
        "• Leads to ineffective therapy in septic patients.",
        "• Standalone FDA AST threshold: VME ≤ 1.5%, EA ≥ 90%.",
    ], fill=WARN_BG, accent=CRIMSON, font_pt=20)
    add_card(sl, 6.75, 4.05, 6.1, 2.45, "Why Uncertainty Quantification Matters", [
        "• Output full MIC distribution + 90% Conformal set.",
        "• Confidently clear safe S cases (U ≤ S_max).",
        "• Defer uncertain boundary isolates to culture AST.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "Critical Analysis of Baseline: You et al. (Engineering, 2025)")
    add_table(sl, 0.42, 1.05, 12.48, 5.45,
              ["Dimension", "You et al. (Engineering 2025 — SARPLLM)", "UniMIC-ESM2 (This Research)"],
              [
                  ["Clinical Output", "Binary S/R only (drops MIC & censoring)", "Censored MIC distribution + 90% Conformal set"],
                  ["Cohort Scope", "1,167 genomes, 1 serovar (S. Typhimurium)", "26,780 blind MICs • 4,503 genomes • 5 genera • 3 orders"],
                  ["Gene Encoding", "Global χ²+CMIM + QSMOTEN + Qwen2/LoRA", "Frozen ESM-2 150M HomGraph (0 manual drug tables)"],
                  ["Novel Genes", "Not tested on unseen gene families", "4/5 unseen families (LOFO); 0.920 cross-order AUROC"],
                  ["Shift & Audit", "Random split only; heavy GPU; no audit", "4 continents, Vitek causal, temporal, 104/104 CPU audit"],
              ], font_pt=20, col_widths=[2.4, 4.9, 5.18], hi_row_fn=lambda r: False)

    sl = add_content_slide(prs, "2. End-to-End 7-Block UniMIC-ESM2 Architecture")
    add_pic_fit(sl, ARCH / "arch_overall.png", 0.35, 0.95, 12.6, 5.65)

    sl = add_content_slide(prs, "2B. Modules 1 & 2: ESM-2 150M HomGraph & SelfCoreDecouple")
    add_card(sl, 0.42, 1.05, 6.1, 5.35, "Module 1: ESM-2 150M HomGraph", [
        "• Frozen facebook/esm2_t30_150M_UR50D → E ∈ R^(669×640) (0 manual drug tables).",
        "• Train-only centered cosine C ≥ 0.85 → sparse graph A_hom.",
        "• Max-pooling x̃_{i,v} = d_v^(-1/2) max_{u ∈ P_i} A_{u,v}.",
        "• Transfers 4/5 unseen gene families (LOFO) vs. 0/5 for 3-mer & discrete!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)
    add_card(sl, 6.78, 1.05, 6.1, 5.35, "Module 2: SelfCoreDecouple (0% Labels)", [
        "• Trap: E. coli chromosomal blaEC (95.5%) shares 0.95 cosine with plasmid blaCMY-2.",
        "• Unlabeled clustering (cos ≥ 0.97, prevalence ≥ 80%) flags species-core loci.",
        "• Cuts cross-class edges (Core ↔ Accessory) without deleting core columns.",
        "• 225/225 (100.0%) core precision across 4 genera & 3 orders; 0 carbapenemase FPs!",
    ], fill=SOFT_BG, accent=CRIMSON, font_pt=20)

    sl = add_content_slide(prs, "Modules 3 & 4: AdaptiveTransfer & Source-Free SelfTau")
    add_card(sl, 0.42, 1.05, 6.1, 5.35, "Module 3: AdaptiveTransfer (Nested CV)", [
        "• Empirical-Bayes prior: (λ_0/2)||β_sal − α_0 β̂_sal||².",
        "• Inner 3-fold CV inside X_ad selects (α_0, λ_0) ∈ {(0,1),(1,0.5),(1,2),(1,8)}.",
        "• Prevents negative transfer automatically:",
        "  – K. pn. GEN: keeps strong prior (λ_0 = 5.60).",
        "  – K. pn. FOX: shuts off prior 90% of splits to learn blaKPC/blaNDM-1/blaOXA-48!",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)
    add_card(sl, 6.78, 1.05, 6.1, 5.35, "Module 4: SelfTau Threshold Geometry", [
        "• Smooth cutpoints: τ_k = τ_0 + Σ softplus(r_m).",
        "• Narrow hospital panels leave empty bins → NoTau collapses Δ_m → 0 (−13.85 nats!).",
        "• SelfTau anchors r_m → ln(e−1) (1 logit/2× step) with λ_δ = 2.0, free intercept τ_0.",
        "• Source-free & beats Salmonella-anchored SalTau across 4 continents & 6/6 Vitek drugs!",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "Module 5 (w_prog_ess Conformal) & Modular QRDR/Porin")
    add_card(sl, 0.42, 1.05, 6.1, 5.35, "Module 5: Weighted Conformal w_prog_ess", [
        "• Covariate shift crashes 4-continent coverage to 76.48% (NAL: 16.3%).",
        "• Density ratio in compact prognostic space φ = [η, P] ∈ R^(K+1) (0% test labels).",
        "• 60-step bisection enforces Kish ESS ≥ 15% (w^β).",
        "• Restores 4-continent coverage: 76.48% → 90.50% (NAL: 16.3% → 99.9%).",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)
    add_card(sl, 6.78, 1.05, 6.1, 5.35, "Extension: Unsupervised QRDR & Porin", [
        "• 8 label-blind chromosomal features from 4 universal PGFams:",
        "  – gyrA (S83, D87, dbl) & parC (S80, E84) via HPHGD motif.",
        "  – OmpF/OmpK35 & OmpC/OmpK36 truncation (< 85% species median).",
        "• Appended modularly: +0.404 nats temporal E. coli & 0.00% CIP VME!",
    ], fill=SOFT_BG, accent=CRIMSON, font_pt=20)

    sl = add_content_slide(prs, "3. Multi-Order Blind Dataset (26,780 MICs • 3 Orders • 0 Duplicates)")
    add_table(sl, 0.40, 1.05, 12.52, 4.95,
              ["Cohort", "Order", "Genomes", "MICs", "Exact", "Key Shift Stress Test"],
              [
                  ["S. enterica (Blind)", "Enterobacterales", "1,663", "14,683", "9,854", "10 unseen serovars; LOFO"],
                  ["E. coli", "Enterobacterales", "600", "3,522", "1,394", "NA ↔ EU; 2013–2022 shift"],
                  ["K. pneumoniae", "Enterobacterales", "600", "2,405", "375", "97.3% non-US; EU/Am ↔ SEA"],
                  ["A. baumannii CRAB", "Moraxellales", "600", "3,170", "828", "WHO Priority-1 • 6 CRAB drugs"],
                  ["P. aeruginosa", "Pseudomonadales", "500", "3,000", "1,490", "3rd Order • 78.8% non-US"],
                  ["Total External", "3 Orders / 5 Genera", "4,503*", "26,780", "13,941", "669 RefSeq proteins • 0 dups"],
              ], font_pt=20, col_widths=[2.65, 2.35, 1.45, 1.35, 1.30, 3.42], hi_row_fn=lambda r: "Total" in r[0])

    sl = add_content_slide(prs, "Real L-BFGS-B Convergence & Flat Sensitivity Plateaus")
    add_pic_fit(sl, ARCH / "plot_loss_lbfgs.png", 0.35, 1.0, 6.25, 5.4)
    add_pic_fit(sl, ARCH / "plot_sensitivity_plateaus.png", 6.72, 1.0, 6.25, 5.4)

    sl = add_content_slide(prs, "Seven-Vector Anti-Data-Leakage Architecture")
    add_bullets(sl, 0.45, 1.05, 12.4, 5.5, [
        ("1. Zero BioSample Overlap", "Global deduplication across all 4,503 external genomes (audited automatically)."),
        ("2. Phylogenetic Disjointness", "10 unseen serovars, cross-genus, cross-order, and cross-continent splits."),
        ("3. Train-Only Centering", "Embedding mean μ_tr and homology edges fitted strictly on training proteins."),
        ("4. Nested Inner 3-Fold CV", "AdaptiveTransfer (α_0, λ_0) tuned exclusively inside target training set X_ad."),
        ("5. 0% Target Labels in Unsupervised Modules", "SelfCoreDecouple and w_prog_ess never touch target MIC labels."),
        ("6. Out-of-Fold Conformal & Chronological Splits", "5-fold OOF conformal scores; strict past → future temporal cutoffs."),
    ], font_pt=20, space_after=10)

    sl = add_content_slide(prs, "4. Exp 1: Drug-Catalog-Free Salmonella (10 Unseen Serovars) & LOFO")
    add_pic_fit(sl, B3 / "hinh_1_salmonella_lofo.png", 0.35, 0.98, 7.6, 5.6)
    add_card(sl, 8.10, 1.08, 4.85, 5.35, "Headline Results (14,683 MICs)", [
        "• VME: 2.12% (46 / 2,172 misses)",
        "• Resistant sensitivity: 97.88%",
        "• Confident S clearance: 83.05%",
        "• S/R AUROC: 0.9847",
        "• Coverage (62 cells): 91.51%",
        "• Mean width: 2.70 dilutions",
        "• Held-out LL: −0.9606 nats",
        "• LOFO transfer: 4 / 5 families",
        "  (0 / 5 for 3-mer & discrete)",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "Exp 1B: Fair Unweighted ML & GBDT_on_ESM2 Decomposition (HBD)")
    add_pic_fit(sl, B3 / "hinh_6_fair_ml_sensitivity.png", 0.35, 0.98, 7.5, 5.6)
    add_card(sl, 8.00, 1.08, 4.95, 5.35, "Separating Graph vs. Head Gains", [
        "• Giving ESM-2 graph to fair GBDT lifts AUROC +7.1 pp (0.912 → 0.982).",
        "• BUT fair unweighted trees explode to 41.7%–49.4% VME (906–1,073 misses!).",
        "• UniMIC-ESM2 beats ALL 5 fair ML baselines on LL (p = 2.9e-8 to 0.021)",
        "  AND cuts VME 20–23× (2.12%)!",
        "• Cross-genus: 16/16 wins vs. GBDT_on_ESM2 (p = 2.41×10⁻¹⁷).",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)

    sl = add_content_slide(prs, "4C. Exp 2 & 3: SelfCoreDecouple (225/225) & Cross-Genus Few-Shot")
    add_pic_fit(sl, B3 / "hinh_2_selfcore_decouple.png", 0.35, 1.00, 6.20, 4.30)
    add_pic_fit(sl, B3 / "hinh_3_fewshot_curves.png", 6.72, 1.00, 6.20, 4.30)
    add_card(sl, 0.38, 5.38, 12.55, 1.18, "Zero-Label Core Precision & Zero Negative Transfer:", [
        "• 225/225 (100%) core precision (E. coli FOX ×15, AUG ×195); K. pn. @20 VME drops 10× (33.8% → 3.3%), shutting off prior 90% on FOX.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "Exp 4: Four Real Cross-Continent Shifts & Vitek Causal Ablation")
    add_pic_fit(sl, B3 / "hinh_4_cross_continent.png", 0.35, 0.98, 7.6, 5.6)
    add_card(sl, 8.10, 1.08, 4.85, 5.35, "Panel & Shift Rescue", [
        "• EU→NA NAL: +11.85 nats (−13.85 → −1.995).",
        "• 4-continent LL: −2.289 → −1.355 (beats SalTau −1.465).",
        "• 4-continent Cov: 76.48% → 90.50% (NAL 16.3% → 99.9%).",
        "• Synthetic Vitek ablation: wins 6/6 drugs (+8.6 pp EA).",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "4E. Exp 5: Multi-Order (CRAB6 & Paer6), Temporal Shift & QRDR/Porin")
    add_pic_fit(sl, B3 / "hinh_7_qrdr_crab_paer.png", 0.35, 0.98, 7.55, 5.6)
    add_card(sl, 8.05, 1.05, 4.90, 5.40, "3-Order & Temporal Highlights", [
        "• Zero-shot Sal → Abau GEN: 0.9197 AUROC; #1 LL on 3-genus temporal splits.",
        "• QRDR/Porin future E. coli (2013–22): +0.404 nats LL, EA 80.0→84.3%, CIP VME = 0.00%!",
        "• Abau6 CRAB (828 exact): #1 LL (−0.9061), 89.9% Cov, 0.9045 carbapenem AUROC.",
        "• Paer6 Order 3 (1,490 exact): #1 LL (−1.4327, 30/30 vs GBDT p=1.86e-9) & 91.1% Cov.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)

    sl = add_content_slide(prs, "Statistical Rigor: Paired Bootstrap 95% CI & Wilcoxon Tests")
    add_table(sl, 0.42, 1.05, 12.48, 5.3,
              ["Benchmark (LL)", "Competitor", "Wins", "Mean ΔLL", "Wilcoxon p"],
              [
                  ["Sal10 Unseen Serovars", "GBDT_Fair (class_weight=None)", "60/70+", "+0.281", "2.94×10⁻⁸"],
                  ["Sal10 Unseen Serovars", "GBDT_on_ESM2_HomGraph", "47/70", "+0.114", "1.66×10⁻²"],
                  ["Cross-Genus Few-Shot", "GBDT_on_ESM2_HomGraph", "16/16", "+0.443", "2.41×10⁻¹⁷"],
                  ["QRDR/Porin E. coli @100", "UniMIC_CDS_Only (ablation)", "26/30", "+0.036", "1.40×10⁻⁵"],
                  ["Abau6 CRAB (Order 2)", "GBDT_Fair / GBDT_on_ESM2", "26–29/30", "+0.169–0.234", "≤ 4.71×10⁻⁷"],
                  ["Paer6 (Order 3)", "GBDT_Fair / GBDT_on_ESM2", "30/30", "+0.415–0.495", "1.86×10⁻⁹"],
              ], font_pt=20, col_widths=[3.2, 3.6, 1.5, 2.0, 2.18], hi_row_fn=lambda r: "Order 3" in r[0])

    sl = add_content_slide(prs, "5. Transparent Scientific Boundaries & Negative Results")
    add_bullets(sl, 0.45, 1.05, 12.4, 5.45, [
        ("Not Standalone FDA AST", "FDA requires VME ≤ 1.5% & EA ≥ 90% on every drug → framed honestly for genomic surveillance & risk triage."),
        ("Non-CDS Regulatory Ceiling", "Promoter mutations (ampC) and P. aeruginosa oprD/Mex regulation cap CDS AUROC (0.755 vs. 0.902 CRAB)."),
        ("Abau6 Tie with RF_Fair", "On 5/6 drugs without Salmonella prior, LL ties RF_Fair (p = 0.792); RF_Fair has higher EA (73.1% vs 59.9%)."),
        ("Documented Negative Rounds", "blaCMY-2 residue attention unstable across seeds; Active_Hybrid degrades tail LL; sul3 fails zero-shot."),
        ("Preregistered Calibration", "64 passed / 32 failed out of 96 tests (vs. 23.55 expected misses) — zero p-hacking."),
    ], font_pt=20, space_after=10)

    sl = add_content_slide(prs, "Conclusions, Deployment SOP & Future Directions")
    add_card(sl, 0.42, 1.08, 6.1, 5.3, "Core Conclusions", [
        "• UniMIC-ESM2 resolves all 5 bottlenecks of You et al. (2025) on CPU laptop.",
        "• Validated blindly on 26,780 MICs across 5 genera, 3 orders, 4 continents.",
        "• 104/104 automated audit reproducibility via soat_ban_thao_3.py.",
        "• Recommended hospital SOP: unlabeled SelfCoreDecouple + 50-isolate recalibration.",
    ], fill=TEAL_BG, accent=TEAL, font_pt=20)
    add_card(sl, 6.78, 1.08, 6.1, 5.3, "Future Directions", [
        "1. Upstream non-coding promoter & regulatory motif encoders (ampC, ISAba1, oprD).",
        "2. Zero-shot novel antibiotic transfer via ChemBERTa-2 on 30+ drug panels.",
        "3. Direct-from-specimen Oxford Nanopore rapid metagenomic triage (< 6h).",
        "4. Prospective multi-center hospital study in Vietnam under TRIPOD+AI.",
    ], fill=SOFT_BG, accent=NAVY, font_pt=20)

    sl = prs.slides.add_slide(prs.slide_layouts[10])
    clean_non_number_placeholders(sl)
    tb = sl.shapes.add_textbox(Inches(5.2), Inches(2.2), Inches(7.6), Inches(3.6))
    tf = tb.text_frame; tf.word_wrap = True
    p0 = tf.paragraphs[0]
    r0 = p0.add_run(); r0.text = "THANK YOU!"
    r0.font.name = FONT; r0.font.size = Pt(48); r0.font.bold = True; r0.font.color.rgb = CRIMSON
    p1 = tf.add_paragraph(); p1.space_before = Pt(18)
    r1 = p1.add_run(); r1.text = "Questions & Discussion"
    r1.font.name = FONT; r1.font.size = Pt(28); r1.font.bold = True; r1.font.color.rgb = NAVY
    p2 = tf.add_paragraph(); p2.space_before = Pt(16)
    r2 = p2.add_run(); r2.text = "Code & 104/104 Audit: https://github.com/bennyy117/adaptive_salmonella"
    r2.font.name = FONT; r2.font.size = Pt(20); r2.font.color.rgb = TEAL

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT_PPTX))
    print(f"Saved Final Presentation: {OUT_PPTX} ({len(prs.slides)} slides)")


if __name__ == "__main__":
    build_deck()
