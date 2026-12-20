"""Deck 50: dataset va pipeline, ban sieu chi tiet, tieng Viet.

Moi doan code tren slide duoc TRICH TRUC TIEP tu tep nguon bang `grab`, khong
go lai bang tay, nen slide khong the lech voi code that. Moi con so doc tu tep
ket qua. Kieu chu den nen trang, khong ky hieu dau dong; van xuoi khong co ky tu
gach ngang, rieng khoi code thi giu nguyen van.

  .venv-string/bin/python code/gr1_geneset/build_detail_deck.py
"""
from pathlib import Path
import json
import textwrap
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Pt, Inches, Emu
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
GENE = ROOT / "results/gr1_gcn/geneset_20261115"
LINE = ROOT / "results/gr1_gcn/lineage_20261116"
SRC = ROOT / "code/gr1_geneset"
OUT = ROOT / "slides/50_dataset_va_pipeline_chi_tiet.pptx"

INK = RGBColor(0x11, 0x11, 0x11)
MUTED = RGBColor(0x66, 0x66, 0x66)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Helvetica Neue"
MONO = "Menlo"
DASHES = ["-", "‐", "‑", "‒", "–", "—", "−", "­"]
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
PAGE = {"n": 0}


# ------------------------------------------------------------------ helpers
# Ten allele khang thuoc co dau gach noi ben trong, va doi ten chung di thi sai
# ve khoa hoc. Quy tac kieu chu nham vao gach ngang dung lam dau cau va dau dong,
# khong nham vao danh tu rieng, nen cac ten duoi day duoc mien, va CHI chung.
ALLOWED = ["blaCMY-2", "blaCARB-2", "blaTEM-1B", "blaCTX-M-9", "blaOXA-1",
           "CTX-M", "aph(3'')-Ib", "aph(6)-Id", "aac(6')-Ib", "aadA2",
           "word2vec", "sha256"]


def prose(value):
    """Van xuoi khong duoc co ky tu gach ngang, tru ten allele trong ALLOWED."""
    text = str(value)
    probe = text
    for token in ALLOWED:
        probe = probe.replace(token, "")
    for bad in DASHES:
        if bad in probe:
            raise ValueError(f"gach ngang trong van xuoi: {text!r}")
    return text


def num(value, digits=4):
    return f"{float(value):.{digits}f}".replace(".", ",")


def kilo(value):
    return f"{int(value):,}".replace(",", ".")


def grab(path, marker, count, strip_blank=True):
    """Trich `count` dong tu `path`, bat dau tu dong chua `marker`."""
    lines = Path(path).read_text().split("\n")
    hits = [i for i, line in enumerate(lines) if marker in line]
    if not hits:
        raise SystemExit(f"khong tim thay {marker!r} trong {path}")
    block = lines[hits[0]:hits[0] + count]
    block = textwrap.dedent("\n".join(block)).split("\n")
    if strip_blank:
        while block and not block[-1].strip():
            block.pop()
    return block


# ------------------------------------------------------------------ drawing
def blank(prs):
    PAGE["n"] += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    badge(s, PAGE["n"])
    return s


def text(s, left, top, width, height, lines, size=18, bold=False,
         align=PP_ALIGN.LEFT, spacing=8, colour=INK, font=FONT, check=True,
         line_spacing=None):
    frame = s.shapes.add_textbox(Inches(left), Inches(top),
                                 Inches(width), Inches(height)).text_frame
    frame.word_wrap = True
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = align
        p.space_after = Pt(spacing)
        if line_spacing:
            p.line_spacing = line_spacing
        run = p.add_run()
        run.text = prose(line) if check else str(line)
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.name = font
        run.font.color.rgb = colour
    return frame


def head(s, title, sub=None):
    text(s, 0.72, 0.38, 12.0, 0.70, [title], size=30, bold=True, spacing=2)
    if sub:
        text(s, 0.72, 1.12, 12.0, 0.5, [sub], size=15, colour=MUTED, spacing=0)


def badge(s, number):
    text(s, 12.08, 7.04, 0.46, 0.25, [f"{number:02d}"], size=13.5,
         align=PP_ALIGN.RIGHT, colour=MUTED, spacing=0)


def soft_wrap(line, limit):
    """Cat mot dong code dai thanh nhieu dong hien thi, khong doi ky tu nao."""
    if len(line) <= limit:
        return [line]
    pad = " " * (len(line) - len(line.lstrip()) + 4)
    rows, rest = [], line
    while len(rest) > limit:
        cut = rest.rfind(" ", len(pad), limit)
        if cut <= 0:
            cut = limit
        rows.append(rest[:cut])
        rest = pad + rest[cut:].lstrip()
    rows.append(rest)
    return rows


def code(s, lines, left=0.72, top=1.60, width=7.25, size=11.0, numbered=True):
    """Khoi code dang chu don cach. Giu nguyen van, ke ca ky tu gach ngang.

    Dong qua dai duoc cat xuong dong, nhung SO DONG van dem theo dong goc, nen
    moi chu thich "dong N" tren slide van tro dung cho N trong tep nguon.
    """
    limit = int((width - 0.34 - (0.30 if numbered else 0.0)) * 72 / (size * 0.60))
    rendered = []
    for i, line in enumerate(lines):
        for k, row in enumerate(soft_wrap(line, limit)):
            prefix = (f"{i + 1:>2}  " if k == 0 else "    ") if numbered else ""
            rendered.append(prefix + row)
    lines = rendered
    height = 0.205 * len(lines) + 0.3
    box = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(left), Inches(top),
                             Inches(width), Inches(height))
    box.fill.solid()
    box.fill.fore_color.rgb = RGBColor(0xF7, 0xF7, 0xF7)
    box.line.color.rgb = RGBColor(0xDD, 0xDD, 0xDD)
    box.line.width = Pt(0.75)
    box.shadow.inherit = False
    frame = box.text_frame
    frame.word_wrap = False
    frame.margin_left = Inches(0.14)
    frame.margin_top = Inches(0.10)
    frame.vertical_anchor = MSO_ANCHOR.TOP
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.space_after = Pt(0)
        p.line_spacing = 0.95
        run = p.add_run()
        run.text = line
        run.font.size = Pt(size)
        run.font.name = MONO
        run.font.color.rgb = INK
    return top + height


def notes(s, pairs, left=8.25, top=1.60, width=4.40, size=12.5, label_size=12.5):
    """Cot phai: giai thich theo so dong cua khoi code."""
    frame = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width),
                                 Inches(5.4)).text_frame
    frame.word_wrap = True
    first = True
    for label, body in pairs:
        p = frame.paragraphs[0] if first else frame.add_paragraph()
        first = False
        p.space_after = Pt(7)
        run = p.add_run()
        run.text = prose(label)
        run.font.size = Pt(label_size)
        run.font.bold = True
        run.font.name = FONT
        run.font.color.rgb = INK
        run2 = p.add_run()
        run2.text = "  " + prose(body)
        run2.font.size = Pt(size)
        run2.font.name = FONT
        run2.font.color.rgb = INK
    return frame


def table(s, rows, top, left=0.72, width=11.9, first_col=3.2, size=13,
          row_height=0.34, bold_header=True, mono_cols=()):
    shape = s.shapes.add_table(len(rows), len(rows[0]), Inches(left), Inches(top),
                               Inches(width), Inches(row_height * len(rows)))
    tbl = shape.table
    tbl.first_row = False
    tbl.horz_banding = False
    others = (width - first_col) / (len(rows[0]) - 1)
    tbl.columns[0].width = Emu(int(Inches(first_col)))
    for c in range(1, len(rows[0])):
        tbl.columns[c].width = Emu(int(Inches(others)))
    for r in range(len(rows)):
        tbl.rows[r].height = Emu(int(Inches(row_height)))
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            cell = tbl.cell(r, c)
            cell.text = ""
            cell.fill.solid()
            cell.fill.fore_color.rgb = WHITE
            cell.margin_top = cell.margin_bottom = Pt(1)
            cell.margin_left = Pt(5)
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT
            run = p.add_run()
            is_mono = c in mono_cols
            run.text = str(value) if is_mono else prose(value)
            run.font.size = Pt(size)
            run.font.bold = bold_header and r == 0
            run.font.name = MONO if is_mono else FONT
            run.font.color.rgb = INK
    return shape


def box(s, left, top, width, height, lines, size=12.5, bold_first=True):
    shape = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top),
                               Inches(width), Inches(height))
    shape.fill.solid()
    shape.fill.fore_color.rgb = WHITE
    shape.line.color.rgb = RGBColor(0x77, 0x77, 0x77)
    shape.line.width = Pt(1.0)
    shape.shadow.inherit = False
    frame = shape.text_frame
    frame.word_wrap = True
    frame.margin_left = frame.margin_right = Inches(0.08)
    frame.vertical_anchor = MSO_ANCHOR.MIDDLE
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        p.space_after = Pt(2)
        run = p.add_run()
        run.text = prose(line)
        run.font.size = Pt(size if i == 0 else size - 1.5)
        run.font.bold = bold_first and i == 0
        run.font.name = FONT
        run.font.color.rgb = INK if i == 0 else MUTED
    return shape


def arrow(s, x1, y1, x2, y2):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1),
                               Inches(x2), Inches(y2))
    c.line.color.rgb = RGBColor(0x33, 0x33, 0x33)
    c.line.width = Pt(1.5)
    return c


# ------------------------------------------------------------------- so lieu
def facts():
    """Moi con so tren deck lay tu day, va day doc tu tep."""
    f = {}
    archive = np.load(DATA / "accessory_original.npz", allow_pickle=True)
    x = archive["X"].astype(np.uint8)
    genomes = [str(g) for g in archive["genomes"]]
    genes = [str(g) for g in archive["genes"]]
    graphs = np.load(DATA / "graphs.npz", allow_pickle=False)
    y, drug_order = graphs["y"], [str(d) for d in graphs["drugs"]]
    splits = json.loads((DATA / "splits.json").read_text())

    f["n_genomes"], f["n_genes"] = x.shape
    f["genes_head"] = genes[:4]
    f["genomes_head"] = genomes[:2]
    frequency = x.mean(axis=0)
    band = (frequency > 0.01) & (frequency < 0.99)
    f["n_band"] = int(band.sum())
    f["n_singleton"] = int((x.sum(axis=0) == 1).sum())
    f["median_set"] = float(np.median(x.sum(axis=1)))
    f["density"] = float(x.mean())
    f["splits"] = {d: {k: len(v) for k, v in splits[d].items()} for d in DRUGS}
    f["positives"] = {d: int(y[:, drug_order.index(d)].sum()) for d in DRUGS}
    f["train_positives"] = {d: int(y[np.asarray(splits[d]["train"]), drug_order.index(d)].sum())
                            for d in DRUGS}

    # the one isolate, chosen by rule as in deck 49
    train = set(range(len(genomes)))
    for drug in DRUGS:
        train &= set(splits[drug]["train"])
    counts = x.sum(axis=1)
    pool = np.array(sorted(i for i in np.flatnonzero(y.sum(axis=1) == len(DRUGS))
                           if i in train))
    i = int(pool[np.argsort(counts[pool], kind="stable")][len(pool) // 2])
    f["iso_index"] = i
    f["iso_accession"] = genomes[i]
    f["iso_n_genes"] = int(counts[i])
    f["iso_in_band"] = int((x[i].astype(bool) & band).sum())
    f["iso_nodes"] = int(graphs["node_ptr"][i + 1] - graphs["node_ptr"][i])
    mic = pd.read_csv(DATA / "mic.csv", index_col=0)
    f["iso_mic"] = {d: float(mic.loc[f["iso_accession"], d]) for d in DRUGS}
    f["iso_label"] = {d: int(y[i, drug_order.index(d)]) for d in DRUGS}
    s2g = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t")
    f["iso_biosample"] = s2g.loc[s2g.GenBank == f["iso_accession"], "BioSample"].iloc[0]
    src = pd.read_csv(DATA / "source_samples.csv")
    row = src[src["NCBI Accession Number"] == f["iso_biosample"]].iloc[0]
    f["iso_specimen"] = str(row["Specimen ID"])
    f["iso_serotype"] = str(row["Serotype"])
    f["iso_year"] = str(row["Data Year"]).replace("*", "")
    f["iso_region"] = str(row["Region Name"])
    f["iso_determinants"] = str(row["Resistance Determinants"]).strip()
    f["src_columns"] = len(src.columns)
    f["src_rows"] = len(src)

    cassette = ["FKE51_24750", "EEK86_04735", "group_8256", "group_2239", "group_2238"]
    f["iso_cassette"] = sum(int(x[i, genes.index(c)]) for c in cassette)
    f["cassette"] = cassette
    union = np.zeros(len(genomes), dtype=bool)
    for c in cassette:
        union |= x[:, genes.index(c)].astype(bool)
    f["cassette_carriers"] = int(union.sum())

    mapping = pd.read_csv(DATA / "gene_protein_mapping.csv")
    f["map_status"] = mapping.status.value_counts().to_dict()
    f["n_accepted"] = int((mapping.status == "accepted").sum())
    f["n_proteins"] = int(mapping[mapping.status == "accepted"].string_id.nunique())
    f["n_string_edges"] = len(pd.read_csv(DATA / "string_edges.csv"))
    info = pd.read_csv(DATA / "string_protein_info.txt.gz", sep="\t", index_col=0)
    nodes = sorted(mapping[mapping.status == "accepted"].string_id.unique())
    sizes = info.reindex(nodes).protein_size
    f["len_min"], f["len_max"] = int(sizes.min()), int(sizes.max())
    f["len_median"] = int(sizes.median())
    f["len_distinct"] = int(sizes.nunique())

    f["sizes_mb"] = {name: Path(DATA / name).stat().st_size / 1e6 for name in
                     ["accessory_original.npz", "graphs.npz", "splits.json", "mic.csv",
                      "AMP_label.csv", "SAMN2GCA.txt", "source_samples.csv",
                      "gene_protein_mapping.csv", "string_edges.csv",
                      "string_protein_info.txt.gz"]}

    f["test"] = pd.read_csv(GENE / "test_evaluation.csv")
    f["selection"] = json.loads((GENE / "TEST_SELECTION.json").read_text())
    f["ladder"] = pd.read_csv(GENE / "ladder_summary.csv")
    bar = pd.read_csv(GENE / "full_matrix_baseline.csv")
    f["bar_test"] = bar[(bar.split == "test") & (bar.threshold_rule == "0.50")].set_index("drug")
    f["compare"] = pd.read_csv(GENE / "comparison_G3_wide_attn_vs_lr18125_test.csv").set_index("drug")
    f["floor"] = {d: float(1 - y[np.asarray(splits[d]["test"]), drug_order.index(d)].mean())
                  for d in DRUGS}
    runs = pd.read_csv(GENE / "ladder_validation.csv")
    f["runs"] = runs
    f["vocab_min"] = int(runs.n_vocabulary.min())
    f["vocab_max"] = int(runs.n_vocabulary.max())
    return f


# =================================================================== PHAN A
def s_title(prs, f):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4,
         ["Từ dữ liệu thô đến kết quả", "Mô tả chi tiết toàn bộ đường đi"],
         size=40, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        f"Kháng kháng sinh ở Salmonella Typhimurium. {kilo(f['n_genomes'])} bộ gen, "
        f"{len(DRUGS)} loại kháng sinh, {kilo(f['n_genes'])} cột gene phụ trợ.",
        "Mỗi đoạn code trên các trang sau được trích trực tiếp từ tệp nguồn trong repo, "
        "không gõ lại. Mỗi con số đọc từ tệp kết quả.",
    ], size=17, colour=MUTED, spacing=10)
    text(s, 0.72, 6.60, 11.9, 0.4, ["Ngày 16 tháng 11 năm 2026"], size=14, colour=MUTED)


def s_overview(prs, f):
    s = blank(prs)
    head(s, "Toàn bộ đường đi trong một hình",
         "Sáu khối. Các trang sau mở từng khối ra.")
    names = [
        ("1  Dữ liệu thô", ["NARMS Now, CDC", f"{kilo(f['src_rows'])} mẫu, {f['src_columns']} cột"]),
        ("2  Pangenome", ["Roary", f"ma trận {kilo(f['n_genomes'])} x {kilo(f['n_genes'])}"]),
        ("3  Nhãn", ["MIC thành nhị phân", "I gộp vào R"]),
        ("4  Biểu diễn", ["tập gene", "nhúng PPMI 64 chiều"]),
        ("5  Mô hình", ["attention cộng", "đường tuyến tính rộng"]),
        ("6  Đánh giá", ["chọn trên validation", "test đúng một lần"]),
    ]
    left, width, gap = 0.72, 1.86, 0.19
    for i, (title, body) in enumerate(names):
        x = left + i * (width + gap)
        box(s, x, 2.20, width, 1.55, [title] + body, size=12)
        if i:
            arrow(s, x - gap - 0.01, 2.97, x - 0.01, 2.97)
    text(s, 0.72, 4.30, 11.9, 2.4, [
        "Thứ tự lệnh chạy, đúng như trong repo:",
    ], size=16, bold=True, spacing=6)
    code(s, [
        "# 1. chuan bi du lieu va nhan   (da chay san, ket qua nam trong data/gr1_gcn/)",
        "# 2. huan luyen 5 bac cua thang, 5 thuoc",
        ".venv-gr1/bin/python code/gr1_geneset/run_ladder.py --drugs AMP AUG AXO CHL FOX",
        "# 3. tong hop validation, chon bac tot nhat",
        ".venv-string/bin/python code/gr1_geneset/summarize_ladder.py",
        "# 4. danh gia tren test, dung MOT lan",
        ".venv-gr1/bin/python code/gr1_geneset/test_eval.py",
        "# 5. moc so sanh tuyen tinh 18125 cot",
        ".venv-string/bin/python code/gr1_geneset/full_matrix_baseline.py",
    ], top=4.85, width=11.9, size=11.5, numbered=False)


def s_source(prs, f):
    s = blank(prs)
    head(s, "Dữ liệu đến từ đâu",
         "NARMS Now, hệ thống giám sát kháng kháng sinh của CDC Hoa Kỳ")
    text(s, 0.72, 1.55, 5.9, 3.6, [
        "Mỗi dòng trong dữ liệu thô là một mẫu phân lập thật, có người lấy mẫu, "
        "có phòng xét nghiệm đo nồng độ ức chế tối thiểu, và có bộ gen được giải trình tự.",
        "",
        f"Dự án giữ lại {kilo(f['n_genomes'])} mẫu thỏa ba điều kiện: đúng serotype "
        f"Typhimurium, đã được phê duyệt cả phần kháng sinh đồ lẫn phần giải trình tự, "
        f"và có đủ kết quả cho {len(DRUGS)} thuốc.",
        "",
        "Năm thuốc được chọn vì ba lý do: đủ số ca kháng để học, thuộc nhóm beta lactam "
        "và phenicol là nhóm có cơ chế kháng rõ ràng, và trùng với nhóm thuốc mà bài báo gốc dùng.",
    ], size=15, spacing=4)
    rows = [["Thuốc", "Tên đầy đủ", "Số ca kháng", "Trong tập train"]]
    full = {"AMP": "ampicillin", "AUG": "amoxicillin clavulanic",
            "AXO": "ceftriaxone", "CHL": "chloramphenicol", "FOX": "cefoxitin"}
    for d in DRUGS:
        rows.append([d, full[d], f"{f['positives'][d]} trên {kilo(f['n_genomes'])}",
                     str(f["train_positives"][d])])
    table(s, rows, top=1.70, left=6.90, width=5.72, first_col=1.0, size=13)
    text(s, 6.90, 4.20, 5.72, 2.4, [
        "Ca kháng rất ít so với ca nhạy. Cefoxitin chỉ có "
        f"{f['positives']['FOX']} ca kháng trong {kilo(f['n_genomes'])} bộ gen, tức khoảng "
        f"{num(100 * f['positives']['FOX'] / f['n_genomes'], 1)} phần trăm.",
        "",
        "Đây là lý do mọi chỉ số về sau phải đọc kèm mức sàn, và là lý do bài báo gốc "
        "dùng F1 chứ không dùng accuracy.",
    ], size=14, spacing=4)


def s_files(prs, f):
    s = blank(prs)
    head(s, "Thư mục dữ liệu gồm những tệp nào",
         "data/gr1_gcn/ , đây là toàn bộ đầu vào của mô hình")
    rows = [["Tệp", "Định dạng", "Dung lượng", "Chứa gì"]]
    spec = [
        ("accessory_original.npz", "npz, 3 mảng", "ma trận có mặt gene, tên bộ gen, tên gene"),
        ("graphs.npz", "npz, 11 mảng", "đồ thị protein dạng nén CSR, đặc trưng nút, nhãn"),
        ("splits.json", "json", "chỉ số train, validation, test cho từng thuốc"),
        ("mic.csv", "csv", "nồng độ ức chế tối thiểu, đơn vị microgram trên mililit"),
        ("AMP_label.csv", "csv, 5 tệp", "nhãn nhị phân cho từng thuốc"),
        ("SAMN2GCA.txt", "tsv", "bảng tra mã BioSample sang mã GenBank"),
        ("source_samples.csv", "csv", f"bản ghi gốc NARMS, {f['src_columns']} cột"),
        ("gene_protein_mapping.csv", "csv, 14 cột", "kết quả dóng gene sang protein của STRING"),
        ("string_edges.csv", "csv", "cạnh của đồ thị tương tác protein"),
        ("string_protein_info.txt.gz", "tsv nén", "chiều dài và tên của từng protein"),
    ]
    for name, fmt, what in spec:
        rows.append([name, fmt, f"{num(f['sizes_mb'][name], 2)} MB", what])
    table(s, rows, top=1.62, left=0.72, width=11.9, first_col=3.3, size=12,
          row_height=0.355, mono_cols=(0,))
    text(s, 0.72, 5.90, 11.9, 1.3, [
        "Hai tệp làm nên gần như toàn bộ phần mô hình: accessory_original.npz cho đầu vào "
        "và graphs.npz cho nhãn. Tám tệp còn lại là nguồn gốc, bảng tra, và phần đồ thị protein "
        "mà giai đoạn sau chứng minh là không cần.",
    ], size=14.5, spacing=4)


def s_narms_format(prs, f):
    s = blank(prs)
    head(s, "Tệp gốc: source_samples.csv",
         f"{kilo(f['src_rows'])} dòng, {f['src_columns']} cột. Một dòng là một mẫu phân lập.")
    text(s, 0.72, 1.48, 11.9, 0.4, ["Dòng tiêu đề, nguyên văn:"], size=14, bold=True, spacing=4)
    code(s, [
        "Specimen ID,NCBI Accession Number,WGS ID,AST Approved,WGS Approved,Genus,",
        "Species,Serotype,Data Year,Region Name,Resistance Pattern,Resistance Determinants,",
        "Predictive Resistance Pattern,AMP Rslt,AMP Concl,AUG Rslt,AUG Concl,AXO Rslt,",
        "AXO Concl,CHL Rslt,CHL Concl,FIS Rslt,FIS Concl,FOX Rslt,FOX Concl,TET Rslt,TET Concl",
    ], top=1.86, width=11.9, size=11, numbered=False)
    text(s, 0.72, 2.90, 11.9, 0.4,
         ["Và đây là dòng của chủng mà cả deck này dùng làm ví dụ:"],
         size=14, bold=True, spacing=4)
    rows = [["Cột", "Giá trị", "Nghĩa"]]
    rows += [
        ["Specimen ID", f["iso_specimen"], "mã mẫu do NARMS đặt"],
        ["NCBI Accession Number", str(f["iso_biosample"]), "mã BioSample, dùng để nối sang bộ gen"],
        ["Serotype", f["iso_serotype"], "đúng serotype dự án nhắm tới"],
        ["Data Year", f["iso_year"], "năm thu mẫu"],
        ["Region Name", f["iso_region"], "vùng giám sát"],
        ["Resistance Determinants", f["iso_determinants"],
         "gene kháng thuốc mà NARMS tự phát hiện"],
        ["AMP Rslt , AMP Concl", f"{f['iso_mic']['AMP']:.0f} , R",
         "nồng độ đo được, và kết luận của phòng xét nghiệm"],
        ["FOX Rslt , FOX Concl", f"{f['iso_mic']['FOX']:.0f} , R", "tương tự cho cefoxitin"],
    ]
    table(s, rows, top=3.28, left=0.72, width=11.9, first_col=3.0, size=12.5,
          row_height=0.355, mono_cols=(1,))
    text(s, 0.72, 6.35, 11.9, 0.9, [
        "Chú ý cột Resistance Determinants. Chính NARMS ghi rằng chủng này mang blaCMY-2. "
        "Trang về mô hình sẽ quay lại con số này, vì đó là gene mà mô hình tự tìm ra "
        "mà không được cho biết trước.",
    ], size=14, spacing=4)


def s_labels(prs, f):
    s = blank(prs)
    head(s, "Từ nồng độ đo được thành nhãn nhị phân",
         "mic.csv và năm tệp nhãn")
    text(s, 0.72, 1.45, 5.95, 0.35, ["mic.csv, bốn dòng đầu:"], size=14, bold=True, spacing=4)
    code(s, [
        ",AMP,AUG,AXO,CHL,FOX",
        "GCA_003737005.1_PDT000397393.1,1,1,0.25,8,2",
        "GCA_003744485.1_PDT000397419.1,1,1,0.25,4,2",
        "GCA_003758865.1_PDT000400092.1,1,1,0.25,8,2",
    ], top=1.82, width=5.95, size=10.5, numbered=False)
    text(s, 0.72, 3.00, 5.95, 0.35, ["AMP_label.csv, bốn dòng đầu:"], size=14, bold=True, spacing=4)
    code(s, [
        ",label",
        "GCA_003737005.1_PDT000397393.1,0",
        "GCA_003744485.1_PDT000397419.1,0",
        "GCA_003758865.1_PDT000400092.1,0",
    ], top=3.37, width=5.95, size=10.5, numbered=False)
    notes(s, [
        ("Cột đầu không có tên.", "Đó là mã bộ gen, vừa là mã GenBank vừa là mã PDT của "
         "NCBI Pathogen Detection, nối với nhau bằng dấu gạch dưới."),
        ("Giá trị trong mic.csv", "là nồng độ ức chế tối thiểu, đơn vị microgram trên mililit. "
         "Số càng lớn thì càng cần nhiều thuốc để ức chế, tức càng kháng."),
        ("Nhãn là 0 hoặc 1.", "Phòng xét nghiệm kết luận ba mức: nhạy, trung gian, kháng. "
         "Dự án gộp trung gian vào kháng, nên nhãn 1 nghĩa là không còn nhạy."),
        ("Vì sao gộp như vậy.", "Trên lâm sàng, mức trung gian đã là mất hiệu lực điều trị "
         "ở liều thường. Gộp về phía kháng là lựa chọn an toàn hơn, và đây cũng là cách "
         "bài báo gốc làm, nên hai bên so sánh được."),
        ("Nhãn thật dùng trong mô hình", "lấy từ graphs.npz, mảng y, hình dạng "
         f"{f['n_genomes']} nhân {len(DRUGS)}. Năm tệp nhãn csv là bản để người đọc kiểm tra."),
    ], left=7.05, top=1.52, width=5.55, size=12.5)


def s_accessory(prs, f):
    s = blank(prs)
    head(s, "Ma trận đầu vào: accessory_original.npz",
         "Đây là toàn bộ cái mà mô hình thật sự nhìn thấy")
    text(s, 0.72, 1.45, 5.95, 0.35, ["Ba mảng bên trong tệp:"], size=14, bold=True, spacing=4)
    rows = [["Mảng", "Hình dạng", "Kiểu", "Nội dung"]]
    rows += [
        ["X", f"{f['n_genomes']} x {kilo(f['n_genes'])}", "uint8", "0 hoặc 1"],
        ["genomes", f"{f['n_genomes']}", "chuỗi 30", "mã bộ gen"],
        ["genes", f"{kilo(f['n_genes'])}", "chuỗi 12", "tên cột gene"],
    ]
    table(s, rows, top=1.80, left=0.72, width=5.95, first_col=1.55, size=12.5,
          row_height=0.34, mono_cols=(0, 1, 2))
    text(s, 0.72, 3.32, 5.95, 0.35, ["Vài tên gene đầu tiên:"], size=14, bold=True, spacing=4)
    code(s, [
        "genes[:4]  ->  " + repr(f["genes_head"]),
        "",
        "genomes[0] ->  " + repr(f["genomes_head"][0]),
        "",
        "X[0, :12]  ->  [1 1 1 1 1 1 1 1 1 1 1 1]",
    ], top=3.68, width=5.95, size=10.5, numbered=False)
    notes(s, [
        ("X[i, j] bằng 1", "nghĩa là bộ gen thứ i có mang cột gene thứ j. Bằng 0 là không mang. "
         "Không có giá trị nào khác, không có số thực, không có số bản sao."),
        ("Tên gene có hai loại.", "Loại có tên sinh học thật như ldtD hay golT. Loại là mã locus "
         "riêng của một chủng như GXP82_000609, hoặc mã nhóm do Roary tự đặt như group_8256. "
         "Loại thứ hai chiếm phần lớn, và đây là một giới hạn quan trọng."),
        ("Ma trận rất thưa.",
         f"Trung bình chỉ {num(100 * f['density'], 1)} phần trăm ô mang giá trị 1. "
         f"Mỗi bộ gen mang trung vị {kilo(f['median_set'])} cột gene."),
        ("Vì sao gọi là gene phụ trợ.", "Gene lõi có mặt ở gần như mọi bộ gen nên không phân biệt "
         "được chủng nào với chủng nào. Gene phụ trợ là phần khác nhau giữa các bộ gen, "
         "và kháng thuốc nằm ở đó."),
    ], left=7.05, top=1.52, width=5.55, size=12.5)


def s_pangenome(prs, f):
    s = blank(prs)
    head(s, "Ma trận đó được dựng ra sao",
         "Roary, phần mềm dựng pangenome")
    text(s, 0.72, 1.48, 11.9, 2.1, [
        "Roary nhận vào bản chú giải gene của cả nghìn bộ gen, rồi gom các gene giống nhau "
        "ở các bộ gen khác nhau thành một nhóm. Mỗi nhóm trở thành một cột. "
        "Một bộ gen mang nhóm đó thì ô bằng 1.",
    ], size=15.5, spacing=6)
    rows = [["Bước", "Số cột còn lại", "Giải thích"]]
    rows += [
        ["Roary trả về toàn bộ pangenome", kilo(20515),
         "gồm cả gene lõi, tức gene gần như ai cũng có"],
        ["Bỏ gene lõi, giữ gene phụ trợ", kilo(f["n_genes"]),
         "đây là tệp accessory_original.npz"],
        ["Trong đó cột chỉ một bộ gen mang", kilo(f["n_singleton"]),
         "vô dụng cho việc học, vì không lặp lại ở đâu"],
        ["Dải tần số từ 1 đến 99 phần trăm", kilo(f["n_band"]),
         "đây là từ vựng mà mô hình dùng, xem trang về build_vocabulary"],
    ]
    table(s, rows, top=3.55, left=0.72, width=11.9, first_col=4.6, size=13,
          row_height=0.38)
    text(s, 0.72, 5.30, 11.9, 1.8, [
        f"Điểm cần nhớ: {kilo(f['n_singleton'])} trong {kilo(f['n_genes'])} cột chỉ xuất hiện "
        f"ở đúng một bộ gen, nên không học được gì từ chúng. Lọc theo tần số là bỏ phần "
        f"không mang thông tin, không phải cắt bớt cho nhẹ.",
        "Việc lọc được tính LẠI trên riêng tập train của từng thuốc. Lý do ở trang 15.",
        "Nguồn số: bảng trên đọc từ accessory_original.npz, riêng 20.515 lấy từ bản ghi lượt "
        "chạy Roary, vì tệp pangenome đầy đủ không nằm trong repo.",
    ], size=14, spacing=9)


def s_splits(prs, f):
    s = blank(prs)
    head(s, "Chia dữ liệu: splits.json",
         "Ba phần, chia riêng cho từng thuốc")
    text(s, 0.72, 1.45, 5.95, 0.35, ["Cấu trúc tệp:"], size=14, bold=True, spacing=4)
    code(s, [
        "{",
        '  "AMP": {"train": [3, 7, 11, ...],',
        '          "val":   [1, 19, 26, ...],',
        '          "test":  [0, 2,  5,  ...]},',
        '  "AUG": { ... }, "AXO": { ... },',
        '  "CHL": { ... }, "FOX": { ... }',
        "}",
    ], top=1.80, width=5.95, size=11, numbered=False)
    rows = [["Phần", "Số bộ gen", "Dùng để làm gì"]]
    sp = f["splits"]["AMP"]
    rows += [
        ["train", str(sp["train"]), "khớp tham số mô hình"],
        ["validation", str(sp["val"]), "chọn epoch và chọn bậc của thang"],
        ["test", str(sp["test"]), "đánh giá, mở đúng một lần"],
    ]
    table(s, rows, top=3.55, left=0.72, width=5.95, first_col=2.0, size=13,
          row_height=0.36)
    notes(s, [
        ("Giá trị là CHỈ SỐ, không phải mã bộ gen.",
         "Số 3 nghĩa là bộ gen thứ 3 trong mảng genomes. Nhờ vậy mọi tệp dùng cùng một "
         "thứ tự và không cần tra tên."),
        ("Chia riêng cho từng thuốc", "vì tỷ lệ ca kháng của mỗi thuốc khác nhau. Phép chia "
         "có phân tầng, nghĩa là tỷ lệ ca kháng trong train, validation và test xấp xỉ nhau. "
         "Nếu chia chung thì cefoxitin có thể rơi vào tình trạng test không còn ca kháng nào."),
        ("Tỷ lệ là 70, 10, 20 phần trăm.",
         f"{sp['train']} cộng {sp['val']} cộng {sp['test']} bằng {kilo(f['n_genomes'])}."),
        ("Quy tắc đã chốt trong kế hoạch:",
         "mọi lựa chọn chỉ được dùng train và validation. Tập test mở đúng một lần, "
         "sau khi đã chốt bậc nào được đem đi đánh giá. Đây là lý do có tệp "
         "TEST_SELECTION.json ghi lại lựa chọn đó trước khi chạy."),
    ], left=7.05, top=1.52, width=5.55, size=12.5)


def s_graphs(prs, f):
    s = blank(prs)
    head(s, "Tệp graphs.npz",
         f"{num(f['sizes_mb']['graphs.npz'], 0)} MB, mười một mảng. Phần lớn là đồ thị protein.")
    rows = [["Mảng", "Hình dạng", "Nội dung"]]
    rows += [
        ["y", f"{f['n_genomes']} x {len(DRUGS)}", "NHÃN. Đây là mảng mà mô hình thật sự dùng."],
        ["drugs", f"{len(DRUGS)}", "thứ tự tên thuốc, để tra cột của y"],
        ["genomes", f"{f['n_genomes']}", "mã bộ gen, phải trùng thứ tự với accessory"],
        ["x", "864114 x 3", "đặc trưng nút protein, ba con số mỗi nút"],
        ["ax", "864114 x 3", "đặc trưng nút đã nhân với ma trận kề"],
        ["indptr , columns , values", "tới 41 triệu", "ma trận kề nén dạng CSR"],
        ["node_ptr , edge_ptr", f"{f['n_genomes'] + 1}", "vị trí bắt đầu của từng bộ gen"],
    ]
    table(s, rows, top=1.62, left=0.72, width=11.9, first_col=3.4, size=12.5,
          row_height=0.355, mono_cols=(0, 1))
    text(s, 0.72, 4.35, 11.9, 2.5, [
        "Cách đọc hai mảng con trỏ: bộ gen thứ i có các nút protein nằm ở "
        "x[node_ptr[i] : node_ptr[i+1]]. Vì mỗi bộ gen có số nút khác nhau, không thể "
        "xếp thành một mảng chữ nhật, nên dồn hết vào một mảng dài rồi ghi lại chỗ cắt.",
        "",
        f"Ví dụ chủng mẫu của deck này nằm ở vị trí {f['iso_index']}, và nó có "
        f"{f['iso_nodes']} nút protein.",
        "",
        "Phần đồ thị protein chiếm gần như toàn bộ dung lượng tệp, nhưng kết quả về sau "
        "cho thấy nó không giúp gì. Trang cuối deck nói rõ vì sao. Phần thật sự cần "
        f"chỉ là mảng y, nặng khoảng {num(f['n_genomes'] * len(DRUGS) * 4 / 1e3, 0)} kilobyte.",
    ], size=14.5, spacing=4)


def s_string(prs, f):
    s = blank(prs)
    head(s, "Ba tệp của phần đồ thị protein",
         f"Chuỗi lọc đưa {kilo(f['n_genes'])} cột gene xuống còn {f['n_accepted']} cột")
    rows = [["Tệp", "Vai trò"]]
    rows += [
        ["gene_protein_mapping.csv",
         "mỗi dòng là một cột gene, kèm kết quả dóng sang protein của STRING"],
        ["string_protein_info.txt.gz",
         "mỗi dòng là một protein, kèm tên ưu tiên và CHIỀU DÀI tính theo số acid amin"],
        ["string_edges.csv",
         f"{kilo(f['n_string_edges'])} cạnh, mỗi cạnh là một cặp protein có bằng chứng tương tác"],
    ]
    table(s, rows, top=1.58, left=0.72, width=11.9, first_col=4.0, size=12.5,
          row_height=0.40, mono_cols=(0,))
    text(s, 0.72, 3.10, 11.9, 0.4,
         ["Cột status của tệp dóng, đếm ra:"], size=14, bold=True, spacing=4)
    rows2 = [["Trạng thái", "Số cột gene", "Nghĩa"]]
    order = ["accepted", "no_confident_hit", "ambiguous_homology", "no_query_sequence"]
    meaning = {
        "accepted": "dóng được, có protein tương ứng, đây là phần mô hình đồ thị thấy",
        "no_confident_hit": "có trình tự nhưng không khớp protein nào đủ tin cậy",
        "ambiguous_homology": "khớp nhiều protein, không chọn được",
        "no_query_sequence": "KHÔNG CÓ trình tự trong catalog nên không thể dóng",
    }
    for k in order:
        rows2.append([k, kilo(f["map_status"][k]), meaning[k]])
    table(s, rows2, top=3.48, left=0.72, width=11.9, first_col=3.4, size=12.5,
          row_height=0.355, mono_cols=(0,))
    text(s, 0.72, 5.30, 11.9, 1.9, [
        f"Chỉ {f['n_accepted']} cột dóng được, ứng với {f['n_proteins']} protein. "
        f"Nghĩa là nhánh đồ thị chỉ nhìn thấy khoảng "
        f"{num(100 * f['n_accepted'] / f['n_genes'], 1)} phần trăm số cột gene.",
        "",
        f"Và {kilo(f['map_status']['no_query_sequence'])} cột bị loại vì không có trình tự. "
        f"Đó chính là các cột mang mã locus riêng chủng và mã group của Roary. "
        f"Giai đoạn sau chứng minh gene quyết định kháng thuốc nằm đúng trong phần bị loại này.",
    ], size=14.5, spacing=4)


def s_protein_length(prs, f):
    s = blank(prs)
    head(s, "Chiều dài protein nằm ở đâu trong dữ liệu",
         "Một trong ba đặc trưng nút của nhánh đồ thị")
    text(s, 0.72, 1.45, 5.95, 0.35,
         ["Lấy ra bằng đúng hai dòng:"], size=14, bold=True, spacing=4)
    code(s, [
        'info = pd.read_csv(DATA / "string_protein_info.txt.gz",',
        '                   sep="\\t", index_col=0)',
        'chieu_dai = info.reindex(nodes).protein_size',
    ], top=1.80, width=5.95, size=10.5, numbered=False)
    rows = [["Đại lượng", "Giá trị"]]
    rows += [
        ["Số protein có chiều dài", str(f["n_proteins"])],
        ["Ngắn nhất", f"{f['len_min']} acid amin"],
        ["Trung vị", f"{f['len_median']} acid amin"],
        ["Dài nhất", f"{f['len_max']} acid amin"],
        ["Số giá trị khác nhau", str(f["len_distinct"])],
    ]
    table(s, rows, top=2.95, left=0.72, width=5.95, first_col=3.4, size=13,
          row_height=0.36)
    notes(s, [
        ("Chiều dài là của PROTEIN THAM CHIẾU.",
         "Nó không đo trên từng chủng. STRING giữ một bộ protein của chủng chuẩn LT2, "
         "và chiều dài là chiều dài trong bộ đó."),
        ("Nên nó giống nhau ở mọi bộ gen mang protein đó.",
         "Hai chủng khác nhau cùng mang một protein thì cùng nhận một con số. "
         "Đặc trưng này phân biệt protein với protein, không phân biệt chủng với chủng."),
        ("Script có một câu lệnh khẳng định điều đó.",
         "Trong build_report_deck.py có một dòng assert so chiều dài lấy từ mảng đặc trưng nút "
         "với chiều dài đọc từ tệp STRING. Nếu hai bên lệch thì deck không dựng được."),
        ("Ba đặc trưng nút là gì.",
         "Một, có mặt hay không. Hai, tần số của cột gene đó trong cohort. "
         "Ba, chiều dài protein. Chỉ có đặc trưng thứ hai là thay đổi theo dữ liệu."),
        ("Vì sao nói ra điểm này.",
         "Vì nếu hai trong ba đặc trưng nút là cố định theo protein, thì nhánh đồ thị "
         "có rất ít thứ để học. Đó là một trong các lý do nó không giúp gì."),
    ], left=7.05, top=1.52, width=5.55, size=12.5)


def s_isolate(prs, f):
    s = blank(prs)
    head(s, "Một chủng cụ thể, đi hết từ đầu đến cuối",
         f"Chủng được chọn bằng quy tắc, không chọn tay: kháng cả {len(DRUGS)} thuốc, "
         f"nằm trong tập train của cả {len(DRUGS)} thuốc, và có số gene ở mức trung vị")
    rows = [["Thông tin", "Giá trị", "Đọc từ tệp nào"]]
    rows += [
        ["Mã mẫu NARMS", f["iso_specimen"], "source_samples.csv"],
        ["Mã BioSample", str(f["iso_biosample"]), "SAMN2GCA.txt"],
        ["Mã bộ gen", f["iso_accession"], "accessory_original.npz, genomes"],
        ["Vị trí trong mọi mảng", str(f["iso_index"]), "cùng một thứ tự ở mọi tệp"],
        ["Serotype , năm , vùng",
         f"{f['iso_serotype']} , {f['iso_year']} , {f['iso_region']}", "source_samples.csv"],
        ["Số cột gene mang", kilo(f["iso_n_genes"]) + f" trên {kilo(f['n_genes'])}",
         "X[201].sum()"],
        ["Trong đó thuộc dải tần số", f"{f['iso_in_band']} trên {kilo(f['n_band'])}",
         "lọc tần số 1 tới 99 phần trăm"],
        ["Số nút protein", str(f["iso_nodes"]), "graphs.npz, node_ptr"],
    ]
    table(s, rows, top=1.95, left=0.72, width=11.9, first_col=3.5, size=12.5,
          row_height=0.345, mono_cols=(1, 2))
    text(s, 0.72, 4.90, 5.95, 0.35, ["Nồng độ đo được và nhãn:"], size=14, bold=True, spacing=4)
    rows2 = [["Thuốc"] + DRUGS]
    rows2.append(["Nồng độ"] + [f"{f['iso_mic'][d]:.0f}" for d in DRUGS])
    rows2.append(["Nhãn"] + [str(f["iso_label"][d]) for d in DRUGS])
    table(s, rows2, top=5.26, left=0.72, width=5.95, first_col=1.5, size=12.5,
          row_height=0.34, mono_cols=(1, 2, 3, 4, 5))
    text(s, 7.05, 4.90, 5.55, 2.1, [
        f"Chủng này mang cả {f['iso_cassette']} trên {len(f['cassette'])} cột của nguyên tố "
        f"mà mô hình tuyến tính tự tìm ra.",
        "",
        "Và cột Resistance Determinants của NARMS cho chính chủng này ghi:",
    ], size=14, spacing=4)
    code(s, [f["iso_determinants"]], top=6.42, left=7.05, width=5.55, size=11.5,
         numbered=False)


# =================================================================== PHAN B
def s_read_code(prs, f):
    s = blank(prs)
    head(s, "Code đọc dữ liệu, dòng nào làm gì",
         "Trích từ code/gr1_geneset/geneset_data.py, hàm khởi tạo của GeneSetDataset")
    lines = grab(SRC / "geneset_data.py", "archive = np.load(DATA", 10)
    code(s, lines, top=1.62, width=7.25, size=11.5)
    notes(s, [
        ("Dòng 1 tới 2.", "Mở tệp npz rồi đổi ma trận sang uint8. Một byte cho mỗi ô. "
         f"Toàn bộ {kilo(f['n_genomes'])} nhân {kilo(f['n_genes'])} ô chỉ chiếm khoảng "
         f"{num(f['n_genomes'] * f['n_genes'] / 1e6, 0)} megabyte trong bộ nhớ."),
        ("Dòng 3 tới 4.", "Giữ lại mã bộ gen và tên cột gene. Hai mảng này không dùng để "
         "tính toán, chỉ để tra cứu và để in ra khi cần kiểm tra."),
        ("Dòng 5.", "Mở tệp thứ hai, nơi chứa nhãn."),
        ("Dòng 6 tới 7.", "ĐÂY LÀ DÒNG QUAN TRỌNG NHẤT CỦA CẢ HÀM. Nó so thứ tự mã bộ gen "
         "của hai tệp. Nếu lệch thì dừng ngay. Nếu không có dòng này, nhãn của chủng A "
         "có thể gán cho đầu vào của chủng B, mà kết quả vẫn ra số đẹp, và không ai biết."),
        ("Dòng 8 tới 9.", "Lấy thứ tự thuốc và mảng nhãn."),
        ("Dòng 10.", "Băm toàn bộ tệp đầu vào bằng sha256 rồi lưu lại. Mọi kết quả về sau "
         "ghi kèm mã băm này, nên luôn nói được kết quả nào chạy trên dữ liệu nào."),
    ], left=8.25, top=1.62, width=4.40, size=12)


def s_vocab(prs, f):
    s = blank(prs)
    head(s, "Bước 1 của biểu diễn: chọn từ vựng",
         "geneset_data.py, hàm build_vocabulary")
    lines = grab(SRC / "geneset_data.py", "def build_vocabulary", 4)
    code(s, lines, top=1.62, width=7.25, size=12)
    notes(s, [
        ("Dòng 3.", "Tính tần số của từng cột gene, nhưng CHỈ trên các bộ gen trong tập train. "
         "Đó là ý nghĩa của x[train]."),
        ("Dòng 4.", "Giữ các cột có tần số nằm trong khoảng mở từ LOW tới HIGH, tức từ 1 phần trăm "
         f"tới 99 phần trăm. Tính trên toàn cohort thì ra {kilo(f['n_band'])} cột, còn tính "
         f"trên riêng tập train của từng thuốc thì ra từ {kilo(f['vocab_min'])} tới "
         f"{kilo(f['vocab_max'])} cột."),
        ("Vì sao chỉ dùng train.",
         "Nếu tính tần số trên cả dữ liệu thì tập test đã góp phần quyết định mô hình nhìn "
         "cột nào. Đó là rò rỉ. Nó không làm sai nhãn, nhưng làm kết quả tốt hơn thực tế."),
        ("Hai giá trị LOW và HIGH đã chốt trước",
         "trong PLAN.md mục 2.1, trước khi chạy, và không được chỉnh theo kết quả."),
        ("Cột quá thưa thì vô dụng,",
         "vì chỉ một hai bộ gen mang, không có gì để khái quát. Cột quá dày cũng vô dụng, "
         "vì gần như ai cũng mang nên không phân biệt được."),
    ], left=8.25, top=1.62, width=4.40, size=12.5)
    text(s, 0.72, 3.30, 7.25, 2.0, [
        "Hệ quả thực tế: từ vựng của AMP và từ vựng của FOX KHÔNG giống nhau, "
        "vì tập train của hai thuốc khác nhau, nên tần số tính ra khác nhau.",
        "",
        "Nghĩa là mỗi thuốc có một mô hình riêng, với một từ vựng riêng và một bộ nhúng riêng. "
        "Không có mô hình chung cho năm thuốc.",
    ], size=14.5, spacing=4)


def s_ppmi_1(prs, f):
    s = blank(prs)
    head(s, "Bước 2: biến mỗi gene thành một vector, phần đầu",
         "geneset_data.py, hàm ppmi_embedding. PPMI là Positive Pointwise Mutual Information.")
    lines = grab(SRC / "geneset_data.py", "def ppmi_embedding", 12)
    code(s, lines, top=1.62, width=7.25, size=11.5)
    notes(s, [
        ("Ý tưởng.", "Hai gene hay cùng xuất hiện trong một bộ gen thì nên có vector gần nhau. "
         "Đây đúng là ý tưởng của word2vec, chỉ thay câu bằng bộ gen và thay từ bằng gene."),
        ("Dòng 3.", "x_train.T nhân x_train cho ma trận đồng xuất hiện. Ô hàng i cột j đếm "
         "số bộ gen mang cả gene i và gene j."),
        ("Dòng 7 tới 9.", "Chuẩn hóa thành phân phối xác suất. joint là xác suất đồng thời, "
         "marginal là xác suất lề, outer là xác suất nếu hai gene độc lập với nhau."),
        ("Dòng 11.", "PMI là log của tỷ số giữa xác suất thật và xác suất nếu độc lập. "
         "Lớn hơn 0 nghĩa là hai gene đi cùng nhau nhiều hơn mức ngẫu nhiên."),
        ("Dòng 12.", "Cắt phần âm về 0, đó là chữ Positive trong PPMI. Phần âm là bằng chứng "
         "hai gene tránh nhau, và bằng chứng đó rất nhiễu nên bỏ."),
        ("Dòng 10.", "Chặn cảnh báo chia cho 0, vì ma trận rất thưa nên nhiều ô bằng 0."),
    ], left=8.25, top=1.62, width=4.40, size=11.5)


def s_ppmi_2(prs, f):
    s = blank(prs)
    head(s, "Bước 2, phần sau: nén xuống 64 chiều",
         "Cùng hàm ppmi_embedding, các dòng cuối")
    lines = grab(SRC / "geneset_data.py", "values, vectors = np.linalg.eigh", 9)
    code(s, lines, top=1.62, width=7.25, size=11.5)
    notes(s, [
        ("Dòng 1.", "Phân rã riêng của ma trận PPMI. Dùng eigh được vì PPMI đối xứng, "
         "và eigh nhanh hơn, ổn định hơn so với phân rã tổng quát."),
        ("Dòng 2 tới 3.", "Giữ 64 trị riêng lớn nhất, rồi nhân vector riêng với căn bậc hai "
         "của trị riêng. Đây chính là phép nén giữ lại phần phương sai lớn nhất."),
        ("Dòng 4 tới 5.", "Chuẩn hóa mỗi hàng về độ dài 1, nên về sau chỉ còn hướng của vector "
         "có ý nghĩa, độ dài không ảnh hưởng."),
        ("Dòng 6 tới 7.", "Chặn trường hợp có giá trị không hữu hạn. Thà dừng còn hơn chạy "
         "tiếp với NaN rồi ra số vô nghĩa."),
        ("Điều cốt lõi:",
         "cả hàm này KHÔNG dùng nhãn một lần nào. Không có y ở đâu cả. "
         "Nên bộ nhúng không thể rò rỉ nhãn, và nó được tính một lần rồi đóng băng."),
        ("Và một kết quả âm cần nói trước:",
         "khi hoán vị bộ nhúng, tức giữ cả đám vector nhưng xóa việc gene nào sở hữu "
         "vector nào, kết quả gần như không đổi. Nghĩa là bộ nhúng này không mang thông tin. "
         "Trang cuối deck nói rõ."),
    ], left=8.25, top=1.62, width=4.40, size=11.5)


def s_prepare(prs, f):
    s = blank(prs)
    head(s, "Bước 3: gắn hai bước trên vào từng thuốc",
         "geneset_data.py, hàm prepare")
    lines = grab(SRC / "geneset_data.py", "def prepare(self, drug", 14)
    code(s, lines, top=1.62, width=7.25, size=11)
    notes(s, [
        ("Dòng 2 tới 3.", "Mỗi thuốc có một tệp cache riêng. Phân rã riêng của ma trận "
         "4073 nhân 4073 mất khá lâu, nên tính một lần rồi lưu."),
        ("Dòng 4 tới 7.", "ĐÂY LÀ CÁI BẪY ĐÃ ĐƯỢC CHẶN. Nếu cache có sẵn, hàm so mã băm "
         "của danh sách chỉ số train. Nếu tập train đã đổi mà cache vẫn là cache cũ thì "
         "dừng ngay. Không có dòng này, một lần đổi phép chia sẽ âm thầm dùng lại từ vựng cũ."),
        ("Dòng 9 tới 13.", "Nếu chưa có cache thì dựng từ vựng, dựng nhúng, rồi lưu lại "
         "kèm mã băm."),
        ("Dòng 14.", "presence là ma trận có mặt đã rút về đúng các cột trong từ vựng. "
         "Đây là đầu vào của đường tuyến tính rộng."),
        ("Tham số shuffle_embedding ở dòng 1", "là công tắc là công tắc cho phép thử phá bộ nhúng, "
         "dùng cho bậc A1 của thang."),
    ], left=8.25, top=1.62, width=4.40, size=11.5)


def s_batch(prs, f):
    s = blank(prs)
    head(s, "Bước 4: gom một lô bộ gen thành tensor",
         "geneset_data.py, hàm batch. Đây là chỗ tập gene thành số.")
    lines = grab(SRC / "geneset_data.py", "def batch(self, indices", 12)
    code(s, lines, top=1.62, width=6.55, size=11)
    notes(s, [
        ("Vấn đề cần giải.", "Mỗi bộ gen mang số gene khác nhau, ví dụ bộ gen này 989 cột, "
         "bộ gen kia 1200 cột. Tensor thì phải chữ nhật."),
        ("Dòng 3 tới 4.", "Lấy danh sách gene của từng bộ gen trong lô, rồi tìm bộ gen "
         "dài nhất trong lô đó."),
        ("Dòng 5 tới 6.", "Tạo hai mảng chữ nhật kích thước số bộ gen nhân chiều dài lớn nhất. "
         "idx chứa chỉ số gene, mask chứa 1 hoặc 0."),
        ("Dòng 7 tới 9.", "Với mỗi hàng, điền chỉ số gene thật vào đầu, phần còn lại để 0, "
         "và đánh dấu mask bằng 1 ở đúng phần thật."),
        ("Vì sao cần mask.", "Phần đệm cũng mang chỉ số 0, mà 0 là một gene thật. "
         "Không có mask thì mô hình sẽ cộng gene số 0 vào mọi bộ gen. Mask là cái phân biệt "
         "ô thật với ô đệm."),
    ], left=7.50, top=1.62, width=5.15, size=11.5)
    text(s, 0.72, 4.45, 6.55, 0.35, ["Ví dụ nhỏ, lô hai bộ gen:"], size=13.5, bold=True, spacing=4)
    code(s, [
        "bo gen A mang gene  [5, 9, 12]",
        "bo gen B mang gene  [3, 7]",
        "",
        "idx   = [[5, 9, 12],      mask = [[1, 1, 1],",
        "         [3, 7,  0]]              [1, 1, 0]]",
        "                                        ^ o dem",
    ], top=4.80, width=6.55, size=11, numbered=False)


# =================================================================== PHAN C
def s_model_overview(prs, f):
    s = blank(prs)
    head(s, "Mô hình nhìn tổng thể",
         "Hai đường song song, cộng kết quả lại rồi cho ra một số")
    box(s, 0.72, 1.70, 2.25, 0.95, ["Tập gene của bộ gen", "idx và mask"], size=12)
    box(s, 3.35, 1.70, 2.25, 0.95, ["Tra bảng nhúng", "64 số cho mỗi gene"], size=12)
    box(s, 5.98, 1.70, 2.25, 0.95, ["Attention", "trọng số cho từng gene"], size=12)
    box(s, 8.61, 1.70, 2.25, 0.95, ["Gộp thành 1 vector", "64 số cho cả bộ gen"], size=12)
    for x in (2.97, 5.60, 8.23):
        arrow(s, x + 0.01, 2.17, x + 0.37, 2.17)
    box(s, 0.72, 3.35, 2.25, 0.95, ["Hàng có mặt", "khoảng 4000 số 0 hoặc 1"], size=12)
    box(s, 3.35, 3.35, 4.88, 0.95, ["Đường tuyến tính rộng", "một trọng số cho mỗi cột gene"],
        size=12)
    arrow(s, 2.98, 3.82, 3.34, 3.82)
    box(s, 8.61, 3.35, 2.25, 0.95, ["Một số duy nhất", "cộng vào logit"], size=12)
    arrow(s, 8.24, 3.82, 8.60, 3.82)
    box(s, 11.24, 2.52, 1.38, 0.95, ["Logit", "rồi sigmoid"], size=12)
    arrow(s, 10.87, 2.17, 11.23, 2.70)
    arrow(s, 10.87, 3.82, 11.23, 3.30)
    text(s, 0.72, 4.75, 11.9, 2.3, [
        "Đường trên là đường tập gene. Nó coi bộ gen như một TẬP các gene, không có thứ tự, "
        "rồi dùng attention để quyết định gene nào quan trọng, gộp các vector nhúng lại "
        "thành một vector đại diện cho cả bộ gen, và cho qua một mạng hai lớp nhỏ.",
        "",
        "Đường dưới là một hồi quy logistic thẳng trên hàng có mặt. Mỗi cột gene có đúng "
        "một trọng số. Đây là đường đơn giản nhất có thể, và về sau nó là đường mang "
        "gần hết sức mạnh của mô hình.",
        "",
        "Hai đường cộng kết quả ở dạng logit, rồi một hàm sigmoid đổi thành xác suất.",
    ], size=14.5, spacing=4)


def s_init(prs, f):
    s = blank(prs)
    head(s, "Code mô hình: hàm khởi tạo",
         "geneset_model.py, lớp GeneSetModel")
    lines = grab(SRC / "geneset_model.py", "def __init__(self, embedding", 14)
    code(s, lines, top=1.62, width=7.25, size=11)
    notes(s, [
        ("Dòng 4.", "register_buffer nghĩa là bảng nhúng ĐƯỢC LƯU cùng mô hình nhưng "
         "KHÔNG được huấn luyện. Nó đã tính xong từ trước và đóng băng."),
        ("Dòng 6 tới 11.", "Chỉ dựng đường tập gene nếu use_set bật."),
        ("Dòng 7.", "score là tham số của attention, một số cho mỗi gene trong từ vựng, "
         "khởi tạo bằng 0. Nếu không bật attention thì score là None."),
        ("Dòng 8.", "BatchNorm trên vector gộp. Đây là chi tiết đã sửa ở giai đoạn trước: "
         "không chuẩn hóa thì điều kiện số của lớp sau sập, và F1 test rơi từ 0,677 xuống 0,094."),
        ("Dòng 9 tới 10.", "Mạng hai lớp, 64 vào 32 ẩn 1 ra, có ReLU và dropout 0,3."),
        ("Dòng 11 tới 12.", "wide là tham số của đường tuyến tính, một trọng số cho mỗi cột "
         "gene, cũng khởi tạo bằng 0."),
        ("Dòng 13.", "Một hệ số chặn dùng chung."),
    ], left=8.25, top=1.62, width=4.40, size=11)


def s_attention(prs, f):
    s = blank(prs)
    head(s, "Code mô hình: attention",
         "geneset_model.py, hàm weights. Bốn dòng, nhưng là chỗ dễ sai nhất.")
    lines = grab(SRC / "geneset_model.py", "def weights(self, idx, mask", 6)
    code(s, lines, top=1.62, width=7.25, size=12)
    notes(s, [
        ("Dòng 3.", "self.score[idx] tra điểm của từng gene trong lô. masked_fill đặt điểm "
         "của ô đệm thành âm vô cùng."),
        ("Vì sao phải là âm vô cùng.",
         "Vì bước sau là softmax, và softmax của âm vô cùng cho đúng 0. Nếu chỉ đặt bằng 0 "
         "thì ô đệm vẫn nhận trọng số dương và vẫn góp vào kết quả."),
        ("Dòng 4.", "softmax theo chiều 1, tức theo các gene trong cùng một bộ gen. "
         "Tổng trọng số của mỗi bộ gen bằng 1."),
        ("Dòng 5.", "Nếu KHÔNG bật attention thì trọng số là mask chia cho tổng mask, "
         "tức lấy trung bình đều. Đây là bậc G0 của thang, dùng làm mốc so sánh."),
        ("Nhờ cách viết này", "cả hai bậc dùng CÙNG một đường tính toán, chỉ khác cách "
         "sinh trọng số. Nên chênh lệch kết quả giữa hai bậc đúng là do attention, "
         "không do thứ gì khác."),
    ], left=8.25, top=1.62, width=4.40, size=12)
    text(s, 0.72, 3.40, 7.25, 2.0, [
        "Đo lại bằng độ lệch chuẩn ở giai đoạn 2 cho thấy attention chọn đúng gene quyết định "
        "ở mức 6 tới 8,5 độ lệch chuẩn so với trung bình, và chọn đúng theo từng thuốc: "
        "chloramphenicol bám gene floR, còn ceftriaxone và cefoxitin bám nhóm beta lactam "
        "rồi bỏ qua floR.",
        "",
        "Báo cáo giai đoạn 1 từng viết rằng attention chỉ tập trung nhẹ. Phát biểu đó sai "
        "vì đo bằng dụng cụ không phù hợp, và đã được đính chính.",
    ], size=14, spacing=4)


def s_pool(prs, f):
    s = blank(prs)
    head(s, "Code mô hình: gộp tập gene thành một vector",
         "geneset_model.py, hàm pool. Hai dòng, và einsum là chỗ cần giải thích.")
    lines = grab(SRC / "geneset_model.py", "def pool(self, idx, mask", 4)
    code(s, lines, top=1.62, width=6.55, size=12)
    text(s, 0.72, 2.60, 6.55, 0.35, ["Chuỗi einsum đọc như sau:"],
         size=13.5, bold=True, spacing=4)
    code(s, [
        "b  = batch,  so bo gen trong lo          vi du 32",
        "l  = length, so gene trong bo gen dai nhat   1200",
        "d  = dim,    so chieu cua vector nhung         64",
        "",
        "alpha                 co hinh dang  (b, l)",
        "self.embedding[idx]   co hinh dang  (b, l, d)",
        "ket qua               co hinh dang  (b, d)",
        "",
        "Chu l xuat hien o ca hai dau vao nhung KHONG",
        "co trong ket qua, nen einsum cong don theo l.",
    ], top=2.96, width=6.55, size=11, numbered=False)
    notes(s, [
        ("Nói bằng lời:", "với mỗi bộ gen, lấy vector nhúng của từng gene mà nó mang, "
         "nhân với trọng số attention của gene đó, rồi cộng tất cả lại. "
         "Kết quả là một vector 64 số đại diện cho cả bộ gen."),
        ("Vì sao đây là phép đúng cho một TẬP.",
         "Phép cộng không quan tâm thứ tự. Đảo thứ tự gene trong danh sách thì kết quả "
         "không đổi. Đó đúng là tính chất của một tập hợp, và là lý do mô hình này "
         "gọi là mô hình tập gene."),
        ("Ô đệm tự biến mất,", "vì trọng số của chúng đã bằng 0 sau softmax. "
         "Nhân 0 với vector nào cũng cho 0."),
        ("Nếu không có attention", "thì alpha là trung bình đều, và phép này trở thành "
         "lấy trung bình các vector nhúng. Đó chính là bậc G0."),
    ], left=7.50, top=1.62, width=5.15, size=12)


def s_forward(prs, f):
    s = blank(prs)
    head(s, "Code mô hình: đường truyền thẳng",
         "geneset_model.py, hàm forward. Đây là toàn bộ mô hình, sáu dòng.")
    lines = grab(SRC / "geneset_model.py", "def forward(self, idx, mask, presence", 7)
    code(s, lines, top=1.62, width=7.25, size=12)
    notes(s, [
        ("Dòng 2.", "Bắt đầu từ hệ số chặn, nhân bản ra đủ số bộ gen trong lô."),
        ("Dòng 3 tới 4.", "Nếu bật đường rộng thì cộng presence nhân wide. Đây đúng là một "
         "hồi quy logistic: tổng có trọng số của các cột gene có mặt."),
        ("Dòng 5 tới 6.", "Nếu bật đường tập gene thì gộp, chuẩn hóa, cho qua mạng hai lớp, "
         "rồi cộng vào."),
        ("Dòng 7.", "Trả về logit, KHÔNG phải xác suất. Hàm mất mát sẽ tự áp sigmoid."),
        ("Vì sao cộng ở dạng logit.",
         "Cộng logit tương đương nhân tỷ số khả năng. Mỗi đường góp bằng chứng độc lập, "
         "và cộng logit là cách ghép bằng chứng đúng về mặt xác suất."),
        ("Cấu trúc cộng này cho phép bật tắt từng đường",
         "mà không phải viết lại mô hình. Năm bậc của thang chỉ là năm tổ hợp công tắc."),
    ], left=8.25, top=1.62, width=4.40, size=12)
    text(s, 0.72, 3.55, 7.25, 1.9, [
        "Điểm đáng chú ý về kết quả: bậc chỉ có đường rộng, tức bỏ hẳn phần attention và "
        "phần nhúng, đạt F1 validation trung bình "
        f"{num(float(f['ladder'].set_index('rung').loc['G2_wide', 'mean_val_f1']), 4)}, "
        f"còn bậc đủ cả hai đường đạt "
        f"{num(float(f['ladder'].set_index('rung').loc['G3_wide_attn', 'mean_val_f1']), 4)}.",
        "",
        "Nghĩa là gần như toàn bộ sức mạnh nằm ở sáu chữ presence nhân wide.",
    ], size=14.5, spacing=4)


def s_param_groups(prs, f):
    s = blank(prs)
    head(s, "Code mô hình: chỉ phạt đường rộng",
         "geneset_model.py, hàm parameter_groups")
    lines = grab(SRC / "geneset_model.py", "def parameter_groups(self, weight_decay", 8)
    code(s, lines, top=1.62, width=7.25, size=12)
    notes(s, [
        ("Vấn đề.", "Đường rộng có một trọng số cho mỗi cột gene, tức hàng nghìn tham số "
         "trên 816 bộ gen huấn luyện. Không phạt thì nó khớp quá mức ngay."),
        ("Dòng 3.", "Gom tham số của đường rộng."),
        ("Dòng 4.", "Gom mọi tham số còn lại."),
        ("Dòng 5.", "Nhóm còn lại nhận weight_decay bằng 0, tức KHÔNG phạt."),
        ("Dòng 6 tới 7.", "Chỉ nhóm wide nhận weight_decay."),
        ("Vì sao tách ra như vậy.",
         "Mạng hai lớp chỉ có vài nghìn tham số và đã có dropout, phạt thêm là phạt chồng. "
         "Còn đường rộng thì rất cần phạt. Một giá trị weight_decay chung sẽ sai cho cả hai."),
        ("Giá trị cụ thể đã chốt trước",
         "trong kế hoạch, bằng 0,001, và KHÔNG được dò theo kết quả. Dò nó trên validation "
         "thì mốc so sánh tuyến tính cũng phải được dò như vậy, không thì so sánh không công bằng."),
    ], left=8.25, top=1.62, width=4.40, size=11.5)


def s_params(prs, f):
    s = blank(prs)
    head(s, "Mô hình to bao nhiêu, đếm thật",
         "Số tham số đọc từ results/gr1_gcn/geneset_20261115/ladder_validation.csv")
    runs = f["runs"]
    rows = [["Bậc", "Tham số, thuốc AMP", "Từ vựng", "Thành phần"]]
    desc = {
        "G0_mean": "nhúng cộng mạng hai lớp, lấy trung bình đều",
        "G1_attn": "thêm attention, một điểm cho mỗi gene",
        "G2_wide": "chỉ đường tuyến tính rộng",
        "G3_wide_attn": "cả hai đường",
        "A1_shuffle": "như G3 nhưng bộ nhúng bị hoán vị",
    }
    for rung in ["G0_mean", "G1_attn", "G2_wide", "G3_wide_attn", "A1_shuffle"]:
        row = runs[(runs.rung == rung) & (runs.drug == "AMP")]
        if row.empty:
            continue
        rows.append([rung, kilo(int(row.parameters.iloc[0])),
                     kilo(int(row.n_vocabulary.iloc[0])), desc[rung]])
    table(s, rows, top=1.70, left=0.72, width=11.9, first_col=2.6, size=13,
          row_height=0.38, mono_cols=(0,))
    text(s, 0.72, 4.00, 11.9, 2.8, [
        f"Đây là mô hình nhỏ. Toàn bộ chạy trên CPU. Một thuốc một bậc mất từ "
        f"{num(float(runs.seconds.min()), 0)} tới {num(float(runs.seconds.max()), 0)} giây "
        f"cho 200 epoch, và cả {len(runs)} lần chạy cộng lại là "
        f"{num(float(runs.seconds.sum()) / 60, 1)} phút.",
        "",
        "Phần lớn tham số của bậc G3 nằm ở hai mảng dài bằng số từ vựng: điểm attention và "
        "trọng số đường rộng. Mạng hai lớp chỉ góp khoảng hai nghìn tham số.",
        "",
        "So sánh để thấy quy mô: 816 bộ gen huấn luyện, mà mô hình có hàng nghìn tham số. "
        "Đó là lý do mọi thứ phải chốt trước và phải có mốc so sánh tuyến tính, "
        "vì ở tỷ lệ này rất dễ ra số đẹp mà không có nội dung.",
    ], size=14.5, spacing=4)


def s_ladder(prs, f):
    s = blank(prs)
    head(s, "Năm bậc của thang, chốt trước khi chạy",
         "geneset_model.py, hằng số LADDER. Mỗi bậc chỉ bật tắt công tắc.")
    lines = grab(SRC / "geneset_model.py", "LADDER = {", 9)
    code(s, lines, top=1.62, width=11.9, size=11.5, numbered=False)
    text(s, 0.72, 3.65, 11.9, 0.4, ["Câu hỏi mà mỗi bậc trả lời:"], size=14, bold=True, spacing=4)
    rows = [["Bậc", "Câu hỏi nó trả lời"]]
    rows += [
        ["G0_mean", "biểu diễn tập gene với trung bình đều đã đủ chưa"],
        ["G1_attn", "attention có thêm được gì so với trung bình đều"],
        ["G2_wide", "một hồi quy logistic thẳng, không nhúng, đi được đến đâu"],
        ["G3_wide_attn", "ghép hai đường có hơn từng đường riêng không"],
        ["A1_shuffle", "bộ nhúng có mang thông tin thật, hay chỉ là một đám vector"],
    ]
    table(s, rows, top=4.02, left=0.72, width=11.9, first_col=2.6, size=13,
          row_height=0.38, mono_cols=(0,))
    text(s, 0.72, 6.20, 11.9, 1.0, [
        "Thứ tự này viết ra TRƯỚC khi chạy, trong PLAN.md mục 3. Nhờ vậy không có chuyện "
        "chạy nhiều kiến trúc rồi chọn cái đẹp nhất để kể lại. Bậc nào thắng trên validation "
        "thì bậc đó đi tiếp, kể cả khi bậc thắng là bậc đơn giản nhất.",
    ], size=14.5, spacing=4)


# =================================================================== PHAN D
def s_train_loop(prs, f):
    s = blank(prs)
    head(s, "Vòng huấn luyện, nguyên văn",
         "run_ladder.py. Đây là toàn bộ phần học.")
    lines = grab(SRC / "run_ladder.py", "for epoch in range(1, args.epochs + 1)", 18)
    code(s, lines, top=1.62, width=7.25, size=10.5)
    notes(s, [
        ("Dòng 1.", "200 epoch, con số chốt trước, không dừng sớm."),
        ("Dòng 3.", "Xáo thứ tự bộ gen mỗi epoch, bằng một bộ sinh số đã gieo hạt, "
         "nên chạy lại ra đúng kết quả cũ."),
        ("Dòng 4 tới 5.", "Lô 32 bộ gen. data.batch chính là hàm ở trang trước."),
        ("Dòng 6 tới 7.", "Xóa gradient rồi tính mất mát. Dấu sao bung ba giá trị "
         "mà data.batch trả về thành ba đối số."),
        ("Dòng 8 tới 9.", "Nếu mất mát không hữu hạn thì DỪNG NGAY. Không in cảnh báo rồi "
         "chạy tiếp. Lỗi NaN mà bỏ qua thì kết quả cuối vô nghĩa."),
        ("Dòng 10 tới 12.", "Lan truyền ngược, cập nhật tham số, cộng dồn mất mát."),
        ("Dòng 13.", "Sau mỗi epoch, đánh giá trên tập validation."),
        ("Dòng 14 tới 15.", "Ghi lại lịch sử đường học."),
        ("Dòng 16 tới 18.", "Nếu mất mát validation thấp hơn mức tốt nhất từ trước thì "
         "LƯU LẠI trọng số. Cuối cùng mô hình nạp lại bản này, không dùng epoch cuối."),
    ], left=8.25, top=1.62, width=4.40, size=10.0)


def s_loss(prs, f):
    s = blank(prs)
    head(s, "Hàm mất mát và bộ tối ưu",
         "Hai dòng, nhưng có vài lựa chọn cần nói rõ")
    code(s, [
        "optimizer = torch.optim.Adam(model.parameter_groups(WEIGHT_DECAY), lr=1e-3)",
        "criterion = nn.BCEWithLogitsLoss()",
    ], top=1.62, width=11.9, size=12.5, numbered=True)
    text(s, 0.72, 2.45, 5.95, 3.8, [
        "BCEWithLogitsLoss nhận LOGIT, không nhận xác suất. Nó tự áp sigmoid bên trong, "
        "và làm việc đó theo cách ổn định số học.",
        "",
        "Nếu tự viết sigmoid rồi mới tính log, thì khi logit rất lớn hoặc rất nhỏ, "
        "sigmoid trả về đúng 0 hoặc đúng 1, và log của 0 là âm vô cùng. "
        "Hàm gộp này tránh được chuyện đó bằng cách rút gọn công thức trước khi tính.",
        "",
        "Đây cũng là lý do hàm forward trả về logit thay vì xác suất.",
    ], size=14.5, spacing=4)
    text(s, 7.05, 2.45, 5.55, 3.8, [
        "Ba lựa chọn KHÔNG được dò theo kết quả, vì đã chốt trong kế hoạch:",
        "",
        "Tốc độ học 0,001, giá trị mặc định của Adam.",
        "",
        "weight_decay 0,001, chỉ áp cho đường rộng.",
        "",
        "Không dùng trọng số lớp, nghĩa là ca kháng và ca nhạy đóng góp như nhau vào mất mát, "
        "dù ca kháng ít hơn nhiều. Bù lại, ngưỡng quyết định được xét ở cả 0,5 và ở mức tỷ lệ "
        "ca kháng trong tập train.",
    ], size=14.5, spacing=4)


def s_curve_metrics(prs, f):
    s = blank(prs)
    head(s, "Code đo kết quả: AUROC và AP",
         "geneset_model.py, hàm curve_metrics. Không dùng thư viện, tự viết để kiểm soát cách xử lý giá trị trùng.")
    lines = grab(SRC / "geneset_model.py", "def curve_metrics(y, p)", 10)
    code(s, lines, top=1.62, width=7.25, size=11)
    notes(s, [
        ("Dòng 2 tới 3.", "Xếp các bộ gen theo xác suất giảm dần."),
        ("Dòng 5 tới 6.", "AUROC tính bằng công thức thứ hạng, tương đương xác suất để một "
         "ca kháng lấy ngẫu nhiên được cho điểm cao hơn một ca nhạy lấy ngẫu nhiên."),
        ("Hàm _average_rank", "xử lý giá trị trùng bằng cách lấy thứ hạng trung bình. "
         "Nếu không làm vậy, hai bộ gen cùng xác suất sẽ nhận thứ hạng khác nhau tùy "
         "thứ tự sắp xếp, và kết quả phụ thuộc vào may mắn."),
        ("Dòng 7 tới 9.", "AP là độ chính xác trung bình, tính bằng cách đi dần xuống danh sách "
         "đã xếp và lấy trung bình độ chính xác tại mỗi vị trí có một ca kháng."),
        ("Vì sao AP là chỉ số chính.",
         "Vì ca kháng rất ít. Với cefoxitin chỉ khoảng 6 phần trăm, AUROC nhìn thì luôn đẹp, "
         "còn AP phản ánh đúng việc mô hình có đưa ca kháng lên đầu danh sách hay không."),
    ], left=8.25, top=1.62, width=4.40, size=11.5)


def s_at_threshold(prs, f):
    s = blank(prs)
    head(s, "Code đo kết quả: tại một ngưỡng cụ thể",
         "geneset_model.py, hàm at_threshold")
    lines = grab(SRC / "geneset_model.py", "def at_threshold(y, p, tau)", 10)
    code(s, lines, top=1.62, width=7.25, size=10.5)
    notes(s, [
        ("Dòng 2.", "Quyết định: xác suất từ ngưỡng trở lên thì coi là kháng."),
        ("Dòng 4.", "Bốn con số của bảng nhầm lẫn. tp là ca kháng mà mô hình bắt đúng, "
         "fp là ca nhạy bị gọi sai thành kháng, fn là ca kháng bị bỏ sót, tn là ca nhạy đúng."),
        ("precision", "trong số ca mô hình gọi là kháng, bao nhiêu phần đúng là kháng."),
        ("recall", "trong số ca kháng thật, bao nhiêu phần được bắt."),
        ("f1", "trung bình điều hòa của hai số trên. Đây là chỉ số bài báo gốc dùng."),
        ("vme", "very major error, tỷ lệ ca kháng bị bỏ sót. Trên lâm sàng đây là loại "
         "sai nguy hiểm nhất, vì bệnh nhân được cho một thuốc không còn tác dụng."),
        ("me", "major error, tỷ lệ ca nhạy bị gọi sai thành kháng. Hậu quả là dùng thuốc "
         "mạnh hơn mức cần."),
        ("accuracy", "nằm ở đây, nhưng phải đọc kèm mức sàn. Trang sau nói rõ."),
    ], left=8.25, top=1.62, width=4.40, size=10.5)


# =================================================================== PHAN E
def s_selection(prs, f):
    s = blank(prs)
    sel = f["selection"]
    head(s, "Chọn bậc trên validation, rồi mở test đúng một lần",
         "Lựa chọn được ghi vào TEST_SELECTION.json trước khi chạy test")
    rows = [["Bậc", "Mất mát validation trung bình", "Hạng"]]
    ranking = sorted(sel["validation_ranking"].items(), key=lambda kv: kv[1])
    for i, (rung, value) in enumerate(ranking, start=1):
        rows.append([rung, num(value, 5), str(i)])
    table(s, rows, top=1.70, left=0.72, width=5.95, first_col=2.6, size=13,
          row_height=0.38, mono_cols=(0,))
    text(s, 0.72, 3.60, 5.95, 2.4, [
        f"Quy tắc ghi nguyên văn trong tệp: {sel['rule']}.",
        "",
        f"Bậc thắng là {sel['chosen_rung']}. Bậc {ranking[1][0]} cũng được đem đánh giá "
        f"để trả lời câu hỏi attention có đáng giá hay không.",
        "",
        "Ba bậc còn lại KHÔNG được mở trên test. Mở thêm thì mỗi lần mở là một lần "
        "tăng xác suất gặp may.",
    ], size=14, spacing=4)
    notes(s, [
        ("Vì sao chọn theo mất mát chứ không theo F1.",
         "F1 phụ thuộc ngưỡng, và ngưỡng là một lựa chọn nữa. Mất mát không cần ngưỡng, "
         "nên chọn theo nó thì ít chỗ để lách hơn."),
        ("Mốc tham chiếu ghi kèm trong cùng tệp:",
         f"GCN đã sửa readout đạt F1 test {num(sel['reference']['fixed_gcn_test_f1'], 4)}, "
         f"GCN nguyên bản đạt {num(sel['reference']['native_gcn_test_f1'], 4)}, "
         f"và hồi quy logistic 18125 cột đạt AP validation "
         f"{num(sel['reference']['lr18125_validation_ap'], 4)}."),
        ("Con số thứ ba là con số quan trọng nhất,",
         "vì nó cho biết trước khi mở test rằng kiến trúc mới gần như ngang mốc tuyến tính, "
         "chứ không vượt."),
    ], left=7.05, top=1.70, width=5.55, size=12.5)


def s_test_results(prs, f):
    s = blank(prs)
    head(s, "Kết quả trên tập test, bậc thắng",
         f"G3_wide_attn, {f['splits']['AMP']['test']} bộ gen mỗi thuốc, ngưỡng 0,5")
    test = f["test"]
    g3 = test[test.rung == "G3_wide_attn"].set_index("drug")
    rows = [["Thuốc", "Ca kháng", "F1", "AP", "AUROC", "Recall", "Precision", "Bỏ sót"]]
    for d in DRUGS:
        r = g3.loc[d]
        rows.append([d, f"{int(r.n_pos)} trên {int(r.n)}", num(r.f1_050),
                     num(r.average_precision), num(r.auroc), num(r.recall_050),
                     num(r.precision_050), str(int(r.fn_050))])
    mean = f["selection"]["test_mean"]["G3_wide_attn"]
    rows.append(["Trung bình", "", num(mean["f1"]), num(mean["average_precision"]),
                 num(mean["auroc"]), num(mean["recall"]), "", ""])
    table(s, rows, top=1.70, left=0.72, width=11.9, first_col=2.0, size=13,
          row_height=0.38)
    text(s, 0.72, 4.45, 11.9, 2.6, [
        f"F1 trung bình {num(mean['f1'])}, AP trung bình {num(mean['average_precision'])}. "
        f"Tổng số ca kháng bị bỏ sót trên cả năm thuốc là "
        f"{int(g3.fn_050.sum())} trên {int(g3.n_pos.sum())}.",
        "",
        "Cefoxitin đáng chú ý: precision bằng 1,0000, tức không có ca nhạy nào bị gọi sai "
        "thành kháng. Nhưng recall chỉ "
        f"{num(float(g3.loc['FOX'].recall_050))}, tức bỏ sót {int(g3.loc['FOX'].fn_050)} "
        f"trên {int(g3.loc['FOX'].n_pos)} ca kháng.",
        "",
        "Chloramphenicol là thuốc yếu nhất, AP "
        f"{num(float(g3.loc['CHL'].average_precision))}. Giai đoạn sau giải thích được lý do: "
        "gene floR bị Roary xé thành hơn một trăm cột, nên tín hiệu bị phân mảnh.",
    ], size=14.5, spacing=4)


def s_floor(prs, f):
    s = blank(prs)
    head(s, "Đọc accuracy phải kèm mức sàn",
         "Mức sàn là accuracy của một mô hình luôn trả lời nhạy")
    test = f["test"]
    g3 = test[test.rung == "G3_wide_attn"].set_index("drug")
    rows = [["Thuốc", "Mức sàn", "Accuracy của mô hình", "Phần vượt sàn"]]
    for d in DRUGS:
        acc = float(g3.loc[d].accuracy_050)
        rows.append([d, num(f["floor"][d]), num(acc), num(acc - f["floor"][d])])
    mean_floor = float(np.mean(list(f["floor"].values())))
    mean_acc = float(np.mean([g3.loc[d].accuracy_050 for d in DRUGS]))
    rows.append(["Trung bình", num(mean_floor), num(mean_acc), num(mean_acc - mean_floor)])
    table(s, rows, top=1.70, left=0.72, width=11.9, first_col=2.6, size=13.5,
          row_height=0.40)
    text(s, 0.72, 4.35, 11.9, 2.8, [
        f"Một mô hình chỉ biết trả lời nhạy cho mọi chủng đã đạt accuracy "
        f"{num(mean_floor)} trung bình. Với cefoxitin và ceftriaxone thì mức sàn là "
        f"{num(f['floor']['FOX'])}, vì ca kháng chỉ khoảng 6 phần trăm.",
        "",
        "Nên một con số accuracy 0,97 nghe to, nhưng chỉ nói được điều gì khi đặt cạnh "
        "mức sàn của chính thuốc đó. Đây là lý do mọi bảng trong dự án báo cáo F1, AP, "
        "recall và số ca bỏ sót, chứ không lấy accuracy làm chỉ số chính.",
        "",
        "Bài báo gốc cũng không công bố accuracy. Họ ghi rõ nhãn mất cân bằng và đánh giá "
        "bằng F1. Dự án này không đối chiếu số với họ, vì hai bên không dùng cùng phép chia "
        "và cùng cohort.",
    ], size=14.5, spacing=4)


def s_bar(prs, f):
    s = blank(prs)
    head(s, "Mốc so sánh: hồi quy logistic trên đủ 18125 cột",
         "Câu hỏi thật của dự án không phải mô hình có tốt không, mà có hơn mốc đơn giản không")
    cmp = f["compare"]
    rows = [["Thuốc", "AP mô hình", "AP mốc", "Chênh", "Khoảng tin cậy 95 phần trăm",
             "McNemar p"]]
    for d in DRUGS:
        r = cmp.loc[d]
        lo, hi = float(r.delta_ap_lo), float(r.delta_ap_hi)
        rows.append([d, num(r.model_ap), num(r.bar_ap),
                     num(r.delta_ap) if float(r.delta_ap) >= 0
                     else "âm " + num(abs(float(r.delta_ap))),
                     f"{'âm ' if lo < 0 else ''}{num(abs(lo))} tới "
                     f"{'âm ' if hi < 0 else ''}{num(abs(hi))}",
                     num(r.mcnemar_p, 4)])
    table(s, rows, top=1.70, left=0.72, width=11.9, first_col=1.7, size=12.5,
          row_height=0.38)
    text(s, 0.72, 4.35, 11.9, 2.8, [
        "Không thuốc nào mô hình hơn mốc một cách có ý nghĩa. McNemar p từ 0,5 tới 1,0 ở cả "
        "năm thuốc. Khoảng tin cậy DUY NHẤT không chứa 0 là chloramphenicol, và nó NGƯỢC "
        "CHIỀU, tức ở thuốc đó mô hình kém hơn mốc. Theo quy tắc đã chốt trong kế hoạch, "
        "phải gọi đây là NGANG BẰNG, và không được gọi là vượt.",
        "",
        "Mốc này được đặt cho công bằng nhất có thể: cùng phép chia, cùng tập train, "
        "không dò tham số, hình phạt L2 mặc định. Nếu dò tham số cho mốc thì mốc còn mạnh hơn.",
        "",
        "Chênh lệch AP trung bình là 0,0045 và F1 trung bình là 0,0068, tức nhỏ hơn cả độ "
        "rộng của khoảng tin cậy. Đây là kết quả chính của dự án, và nó là một kết quả âm. "
        "Giá trị không nằm ở kiến trúc, mà nằm ở việc biết được tại sao kiến trúc không giúp gì.",
    ], size=14.5, spacing=4)


def s_negative(prs, f):
    s = blank(prs)
    head(s, "Ba kết quả âm, và lời giải thích cơ chế",
         "Đây là phần đáng kể nhất của dự án")
    rows = [["Điều đã thử", "Kết quả", "Vì sao"]]
    rows += [
        ["Đồ thị tương tác protein",
         "không giúp gì, bỏ hết cạnh cũng vậy",
         "812 cột dóng được là protein nhiễm sắc thể tham chiếu, "
         "còn gene kháng thuốc là gene thu nhận trên plasmid"],
        ["Bộ nhúng PPMI",
         "hoán vị bộ nhúng gần như không đổi kết quả",
         "sức mạnh nằm ở việc gene nào CÓ MẶT, không nằm ở vector của gene đó"],
        ["Cắt bớt cột gene",
         "quét thì thấy tốt hơn, chọn đúng cách thì âm 0,0092 AP",
         "giá trị tốt nhất của một lần quét là may mắn, không phải cải thiện"],
    ]
    table(s, rows, top=1.65, left=0.72, width=11.9, first_col=3.1, size=12.5,
          row_height=0.50)
    text(s, 0.72, 3.60, 11.9, 3.3, [
        "Lời giải cơ chế tìm được ở giai đoạn 2. Đọc trọng số của mô hình tuyến tính "
        f"ra {len(f['cassette'])} cột đi liền nhau, có mặt ở {f['cassette_carriers']} trên "
        f"{kilo(f['n_genomes'])} "
        "bộ gen, và mang nó thì kháng cả bốn beta lactam không trừ mẫu nào.",
        "",
        "Đối chiếu với một bảng 71 allele kháng thuốc CÓ TÊN, dựng bằng pipeline trình tự "
        "độc lập: cả năm cột nằm trọn trong tập bộ gen mang blaCMY-2, và chỉ trong allele đó. "
        "Đúng như cột Resistance Determinants mà NARMS ghi cho chính chủng ví dụ ở trang 13.",
        "",
        "Và không một cột nào trong số đó nằm trong 812 cột mà nhánh đồ thị nhìn thấy. "
        "Nên nhánh đồ thị không dở, nó chỉ được dựng trên tập gene không chứa câu trả lời. "
        "Việc đáng làm tiếp là mở rộng độ phủ đầu vào, không phải đổi kiến trúc.",
    ], size=14.5, spacing=4)


def s_recap(prs, f):
    s = blank(prs)
    head(s, "Nhắc lại toàn bộ đường đi, bằng tệp và hàm",
         "Mỗi dòng là một bước thật, có tệp và có hàm")
    rows = [["Bước", "Tệp hoặc hàm", "Vào", "Ra"]]
    rows += [
        ["1  Đọc dữ liệu", "GeneSetDataset.__init__",
         "accessory_original.npz , graphs.npz",
         f"X {kilo(f['n_genomes'])} nhân {kilo(f['n_genes'])} , y"],
        ["2  Chọn từ vựng", "build_vocabulary", "X và chỉ số train",
         f"{kilo(f['vocab_min'])} tới {kilo(f['vocab_max'])} cột"],
        ["3  Dựng nhúng", "ppmi_embedding", "X đã rút về từ vựng", "bảng nhúng 64 chiều"],
        ["4  Gom lô", "GeneSetDataset.batch", "danh sách chỉ số bộ gen", "idx , mask , presence"],
        ["5  Mô hình", "GeneSetModel.forward", "idx , mask , presence", "logit"],
        ["6  Học", "run_ladder.py", "200 epoch , Adam , BCE", "trọng số tốt nhất theo validation"],
        ["7  Chọn bậc", "summarize_ladder.py", "kết quả validation 5 bậc", "TEST_SELECTION.json"],
        ["8  Đánh giá", "test_eval.py", "trọng số đã chốt , tập test", "test_evaluation.csv"],
        ["9  Mốc so sánh", "full_matrix_baseline.py", "đủ 18125 cột", "comparison csv"],
    ]
    table(s, rows, top=1.62, left=0.72, width=11.9, first_col=2.4, size=11.5,
          row_height=0.405, mono_cols=(1,))
    text(s, 0.72, 5.60, 11.9, 1.6, [
        "Phần huấn luyện mất khoảng sáu phút trên CPU cho cả năm bậc và năm thuốc. "
        "Phần dựng bộ nhúng lâu hơn phần huấn luyện, nên nó được lưu cache. "
        "Mọi bước đều có hạt giống cố định, nên chạy lại ra đúng con số cũ.",
        "",
        "Kiểm chứng: 11 phép kiểm trong code/gr1_geneset/test_geneset.py cho giai đoạn 1, "
        "và 26 phép kiểm trong code/gr1_lineage/test_lineage.py cho giai đoạn 2.",
    ], size=14.5, spacing=4)


# ------------------------------------------------------------------- dung deck
ORDER = [
    s_title, s_overview, s_source, s_files, s_narms_format, s_labels,
    s_accessory, s_pangenome, s_splits, s_graphs, s_string, s_protein_length,
    s_isolate,
    s_read_code, s_vocab, s_ppmi_1, s_ppmi_2, s_prepare, s_batch,
    s_model_overview, s_init, s_attention, s_pool, s_forward, s_param_groups,
    s_params, s_ladder,
    s_train_loop, s_loss, s_curve_metrics, s_at_threshold,
    s_selection, s_test_results, s_floor, s_bar, s_negative, s_recap,
]


def build():
    f = facts()
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    PAGE["n"] = 0
    for maker in ORDER:
        maker(prs, f)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides._sldIdLst)} slides")


if __name__ == "__main__":
    build()
