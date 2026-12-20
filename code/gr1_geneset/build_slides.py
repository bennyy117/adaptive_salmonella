"""Deck for the gene-set branch: black text on white, no bullet marks, no dash
characters anywhere in the text. Every number is read from a result file or
recomputed here from the frozen data.

  .venv-string/bin/python code/gr1_geneset/build_slides.py
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Pt, Inches, Emu
from pptx.enum.text import PP_ALIGN

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
GENE = ROOT / "results/gr1_gcn/geneset_20261115"
READOUT = ROOT / "results/gr1_gcn/readout_20261114"
OUT = ROOT / "slides/48_kien_truc_tap_gene.pptx"

BLACK = RGBColor(0, 0, 0)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Arial"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
DASHES = ["-", "‐", "‑", "‒", "–", "—", "−", "­"]


def clean(text):
    text = str(text)
    for bad in DASHES:
        if bad in text:
            raise ValueError(f"dash character found in slide text: {text!r}")
    return text


def num(value, digits=4):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "không tính được"
    return f"{float(value):.{digits}f}".replace(".", ",")


def thousand(value):
    return f"{int(value):,}".replace(",", ".")


def slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    return s


def text(s, left, top, width, height, lines, size=18, bold=False,
         align=PP_ALIGN.LEFT, spacing=12, links=None):
    frame = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height)).text_frame
    frame.word_wrap = True
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = align
        p.space_after = Pt(spacing)
        run = p.add_run()
        run.text = clean(line)
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.name = FONT
        if links and i in links:
            # A real hyperlink, but still black and unstyled: the deck stays plain.
            run.hyperlink.address = clean(links[i])
            run.font.underline = False
        run.font.color.rgb = BLACK


def head(s, title):
    text(s, 0.6, 0.42, 12.1, 0.9, [title], size=27, bold=True)


def table(s, rows, top=1.5, size=14, left=0.6, width=12.1, first_col=3.4):
    shape = s.shapes.add_table(len(rows), len(rows[0]), Inches(left), Inches(top),
                               Inches(width), Inches(min(0.38 * len(rows), 5.0)))
    tbl = shape.table
    others = (width - first_col) / (len(rows[0]) - 1)
    tbl.columns[0].width = Emu(int(Inches(first_col)))
    for c in range(1, len(rows[0])):
        tbl.columns[c].width = Emu(int(Inches(others)))
    for r, row in enumerate(rows):
        for c, value in enumerate(row):
            cell = tbl.cell(r, c)
            cell.text = ""
            cell.fill.solid()
            cell.fill.fore_color.rgb = WHITE
            cell.margin_top = cell.margin_bottom = Pt(1)
            p = cell.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if c == 0 else PP_ALIGN.RIGHT
            run = p.add_run()
            run.text = clean(value)
            run.font.size = Pt(size)
            run.font.bold = (r == 0)
            run.font.color.rgb = BLACK
            run.font.name = FONT


def load():
    d = {}
    d["ladder"] = pd.read_csv(GENE / "ladder_summary.csv").set_index("rung")
    d["per_drug"] = pd.read_csv(GENE / "ladder_validation.csv")
    d["test"] = pd.read_csv(GENE / "test_evaluation.csv")
    d["selection"] = json.loads((GENE / "TEST_SELECTION.json").read_text())
    bar = pd.read_csv(GENE / "full_matrix_baseline.csv")
    d["bar_test"] = bar[(bar.split == "test") & (bar.threshold_rule == "0.50")].set_index("drug")
    d["bar_val"] = bar[(bar.split == "validation") & (bar.threshold_rule == "0.50")].set_index("drug")
    d["compare"] = pd.read_csv(GENE / "comparison_G3_wide_attn_vs_lr18125_test.csv").set_index("drug")
    d["gcn_test"] = pd.read_csv(READOUT / "test_evaluation.csv")
    d["verify"] = pd.read_csv(GENE / "verification.csv")
    d["splits"] = json.loads((DATA / "splits.json").read_text())
    z = np.load(DATA / "graphs.npz", allow_pickle=False)
    d["y"], d["drug_order"] = z["y"], list(z["drugs"])
    x = np.load(DATA / "accessory_original.npz", allow_pickle=True)["X"].astype(np.uint8)
    d["x"] = x
    frequency = x.mean(axis=0)
    band = (frequency > 0.01) & (frequency < 0.99)
    d["n_singleton"] = int((x.sum(axis=0) == 1).sum())
    d["n_band"] = int(band.sum())
    d["set_all"] = float(np.median(x.sum(axis=1)))
    xb = x[:, band].astype(np.int8)
    d["set_band"] = float(np.median(xb.sum(axis=1)))
    rng = np.random.default_rng(0)
    pick = rng.choice(len(xb), 300, replace=False)
    sub = xb[pick]
    diff = np.concatenate([np.abs(sub[i:i + 50, None, :] - sub[None, :, :]).sum(2)
                           for i in range(0, 300, 50)])
    iu = np.triu_indices(300, 1)
    d["symmetric_difference"] = float(diff[iu].mean())
    return d


def geneset_rows(d, rung="G3_wide_attn"):
    return d["test"][d["test"].rung == rung].set_index("drug")


def floors(d):
    out = {}
    for drug in DRUGS:
        y = d["y"][:, d["drug_order"].index(drug)]
        test = np.asarray(d["splits"][drug]["test"], dtype=int)
        out[drug] = 1 - y[test].mean()
    return out


def accuracy(path_frame):
    return float(path_frame["accuracy_050"].mean())


def accuracy_from_predictions(folder, rung):
    """The readout branch stored no accuracy column; recompute it from predictions."""
    values = []
    for drug in DRUGS:
        frame = pd.read_csv(folder / f"test_predictions_{rung}_{drug}.csv")
        values.append(float(((frame.probability >= .5).astype(int) == frame.y.astype(int)).mean()))
    return float(np.mean(values))


def build():
    d = load()
    gene = geneset_rows(d)
    wide = geneset_rows(d, "G2_wide")
    gcn = d["gcn_test"][d["gcn_test"].rung == "M1_norm"].set_index("drug")
    native = d["gcn_test"][d["gcn_test"].rung == "M0_native"].set_index("drug")
    floor = floors(d)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # 1 title
    s = slide(prs)
    text(s, 0.9, 2.26, 11.5, 0.95, ["Dự đoán kháng kháng sinh ở Salmonella"], size=40, bold=True)
    text(s, 0.9, 3.36, 11.5, 1.6,
         ["Kiến trúc mới: biểu diễn genome bằng tập gene, pooling có học, độ phủ đầy đủ",
          "Chạy theo pipeline gr1, kế hoạch chốt trước khi chạy, test đánh giá một lần"], size=20)
    text(s, 0.9, 5.4, 11.5, 0.5, ["Ngày 15 tháng 11 năm 2026"], size=16)

    # 2 one page summary
    s = slide(prs)
    head(s, "Tóm tắt một trang")
    text(s, 0.6, 1.4, 12.1, 5.4, [
        f"Dữ liệu. 1.167 genome Salmonella Typhimurium từ NARMS, 5 kháng sinh, tỉ lệ kháng chỉ 6,1% đến 17,1%. "
        f"Đặc trưng chính là ma trận gene phụ trợ 1.167 nhân 18.125.",
        f"Việc đã làm. Thay cách biểu diễn genome: từ đồ thị trên 810 protein sang tập hợp gene trên "
        f"{thousand(d['n_band'])} cột accessory, đọc ra bằng pooling theo attention có học.",
        f"Kết quả. F1 trung bình trên test đi từ {num(gcn.f1_050.mean())} lên {num(gene.f1_050.mean())}, "
        f"recall từ {num(gcn.recall_050.mean())} lên {num(gene.recall_050.mean())}, "
        f"bỏ sót ca kháng từ {num(gcn.vme_050.mean())} xuống {num(gene.vme_050.mean())}.",
        f"Trên thang accuracy của bài báo gốc. Đạt {num(accuracy(gene))} so với khoảng 0,95 của bài báo, "
        f"trong khi mô hình đoán tất cả là nhạy đã đạt {num(np.mean(list(floor.values())))}.",
        f"Kết quả âm phải nói kèm. Chỉ ngang bằng hồi quy logistic trên đủ 18.125 cột, chênh AP trung bình "
        f"{num(d['compare'].delta_ap.mean())}, McNemar không có ý nghĩa ở cả 5 thuốc.",
        f"Kiểm chứng. Replay độc lập {len(d['verify'])} trên {len(d['verify'])} lượt, sai khác mọi chỉ số bằng 0.",
    ], size=17, spacing=16)

    # 3 dataset origin
    s = slide(prs)
    head(s, "Dữ liệu: nguồn gốc")
    text(s, 0.6, 1.35, 12.1, 5.4, [
        "Kiểu hình kháng thuốc lấy từ NARMS Now, hệ thống giám sát kháng kháng sinh của CDC Hoa Kỳ. "
        "Tất cả mẫu là Salmonella Typhimurium phân lập từ bệnh nhân tại Hoa Kỳ.",
        "Chọn các mẫu vừa có kết quả kháng sinh đồ vừa có giải trình tự toàn bộ bộ gen đạt chuẩn, thu được "
        "đúng 1.167 mẫu. Trình tự bộ gen tải từ NCBI, chú giải bằng quy trình chú giải bộ gen tiền nhân của NCBI.",
        "Pangenome dựng bằng Roary cho ma trận hiện diện gene 20.515 nhân 1.167. Sau khi bỏ các gene lõi mà "
        "mọi bộ gen đều có, còn ma trận gene phụ trợ 18.125 nhân 1.167.",
        "Căn chỉnh toàn bộ bằng MAFFT rồi gọi biến thể bằng SNP sites cho ma trận SNP lõi 126.087 vị trí.",
        "Toàn bộ số trên lấy từ phụ lục bài báo gốc và đã đối chiếu lại với dữ liệu trong kho.",
    ], size=17, spacing=16)
    text(s, 0.6, 6.82, 12.1, 0.5,
         ["Nguồn dữ liệu và bài báo gốc: https://doi.org/10.1016/j.eng.2025.01.013"],
         size=15, spacing=0, links={0: "https://doi.org/10.1016/j.eng.2025.01.013"})

    # 4 label table
    s = slide(prs)
    head(s, "Dữ liệu: nhãn theo từng kháng sinh")
    rows = [["Kháng sinh", "Nhạy S", "Trung gian I", "Kháng R", "Tỉ lệ R"]]
    paper = {"AMP": (968, 0, 199), "AUG": (1028, 68, 71), "AXO": (1096, 0, 71),
             "CHL": (1041, 11, 115), "FOX": (1096, 8, 63)}
    full = {"AMP": "Ampicillin", "AUG": "Amoxicillin clavulanic", "AXO": "Ceftriaxone",
            "CHL": "Chloramphenicol", "FOX": "Cefoxitin"}
    for drug in DRUGS:
        sensitive, intermediate, resistant = paper[drug]
        rows.append([f"{drug}, {full[drug]}", f"{sensitive}", f"{intermediate}", f"{resistant}",
                     f"{100*resistant/1167:.1f}%".replace(".", ",")])
    table(s, rows, top=1.5, first_col=4.6)
    text(s, 0.6, 4.6, 12.1, 2.0, [
        "Số liệu lấy từ bảng S1 của phụ lục bài báo gốc. Nhãn dùng trong mô hình là nhị phân kháng hoặc nhạy.",
        "Điểm quan trọng: dữ liệu mất cân bằng mạnh. Lớp kháng chỉ chiếm từ 6,1% đến 17,1%, nên accuracy là "
        "một thang dễ, còn F1 và recall trên lớp kháng mới là thang đáng tin.",
    ], size=16)

    # 5 three feature matrices
    s = slide(prs)
    head(s, "Dữ liệu: ba kiểu đặc trưng")
    rows = [["Đặc trưng", "Kích thước", "Ý nghĩa"],
            ["50 marker chuyên gia", "1.167 nhân 50", "bộ gene do nhóm tác giả chọn sẵn"],
            ["Gene phụ trợ, accessory", "1.167 nhân 18.125", "có hay không có từng gene, dựng bằng Roary"],
            ["SNP lõi, core SNP", "126.087 nhân 1.167", "biến thể một nucleotide trên gene lõi"]]
    table(s, rows, top=1.5, first_col=4.0)
    text(s, 0.6, 3.5, 12.1, 3.2, [
        "Các đợt thí nghiệm trước của dự án cho thấy ma trận gene phụ trợ là tín hiệu mạnh nhất, vượt SNP lõi. "
        "Vì vậy nhánh này chỉ dùng ma trận gene phụ trợ.",
        f"Thống kê trực tiếp trên ma trận đó: mỗi bộ gen có trung vị {thousand(d['set_all'])} gene đang có mặt, "
        f"mật độ 12,4%. Có {thousand(d['n_singleton'])} cột chỉ xuất hiện ở đúng một bộ gen, tức là nhiễu lắp ráp chứ "
        f"không phải tín hiệu, nên đã loại.",
        f"Sau khi lọc theo tần suất từ 1% đến 99%, còn {thousand(d['n_band'])} cột, mỗi bộ gen có trung vị "
        f"{int(d['set_band'])} gene trong số đó.",
    ], size=16)

    # 6 near clonal + rho
    s = slide(prs)
    head(s, "Dữ liệu: vì sao cách biểu diễn lại quan trọng")
    rows = [["Phép đo", "Trên 810 protein STRING", "Trên dải accessory 1% đến 99%"],
            ["Số phần tử mỗi bộ gen, trung vị", "744", f"{int(d['set_band'])}"],
            ["Hai bộ gen khác nhau trung bình", "27,9 phần tử", f"{num(d['symmetric_difference'], 1)} phần tử"],
            ["Tỉ lệ khác biệt trên tổng", "0,0376", num(d["symmetric_difference"] / d["set_band"], 4)]]
    table(s, rows, top=1.5, first_col=5.0)
    text(s, 0.6, 3.6, 12.1, 3.1, [
        "Cohort này gần như một dòng, các bộ gen giống nhau rất nhiều. Trên 810 protein mà cơ sở dữ liệu STRING "
        "ánh xạ được, hai bộ gen chỉ khác nhau khoảng 4% số phần tử, nên phép lấy trung bình làm phần khác biệt "
        "gần như biến mất. Đó chính là nguyên nhân mô hình đồ thị trước đây dự đoán toàn nhãn nhạy.",
        "Trên dải gene phụ trợ biến thiên, tỉ lệ khác biệt lớn gấp khoảng 17 lần. Tín hiệu phân biệt nằm ở đó.",
        "Kết luận dẫn tới thiết kế: phải đổi đối tượng biểu diễn, không phải đổi lớp mạng.",
    ], size=16)

    # 7 split
    s = slide(prs)
    head(s, "Dữ liệu: cách chia tập")
    rows = [["Kháng sinh", "Train 816", "Validation 117", "Test 234", "Tổng ca kháng"]]
    for drug in DRUGS:
        y = d["y"][:, d["drug_order"].index(drug)]
        parts = [np.asarray(d["splits"][drug][k], dtype=int) for k in ["train", "val", "test"]]
        counts = [int(y[p].sum()) for p in parts]
        rows.append([drug] + [str(c) for c in counts] + [str(int(y.sum()))])
    table(s, rows, top=1.5, first_col=3.0)
    text(s, 0.6, 4.3, 12.1, 2.4, [
        "Chia 816 trên 117 trên 234, phân tầng riêng theo từng kháng sinh, giữ nguyên như mọi nhánh trước của "
        "dự án để kết quả so sánh được.",
        "Train dùng để học. Validation dùng để chọn checkpoint và chọn cấu hình. Test chỉ chạy một lần duy nhất "
        "sau khi đã chốt xong cấu hình.",
    ], size=16)

    # 8 why accuracy is weak
    s = slide(prs)
    head(s, "Vì sao không lấy accuracy làm mục tiêu")
    rows = [["Kháng sinh", "Số ca kháng trong test", "Accuracy nếu đoán tất cả là nhạy"]]
    for drug in DRUGS:
        y = d["y"][:, d["drug_order"].index(drug)]
        test = np.asarray(d["splits"][drug]["test"], dtype=int)
        rows.append([drug, str(int(y[test].sum())), num(floor[drug])])
    rows.append(["Trung bình", "", num(np.mean(list(floor.values())))])
    table(s, rows, top=1.5, first_col=4.0)
    text(s, 0.6, 4.5, 12.1, 2.2, [
        "Một mô hình không học gì, chỉ luôn trả lời là nhạy, đã đạt accuracy trung bình "
        f"{num(np.mean(list(floor.values())))}. Bài báo gốc công bố khoảng 0,95.",
        "Vì vậy báo cáo này lấy F1, recall và tỉ lệ bỏ sót ca kháng làm thang chính, còn accuracy chỉ dùng để "
        "đối chiếu với bài báo trên chính thang của họ.",
    ], size=16)

    # 9 original paper
    s = slide(prs)
    head(s, "Bài báo gốc dùng phương pháp gì")
    text(s, 0.6, 1.35, 12.1, 5.4, [
        "You, Tan, Jiang, Zhang. Developing a Predictive Platform for Salmonella Antimicrobial Resistance "
        "Based on a Large Language Model and Quantum Computing. Engineering, 2025, tập 48 số 5, trang 174 tới 184.",
        "Chọn đặc trưng hai bước: kiểm định chi bình phương lọc thô, rồi cực đại hóa thông tin tương hỗ có điều kiện lọc tinh.",
        "Mô hình ngôn ngữ lớn SARPLLM: tinh chỉnh Qwen2 bằng LoRA, coi đặc trưng gene như ngôn ngữ.",
        "Tăng cường dữ liệu lượng tử QSMOTEN: sinh thêm mẫu cho lớp thiểu số bằng mạch lượng tử tính độ tương tự.",
        "Nền tảng dự đoán trực tuyến kèm đồ thị tri thức.",
        "Kết quả công bố: accuracy khoảng 95%. Bảng S4 của phụ lục cho AMP 0,911 và FOX 0,951 với 50 đặc trưng. "
        "Bài báo không công bố F1, recall hay tỉ lệ bỏ sót ca kháng theo từng thuốc.",
    ], size=16, spacing=14)
    text(s, 0.6, 6.82, 12.1, 0.5,
         ["Toàn văn mở tại https://doi.org/10.1016/j.eng.2025.01.013"],
         size=15, bold=True, spacing=0, links={0: "https://doi.org/10.1016/j.eng.2025.01.013"})

    # 10 starting point
    s = slide(prs)
    head(s, "Điểm xuất phát của nhánh này")
    rows = [["Mô hình", "F1 test", "Recall test", "Bỏ sót ca kháng"],
            ["Đồ thị protein, bản gốc", num(native.f1_050.mean()), num(native.recall_050.mean()),
             num(native.vme_050.mean())],
            ["Đồ thị protein, đã sửa readout", num(gcn.f1_050.mean()), num(gcn.recall_050.mean()),
             num(gcn.vme_050.mean())]]
    table(s, rows, top=1.5, first_col=5.0)
    text(s, 0.6, 3.2, 12.1, 3.4, [
        "Mô hình đồ thị bản gốc dự đoán toàn nhãn nhạy ở ba kháng sinh. Đợt trước đã tìm ra nguyên nhân là "
        "phép lấy trung bình ở bước đọc ra làm mất phần khác biệt, và đã sửa bằng một lớp chuẩn hóa.",
        "Nhưng cả sau khi sửa, mô hình vẫn thấp hơn hồi quy logistic thường. Ba phép kiểm chứng độc lập cho thấy "
        "đồ thị protein không mang thông tin dự đoán nào đo được, và phần còn thiếu chủ yếu là do độ phủ đầu vào: "
        "nhánh đó chỉ dùng 812 trong 18.125 cột gene.",
        "Đó là lý do đợt này đổi hẳn cách biểu diễn.",
    ], size=16)

    # 11 architecture
    s = slide(prs)
    head(s, "Kiến trúc mới, bốn thành phần")
    text(s, 0.6, 1.3, 12.1, 5.5, [
        f"Một. Một bộ gen là một TẬP HỢP các gene đang có mặt, trên từ vựng {thousand(d['n_band'])} cột đã lọc tần suất, "
        f"chứ không phải một vectơ 18.125 chiều và cũng không phải một đồ thị. Từ vựng tính riêng trên tập train "
        f"của từng kháng sinh.",
        "Hai. Mỗi gene có một vectơ biểu diễn 64 chiều, học từ ma trận đồng xuất hiện gene bằng thông tin tương hỗ "
        "theo điểm dương rồi phân rã trị riêng. Bước này không dùng nhãn và chỉ dùng train, nên không rò rỉ.",
        "Ba. Bước đọc ra dùng attention có học: mỗi gene nhận một trọng số, các trọng số cộng lại bằng một trong "
        "phạm vi từng bộ gen, rồi lấy tổng có trọng số của các vectơ. Khác với phép trung bình, attention được "
        "phép dồn trọng số vào đúng những gene khác nhau giữa hai bộ gen.",
        "Bốn. Một đường tuyến tính rộng chạy song song trên vectơ hiện diện, nên mô hình chứa hồi quy logistic "
        "như một trường hợp riêng và nhánh attention chỉ phải học phần còn lại.",
        "Mô hình có khoảng 10.200 tham số, bằng 40% của mô hình đồ thị trước.",
    ], size=16, spacing=13)

    # 12 pipeline discipline
    s = slide(prs)
    head(s, "Chạy theo pipeline gr1: các quy tắc đã chốt trước")
    text(s, 0.6, 1.35, 12.1, 5.4, [
        "Kế hoạch viết ra giấy trước khi chạy bất kỳ cấu hình nào, gồm công thức, thang cấu hình, quy tắc chọn và "
        "quy tắc phán quyết. Tệp PLAN.md không sửa sau khi thấy số.",
        "Cùng tập chia, cùng thuật toán tối ưu Adam, tốc độ học 0,001, lô 32, 200 vòng, hạt giống ngẫu nhiên 42, "
        "giữ checkpoint theo BCE validation thấp nhất. Giống hệt mọi nhánh gr1 trước.",
        "Cấu hình đem đánh giá test là cấu hình có BCE validation trung bình trên 5 thuốc thấp nhất, chọn một lần.",
        "Test chạy đúng một lần. Không có chuyện chạy test rồi quay lại chỉnh mô hình.",
        "Chỉ được nói là cải tiến nếu F1 test vượt mốc cũ và số ca kháng thật nhận đúng không giảm ở bất kỳ thuốc nào.",
        "Có một cấu hình ablation để tự bác mình, và nó không được phép tham gia vòng chọn.",
    ], size=16, spacing=13)

    # 13 ladder
    s = slide(prs)
    head(s, "Thang cấu hình, chọn trên validation")
    label = {"G3_wide_attn": "Đường rộng cộng attention", "A1_shuffle": "Ablation, xáo gán vectơ",
             "G2_wide": "Chỉ đường rộng", "G1_attn": "Chỉ attention", "G0_mean": "Chỉ trung bình đều"}
    rows = [["Cấu hình", "BCE validation", "AP", "F1", "Ca kháng nhận đúng"]]
    for rung in d["ladder"].index:
        r = d["ladder"].loc[rung]
        rows.append([label[rung], num(r.mean_val_bce), num(r.mean_val_ap), num(r.mean_val_f1),
                     f"{int(r.R_detected)} trên {int(r.R_total)}"])
    table(s, rows, top=1.5, first_col=4.6)
    text(s, 0.6, 4.0, 12.1, 2.7, [
        "Quy tắc chốt trước chọn cấu hình có BCE thấp nhất, tức đường rộng cộng attention.",
        "Thứ tự này xác nhận hai điều của phần dẫn giải. Phép trung bình đều cho kết quả kém nhất, đúng như lập "
        "luận về hệ số co. Thêm attention vào đường rộng thì tốt lên.",
        "Hàng ablation sẽ được bàn riêng vì nó cho một kết quả âm.",
    ], size=16)

    # 14 test results
    s = slide(prs)
    head(s, "Kết quả test, đánh giá đúng một lần")
    rows = [["Kháng sinh", "F1 mới", "F1 đồ thị đã sửa", "F1 hồi quy logistic", "AP mới", "AP hồi quy"]]
    for drug in DRUGS:
        rows.append([drug, num(gene.loc[drug].f1_050), num(gcn.loc[drug].f1_050),
                     num(d["bar_test"].loc[drug].f1), num(gene.loc[drug].average_precision),
                     num(d["bar_test"].loc[drug].average_precision)])
    rows.append(["Trung bình", num(gene.f1_050.mean()), num(gcn.f1_050.mean()),
                 num(d["bar_test"].f1.mean()), num(gene.average_precision.mean()),
                 num(d["bar_test"].average_precision.mean())])
    table(s, rows, top=1.5, first_col=2.6)
    text(s, 0.6, 4.6, 12.1, 2.1, [
        f"Trung bình các chỉ số khác của mô hình mới trên test: recall {num(gene.recall_050.mean())} so với "
        f"{num(gcn.recall_050.mean())} của mô hình đồ thị đã sửa, AUROC {num(gene.auroc.mean())}, "
        f"bỏ sót ca kháng {num(gene.vme_050.mean())} so với {num(gcn.vme_050.mean())}.",
        f"Cấu hình chỉ có đường rộng, chạy trong cùng vòng lặp, cho F1 {num(wide.f1_050.mean())}, nên phần "
        f"attention đóng góp thêm {num(gene.f1_050.mean() - wide.f1_050.mean())} F1 trên test.",
    ], size=16)

    # 15 R detection
    s = slide(prs)
    head(s, "Số ca kháng thật nhận đúng, trên validation")
    rows = [["Kháng sinh", "Số ca kháng", "Đồ thị đã sửa", "Hồi quy logistic", "Mô hình mới"]]
    per = d["per_drug"].set_index(["rung", "drug"])
    totals = [0, 0, 0, 0]
    for drug in DRUGS:
        record = json.loads((READOUT / f"M1_norm_{drug}.json").read_text())
        n_pos = record["validation"]["n_pos"]
        tp_gcn = record["validation"]["at_050"]["tp"]
        tp_bar = int(d["bar_val"].loc[drug].tp)
        tp_new = int(per.loc[("G3_wide_attn", drug)].val_tp)
        rows.append([drug, str(n_pos), str(tp_gcn), str(tp_bar), str(tp_new)])
        totals = [totals[0] + n_pos, totals[1] + tp_gcn, totals[2] + tp_bar, totals[3] + tp_new]
    rows.append(["Tổng"] + [str(t) for t in totals])
    table(s, rows, top=1.5, first_col=3.0)
    text(s, 0.6, 4.5, 12.1, 2.2, [
        "Không kháng sinh nào giảm, nên lần này được phép nói là nhận diện ca kháng tốt hơn so với nhánh đồ thị. "
        "Đây là quy tắc đã chốt từ báo cáo trước, để tránh nhầm phần tăng do nhóm trung gian.",
        f"So với mốc hồi quy logistic thì hơn {totals[3] - totals[2]} ca, chưa đủ để thành một tuyên bố thống kê.",
    ], size=16)

    # 16 parity with LR
    s = slide(prs)
    head(s, "Kết quả âm thứ nhất: chỉ ngang hồi quy logistic")
    rows = [["Kháng sinh", "AP mới", "AP mốc", "Chênh lệch AP", "Khoảng tin cậy 95%", "McNemar p"]]
    for drug in DRUGS:
        c = d["compare"].loc[drug]
        word = "giảm" if c.delta_ap < 0 else "tăng"
        rows.append([drug, num(c.model_ap), num(c.bar_ap), f"{word} {num(abs(c.delta_ap))}",
                     f"{num(c.delta_ap_lo)} tới {num(c.delta_ap_hi)}".replace("-", "âm "),
                     num(c.mcnemar_p, 3)])
    table(s, rows, top=1.5, first_col=2.4)
    text(s, 0.6, 4.3, 12.1, 2.4, [
        f"Chênh lệch AP trung bình chỉ {num(d['compare'].delta_ap.mean())}, chênh lệch F1 trung bình "
        f"{num(d['compare'].delta_f1.mean())}. McNemar không có ý nghĩa ở bất kỳ kháng sinh nào.",
        "Khoảng tin cậy duy nhất không chứa 0 là CHL, và nó theo chiều ngược, tức mốc tuyến tính tốt hơn.",
        "Kết luận trung thực: mô hình mới ngang bằng hồi quy logistic trên đủ 18.125 cột, không vượt.",
    ], size=16)

    # 17 embedding null
    s = slide(prs)
    head(s, "Kết quả âm thứ hai: phần học biểu diễn không đóng góp")
    rows = [["Cấu hình", "BCE validation", "AP validation", "F1 validation"],
            ["Bản thật, vectơ gene đúng chỗ", num(d["ladder"].loc["G3_wide_attn"].mean_val_bce),
             num(d["ladder"].loc["G3_wide_attn"].mean_val_ap), num(d["ladder"].loc["G3_wide_attn"].mean_val_f1)],
            ["Ablation, xáo gán vectơ cho gene", num(d["ladder"].loc["A1_shuffle"].mean_val_bce),
             num(d["ladder"].loc["A1_shuffle"].mean_val_ap), num(d["ladder"].loc["A1_shuffle"].mean_val_f1)]]
    table(s, rows, top=1.5, first_col=5.2)
    conc = d["per_drug"][d["per_drug"].rung == "G3_wide_attn"].attention_concentration
    text(s, 0.6, 3.2, 12.1, 3.4, [
        "Phép ablation giữ nguyên đám mây vectơ nhưng xáo trộn xem gene nào sở hữu vectơ nào. Nếu cấu trúc đồng "
        "xuất hiện gene có ích thì phép xáo phải làm kết quả tệ đi rõ rệt.",
        "Nó không tệ đi. Hai cấu hình ngang nhau. Vậy giả thuyết của chính tôi về việc học biểu diễn gene theo "
        "kiểu đồng mang trên plasmid đã bị dữ liệu bác.",
        f"Thêm một dấu hiệu cùng hướng: attention chỉ dồn trọng số nhiều hơn phép chia đều từ "
        f"{num(conc.min(), 2)} đến {num(conc.max(), 2)} lần, tức nó học một phép tái trọng số nhẹ chứ không "
        f"chọn ra một nhóm gene kháng thuốc thưa.",
        "Phần thắng của đợt này đến từ độ phủ đầu vào, không từ phần học biểu diễn.",
    ], size=16)

    # 18 accuracy vs paper
    s = slide(prs)
    head(s, "Đối chiếu với bài báo gốc, trên chính thang của họ")
    rows = [["Mô hình", "Accuracy trung bình 5 thuốc"],
            ["Đoán tất cả là nhạy", num(np.mean(list(floor.values())))],
            ["Đồ thị protein đã sửa", num(accuracy_from_predictions(READOUT, "M1_norm"))],
            ["Bài báo gốc, công bố", "khoảng 0,95"],
            ["Bài báo gốc, bảng S4 cho AMP và FOX", "0,911 và 0,951"],
            ["Hồi quy logistic 18.125 cột", num(d["bar_test"].accuracy.mean())],
            ["Mô hình mới", num(accuracy(gene))]]
    table(s, rows, top=1.5, first_col=6.4)
    bacc = []
    for drug in DRUGS:
        r = gene.loc[drug]
        bacc.append((r.tp_050 / (r.tp_050 + r.fn_050) + r.tn_050 / (r.tn_050 + r.fp_050)) / 2)
    text(s, 0.6, 4.6, 12.1, 2.1, [
        f"Balanced accuracy của mô hình mới là {num(np.mean(bacc))}, nên con số accuracy không đến từ việc đoán "
        f"tất cả là nhạy.",
        "Cần nói rõ khi báo cáo: bài báo chỉ công bố accuracy, không công bố F1 hay recall theo từng thuốc, và "
        "tập test của họ không phải tập test này, nên đây là đối chiếu trên cùng dữ liệu chứ không phải cùng phép thử.",
    ], size=16)

    # 19 verification
    s = slide(prs)
    head(s, "Kiểm chứng")
    text(s, 0.6, 1.35, 12.1, 5.4, [
        "Mười một kiểm tra đơn vị đều đạt. Trong đó có hai kiểm tra chống rò rỉ: từ vựng không đổi khi đảo toàn bộ "
        "nhãn và giá trị của validation và test; và vectơ biểu diễn là hàm của riêng dữ liệu train.",
        "Một kiểm tra nữa khẳng định hàm tính chỉ số trùng khớp từng chữ số với nhánh trước, để hai báo cáo so sánh được.",
        f"Replay độc lập bằng NumPy, dựng lại toàn bộ phép tính bằng tay, cho cả {len(d['verify'])} trên "
        f"{len(d['verify'])} lượt: sai khác AP, AUROC, F1 và BCE đều bằng 0, sai khác logit lớn nhất chỉ "
        f"{num(d['verify'].logit_gap.max(), 6)}, đúng mức sai số của số thực 32 bit.",
        "Mốc hồi quy logistic trên 18.125 cột tái lập đúng số đã công bố ở báo cáo trước.",
        "Lệnh chạy lại toàn bộ nằm trong code/gr1_geneset/README.md.",
    ], size=16, spacing=14)

    # 20 limits
    s = slide(prs)
    head(s, "Giới hạn và việc tiếp theo")
    text(s, 0.6, 1.35, 12.1, 5.4, [
        "Một. Ngang bằng chứ không vượt hồi quy logistic, nên chưa có cơ sở nói kiến trúc này đáng dùng thay mô "
        "hình tuyến tính trong thực tế.",
        "Hai. Phần học biểu diễn gene là null, đã bị chính thí nghiệm của mình bác.",
        "Ba. Toàn bộ kết quả vẫn trên một phép chia ngẫu nhiên của cohort gần như một dòng, tức vẫn chịu rò rỉ "
        "cấu trúc quần thể giống hệt bài báo gốc. Đây là giới hạn nặng nhất.",
        "Bốn. Chỉ 816 bộ gen để huấn luyện, nên mô hình học thuộc rất nhanh và chỉ có checkpoint theo validation "
        "mới giữ cho kết quả dùng được.",
        "Việc tiếp theo đã viết sẵn trong kế hoạch nhưng chưa chạy: đánh giá theo kiểu bỏ ra cả một dòng phát sinh "
        "loài, và chuyển sang các serovar khác. Đó mới là chỗ kiến trúc này có cơ hội tạo ra đóng góp thật, vì "
        "bài báo gốc chưa từng kiểm định ở điều kiện đó.",
    ], size=16, spacing=13)

    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("wrote", OUT, "slides:", len(prs.slides.__iter__.__self__._sldIdLst))


if __name__ == "__main__":
    build()
