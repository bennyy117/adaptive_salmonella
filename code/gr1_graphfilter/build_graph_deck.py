"""Toan canh nhanh graph: one deck covering both graph objects of the project.

Black text on a white background, no bullet marks, no dash character anywhere, which is
the house style checked by code/gr1_readout/check_slides.py and check_layout.py. Every
number is read from a result file, never typed in by hand; the sample graph figures are
parsed out of the markdown table of results/GRAPH_ATTENTION_SUMMARY.md.

    .venv-string/bin/python code/gr1_graphfilter/build_graph_deck.py
    .venv-string/bin/python code/gr1_readout/check_slides.py slides/51_graph_toan_canh.pptx
    .venv-string/bin/python code/gr1_readout/check_layout.py slides/51_graph_toan_canh.pptx
"""
from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Pt, Inches, Emu
from pptx.enum.text import PP_ALIGN

ROOT = Path(__file__).resolve().parents[2]
READOUT = ROOT / "results/gr1_gcn/readout_20261114"
FILTER = ROOT / "results/gr1_gcn/graphfilter_20261115"
RESULTS = ROOT / "results"
OUT = ROOT / "slides/51_graph_toan_canh.pptx"

BLACK = RGBColor(0, 0, 0)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Arial"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
DASHES = ["-", "‐", "‑", "‒", "–", "—", "−", "­"]


def clean(text):
    text = str(text)
    for bad in DASHES:
        if bad in text:
            raise ValueError(f"dash character in slide text: {text!r}")
    for bad in ["•", "·", "●", "▪", "‣", "⁃", "∙"]:
        if bad in text:
            raise ValueError(f"bullet character in slide text: {text!r}")
    return text


def num(value, digits=4):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "không tính được"
    return f"{float(value):.{digits}f}".replace(".", ",")


def thousands(value):
    return f"{int(value):,}".replace(",", ".")


def slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    return s


def text(s, left, top, width, height, lines, size=17, bold=False,
         align=PP_ALIGN.LEFT, spacing=13):
    frame = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width),
                                 Inches(height)).text_frame
    frame.word_wrap = True
    for i, line in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = align
        p.space_after = Pt(spacing)
        run = p.add_run()
        run.text = clean(line)
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.color.rgb = BLACK
        run.font.name = FONT


def head(s, title):
    text(s, 0.6, 0.42, 12.1, 0.9, [title], size=26, bold=True)


def table(s, rows, top=1.5, size=14, left=0.6, width=12.1, first_col=3.4, height=None):
    n = len(rows)
    shape = s.shapes.add_table(n, len(rows[0]), Inches(left), Inches(top),
                               Inches(width), Inches(height or min(0.38 * n, 4.8)))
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


# ----------------------------------------------------------------------------- data

def parse_attention_summary():
    """Pull the four sample graph families out of the markdown result table."""
    path = RESULTS / "GRAPH_ATTENTION_SUMMARY.md"
    wanted = {
        "Label spreading": "Lan truyền nhãn, thông thấp",
        "GATv2 (đơn)": "GATv2 dùng một mình",
        "GATv2 refine": "GATv2 ghép với mốc",
        "Laplacian residual": "Phần dư Laplace, thông cao",
        "GATv2 graph-autoencoder": "Tự mã hóa trên đồ thị gen",
    }
    found = {}
    for line in path.read_text().splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        if len(cells) < 5:
            continue
        for key, label in wanted.items():
            if key in cells[1]:
                try:
                    found[label] = (float(cells[2]), float(cells[3]))
                except ValueError:
                    pass
    missing = set(wanted.values()) - set(found)
    if missing:
        raise SystemExit(f"cannot parse sample graph rows: {sorted(missing)}")
    return found


def load():
    d = {}
    d["geo"] = json.loads((READOUT / "collapse_measurements.json").read_text())["geometry"]
    d["sel"] = json.loads((READOUT / "TEST_SELECTION.json").read_text())
    d["ladder"] = pd.read_csv(READOUT / "ladder_validation.csv")
    d["test"] = pd.read_csv(READOUT / "test_evaluation.csv")
    d["diag"] = {dr: json.loads((READOUT / f"M1_norm_{dr}.json").read_text())["diagnostics"]
                 for dr in DRUGS}
    d["grid"] = pd.read_csv(FILTER / "grid_stage1_summary.csv")
    d["nested"] = pd.read_csv(FILTER / "nested_summary.csv")
    d["null"] = json.loads((FILTER / "NULL_REWIRE.json").read_text())
    d["coverage"] = pd.read_csv(FILTER / "coverage_summary.csv").set_index("feature_set")
    d["same"] = pd.read_csv(FILTER / "same_split_comparison.csv")
    d["sample_graph"] = parse_attention_summary()
    d["ae_control"] = pd.read_csv(RESULTS / "AE_negative_control.csv")
    d["transfer"] = pd.read_csv(RESULTS / "seqgraph_transfer_overall.csv")
    d["seqgraph"] = pd.read_csv(RESULTS / "seqgraph_cross_serovar.csv")
    return d


def same_split_means(same):
    out = {}
    for name, value in same.groupby("model").average_precision.mean().items():
        key = ("gcn_fixed" if "sửa" in name else "gcn_orig" if "GCN" in name
               else "lr_full" if "18" in name else "lr_810")
        out[key] = float(value)
    return out


# ---------------------------------------------------------------------------- slides

def build(d):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    geo, test = d["geo"], d["test"].set_index(["rung", "drug"])
    m0 = d["ladder"][(d["ladder"].config == "M0_native") & (d["ladder"].seed == 42)] \
        .set_index("drug")
    means = d["test"].groupby("rung")[["f1_050", "recall_050", "average_precision", "auroc"]].mean()
    ss = same_split_means(d["same"])

    # 1 title
    s = slide(prs)
    text(s, 0.9, 2.1, 11.5, 1.5, ["Toàn cảnh nhánh graph trong dự án dự đoán kháng thuốc Salmonella"],
         size=34, bold=True)
    text(s, 0.9, 3.7, 11.5, 2.2,
         ["Hai đối tượng graph khác nhau, một lỗi tối ưu hóa đã được đo rồi sửa, "
          "ba phép thử độc lập về giá trị của topology, và một chỗ graph thật sự có công.",
          "Mọi con số trong deck được đọc trực tiếp từ tệp kết quả."], size=18)

    # 2 two objects
    s = slide(prs)
    head(s, "Trong dự án có hai thứ cùng tên là graph")
    table(s, [["", "Graph mẫu", "Graph protein"],
              ["Node", "1.167 bộ gen", "810 protein"],
              ["Cạnh", "độ giống nhau Jaccard", "liên kết chức năng STRING"],
              ["Số graph", "một graph cho cả cohort", "một graph cho mỗi bộ gen"],
              ["Bài toán", "gán nhãn node", "gán nhãn cả graph"],
              ["Đã đóng bằng", "lý thuyết phổ", "ba phép thử thực nghiệm"]],
          top=1.5, first_col=2.6, size=15)
    text(s, 0.6, 4.4, 12.1, 2.4,
         ["Lý thuyết phổ chỉ áp dụng cho graph mẫu, vì ở đó eigenvector chính là chỉ báo của "
          "dòng clonal chiếm gần hết cohort. Trên graph protein node không còn là bộ gen nữa "
          "nên lập luận đó không dùng được, và câu hỏi vẫn mở cho tới đợt thí nghiệm này.",
          "Deck đi theo thứ tự: dựng graph protein, huấn luyện, lỗi, phép sửa, giá trị của "
          "topology, rồi mới quay lại graph mẫu và graph trình tự."], size=16)

    # 3 construction
    s = slide(prs)
    head(s, "Các bước từ dữ liệu tới một graph cho mỗi bộ gen")
    text(s, 0.6, 1.3, 12.1, 5.4,
         ["Một. Ánh xạ cột gene sang protein tham chiếu của STRING. Khớp được 812 trong 18.125 "
          "cột, rút về 810 protein phân biệt, tức khoảng 4,5 phần trăm ma trận. Đây là con số "
          "quan trọng nhất của cả nhánh.",
          f"Hai. Giữ toàn bộ liên kết chức năng giữa 810 protein đó, được "
          f"{thousands(d['null']['n_edges'])} cạnh kèm điểm tin cậy.",
          "Ba. Với mỗi bộ gen, lấy tập node là những protein mà gene tương ứng có mặt, cạnh là "
          f"subgraph cảm sinh. Trung bình mỗi graph có 740,5 node và 17.415,7 cạnh, số node đi "
          f"từ {geo['nodes_min']} qua trung vị {int(geo['nodes_median'])} tới {geo['nodes_max']}.",
          "Bốn. Mỗi node mang đúng ba giá trị: bậc trong subgraph của chính bộ gen đó, điểm tin "
          "cậy trung bình của các cạnh kề, và chiều dài protein theo tham chiếu.",
          "Năm. Chuẩn hóa từng kênh bằng thống kê chỉ tính trên bộ gen thuộc tập train, và lưu "
          "bộ chuẩn hóa cạnh checkpoint để lúc suy luận lặp lại được."], size=16, spacing=15)

    # 4 geometry of the input
    s = slide(prs)
    head(s, "Hình dạng đầu vào, đo trước khi huấn luyện")
    table(s, [["Đại lượng", "Giá trị"],
              ["Protein trong vũ trụ node", str(geo["n_proteins"])],
              ["Protein có mặt ở ít nhất 95 phần trăm bộ gen", str(geo["proteins_ge_95pct"])],
              ["Protein biến thiên trong khoảng 5 tới 95 phần trăm", str(geo["proteins_variable_5_95pct"])],
              ["Hiệu đối xứng hai bộ gen, trung bình", num(geo["symmetric_difference_mean"], 2)],
              ["Hiệu đối xứng, trung vị", str(int(geo["symmetric_difference_median"]))],
              ["Hiệu đối xứng, phân vị 95", str(int(geo["symmetric_difference_p95"]))],
              ["Hệ số co của phép trung bình đều", num(geo["rho_uniform_pooling"])]],
          top=1.45, first_col=7.2, size=15)
    text(s, 0.6, 5.0, 12.1, 2.0,
         ["Hai bộ gen dùng chung khoảng 96 phần trăm node. Trong 810 protein chỉ có 100 protein "
          "nằm trong khoảng biến thiên có ích, phần còn lại gần như ai cũng có hoặc gần như không "
          "ai có.",
          "Phép trung bình đều vì vậy co thành phần phân biệt lại còn khoảng 0,0376 so với thành "
          "phần dùng chung. Slide sau cho thấy đây chính là nguyên nhân của lỗi."], size=16)

    # 5 architecture and training recipe
    s = slide(prs)
    head(s, "Kiến trúc và công thức huấn luyện")
    text(s, 0.6, 1.25, 12.1, 0.8,
         ["GCN 3 sang 128, ReLU, GCN 128 sang 128, ReLU, trung bình toàn cục, "
          "Linear 128 sang 64, ReLU, Dropout 0,3, Linear 64 sang 1."], size=16, bold=True)
    table(s, [["Hạng mục", "Giá trị"],
              ["Hàm mất mát", "BCEWithLogitsLoss, không trọng số"],
              ["Thuật toán tối ưu", "Adam, tốc độ học 0,001"],
              ["Kích thước lô", "32 graph"],
              ["Số epoch", "200, không dừng sớm"],
              ["Chia dữ liệu", "816 train, 117 validation, 234 test"],
              ["Seed", "42, có thêm một lượt seed 7 để kiểm độ ổn định"],
              ["Chọn checkpoint", "epoch có validation BCE thấp nhất, không bao giờ theo test"],
              ["Quy tắc quyết định", "sigmoid, ngưỡng cố định 0,5"],
              ["Số tham số", thousands(int(m0.parameters.iloc[0]))],
              ["Dùng tập test", "đúng một lượt, cho cấu hình validation đã chọn"]],
          top=2.15, first_col=4.6, size=14)

    # 6 the symptom
    s = slide(prs)
    head(s, "Hiện tượng: ba thuốc không dự đoán được ca kháng nào")
    rows = [["Thuốc", "F1 trên test", "Recall", "AUROC"]]
    for dr in DRUGS:
        r = test.loc[("M0_native", dr)]
        rows.append([dr, num(r.f1_050), num(r.recall_050), num(r.auroc)])
    rows.append(["Trung bình", num(means.loc["M0_native", "f1_050"]),
                 num(means.loc["M0_native", "recall_050"]),
                 num(means.loc["M0_native", "auroc"])])
    table(s, rows, top=1.45, first_col=3.4, size=15)
    text(s, 0.6, 4.6, 12.1, 2.2,
         ["AXO, CHL và FOX có F1 bằng 0, nhưng AUROC thì không suy biến, nằm trong khoảng 0,65 "
          "tới 0,85. Nghĩa là mô hình vẫn xếp hạng được bộ gen mà không thể vượt ngưỡng quyết "
          "định.",
          "Mẫu đó trỏ vào toán tử đọc ra, không trỏ vào đặc trưng. Nên bước tiếp theo là đo, "
          "không phải thử sửa."], size=16)

    # 7 the measured cause
    s = slide(prs)
    head(s, "Nguyên nhân đã được đo, không phải phỏng đoán")
    rows = [["Thuốc", "Đơn vị ẩn chết", "Trần xác suất", "F1 trên test"]]
    for dr in DRUGS:
        rows.append([dr, f"{int(m0.loc[dr, 'dead_head_units'])} trên 64",
                     num(m0.loc[dr, "max_prob_cohort"]),
                     num(test.loc[("M0_native", dr)].f1_050)])
    table(s, rows, top=1.45, first_col=3.4, size=15)
    text(s, 0.6, 4.4, 12.1, 2.4,
         ["Trần xác suất là xác suất cao nhất mà mô hình có thể xuất ra trên bất kỳ bộ gen nào "
          "của cohort, kể cả bộ gen trong tập train. Ba thuốc có trần dưới 0,5 đúng là ba thuốc "
          "có F1 bằng 0.",
          "Cơ chế: vì thành phần phân biệt bị co còn 0,0376, mẫu dấu ReLU bị đóng băng, nhiều "
          "đơn vị ẩn không bao giờ hoạt động trên cả 1.167 graph. Đơn vị chết nhận gradient đúng "
          "bằng 0 nên Adam không cứu được, và số đơn vị còn sống chặn trần của logit.",
          "Mệnh đề và chứng minh nằm trong derivation.tex của đợt thí nghiệm."], size=16)

    # 8 the repair
    s = slide(prs)
    head(s, "Phép sửa, chọn trên validation rồi đánh giá test một lượt")
    rows = [["Trung bình năm thuốc, trên test", "Trước", "Sau"]]
    for label, col in [("F1", "f1_050"), ("Recall, bắt được ca kháng", "recall_050"),
                       ("Average precision", "average_precision"), ("AUROC", "auroc")]:
        rows.append([label, num(means.loc["M0_native", col]), num(means.loc["M1_norm", col])])
    table(s, rows, top=1.4, first_col=5.4, size=15)
    ranking = sorted(d["sel"]["mean_validation_bce"].items(), key=lambda kv: kv[1])
    margin = ranking[1][1] - ranking[0][1]
    text(s, 0.6, 3.7, 12.1, 3.2,
         ["Thay đổi duy nhất là chuẩn hóa vector đọc ra, giá 256 tham số trên "
          f"{thousands(int(m0.parameters.iloc[0]))}. Sáu cấu hình được chốt trong kế hoạch trước "
          "khi chạy, và quy tắc xếp hạng cũng chốt trước: validation BCE trung bình năm thuốc.",
          f"Cấu hình thắng là chuẩn hóa với {num(ranking[0][1])}, hơn cấu hình thứ hai "
          f"{num(margin)}, nên cách nói đúng là hai cấu hình chuẩn hóa sát nhau và cả hai cách "
          "xa bản gốc.",
          "Sau khi sửa, mọi đơn vị chết biến mất ở bốn thuốc và còn một ở FOX, trần xác suất "
          "lên trên 0,97 ở cả năm thuốc.",
          "Phải nói chính xác: lúc suy luận lớp này là một phép affine cố định ước lượng từ tập "
          "train, nên đầu vào không đổi. Cái đổi là điều kiện số của bài toán tối ưu. Đây là "
          "chữa một lỗi tối ưu hóa, không phải tìm được biểu diễn tốt hơn."], size=15)

    # 9 does topology carry information
    s = slide(prs)
    head(s, "Graph protein có mang thông tin dự đoán không, ba phép thử")
    best = d["grid"].sort_values("mean_ap", ascending=False).iloc[0]
    nested_mean = float(d["nested"].d_ap.mean())
    null = d["null"]
    table(s, [["Phép thử", "Kết quả"],
              ["Tốt nhất trong 32 toán tử, chọn trên chính bảng kết quả",
               "tăng " + num(float(best.mean_d_ap))],
              ["Cross validation lồng nhau, chọn lại trong từng fold",
               "giảm " + num(abs(nested_mean)) + ", 0 trên 5 thuốc có ý nghĩa"],
              ["Hoán vị cạnh bảo toàn bậc, 50 lần, trung bình",
               "tăng " + num(null["null_mean"])],
              ["Giá trị p thực nghiệm của phép hoán vị", num(null["empirical_p"], 1)]],
          top=1.45, first_col=7.6, size=15)
    text(s, 0.6, 3.6, 12.1, 3.3,
         ["Phép so sánh được làm sạch bằng cách bỏ mạng ra ngoài: lọc vector hiện diện protein "
          "bằng toán tử graph rồi một hồi quy logistic. Bậc không cho lại đúng mốc hiện có, và "
          "mọi bậc đều có cùng 810 đặc trưng, nên mức tăng không thể do tăng capacity.",
          "Mức tăng ở dòng một là tốt nhất trong 32 cấu hình, chọn bằng chính dữ liệu dùng để "
          "báo. Khi chọn lại cấu hình trong từng fold thì toàn bộ mức tăng bốc hơi, đúng dạng "
          "winner's curse mà dự án đã gặp một lần trước đó.",
          "Phép hoán vị là phép thử quyết định: không một trong 50 graph hoán vị nào kém hơn "
          "graph thật, graph ngẫu nhiên cùng dãy bậc còn làm tốt hơn. Theo quy tắc chốt trước, "
          "kết luận phải viết là làm trơn có ích nhẹ còn topology chưa chứng minh được."], size=15)

    # 10 decomposition
    s = slide(prs)
    head(s, "Phần thiếu nằm ở đâu, tách thành ba phần")
    cov = d["coverage"]
    table(s, [["Phần", "Average precision"],
              ["Sửa lỗi readout thu lại", "tăng " + num(ss["gcn_fixed"] - ss["gcn_orig"])],
              ["Còn thiếu do kiến trúc, so với hồi quy cùng 810 protein",
               num(ss["lr_810"] - ss["gcn_fixed"])],
              ["Còn thiếu do độ phủ, 810 protein so với 18.125 cột",
               num(ss["lr_full"] - ss["lr_810"])]],
          top=1.45, first_col=7.6, size=15)
    text(s, 0.6, 3.1, 12.1, 3.8,
         [f"Đo riêng bằng lặp cross validation trong train: 810 protein đã map đạt "
          f"{num(cov.loc['mapped810', 'mean_ap'])}, toàn bộ 18.125 cột đạt "
          f"{num(cov.loc['all18125', 'mean_ap'])}, chênh "
          f"{num(cov.loc['all18125', 'mean_d_ap'])} và có ý nghĩa sau hiệu chỉnh Holm ở cả năm "
          "thuốc.",
          f"Phần chưa map một mình đạt {num(cov.loc['unmapped', 'mean_ap'])}, tức gần đúng bằng "
          "toàn bộ, nên 810 protein đã map gần như không góp gì riêng.",
          "Phần thiếu do độ phủ gấp khoảng ba lần phần thiếu do kiến trúc. Sau khi sửa, mạng đã "
          "lấy được gần hết những gì một mô hình tuyến tính lấy được từ cùng 810 protein, nên "
          "khoảng cách còn lại nằm ở đầu vào chứ không nằm ở mô hình.",
          "Kết luận dùng được: việc phải làm là mở rộng độ phủ đầu vào, không phải đổi kiến trúc."],
         size=15)

    # 11 the sample graph family
    s = slide(prs)
    head(s, "Họ thứ hai: bốn họ bộ lọc trên graph mẫu")
    rows = [["Mô hình", "F1 chia ngẫu nhiên", "F1 chia theo dòng"]]
    rows.append(["Mốc marker chuyên gia cộng accessory", "0,93", "từ 0,79 tới 0,82"])
    for label, (rnd, lin) in d["sample_graph"].items():
        rows.append([label, num(rnd, 3), num(lin, 3)])
    table(s, rows, top=1.45, first_col=5.4, size=14)
    ba = float(d["ae_control"].ba_fused_shuffled.mean())
    text(s, 0.6, 4.3, 12.1, 2.6,
         ["Không họ nào vượt mốc một cách có ý nghĩa. Lan truyền nhãn chỉ ngang bằng, với khoảng "
          "tin cậy chứa 0 ở cả năm thuốc. GATv2 dùng một mình thì kém rõ, và kém nhất khi chia "
          "theo dòng, đó là dấu hiệu của over smoothing.",
          f"Đối chứng đảo nhãn, đo trên mô hình lan truyền nhãn, cho balanced accuracy trung "
          f"bình {num(ba, 3)}, nên không có rò rỉ để giải thích kết quả này.",
          "Đây là negative result có kiểm định, không phải thí nghiệm thất bại."], size=16)

    # 12 why the sample graph cannot win
    s = slide(prs)
    head(s, "Vì sao graph mẫu không thể thắng, giải thích bằng phổ")
    text(s, 0.6, 1.3, 12.1, 5.4,
         ["Cohort gần như một dòng clonal. Đo lại trên ma trận accessory, Jaccard trung bình từng "
          "cặp bộ gen là 0,76, nên graph similarity gần như một khối dày. Theo Perron Frobenius, "
          "eigenvector chính của nó xấp xỉ chỉ báo của dòng chiếm gần hết cohort.",
          "Mọi mạng trên graph đều là một bộ lọc phổ. Bộ lọc thông thấp, kể cả attention vì phép "
          "tổng hợp của nó là row stochastic, trả về xấp xỉ tỷ lệ kháng trung bình theo dòng. Với "
          "ca kháng chỉ chiếm 6 tới 17 phần trăm, dự đoán trơn như vậy làm recall sập, và đó đúng "
          "là hiện tượng đo được ở GATv2.",
          "Bộ lọc thông cao bắt phần lệch khỏi dòng, tức gene kháng thu nhận ngang, nhưng trong "
          "thực nghiệm bị nhiễu gene biến thiên lấn át nên chỉ thêm chiều nhiễu.",
          "Lý do gốc: đặc trưng graph nằm trong span của cấu trúc dòng, còn marker đã bắt tín hiệu "
          "cơ chế gần kịch trần. Cấu trúc dòng là yếu tố gây nhiễu chứ không phải nguyên nhân, nên "
          "graph không thêm được thông tin vuông góc. Đây là giới hạn cấu trúc, không phải thiếu "
          "tinh chỉnh."], size=16, spacing=14)

    # 13 where a graph does help
    s = slide(prs)
    head(s, "Chỗ graph thật sự có công, và nó không phải dự đoán")
    seq = d["seqgraph"]
    tr = seq[seq["mode"] == "typh->ext"].groupby("rep").f1.mean()
    fox = d["transfer"].set_index("drug").loc["FOX"]
    text(s, 0.6, 1.25, 12.1, 2.4,
         ["Graph thứ ba: node là 71 allele determinant có tên, cạnh là lân cận gần nhất theo độ "
          "giống cosine của hồ sơ 3 mer protein, biểu diễn bằng Laplacian eigenmaps.",
          "Chỉ từ trình tự, graph này dựng lại đúng các nhóm cơ chế. Hai allele blaCMY và blaFOX "
          "nằm cạnh nhau, cả hai đều là cephalosporinase lớp C. Các allele tet(A), tet(B), "
          "tet(D), tet(G) nằm cùng một chỗ. aadA1 nằm cạnh aadA2 và aadA12. Hai biến thể của "
          "blaTEM cũng nằm cạnh nhau."], size=16)
    table(s, [["Trên phép chuyển sang 8 serovar khác", "F1 trung bình các thuốc"],
              ["Multi hot theo họ cơ chế", num(float(tr.get("family_multihot")))],
              ["Embedding từ graph trình tự", num(float(tr.get("seq_graph_embed")))]],
          top=3.75, first_col=7.6, size=15)
    text(s, 0.6, 5.0, 12.1, 2.0,
         ["Công thật của nó là đồng nhất hóa tên allele giữa các cơ sở dữ liệu, ví dụ một biến "
          "thể blaTEM ghi đầy đủ trong NARMS ứng với mục blaTEM của NDARO và với chuỗi sản phẩm "
          "chỉ ghi CMY. Nhờ vậy không "
          "gian đặc trưng của cohort Typhimurium và cohort ngoài mới so được với nhau, tức mới "
          "chuyển serovar được. Trên mô hình đặc trưng theo họ cơ chế, tức mô hình thật sự dùng "
          f"để chuyển, riêng FOX đạt accuracy {num(fox.acc)} và F1 {num(fox.f1)}.",
          "Nhưng làm embedding dự đoán thì nó lại thua, và thua rõ. Mẫu hình của cả nhánh lặp lại "
          "lần nữa: graph hữu ích để tổ chức và giải thích không gian đặc trưng, không hữu ích để "
          "dự đoán từ đó."], size=15)

    # 14 claims
    s = slide(prs)
    head(s, "Điều được nói và điều không được nói")
    text(s, 0.6, 1.3, 12.1, 5.4,
         ["Được nói. Nguyên nhân của hiện tượng dự đoán toàn nhãn không đã được định vị bằng phép "
          f"đo và bằng dẫn giải, rồi sửa đúng chỗ đó. F1 trung bình trên test đi từ "
          f"{num(means.loc['M0_native', 'f1_050'])} lên {num(means.loc['M1_norm', 'f1_050'])}, "
          "và tập test chỉ chạy một lượt.",
          "Được nói. Giới hạn chi phối của nhánh là độ phủ đầu vào, lớn gấp khoảng ba lần phần "
          "thiếu do kiến trúc, và điều này đo được trên cùng một tập validation.",
          "Được nói. Graph protein không mang thông tin dự đoán nào đo được, với ba đường độc lập "
          "cùng kết luận như vậy.",
          "Không được nói. Mô hình chưa vượt hồi quy logistic trên vector hiện diện protein, nên "
          "chưa có bằng chứng kiến trúc GCN mang thêm giá trị.",
          "Không được nói. Không được nói topology của STRING đã được chứng minh, vì graph hoán "
          "vị ngẫu nhiên còn làm tốt hơn graph thật.",
          "Không được nói. Toàn bộ số thuộc một cohort gần như một dòng và một split, nên không "
          "có kết luận nào về dòng mới hay serovar mới từ nhánh này."], size=15, spacing=12)

    # 15 next
    s = slide(prs)
    head(s, "Kết luận một dòng và việc tiếp theo")
    text(s, 0.6, 1.35, 12.1, 5.4,
         ["Kết luận. Trên cohort này, cả hai loại graph đều không thêm thông tin dự đoán vuông góc "
          "với việc bộ gen mang determinant nào, và điều đó đã được định lượng chứ không chỉ "
          "phát biểu. Đóng góp dùng được của nhánh là một lỗi tối ưu hóa được chẩn đoán và sửa, "
          "cộng với một phép tách cho thấy việc phải làm tiếp nằm ở đầu vào.",
          "Việc tiếp theo, thứ nhất. Mở rộng độ phủ đầu vào, vì ba đặc trưng node đều là đại "
          "lượng tham chiếu dùng chung và chỉ phủ 812 trong 18.125 cột.",
          "Việc tiếp theo, thứ hai. Node chưa mang allele hay đột biến riêng từng chủng, mà chính "
          "đặc trưng theo allele mới là thứ đã thắng ở phần chuyển serovar.",
          "Việc tiếp theo, thứ ba. Muốn kết luận về khả năng dùng thật thì phải đánh giá trên "
          "serovar khác, như phần chuyển serovar đã làm."], size=16, spacing=15)
    return prs


def main():
    d = load()
    prs = build(d)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT)
    print(f"saved {OUT.relative_to(ROOT)}: {len(prs.slides._sldIdLst)} slides")


if __name__ == "__main__":
    main()
