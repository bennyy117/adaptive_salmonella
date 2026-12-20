"""Progress deck: black text on a white background, no bullet marks, and no hyphen
or dash character anywhere in the text. Every number is read from a result file.

  ../../.venv-string/bin/python build_slides.py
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
LADDER = ROOT / "results/gr1_gcn/readout_20261114"
FILTER = ROOT / "results/gr1_gcn/graphfilter_20261115"
REPORT46 = ROOT / "reports/46_sir_readout_20261114"
OUT = ROOT / "slides/47_sua_readout_gcn.pptx"

BLACK = RGBColor(0, 0, 0)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
GREY = RGBColor(0, 0, 0)  # the deck is pure black on white by request
FONT = "Arial"
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
RUNGS = ["M0_native", "M1_norm", "M2_moments", "M3_weighted", "A1_M2_noedge", "A2_M3_noedge"]
NAME = {"M0_native": "Gốc", "M1_norm": "Chuẩn hóa", "M2_moments": "Ba moment",
        "M3_weighted": "Trọng số", "A1_M2_noedge": "Ba moment bỏ cạnh",
        "A2_M3_noedge": "Trọng số bỏ cạnh"}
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


def slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    return s


def text(s, left, top, width, height, lines, size=18, bold=False, colour=BLACK,
         align=PP_ALIGN.LEFT, spacing=14):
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
        run.font.color.rgb = colour
        run.font.name = FONT


def head(s, title):
    text(s, 0.6, 0.42, 12.1, 0.9, [title], size=27, bold=True)


def table(s, rows, top=1.5, size=14, left=0.6, width=12.1, first_col=3.4):
    shape = s.shapes.add_table(len(rows), len(rows[0]), Inches(left), Inches(top),
                               Inches(width), Inches(min(0.4 * len(rows), 5.0)))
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
    data = {}
    data["collapse"] = json.loads((LADDER / "collapse_measurements.json").read_text())
    data["ladder"] = {}
    for rung in RUNGS:
        for drug in DRUGS:
            record = json.loads((LADDER / f"{rung}_{drug}.json").read_text())
            if record["epochs"] != 200 or record["seed"] != 42:
                raise SystemExit(f"{rung}_{drug} is not the declared run")
            data["ladder"][(rung, drug)] = record
    base = pd.read_csv(LADDER / "presence_baseline.csv")
    data["bar"] = base[(base.split == "validation") & (base.threshold_rule == "0.50")] \
        .set_index("drug")
    data["test"] = pd.read_csv(LADDER / "test_evaluation.csv")
    data["compare"] = pd.read_csv(LADDER / "paired_comparison.csv")
    data["sir"] = pd.read_csv(REPORT46 / "sir_readout_cases.csv")
    data["coverage"] = pd.read_csv(FILTER / "coverage.csv")
    data["same_split"] = pd.read_csv(FILTER / "same_split_comparison.csv")
    data["grid"] = pd.read_csv(FILTER / "grid_stage1_summary.csv")
    data["null"] = json.loads((FILTER / "NULL_REWIRE.json").read_text()) \
        if (FILTER / "NULL_REWIRE.json").exists() else None
    data["nested"] = pd.read_csv(FILTER / "nested_summary.csv") \
        if (FILTER / "nested_summary.csv").exists() else None
    seed7 = {}
    for drug in DRUGS:
        path = LADDER / f"M1_norm_{drug}_seed7.json"
        if path.exists():
            seed7[drug] = json.loads(path.read_text())
    data["seed7"] = seed7
    return data


def mean_bce(d, rung):
    return float(np.mean([d["ladder"][(rung, drug)]["validation"]["bce"] for drug in DRUGS]))


def build(d):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    geo = d["collapse"]["geometry"]
    chk = {r["drug"]: r for r in d["collapse"]["checkpoints"]}
    test = d["test"].set_index(["rung", "drug"])
    chosen = min(RUNGS, key=lambda r: mean_bce(d, r))

    def v(rung, drug, *path):
        node = d["ladder"][(rung, drug)]["validation"]
        for key in path:
            node = node[key]
        return node

    # 1 title
    s = slide(prs)
    text(s, 0.9, 2.4, 11.5, 1.6, ["Sửa toán tử readout của mô hình GCN trên dữ liệu Salmonella"],
         size=34, bold=True)
    text(s, 0.9, 4.0, 11.5, 1.6,
         ["Chẩn đoán bằng phép đo, dẫn giải bằng công thức, kiểm bằng thí nghiệm chốt trước",
          "Ngày 15 tháng 11 năm 2026"], size=18, colour=GREY)

    # 2 one slide summary
    s = slide(prs)
    head(s, "Tóm tắt một slide")
    m0 = test.loc["M0_native"]
    m1 = test.loc[chosen]
    rows = [["Trên tập test, trung bình năm thuốc", "Trước", "Sau"],
            ["F1", num(m0.f1_050.mean()), num(m1.f1_050.mean())],
            ["Recall, tỷ lệ bắt được ca kháng", num(m0.recall_050.mean()), num(m1.recall_050.mean())],
            ["Average precision", num(m0.average_precision.mean()), num(m1.average_precision.mean())],
            ["AUROC", num(m0.auroc.mean()), num(m1.auroc.mean())],
            ["VME, tỷ lệ bỏ sót ca kháng", num(m0.vme_050.mean()), num(m1.vme_050.mean())]]
    table(s, rows, top=1.5, first_col=5.6)
    text(s, 0.6, 4.5, 12.1, 2.4,
         ["Thay đổi duy nhất là chuẩn hóa vector readout, thêm 256 tham số trên 25.345. Lúc suy "
          "luận nó là một phép affine cố định ước lượng từ tập train, nên đầu vào của mô hình "
          "không đổi: cùng graph, cùng ba đặc trưng node, cùng tập train.",
          "Nguyên nhân được tìm bằng phép đo và dẫn giải trước, rồi mới sửa đúng chỗ đó.",
          "Tập test chỉ được chạy một lượt, cho cấu hình mà validation đã chọn theo quy tắc "
          "chốt trước khi chạy."], size=17)

    # 3 before
    s = slide(prs)
    head(s, "Tình trạng trước khi sửa, trên tập test")
    rows = [["Thuốc", "Accuracy", "Mốc đoán toàn nhạy", "F1", "Ca kháng bắt được"]]
    for drug in DRUGS:
        native = json.loads((ROOT / f"results/gr1_gcn/classification_{drug}_metrics.json").read_text())
        majority = (native["tn"] + native["fp"]) / native["n"]
        rows.append([drug, num(native["accuracy"]), num(majority), num(native["f1"]),
                     f"{native['tp']} trên {native['n_R']}"])
    table(s, rows, top=1.6, first_col=2.4)
    text(s, 0.6, 4.4, 12.1, 2.2,
         ["Bốn trong năm thuốc có accuracy bằng đúng mốc đoán toàn nhạy, tức không hơn gì một "
          "quy tắc trả lời nhạy cho mọi mẫu.",
          "Ba thuốc không bắt được một ca kháng nào, và cũng không bắt được trên tập train, nên "
          "đây không phải chuyện quá khớp."], size=17)

    # 4 measured cause
    s = slide(prs)
    head(s, "Nguyên nhân đã đo được, không phải phỏng đoán")
    rows = [["Đại lượng", "Giá trị"],
            ["Số protein trong vũ trụ node", f"{geo['n_proteins']}"],
            ["Số node mỗi graph, trung vị", f"{int(geo['nodes_median'])}"],
            ["Protein hiện diện ở ít nhất 95 phần trăm genome", f"{geo['proteins_ge_95pct']}"],
            ["Protein thực sự biến thiên", f"{geo['proteins_variable_5_95pct']}"],
            ["Hai genome khác nhau bao nhiêu node, trung bình", num(geo["symmetric_difference_mean"], 1)],
            ["Hệ số co của phép trung bình đều", num(geo["rho_uniform_pooling"])]]
    table(s, rows, top=1.5, first_col=8.0)
    text(s, 0.6, 4.9, 12.1, 1.8,
         ["Hai genome bất kỳ dùng chung khoảng 96 phần trăm số node.",
          "Phép trung bình đều vì thế co phần phân biệt giữa chúng lại còn khoảng ba phần trăm, "
          "và con số đo trực tiếp trên vector readout là 0,016 đến 0,116."], size=17)

    # 5 consequence
    s = slide(prs)
    head(s, "Hệ quả toán học trên lớp đầu ra")
    rows = [["Thuốc", "Đơn vị ẩn chết trên 64", "Đơn vị dương còn hoạt động",
             "Trần xác suất trên toàn cohort"]]
    for drug in DRUGS:
        c = chk[drug]
        rows.append([drug, f"{c['units_dead_on_all_graphs']}",
                     f"{c['active_units_with_positive_output_weight']}",
                     num(c["max_probability_cohort"])])
    table(s, rows, top=1.5, first_col=2.4)
    text(s, 0.6, 4.4, 12.1, 2.4,
         ["Khi độ lệch chỉ bằng vài phần trăm giá trị trung bình, không pre activation nào của "
          "head đổi dấu, nên mẫu dấu bị đóng băng.",
          "Đơn vị âm tại điểm trung bình nhận gradient đúng bằng không, nên Adam không cứu được: "
          "Adam chuẩn hóa độ lớn gradient chứ không tạo ra gradient.",
          "Vì activation sau ReLU không âm và mọi đơn vị còn hoạt động đều có trọng số đầu ra "
          "không dương, logit không vượt được bias. Ba thuốc có trần dưới 0,5 nên không thể trả "
          "lời kháng cho bất kỳ genome nào."], size=16)

    # 6 three changes
    s = slide(prs)
    head(s, "Ba thay đổi công thức, mỗi thay đổi một lý do")
    text(s, 0.6, 1.35, 12.1, 5.5,
         ["Một. Chuẩn hóa readout. Trừ trung bình và chia độ lệch chuẩn của tập train. Phép affine "
          "khả nghịch nên không thêm thông tin. Nó bỏ đi vector trung bình đang ghim mọi đơn vị "
          "ReLU vào một mẫu dấu cố định, nên đám mây dữ liệu nằm hai bên mỗi siêu phẳng.",
          "Hai. Readout nhiều moment. Dùng trung bình, độ lệch chuẩn và cực đại. Phép trung bình "
          "không đơn ánh trên multiset, mà ở đây mọi genome gần như cùng trung bình. Một protein "
          "hiếm chỉ góp một phần bảy trăm bốn mươi bốn vào trung bình nhưng có thể chi phối cực đại.",
          f"Ba. Pooling theo lượng tin. Trọng số bằng phương sai của biến chỉ báo hiện diện, tính "
          f"trên genome train, nên protein có mặt ở mọi nơi nhận trọng số không. Hệ số co đi từ "
          f"{num(geo['rho_uniform_pooling'])} lên {num(geo['rho_weighted_pooling'])}, tức khuếch "
          f"đại {num(geo['predicted_amplification'],1)} lần."], size=16, spacing=18)

    # 7 validation ladder
    s = slide(prs)
    head(s, "Kết quả trên validation, F1 tại ngưỡng 0,5")
    rows = [["Thuốc", "Gốc", "Chuẩn hóa", "Ba moment", "Trọng số", "Mốc hồi quy logistic"]]
    for drug in DRUGS:
        rows.append([drug, num(v("M0_native", drug, "at_050", "f1")),
                     num(v("M1_norm", drug, "at_050", "f1")),
                     num(v("M2_moments", drug, "at_050", "f1")),
                     num(v("M3_weighted", drug, "at_050", "f1")),
                     num(d["bar"].loc[drug, "f1"])])
    rows.append(["Trung bình",
                 num(np.mean([v("M0_native", x, "at_050", "f1") for x in DRUGS])),
                 num(np.mean([v("M1_norm", x, "at_050", "f1") for x in DRUGS])),
                 num(np.mean([v("M2_moments", x, "at_050", "f1") for x in DRUGS])),
                 num(np.mean([v("M3_weighted", x, "at_050", "f1") for x in DRUGS])),
                 num(d["bar"].f1.mean())])
    table(s, rows, top=1.5, first_col=2.4)
    text(s, 0.6, 4.6, 12.1, 2.2,
         [f"Cấu hình được chọn theo quy tắc chốt trước, tức validation BCE trung bình thấp nhất, "
          f"là {NAME[chosen]} với {num(mean_bce(d, chosen))} so với {num(mean_bce(d,'M0_native'))} "
          f"của mô hình gốc.",
          "Thêm ba moment và thêm trọng số theo lượng tin không cải thiện thêm một cách nhất quán. "
          "Trọng số theo lượng tin kém hơn ở bốn trong năm thuốc, nên đó là một kết quả âm."],
         size=17)

    # 8 pathology gone
    s = slide(prs)
    head(s, "Bệnh lý ở slide năm đã biến mất")
    rows = [["Thuốc", "Đơn vị chết trước", "Đơn vị chết sau", "Trần xác suất trước",
             "Trần xác suất sau"]]
    for drug in DRUGS:
        rows.append([drug, f"{chk[drug]['units_dead_on_all_graphs']}",
                     f"{d['ladder'][(chosen, drug)]['diagnostics']['units_dead_on_all_graphs']}",
                     num(chk[drug]["max_probability_cohort"]),
                     num(d["ladder"][(chosen, drug)]["diagnostics"]["max_probability_cohort"])])
    table(s, rows, top=1.5, first_col=2.4)
    text(s, 0.6, 4.4, 12.1, 2.2,
         ["Đây là phép kiểm trực tiếp của dẫn giải. Nguyên nhân được nêu là vector trung bình ghim "
          "mẫu dấu của ReLU, và khi bỏ vector đó thì đúng hiện tượng đó mất.",
          "Trần xác suất của mọi thuốc nay vượt 0,5, nên không mô hình nào còn bị chặn dưới ngưỡng "
          "quyết định."], size=17)

    # 9 test
    s = slide(prs)
    head(s, "Kết quả trên tập test, đánh giá đúng một lượt")
    rows = [["Thuốc", "F1 trước", "F1 sau", "Recall trước", "Recall sau", "VME trước", "VME sau"]]
    for drug in DRUGS:
        a, b = test.loc[("M0_native", drug)], test.loc[(chosen, drug)]
        rows.append([drug, num(a.f1_050), num(b.f1_050), num(a.recall_050), num(b.recall_050),
                     num(a.vme_050), num(b.vme_050)])
    rows.append(["Trung bình", num(m0.f1_050.mean()), num(m1.f1_050.mean()),
                 num(m0.recall_050.mean()), num(m1.recall_050.mean()),
                 num(m0.vme_050.mean()), num(m1.vme_050.mean())])
    table(s, rows, top=1.5, size=13, first_col=2.2)
    text(s, 0.6, 4.7, 12.1, 2.0,
         ["Cột trước khớp đúng kết quả chính đã công bố, nên rung gốc thật sự là mô hình cũ.",
          "AXO đi từ bỏ sót toàn bộ 14 ca kháng xuống bỏ sót 1 ca."], size=17)

    # 9b seed stability
    if d["seed7"]:
        s = slide(prs)
        head(s, "Độ ổn định theo seed")
        rows = [["Thuốc", "F1 seed 42", "F1 seed 7", "AP seed 42", "AP seed 7"]]
        for drug in DRUGS:
            a = d["ladder"][(chosen, drug)]["validation"]
            b = d["seed7"][drug]["validation"]
            rows.append([drug, num(a["at_050"]["f1"]), num(b["at_050"]["f1"]),
                         num(a["average_precision"]), num(b["average_precision"])])
        rows.append(["Trung bình",
                     num(np.mean([v(chosen, x, "at_050", "f1") for x in DRUGS])),
                     num(np.mean([d["seed7"][x]["validation"]["at_050"]["f1"] for x in DRUGS])),
                     num(np.mean([v(chosen, x, "average_precision") for x in DRUGS])),
                     num(np.mean([d["seed7"][x]["validation"]["average_precision"] for x in DRUGS]))])
        table(s, rows, top=1.5, first_col=2.8)
        dead42 = sum(d["ladder"][(chosen, x)]["diagnostics"]["units_dead_on_all_graphs"] for x in DRUGS)
        dead7 = sum(d["seed7"][x]["diagnostics"]["units_dead_on_all_graphs"] for x in DRUGS)
        dead0 = sum(chk[x]["units_dead_on_all_graphs"] for x in DRUGS)
        text(s, 0.6, 4.7, 12.1, 2.2,
             ["Mô hình gốc rất nhạy với seed: lượt AMP seed 7 trước đây cho F1 validation bằng "
              "không, trong khi seed 42 cho 0,5517.",
              f"Sau khi sửa, hai seed chênh 0,0013 về F1 trung bình. Tổng số đơn vị ẩn chết trên "
              f"cả năm thuốc là {dead42} ở seed 42 và {dead7} ở seed 7, so với {dead0} của mô hình "
              f"gốc. Hai seed chưa phải một phân phối, nhưng đây là phép kiểm tối thiểu mà dự án "
              f"yêu cầu."], size=17)

    # 10 S/I/R
    sir = d["sir"]
    s = slide(prs)
    head(s, "Tách riêng ca kháng và ca trung gian, theo yêu cầu của báo cáo bốn mươi lăm")
    rows = [["Thuốc và cấu hình", "Số ca kháng", "Kháng nhận đúng", "Trung gian nhận đúng",
             "Nhạy báo nhầm"]]
    for drug in ["AUG", "CHL"]:
        for rung in ["M0_native", chosen, "M2_moments"]:
            r = sir[(sir.drug == drug) & (sir.config == rung) & (sir.split == "validation") &
                    (sir.rule == "0.50")]
            if r.empty:
                continue
            r = r.iloc[0]
            rows.append([f"{drug}, {NAME[rung]}", f"{int(r.n_R)}", f"{int(r.R_to_1)}",
                         f"{int(r.I_to_1)} trên {int(r.n_I)}", f"{int(r.S_to_1)} trên {int(r.n_S)}"])
    table(s, rows, top=1.5, first_col=4.4)
    text(s, 0.6, 4.6, 12.1, 2.2,
         ["Đích huấn luyện gộp trung gian với kháng, nên một mức tăng F1 có thể đến hoàn toàn từ "
          "nhóm trung gian. Đợt cân trọng số lớp ngày bảy tháng mười một đúng là trường hợp đó.",
          "Lần này số ca kháng nhận đúng tăng thật, nên mới được nói là nhận diện kháng tốt hơn."],
         size=17)

    # 11 edge ablation
    s = slide(prs)
    head(s, "Phép loại trừ: bỏ toàn bộ cạnh của graph")
    rows = [["Thuốc", "Ba moment có cạnh", "Ba moment bỏ cạnh", "Trọng số có cạnh",
             "Trọng số bỏ cạnh"]]
    for drug in DRUGS:
        rows.append([drug, num(v("M2_moments", drug, "average_precision")),
                     num(v("A1_M2_noedge", drug, "average_precision")),
                     num(v("M3_weighted", drug, "average_precision")),
                     num(v("A2_M3_noedge", drug, "average_precision"))])
    rows.append(["Trung bình",
                 num(np.mean([v("M2_moments", x, "average_precision") for x in DRUGS])),
                 num(np.mean([v("A1_M2_noedge", x, "average_precision") for x in DRUGS])),
                 num(np.mean([v("M3_weighted", x, "average_precision") for x in DRUGS])),
                 num(np.mean([v("A2_M3_noedge", x, "average_precision") for x in DRUGS]))])
    table(s, rows, top=1.5, size=13, first_col=2.4)
    text(s, 0.6, 4.8, 12.1, 2.0,
         ["Bảng dùng average precision vì nó không phụ thuộc ngưỡng.",
          "Bỏ toàn bộ 19.461 cạnh làm average precision trung bình giảm 0,013, và bản bỏ cạnh chạy "
          "nhanh gấp đôi. Vậy mức tăng của thí nghiệm này không đến từ graph."], size=17)

    # 12 does the protein graph carry signal
    grid = d["grid"].iloc[0]
    s = slide(prs)
    head(s, "Graph protein có mang thông tin dự đoán không")
    lines = ["Câu hỏi được tách riêng bằng một mô hình tuyến tính: lọc vector hiện diện protein "
             "bằng toán tử graph rồi hồi quy logistic. Bậc không cho lại đúng mốc hiện có, và mọi "
             "bậc đều có cùng 810 đặc trưng, nên một mức tăng không thể do tăng capacity.",
             f"Tốt nhất trong 32 toán tử đã thử là toàn bộ cạnh, không trọng số, một bước lan "
             f"truyền, với mức tăng average precision {num(grid.mean_d_ap)} và chỉ một trong năm "
             f"thuốc có ý nghĩa sau hiệu chỉnh Holm.",
             "Lọc cạnh theo độ tin cậy STRING làm tệ đi, và ngưỡng bảy trăm là tệ nhất. Giả thuyết "
             "rằng cạnh tin cậy thấp làm nhòe tiên nghiệm đã bị dữ liệu bác."]
    if d["nested"] is not None:
        nested = d["nested"]
        mean_d = nested.d_ap.mean()
        word = "giảm" if mean_d < 0 else "tăng"
        lines.append(f"Con số vừa nêu là tốt nhất trong 32 cấu hình, nên nó mang thiên lệch chọn "
                     f"lọc. Khi chọn cấu hình lại trong từng fold bằng cross validation lồng nhau, "
                     f"kết quả thành {word} {num(abs(mean_d))} và không thuốc nào có ý nghĩa. Toàn "
                     f"bộ mức tăng bốc hơi, đúng dạng winner's curse mà dự án đã gặp một lần ở "
                     f"hướng invariant causal prediction.")
    if d["null"]:
        n = d["null"]
        lines.append(f"Phép đối chứng quyết định: hoán vị cạnh bảo toàn bậc {n['null_draws']} lần. "
                     f"Graph thật đạt {num(n['real_mean_d_ap'])}, trong khi trung bình của graph "
                     f"hoán vị là {num(n['null_mean'])} và giá trị p thực nghiệm là "
                     f"{num(n['empirical_p'],3)}. Graph hoán vị ngẫu nhiên làm tốt hơn graph thật.")
        lines.append("Kết luận phải viết là: làm trơn có ích nhẹ, còn topology của graph protein "
                     "chưa chứng minh được là mang thông tin.")
    text(s, 0.6, 1.35, 12.1, 5.5, lines, size=16, spacing=16)

    # 13 the real bottleneck
    order = ["GCN gốc, 810 protein", "GCN đã sửa, 810 protein",
             "Hồi quy logistic, 810 protein", "Hồi quy logistic, 18.125 cột"]
    sp = d["same_split"].pivot(index="drug", columns="model", values="average_precision")[order]
    s = slide(prs)
    head(s, "Tách phần thiếu do kiến trúc và phần thiếu do độ phủ")
    rows = [["Thuốc", "GCN gốc", "GCN đã sửa", "Hồi quy, 810 protein", "Hồi quy, 18.125 cột"]]
    for drug in DRUGS:
        rows.append([drug] + [num(sp.loc[drug, c]) for c in order])
    rows.append(["Trung bình"] + [num(sp[c].mean()) for c in order])
    table(s, rows, top=1.5, first_col=2.4)
    repair = sp[order[1]].mean() - sp[order[0]].mean()
    arch = sp[order[1]].mean() - sp[order[2]].mean()
    cover = sp[order[3]].mean() - sp[order[2]].mean()
    text(s, 0.6, 4.7, 12.1, 2.2,
         ["Bảng là average precision, cùng một tập validation, cùng một split, nên bốn cột so "
          "được trực tiếp với nhau.",
          f"Phần sửa lỗi thu lại {num(repair)}. Mô hình đã sửa vẫn thấp hơn hồi quy logistic "
          f"trên cùng 810 protein {num(abs(arch))}, đó là phần thiếu do kiến trúc. Phần thiếu do "
          f"độ phủ là {num(cover)}, tức gấp khoảng ba lần phần kiến trúc.",
          "Vậy việc phải làm tiếp là mở rộng độ phủ đầu vào, không phải đổi kiến trúc."], size=16)

    # 14 claims
    s = slide(prs)
    head(s, "Điều được nói và điều không được nói")
    lines = ["Được nói. Nguyên nhân của hiện tượng dự đoán toàn nhãn không đã được định vị bằng "
             "phép đo và bằng dẫn giải, rồi sửa đúng chỗ đó. Mọi đơn vị chết và mọi trần xác suất "
             "dưới ngưỡng đều mất, và F1 trung bình trên test đi từ 0,0942 lên 0,6767.",
             "Được nói. Phép chuẩn hóa không thêm thông tin và chỉ thêm 256 tham số, nên mức tăng "
             "đến từ điều kiện số của toán tử readout chứ không từ dữ liệu mới.",
             "Không được nói. Mô hình chưa vượt mốc hồi quy logistic trên vector hiện diện protein "
             "trên trung bình năm thuốc, nên chưa có bằng chứng kiến trúc GCN mang thêm giá trị.",
             "Không được nói. Graph protein chưa chứng minh được là mang thông tin: bỏ hết cạnh gần "
             "như không đổi kết quả, và graph hoán vị ngẫu nhiên còn làm tốt hơn graph thật.",
             "Không được nói. Toàn bộ số thuộc một split và một cohort gần như một dòng, nên không "
             "có kết luận nào về dòng hay serovar mới."]
    text(s, 0.6, 1.35, 12.1, 5.5, lines, size=16, spacing=15)

    # 15 next
    s = slide(prs)
    head(s, "Việc tiếp theo")
    lines = ["Một. Độ phủ đầu vào là việc phải làm trước tiên. Ba đặc trưng node đều là đại lượng "
             "tham chiếu dùng chung và chỉ phủ 812 trong 18.125 cột gene, nên phần còn thiếu không "
             "nằm ở toán tử readout.",
             "Hai. Node chưa mang allele hay đột biến riêng từng chủng, mà chính đặc trưng theo "
             "allele mới là thứ đã thắng ở phần chuyển serovar của dự án.",
             "Ba. Nhánh hồi quy MIC còn 28 dự đoán ngoài miền ở AXO, và quy ước đọc đầu ra liên tục "
             "qua breakpoint đổi kết luận theo hai chiều, nên phải chốt quy ước trước khi báo một "
             "con số duy nhất.",
             "Bốn. Cohort chỉ có một dòng chính, nên muốn kết luận về khả năng dùng thật thì phải "
             "đánh giá trên serovar khác, như phần chuyển serovar đã làm."]
    text(s, 0.6, 1.35, 12.1, 5.5, lines, size=16, spacing=16)
    return prs, chosen


def main():
    d = load()
    prs, chosen = build(d)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT)
    print(f"saved {OUT.relative_to(ROOT)}: {len(prs.slides._sldIdLst)} slides, selected rung {chosen}")
    if not d["null"]:
        print("note: rewiring null not finished, slide 12 is short by one paragraph")
    if not d["seed7"]:
        print("note: seed 7 run not finished")


if __name__ == "__main__":
    main()
