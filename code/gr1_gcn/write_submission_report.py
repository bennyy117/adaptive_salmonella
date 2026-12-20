"""Create the short Vietnamese classification report from saved results only."""
from pathlib import Path
import csv
from docx import Document
from docx.shared import Cm, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path(__file__).resolve().parents[2]
DEST = ROOT / "submission_gr1"
doc = Document()
section = doc.sections[0]
section.page_width, section.page_height = Cm(21), Cm(29.7)
section.top_margin = section.bottom_margin = Cm(1.8)
section.left_margin = section.right_margin = Cm(1.9)
section.header_distance = section.footer_distance = Cm(.8)
normal = doc.styles["Normal"]
normal.font.name = "Calibri"
normal.font.size = Pt(11)
normal.font.color.rgb = RGBColor(0, 0, 0)
normal.paragraph_format.line_spacing = 1.08
normal.paragraph_format.space_after = Pt(7)
for name, size in [("Title", 20), ("Subtitle", 11), ("Heading 1", 13), ("Heading 2", 11)]:
    style = doc.styles[name]
    style.font.name = "Calibri"
    style.font.size = Pt(size)
    style.font.color.rgb = RGBColor(0, 0, 0)
    style.paragraph_format.space_after = Pt(6)
    if name.startswith("Heading"):
        style.paragraph_format.space_before = Pt(10)
        style.paragraph_format.keep_with_next = True
# Remove inherited decorative rules from the bundled Word template.
for style in doc.styles:
    for border in list(style.element.iter(qn("w:pBdr"))):
        border.getparent().remove(border)
doc.core_properties.title = "Thử nghiệm GCN dự đoán kháng kháng sinh trên dữ liệu Salmonella"
doc.core_properties.subject = "Báo cáo thực nghiệm ban đầu theo kiến trúc GR1"
doc.core_properties.author = ""

def p(text, style=None):
    return doc.add_paragraph(text, style)

def h(text):
    doc.add_heading(text, level=1)

def hyperlink(paragraph, text, url):
    rel = paragraph.part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
    link = OxmlElement("w:hyperlink")
    link.set(qn("r:id"), rel)
    run = OxmlElement("w:r")
    txt = OxmlElement("w:t")
    txt.text = text
    run.append(txt)
    link.append(run)
    paragraph._p.append(link)

footer = section.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
footer.add_run("Thực nghiệm GCN trên Salmonella  |  ").font.size = Pt(9)
field = OxmlElement("w:fldSimple")
field.set(qn("w:instr"), "PAGE")
footer._p.append(field)

doc.add_heading("Thử nghiệm GCN dự đoán kháng kháng sinh trên dữ liệu Salmonella", 0)
p("Báo cáo thực nghiệm ban đầu theo kiến trúc GR1    18 tháng 10 năm 2026", "Subtitle")
p("Thực nghiệm đã triển khai mô hình tích chập đồ thị GCN và hoàn thành huấn luyện cho 5 kháng sinh. Kết quả AMP đạt AUROC 0,789 và F1 0,346 trên tập test. Sản phẩm gồm mã nguồn, kết quả đầy đủ và demo chạy lại checkpoint. Khả năng nhận diện mẫu nhãn 1 còn hạn chế, nên đây là bước kiểm chứng cách triển khai và đánh giá ban đầu.")

h("1 Mục tiêu và dữ liệu")
p("Mục tiêu là chuyển kiến trúc GCN trong báo cáo GR1 sang bộ dữ liệu Salmonella của bài báo nguồn. Chỉ sử dụng 1.167 genome và 5 file nhãn nhị phân do tác giả công bố cho AMP, AUG, AXO, CHL và FOX. Nhãn 1 được giữ nguyên theo các file này, không tái mã hóa S/I/R. Mỗi kháng sinh được huấn luyện bằng một mô hình riêng.")
p("Đầu vào gốc có 18.125 cột gene accessory. Có 812 cột gene ánh xạ được vào 810 protein STRING Salmonella LT2, tương đương khoảng 4,5% số cột. Với mỗi genome, các protein hiện diện tạo thành một graph riêng; cạnh lấy từ mạng STRING v12.0 giữa các protein đó. Không đặt thêm ngưỡng điểm cạnh.")

h("2 Biểu diễn đồ thị và kiến trúc")
p("Mỗi node có ba đặc trưng: bậc của node trong graph, điểm STRING trung bình của các cạnh kề và chiều dài protein tham chiếu. Đặc trưng được chuẩn hóa bằng thống kê của node thuộc tập train. Các graph trong một batch được xử lý độc lập, không có cạnh nối giữa hai genome.")
architecture = p("GCN 3 → 128 → ReLU → GCN 128 → 128 → ReLU\nGlobal Mean Pooling\nLinear 128 → 64 → ReLU → Dropout 0,3 → Linear 64 → 1")
architecture.paragraph_format.left_indent = Cm(.35)
architecture.paragraph_format.space_before = Pt(3)
architecture.paragraph_format.space_after = Pt(9)
for run in architecture.runs:
    run.font.name = "Calibri"
    run.font.size = Pt(11)
    run.bold = True
p("GCN sử dụng adjacency không trọng số, có self loop và chuẩn hóa đối xứng. Điểm STRING được dùng qua đặc trưng trung bình tại node. Toàn bộ mạng có 25.345 tham số; sigmoid chuyển đầu ra thành xác suất khi dự đoán.")

h("3 Thiết lập thực nghiệm")
p("Chia ngẫu nhiên có phân tầng riêng cho từng thuốc với seed 42: 816 mẫu train, 117 validation và 234 test, xấp xỉ 70/10/20. Huấn luyện 200 epoch bằng Adam, learning rate 0,001, batch size 32, BCEWithLogitsLoss và ngưỡng dự đoán cố định 0,5. Checkpoint được chọn theo validation loss thấp nhất; không chọn kiến trúc hoặc ngưỡng theo điểm test. Chạy CPU với tối đa hai luồng.")

doc.add_page_break()
h("4 Kết quả phân loại trên tập test")
p("Mỗi thuốc có 234 mẫu test. Baseline chọn lớp chiếm đa số trên train rồi luôn dự đoán lớp đó trên test; ở cả 5 thuốc, lớp được chọn là 0. F1 và recall dưới đây tính cho nhãn 1.")
rows = list(csv.DictReader((DEST / "results/classification_summary.csv").open()))
headers = ["Thuốc", "Nhãn 1\ntrên test", "Acc\nbaseline", "Acc\nGCN", "Recall", "F1", "AUROC"]
table = doc.add_table(rows=1, cols=7)
table.alignment = WD_TABLE_ALIGNMENT.CENTER
table.autofit = False
widths = [1.5, 2.5, 2.8, 2.8, 2.4, 2.3, 2.9]
for cell, text, width in zip(table.rows[0].cells, headers, widths):
    cell.text = text
    cell.width = Cm(width)
for row in rows:
    cells = table.add_row().cells
    values = [row["drug"], row["n_positive"], *[f"{float(row[k]):.3f}" for k in ["majority_accuracy", "accuracy", "recall", "f1", "auroc"]]]
    for cell, text, width in zip(cells, values, widths):
        cell.text = text.replace(".", ",")
        cell.width = Cm(width)
for i, row in enumerate(table.rows):
    for cell in row.cells:
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        tcpr = cell._tc.get_or_add_tcPr()
        borders = OxmlElement("w:tcBorders")
        for side in ["top", "left", "bottom", "right"]:
            edge = OxmlElement(f"w:{side}")
            edge.set(qn("w:val"), "single")
            edge.set(qn("w:sz"), "4")
            edge.set(qn("w:color"), "D9D9D9")
            borders.append(edge)
        tcpr.append(borders)
        margins = OxmlElement("w:tcMar")
        for side in ["top", "bottom", "left", "right"]:
            margin = OxmlElement(f"w:{side}")
            margin.set(qn("w:w"), "85")
            margin.set(qn("w:type"), "dxa")
            margins.append(margin)
        tcpr.append(margins)
        if i == 0:
            shade = OxmlElement("w:shd")
            shade.set(qn("w:fill"), "E7EDF2")
            tcpr.append(shade)
        for paragraph in cell.paragraphs:
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            paragraph.paragraph_format.space_after = Pt(0)
            paragraph.paragraph_format.line_spacing = 1.05
            for run in paragraph.runs:
                run.font.size = Pt(10)
                run.bold = i == 0
    no_split = OxmlElement("w:cantSplit")
    row._tr.get_or_add_trPr().append(no_split)
caption = p("Acc là accuracy. F1 bằng 0 khi không có dự đoán đúng cho nhãn 1; các giá trị trong bảng làm tròn đến ba chữ số thập phân.")
caption.paragraph_format.space_before = Pt(5)
caption.runs[0].font.size = Pt(9)
p("AMP có accuracy 85,47%, cao hơn baseline 82,91%, nhưng chỉ phát hiện 9/40 mẫu nhãn 1, bỏ sót 31 mẫu và có 3 dự đoán dương sai. AUG chỉ phát hiện 2/28 mẫu nhãn 1. Với AXO, CHL và FOX, mô hình dự đoán toàn nhãn 0 tại ngưỡng 0,5 nên F1 và recall đều bằng 0, dù accuracy đạt 89–94%.")
p("AUROC dao động 0,649–0,848, cho thấy điểm dự đoán có khả năng phân hạng ở mức ban đầu trên split này. Tuy nhiên, kết quả tại ngưỡng cố định cho thấy mô hình chưa nhận diện tốt lớp ít mẫu. Chưa có căn cứ kết luận mô hình vượt phương pháp của bài báo nguồn.")

h("5 Sản phẩm đã hoàn thành và kiểm tra")
p("Gói kèm theo có mã nguồn huấn luyện, metrics và dự đoán của đủ 5 thuốc, checkpoint AMP và demo.py. Demo chạy suy luận trên 12 mẫu đầu của tập AMP test, không chọn theo nhãn, và tái tạo dự đoán gốc với sai lệch xác suất tối đa dưới 10⁻⁵. Demo chỉ minh họa cách chạy; bảng trên sử dụng đủ tập test. Hai kiểm tra kỹ thuật về hoán vị node và tính độc lập giữa các graph trong batch đều đạt.")

h("6 Giới hạn và bước tiếp theo")
p("Đây là chuyển kiến trúc GR1 sang Salmonella, chưa tái lập đầy đủ bước lọc AMR/VFDB trong báo cáo GR1. Mức phủ gene còn thấp; chiều dài protein lấy từ tham chiếu. Có 1.045 graph khác nhau trên 1.167 mẫu và có graph trùng giữa train và test, trong đó AMP có 28/234 graph test đã xuất hiện ở train. Một seed và split ngẫu nhiên chưa đánh giá được khả năng tổng quát hóa sang dòng mới. Bước tiếp theo phù hợp là hoàn thiện chú giải và ánh xạ protein trước khi đánh giá lại trên split độc lập.")

h("Nguồn đối chiếu")
source = p("Báo cáo cuối kì GR1, trang 42–46, dùng đối chiếu kiến trúc. Dữ liệu và nhãn: ")
hyperlink(source, "repository bài báo Salmonella", "https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/e32c4d159772c954339731a35130d67629238d22")
source.add_run(" tại commit e32c4d159772c954339731a35130d67629238d22. Nguồn và hash đầu vào được lưu trong results/manifest.json; số liệu báo cáo lấy từ kết quả phân loại đã hoàn tất.")
for run in source.runs:
    run.font.size = Pt(9)

path = DEST / "Bao_cao_thu_nghiem_GCN.docx"
doc.save(path)
print(path)
