"""Deck 53: lo hong tim thay khi ra lai pipeline tu du lieu den mo hinh, va viec da lam (29/11/2026).

Cung kieu voi deck 50 va 52: chu den nen trang, khong ky hieu dau dong, van xuoi khong gach ngang.
So lieu chep tu results/SUMMARY_20261129_VI.md va results/gr1_scaling_lab_20261129/SUMMARY_VI.md.

  .venv-string/bin/python code/gr1_reads/build_gap_deck.py
"""
from pathlib import Path
import importlib.util
from pptx import Presentation
from pptx.util import Inches
from pptx.dml.color import RGBColor

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("deck50", ROOT / "code/gr1_geneset/build_detail_deck.py")
bd = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bd)
blank, text, head, table, box, arrow = bd.blank, bd.text, bd.head, bd.table, bd.box, bd.arrow
MUTED = bd.MUTED


def head(s, title, sub=None):
    """Chi giu tieu de; dong phu duoi tieu de da bo theo yeu cau ngay 29/11."""
    bd.head(s, title)
OUT = ROOT / "slides/53_lo_hong_va_viec_da_lam.pptx"


def body(s, lines, top=1.75, size=17, height=5.0, spacing=12):
    return text(s, 0.72, top, 11.9, height, lines, size=size, spacing=spacing)


def s_title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4,
         ["Rà lại pipeline từ dữ liệu đến mô hình", "Lỗ hổng tìm thấy và việc đã làm"],
         size=38, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Sau khi liệt kê toàn bộ các bước dữ liệu, code và mô hình ở deck 50 và 52, "
        "lần này đi lại từng bước trên dữ liệu thật để tìm chỗ hỏng.",
        "Mỗi phép đo có tệp chốt trước viết trước khi chạy. Dự đoán sai được giữ lại trong hồ sơ.",
    ], size=17, colour=MUTED, spacing=10)
    text(s, 0.72, 6.60, 11.9, 0.4, ["Ngày 29 tháng 11 năm 2026"], size=14, colour=MUTED)


def s_map(prs):
    s = blank(prs)
    head(s, "Lỗ hổng nằm ở đâu trên đường đi",
         "Bảy bước đã liệt kê hôm trước. Dòng dưới mỗi ô là kết quả rà lần này.")
    steps = [
        ("1  Bảng mẫu NARMS", ["4 thuốc có nhãn", "chưa từng dùng"]),
        ("2  Nhãn", ["hai định nghĩa", "cùng tồn tại"]),
        ("3  Bộ gen, chú giải", ["36 bộ gen kháng", "mà trống gene"]),
        ("4  Đặc trưng", ["không lệch tên", "theo năm"]),
        ("5  Phép chia", ["không thấy", "lỗ hổng mới"]),
        ("6  Mô hình", ["không thấy", "lỗ hổng mới"]),
        ("7  Đánh giá", ["EA của MIC", "thiếu mức sàn"]),
    ]
    left, width, gap = 0.72, 1.56, 0.163
    for i, (title, sub) in enumerate(steps):
        x = left + i * (width + gap)
        box(s, x, 2.05, width, 1.45, [title] + sub, size=12)
        if i:
            arrow(s, x - gap - 0.01, 2.77, x - 0.01, 2.77)
    box(s, 0.72, 3.95, 11.9, 0.95, [
        "Cohort ngoài, 2.675 bộ gen 8 serovar lấy từ BV BRC",
        "Lỗ hổng nặng nhất: 75,9 phần trăm ô nhãn là dự đoán của máy, không phải kết quả đo",
    ], size=14)
    body(s, [
        "Lỗ hổng mới dồn vào các bước đầu, nơi dữ liệu và nhãn được tạo ra. "
        "Phép chia và mô hình đã được tấn công nhiều lần từ ngày 15 đến ngày 21 tháng 11, lần này không thấy gì thêm.",
        "Nghĩa là giới hạn hiện tại của dự án là chất lượng nhãn và dữ liệu, không phải kiến trúc mạng.",
    ], top=5.20, size=15.5, height=1.6, spacing=8)


def s_summary(prs):
    s = blank(prs)
    head(s, "Sáu lỗ hổng và việc đã làm với từng cái", "Xếp theo mức ảnh hưởng tới kết luận của dự án.")
    table(s, [
        ["Bước", "Lỗ hổng tìm thấy", "Việc đã làm"],
        ["Nhãn cohort ngoài", "75,9 phần trăm ô nhãn là dự đoán của mô hình BV BRC",
         "Tải lại, tách nhãn đo thật, đo lại các kết quả chính"],
        ["Bộ gen, chú giải", "36 bộ gen kháng mà không có gene kháng nào",
         "Map read thô để xem gene có bị rơi khi lắp ráp không"],
        ["Nhãn nội bộ", "Hai nhánh code dùng hai cách xử lý mức trung gian I",
         "Đo ra khác biệt, giải thích bằng allele"],
        ["Bảng mẫu NARMS", "Nhãn của STR, NAL, COT, GEN có sẵn mà chưa dùng",
         "Thử luật và mô hình trên STR ở cả hai cohort"],
        ["Đánh giá MIC", "EA 0,969 báo mà không có mức sàn", "Tính mức sàn và EA trên ca khó"],
        ["Kết luận ngày 18 tháng 11", "Đường cong mở rộng cohort đo trên nhãn máy",
         "Chạy lại trên nhãn đo thật, gắn đính chính 9 tệp"],
    ], top=1.85, first_col=2.6, size=13.5, row_height=0.62)


def s_gap1(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 1: nhãn cohort ngoài phần lớn là dự đoán của máy",
         "Bước tải dữ liệu từ tháng 9 lấy cột kiểu hình mà không lọc cột evidence.")
    body(s, [
        "Bước tải dữ liệu từ tháng 9 lấy cột kiểu hình mà không lọc cột evidence. "
        "BV BRC lưu hai loại bản ghi cho cùng một bộ gen: Laboratory Method là kết quả đo, "
        "Computational Method là kiểu hình do mô hình XGBoost của chính BV BRC dự đoán.",
        "20.286 trên 26.732 ô nhãn, tức 75,9 phần trăm, chỉ có dự đoán của máy. Serovar Saintpaul không có nhãn đo thật nào.",
        "Trong 668 ô mà máy và phòng thí nghiệm lệch nhau, nhãn dự án đang dùng đi theo máy ở 583 ô.",
        "Máy trùng với kết quả đo ở mức 0,94 trở lên cho 8 thuốc, nhưng chỉ 0,677 ở CHL và 0,638 ở GEN.",
        "Vì vậy thứ trước đây gọi là nhãn trộn phương pháp hay lỗi AST ở CHL, GEN và NAL của Anatum "
        "thực ra là lỗi của mô hình BV BRC.",
        "Số bộ gen có nhãn đo thật chỉ từ 423 đến 826 mỗi thuốc, trên tổng 2.675.",
    ], size=16, spacing=11)


def s_gap1_effect(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 1: kết quả nào còn đứng, kết quả nào bị bào mòn",
         "Huấn luyện trên Typhimurium, kiểm thử trên cohort ngoài, trung bình 7 thuốc.")
    table(s, [
        ["Nhãn kiểm thử (huấn luyện Typhimurium, kiểm thử cohort ngoài, 7 thuốc)", "Accuracy", "AUC", "Tỉ lệ bỏ sót ca kháng"],
        ["Đang dùng, lẫn nhãn máy", "0,9537", "0,9382", "0,2522"],
        ["Chỉ nhãn đo thật", "0,9581", "0,9709", "0,2155"],
        ["Chỉ nhãn broth dilution", "0,9653", "0,9704", "0,2110"],
    ], top=1.85, first_col=4.4, size=14, row_height=0.42)
    body(s, [
        "Còn đứng: con số chuyển serovar đầu bảng, và mọi kết quả trên nhãn broth, vì chỉ bản ghi đo thật mới có tên phương pháp.",
        "Bị bào mòn: phần hơn về AP của mô hình học so với luật tra catalog, không tính CHL và FIS, "
        "từ 0,0554 trên nhãn đang dùng xuống còn 0,0043 trên nhãn đo thật.",
        "Tức là phần lớn lợi thế của mô hình học trước đây là học cách bắt chước mô hình của BV BRC.",
        "Trên nhãn đo thật, không tính FIS, luật bỏ sót 2,2 phần trăm ca kháng, mô hình học bỏ sót 11,7 phần trăm.",
    ], top=3.95, size=15.5, height=3.0, spacing=10)


def s_rerun(prs):
    s = blank(prs)
    head(s, "Việc đã làm: chạy lại đường cong ngày 18 tháng 11 trên nhãn đo thật",
         "Code gốc không sửa, chỉ đổi nhãn. Còn 24 ô đủ lực thay vì 39.")
    table(s, [
        ["Kết luận ngày 18 tháng 11", "Trên nhãn đo thật", "Phán xử"],
        ["Thêm bộ gen gần như vô ích", "Không đủ bộ gen có nhãn đo thật để đo", "Không còn chỗ dựa"],
        ["175 bộ gen đạt 96,9 phần trăm AP", "175 lên 557 bộ gen: AP tăng 0,0251, bỏ sót 0,30 xuống 0,17",
         "Không tái lập"],
        ["Đa dạng serovar tăng AP 0,0628", "Tăng 0,0280 khi khớp ngân sách 60 bộ gen", "Cùng chiều, nhỏ hơn"],
        ["Mô hình học hơn luật 0,1600 AP", "Còn 0,0906, gần như toàn bộ từ FIS", "Sáu thuốc kia không phân định"],
        ["Ra ngoài serovar không mất AP", "Vẫn đúng", "Tái lập"],
    ], top=1.85, first_col=3.9, size=13.5, row_height=0.62)
    body(s, [
        "Code gốc không sửa, chỉ đổi nhãn. Còn 24 ô đủ lực thay vì 39. "
        "Hai câu không được nói nữa: thu thêm bộ gen là vô ích, và 175 bộ gen là đủ.",
        "Con số 0,0280 là phép đo bổ sung, thêm sau khi thấy bản chạy nguyên văn lẫn số lượng với đa dạng.",
    ], top=5.75, size=15, height=1.2, spacing=8)


def s_gap2(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 2: 36 bộ gen kháng thuốc mà không có gene kháng",
         "27 trong 36 bộ gen thuộc năm 2015 và 2016. Câu hỏi: gene có bị rơi khi lắp ráp không.")
    body(s, [
        "27 trong 36 bộ gen thuộc năm 2015 và 2016, nên câu hỏi là gene có bị rơi khi lắp ráp không. "
        "Việc đã làm: tải read thô từ ENA, lấy 600.000 read đầu của mỗi bộ gen, độ sâu khoảng 30 lần, "
        "map vào catalog AMRFinderPlus cùng 5 đoạn nhiễm sắc thể làm mốc độ sâu.",
    ], size=16, height=1.2)
    table(s, [
        ["Phép kiểm chốt trước", "Kết quả"],
        ["Đối chứng dương: gene của bảng NARMS tìm lại được trong read", "54 trên 54"],
        ["Đối chứng âm: bộ gen nhạy có gene thu nhận", "0 trên 12"],
        ["Ca nhiều thuốc có gene giải thích kiểu hình", "1 trên 16"],
        ["Ca chỉ kháng STR có gene STR", "0 trên 14"],
    ], top=3.05, first_col=8.6, size=14, row_height=0.42)
    body(s, [
        "Giả thuyết lắp ráp thiếu bị bác. DNA được giải trình tự không mang gene, "
        "nên mức bỏ sót khoảng 3 phần trăm của cohort nội bộ không hạ được bằng tin sinh học.",
        "Ca duy nhất có gene, một chủng năm 2019, mang một integron ở độ sâu từ 0,06 đến 0,39 lần nhiễm sắc thể, tức chỉ một phần quần thể mang nó.",
        "Chưa tách được ba khả năng còn lại: mẫu đo khác mẫu giải trình tự, sai số AST, cơ chế ngoài catalog.",
    ], top=5.30, size=14.5, height=1.7, spacing=7)


def s_gap3(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 3: hai nhánh code dùng hai định nghĩa nhãn",
         "Không tài liệu nào của dự án ghi điều này. Số của AUG, CHL, FOX ở hai nhánh không so được với nhau.")
    table(s, [
        ["Nhánh", "Xử lý mức trung gian I", "Ca dương AUG", "CHL", "FOX"],
        ["Graph, tập gene, lineage", "Gộp I vào R, theo tệp nhãn bài báo gốc", "139", "126", "71"],
        ["Trình tự, chú giải lại, mở rộng cohort", "Bỏ I", "71", "115", "63"],
    ], top=1.95, first_col=4.2, size=13.5, row_height=0.46)
    body(s, [
        "Mức trung gian của AUG không phải nhiễu mà là chuyện allele:",
    ], top=3.55, size=16, height=0.5)
    table(s, [
        ["Allele mang", "MIC của AUG", "Phân loại"],
        ["blaCMY-2", "32 ở 66 trên 66 bộ gen", "Kháng"],
        ["blaCARB-2", "16 ở 64 trên 72 bộ gen", "Trung gian"],
        ["blaTEM-1B", "8 ở 38 trên 43 bộ gen", "Nhạy"],
    ], top=4.10, first_col=3.0, size=13.5, row_height=0.42)
    body(s, [
        "Điều này giải thích vì sao các ca bỏ sót AUG ở nhánh lineage dồn vào bộ gen mang blaCARB-2. "
        "Chưa tài liệu nào của dự án ghi điều này, nên từ nay mỗi con số AUG, CHL, FOX phải ghi kèm nhánh và định nghĩa nhãn.",
    ], top=6.00, size=15, height=1.0)


def s_gap4(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 4: nhãn của bốn thuốc có sẵn mà chưa dùng, và STR là thuốc khó",
         "Cột Resistance Pattern của bảng NARMS ghi ca kháng: STR 153, NAL 28, COT 23, GEN 13.")
    table(s, [
        ["Streptomycin", "Bắt đúng", "Bỏ sót", "Báo nhầm"],
        ["Nội bộ, dự đoán chính thức của NARMS", "124", "29", "38"],
        ["Nội bộ, hồi quy logistic 71 allele, chia theo dòng", "92", "61", "29"],
        ["Cohort ngoài, luật, nhãn broth đo thật, 381 bộ gen", "111", "5", "20"],
    ], top=1.95, first_col=6.6, size=14, row_height=0.42)
    body(s, [
        "Cột Resistance Pattern của bảng NARMS ghi ca kháng: STR 153, NAL 28, COT 23, GEN 13. "
        "Nội bộ: luật hỏng cả hai chiều và mô hình học không cứu được.",
        "Cohort ngoài: bất đồng là báo nhầm do aadA1. Bộ gen chỉ mang aadA kháng 52 phần trăm, "
        "còn cặp aph(3'')-Ib cộng aph(6)-Id kháng 95 phần trăm.",
        "Dự đoán của em rằng cohort ngoài cũng bỏ sót nhiều là sai: tỉ lệ bỏ sót chỉ 0,043.",
        "Hai cohort dùng hai breakpoint, 32 và 64. Giả thuyết ca bỏ sót nội bộ nằm sát breakpoint chưa chứng minh được "
        "vì bảng nội bộ không có MIC của STR.",
    ], top=4.00, size=15.5, height=3.0, spacing=10)


def s_gap5(prs):
    s = blank(prs)
    head(s, "Lỗ hổng 5: EA của MIC thiếu mức sàn, và hai kiểm tra không tìm thấy lỗi",
         "EA là tỉ lệ dự đoán MIC lệch không quá một bậc pha loãng.")
    body(s, [
        "EA là tỉ lệ dự đoán MIC lệch không quá một bậc pha loãng. "
        "Kết quả đã báo: EA trung bình 0,969, vượt ngưỡng 90 phần trăm của FDA.",
        "Mức sàn chưa từng báo: chỉ cần đoán giá trị MIC phổ biến nhất đã đạt EA từ 0,82 đến 0,94, trung bình 0,865. "
        "Riêng AXO 0,939 và FOX 0,918 tự vượt ngưỡng 90 phần trăm mà không cần mô hình.",
        "Mô hình vẫn hơn mức sàn rõ. Nhưng trên các ca có MIC khác giá trị phổ biến, EA chỉ từ 0,69 ở FOX đến 0,95.",
        "Việc cần làm khi viết báo cáo: báo EA kèm mức sàn và EA trên ca khó.",
        "Hai kiểm tra không tìm thấy lỗi: panel 71 allele không đổi cách đặt tên theo năm, "
        "và nhãn nhất quán về dược lý, không có ca nào kháng AXO hoặc FOX mà nhạy AMP.",
    ], size=16, spacing=12)


def s_honest(prs):
    s = blank(prs)
    head(s, "Dự đoán sai và sai sót trong lần rà này",
         "Giữ lại trong hồ sơ, đúng quy ước của dự án.")
    table(s, [
        ["Em đã đoán hoặc làm", "Thực tế"],
        ["Máy trùng kết quả đo dưới 0,90 ở NAL", "0,996"],
        ["Luật STR bỏ sót nhiều ở cohort ngoài", "Bỏ sót 0,043, lỗi chính là báo nhầm"],
        ["Ca STR sai nằm sát breakpoint", "Không kiểm được, panel cũ chỉ có hai mức"],
        ["Đường cong vẫn bão hoà theo số bộ gen", "AP tăng 0,0251, vượt ngưỡng 0,02 đã đặt"],
        ["Script phán xử read so tên allele với tên họ gene", "Báo sai 39 trên 54, sửa xong là 54 trên 54"],
        ["Đề xuất lớp từ chối dự đoán", "Rút lại: ca sai không có tín hiệu nào trong bộ gen"],
    ], top=1.85, first_col=6.4, size=14, row_height=0.50)
    body(s, [
        "Dự đoán đúng: nhãn lẫn dự đoán máy, giả thuyết lắp ráp thiếu bị bác, ca chỉ kháng STR không có gene.",
    ], top=5.80, size=15, height=0.9)


def s_next(prs):
    s = blank(prs)
    head(s, "Việc đã xong và việc còn lại")
    text(s, 0.72, 1.55, 11.9, 0.4, ["Đã xong"], size=18, bold=True)
    body(s, [
        "Ba phép đo có chốt trước: nhãn cohort ngoài, read thô, streptomycin.",
        "Bảng nhãn đo thật mới: results/gr1_evidence_20261129/external_labels_lab.csv.",
        "Chạy lại đường cong ngày 18 tháng 11, gắn dòng đính chính ở đầu 9 tệp tóm tắt cũ. Hai bộ kiểm tra con số cũ vẫn đạt.",
    ], top=2.05, size=15.5, height=1.9, spacing=8)
    text(s, 0.72, 4.05, 11.9, 0.4, ["Còn lại"], size=18, bold=True)
    body(s, [
        "Lấy MIC streptomycin của 1.167 bộ gen nội bộ. CDC đã chuyển NARMS Now sang nền tảng khác, chưa tìm được đường tải.",
        "Kiểm bảng nhãn ngoài của khoá luận, tệp AMR.tbl.v4, xem có lẫn nhãn máy không. Tệp không còn trong máy.",
        "Sửa slide cũ và luận văn theo các đính chính trên. Chưa commit gì.",
    ], top=4.55, size=15.5, height=2.2, spacing=8)


ORDER = [s_title, s_map, s_summary, s_gap1, s_gap1_effect, s_rerun, s_gap2, s_gap3, s_gap4,
         s_gap5, s_honest, s_next]


def build():
    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    bd.PAGE["n"] = 0
    for maker in ORDER:
        maker(prs)
    black = RGBColor(0, 0, 0)          # den tuyet doi, theo check_slides.py
    for slide in prs.slides:
        for shape in slide.shapes:
            frames = []
            if shape.has_text_frame:
                frames.append(shape.text_frame)
            if getattr(shape, "has_table", False) and shape.has_table:
                frames += [c.text_frame for r in shape.table.rows for c in r.cells]
            for frame in frames:
                for para in frame.paragraphs:
                    for run in para.runs:
                        run.font.color.rgb = black
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides._sldIdLst)} slides")


if __name__ == "__main__":
    build()
