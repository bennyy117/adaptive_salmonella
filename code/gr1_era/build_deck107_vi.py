"""Deck 107, tieng Viet: dem thu nam muoi tam va nam muoi chin, khong co co che an trong chu giai rong hon, va co serovar khong phai dai dien cho gene (15 va 16/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/107_two_reviewer_questions_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Hai câu người phản biện sẽ hỏi", "và câu trả lời"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Ô bỏ sót có phải do một cơ chế mà danh mục của em không có? Một chú giải rộng hơn nhiều, do nơi khác chạy, không chỉ ra cơ chế nào. Cách "
        "đọc ấy hẹp lại, nhưng chưa đóng hẳn.",
        "Cờ serovar có phải chỉ là cách đếm gene gián tiếp? Không. Hiệu chỉnh theo lượng gene, liên hệ của nó với ô sai còn mạnh hơn. Tám dự đoán, "
        "không cái nào sai.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["15 và 16/01/2027, đêm thứ năm mươi tám và năm mươi chín"])


def gs_design(prs):
    s = blank(prs, "Tìm một cơ chế mà em có thể đã bỏ sót")
    body(s, ["Luận điểm trung tâm của bài là ở phần lớn ô bỏ sót, gene kháng đơn giản là vắng trong ADN đã giải trình tự. Phản bác hiển nhiên là "
             "một cơ chế chưa biết.",
             "Em không bác được một cơ chế chưa ai mô tả. Em hỏi được câu hẹp hơn: trong chú giải CARD của chính BV BRC, gồm cả bơm tống, gene "
             "điều hoà và gene nội tại, có yếu tố nào hay gặp ở bộ gen kháng mà không mang gene danh mục, và hiếm ở bộ gen nhạy cũng không mang "
             "gene danh mục, cho cùng một thuốc không?"], top=1.45, height=4.4)


def gs_result(prs):
    s = blank(prs, "Không có gì vượt ngưỡng")
    table(s, [
        ["Cohort ngoài, cả 2.518 bộ gen", "Số lượng"],
        ["Dòng chú giải CARD", "279.071"],
        ["Yếu tố khác nhau", "164"],
        ["Cặp thuốc và yếu tố được kiểm", "289"],
        ["Cặp vượt ngưỡng Bonferroni", "0"],
    ], top=1.3, first_col=7.4, row_h=0.46)
    body(s, ["Giá trị p nhỏ nhất, 0,02 trước hiệu chỉnh, là một gene sulfonamide trong các bộ gen kháng tetracycline: một hộp gene mang theo cho "
             "thuốc khác, không phải cơ chế tetracycline. Còn lại là protein nội tại có ở gần như mọi bộ gen.",
             "Cả bốn dự đoán đạt. Lần chấm đầu của một dự đoán dùng danh sách dấu hiệu thô và báo trượt; luật em đã viết đòi gene của chính lớp "
             "thuốc ấy, nên em sửa mã và giữ lại console sai."], top=4.2, height=2.6)


def gt_question(prs):
    s = blank(prs, "Cờ serovar có phải chỉ đang đếm gene")
    table(s, [
        ["Số họ gene mang", "Trái serovar", "Khớp serovar"],
        ["không có", "76", "253"],
        ["một", "40", "146"],
        ["hai", "43", "172"],
        ["ba", "12", "54"],
        ["từ bốn trở lên", "9", "131"],
    ], top=1.3, first_col=5.0, row_h=0.42)
    body(s, ["Bản ghi trái serovar mang ít gene kháng hơn. Bộ gen nhiều gene lại hay sai hơn, nên khác biệt này nếu có thì phải che bớt liên hệ chứ "
             "không tạo ra nó. Em đăng ký trước một mô hình hiệu chỉnh theo nó."], top=4.2, height=2.2)


def gt_result(prs):
    s = blank(prs, "Hiệu chỉnh theo gene, cờ còn mạnh hơn")
    table(s, [
        ["Mô hình", "Tỉ số chênh của cờ", "p"],
        ["Không hiệu chỉnh", "1,92", "0,0017"],
        ["Hiệu chỉnh theo lượng gene", "2,17", "0,0004"],
        ["Hiệu chỉnh theo gene và lượng kháng ghi", "1,78", "0,039"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Lượng gene là yếu tố dự báo mạnh hơn, nhưng cờ mang thông tin mà lượng gene không có. Nó nói về chuyện bộ gen và bản ghi có thuộc về "
             "nhau không, chứ không nói về bao nhiêu gene."], top=3.8, height=2.4)


def gt_genefree(prs):
    s = blank(prs, "Khi bộ gen trống gene chính là tín hiệu")
    table(s, [
        ["Chỉ bộ gen trống gene", "Bản ghi ghi kháng ít nhất một thuốc"],
        ["Trái serovar", "17 trên 76, tức 22,4 phần trăm"],
        ["Khớp serovar", "13 trên 253, tức 5,1 phần trăm"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Tỉ số chênh 5,32, p 0,00003. Một bản ghi ghi kháng nằm trên một bộ gen không mang gì là dạng sạch nhất của tín hiệu lệch, và nó dày "
             "gấp bốn ở bản ghi trái serovar.",
             "Vậy bộ gen trống gene có hai mặt. Khớp một hàng xóm nhạy thì không chứng minh gì. Nằm dưới một bản ghi kháng thì chính là tín hiệu. "
             "Như trước, kết quả còn khi bỏ ba dự án đã nêu và nhạt đi khi bỏ thêm PRJNA183848."], top=3.5, height=3.2)


def tally(prs):
    s = blank(prs, "Tám dự đoán, không cái nào sai")
    table(s, [
        ["Đợt", "Phép thử thật", "Đạt", "Trượt"],
        ["GS, cơ chế ngoài danh mục", "4", "4", "0"],
        ["GT, cờ có phải đại diện cho gene", "4", "4", "0"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới năm mươi chín: 654 phép thử thật, 213 sai. Phép tính lại độc lập nay 1.231 phép kiểm, không chỗ nào lệch, và nó "
             "tự đếm số phép kiểm của mình."], top=3.3, height=2.2)


ORDER = [title, gs_design, gs_result, gt_question, gt_result, gt_genefree, tally]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    vi.PAGE["n"] = 0
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"viet {OUT} voi {len(prs.slides)} slide")


if __name__ == "__main__":
    build()
