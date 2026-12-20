"""Deck 95, tieng Viet: dem thu ba muoi lam, bang chung co che va hai phep thu o cohort ngoai (23/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/95_other_strains_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bộ gen bị bỏ sót trông như chủng khác,", "còn chuyện lô là của riêng một chương trình"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Lúc tìm câu hỏi cho đêm nay, em thấy khung bản thảo viết hôm qua bỏ sót gần hết bằng chứng về cơ chế mà dự án đã có: bộ gen bị "
        "bỏ sót thuộc dòng của chủng nhạy, nằm trong một lô hồi cứu, đi thành chuỗi số mẫu, và có khi đứng cạnh đúng mẫu có kiểu gene "
        "giải thích được chúng. Giờ chúng nằm trong khung thành sáu khẳng định.",
        "Rồi em thử hai trong số đó ở cohort ngoài. Chuyện dòng đứng được ở chỗ MLST phân biệt được dòng. Chuyện lô thì không tách được "
        "khỏi tuổi của chủng, và báo nhầm cũng dồn vào đó.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["23/12/2026, đêm thứ ba mươi lăm"])


def bang16(prs):
    s = blank(prs, "Bốn loại bằng chứng cùng chỉ vào 16 bộ gen")
    table(s, [
        ["Bộ gen nội bộ bị luật bỏ sót và không mang họ gene nào của danh mục", "Bộ gen"],
        ["Số bộ gen trong nhóm", "16"],
        ["Thu năm 2015 hoặc 2016 và đăng ký giải trình tự sau khi thu hai tới ba năm", "15"],
        ["Nằm trong một trong bốn chuỗi số mẫu liền nhau", "9"],
        ["Đứng cạnh một mẫu có kiểu gene trùng đúng kiểu hình của nó", "4"],
        ["Ô bỏ sót có gene của lớp thuốc trong đọc thô", "0 trên 33"],
    ], top=1.35, first_col=9.2, row_h=0.47)
    body(s, ["Phép thử dòng ngày 6 tháng 12, có chốt trước, trên 11 bộ gen kháng từ hai lớp mà không mang gene nào, cho tỉ lệ giống dòng kháng là 0,07, đối chứng 1,00 và 0,00. "
             "Bộ gen duy nhất nằm ngoài lô, 2019AM 3554, được giải trình tự ngay, và mẫu đứng cạnh 2019AM 3555 mang đúng kiểu gene cho "
             "cả bảy thuốc mà nó kháng.",
             "Các kết quả này có từ trước đêm nay; cái mới là đặt chúng lên cùng một bảng, sẽ thành Bảng 2 của bài."],
         top=4.55, height=2.3)


def fn_slide(prs):
    s = blank(prs, "Ở cohort ngoài chúng cũng thuộc dòng của chủng nhạy")
    table(s, [
        ["Bộ gen ngoài trống allele có nhãn kháng, dòng là kiểu MLST", "Tỉ lệ giống dòng kháng", "Đối chứng đạt"],
        ["Mô hình trong serovar, phép thử chính", "0,00", "có, 1,00 và 0,00"],
        ["Mô hình gộp, không mù với serovar", "0,00", "có, 1,00 và 0,00"],
        ["Bỏ bộ gen Heidelberg đáng ngờ và hai bộ chỉ do làm trơn quyết định", "0,00", ""],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt FN đạt. Nhưng sức nặng thật nhỏ hơn con số không gợi ý: MLST chỉ tách được chủng kháng với chủng "
             "nhạy ở vài serovar. Phần lớn bằng chứng nằm ở hai bộ gen Newport ST118, một dòng chứa 3 trên 70 bộ gen kháng và 33 trên 81 "
             "bộ gen nhạy của Newport, bốn bộ gen Enteritidis ST11 thêm chút ít. Ở Anatum và Infantis kiểu trội là chung, nên MLST "
             "không nói được gì."], top=4.0, height=2.6)


def fm_slide(prs):
    s = blank(prs, "Chuyện lô không đi theo sang cohort ngoài")
    table(s, [
        ["Bộ gen ngoài, theo độ trễ từ lúc thu tới lúc giải trình tự", "Từ hai năm", "Trong một năm"],
        ["Số bộ gen", "1530", "782"],
        ["Trống allele mà có nhãn kháng", "11", "1"],
        ["Có ô báo nhầm, hậu nghiệm", "47", "3"],
        ["Bộ gen kháng trống allele thu từ 1977 tới 2014", "11", "0"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FM2 đạt sát nút, p 0,0499. Nhưng mọi bộ gen hồi cứu ấy đều thu trước 2015, chỉ hai bộ rơi vào các năm có cả hai kiểu "
             "giải trình tự, nên phép thử chính trong cùng năm FM1 không phải phép thử. Báo nhầm còn dồn vào bộ gen cũ mạnh hơn, và 22 "
             "trên 47 trong số ấy là blaHERA với ceftriaxone ở 2006 tới 2012, một chuyện danh mục. FM4 trượt: không hai bộ gen nào như "
             "vậy đứng cạnh nhau theo số BioSample. Chuyện lô vẫn là phát hiện của một chương trình."],
         top=4.3, height=2.4)


def tally(prs):
    s = blank(prs, "Tám dự đoán, một sai")
    table(s, [
        ["Dự đoán", "Độ tin", "Kết quả"],
        ["FM1, lô trong cùng năm thu mẫu", "35", "không phải phép thử, 2 bộ gen"],
        ["FM2, lô trên mọi năm", "70", "đạt, p 0,0499"],
        ["FM3, báo nhầm không dồn trong cùng năm", "60", "đạt"],
        ["FM4, chuỗi số BioSample", "30", "trượt"],
        ["FN1 tới FN4, dòng trong serovar và gộp", "40 tới 75", "đều đạt"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Độ tin trung bình 57,1 phần trăm dự báo 3,0 lần trượt; em trượt 1, tức đêm nay em dè dặt quá. Cộng đêm thứ hai tới ba "
             "mươi lăm: 559 phép thử thật, 176 sai. Em chạy thử mã chấm một lần trên nhãn đã xáo trộn trước khi chấm, và phép tính lại "
             "độc lập nay chạy 989 phép kiểm không lệch chỗ nào."], top=4.4, height=2.2)


def conclusion(prs):
    s = blank(prs, "Phần cơ chế của bài giờ nói gì")
    body(s, ["DNA đã giải trình tự không có gene kháng, ở cả hai cohort. Bộ gen bị bỏ sót thuộc dòng của chủng nhạy, chắc chắn ở cohort "
             "nội bộ, mỏng nhưng nhất quán ở cohort ngoài. Ở cohort nội bộ chúng còn dồn vào một lô hồi cứu, đi thành chuỗi, và có khi "
             "đứng cạnh đúng mẫu có kiểu gene giải thích được chúng; ở cohort ngoài chuyện lô không tách được khỏi tuổi của chủng, còn "
             "phép thử mẫu đứng cạnh không qua ngưỡng.",
             "Thư mục bản thảo giờ có bản nháp Kết quả, bản nháp Mở đầu và Bàn luận, ba hình kèm bảng số liệu, và Bảng 2."],
         top=1.45, height=3.8)
    text(s, 0.72, 5.45, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Cột mất kháng khi đo lại của CDC, việc cần tải tay, và một cohort có độ phân giải dòng mịn hơn MLST."],
         top=5.8, height=0.6, spacing=6)


ORDER = [title, bang16, fn_slide, fm_slide, tally, conclusion]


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
