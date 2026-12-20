"""Deck 110, tieng Viet: dem thu sau muoi tu, muoi sau bo gen giu ca lap luan noi bo phan lon la mot dong (22/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/110_mostly_one_lineage_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mười sáu bộ gen ấy", "phần lớn là một dòng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Mười sáu bộ gen giữ toàn bộ lập luận nội bộ của bài. Em hỏi một câu chưa bao giờ hỏi về chúng: chúng có họ hàng với nhau không? "
        "Mười một trên mười sáu nằm trong cùng một cụm dòng.",
        "Đó là cấu trúc chắc hơn câu chuyện lô mà em vẫn kể, và nó mở ra một cách đọc em chưa hề thử. Nó cũng có nghĩa hai thứ em vẫn đếm "
        "thành hai bằng chứng thật ra là một.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["22/01/2027, đêm thứ sáu mươi tư"])


def why(prs):
    s = blank(prs, "Vì sao em đi tìm")
    body(s, ["Phần nội bộ của bài đứng trên mười sáu bộ gen mang nhãn kháng mà không có lấy một gene kháng. Gần như tất cả thuộc một lô chủng "
             "được giải trình tự nhiều năm sau khi thu, và cái lô ấy chính là câu chuyện bài đang kể.",
             "Một đợt kiểm toán toàn bản thảo chỉ ra rằng một sự cố ở một phòng thí nghiệm sẽ sinh ra tất cả những quan sát ấy cùng lúc. Hai "
             "đêm trước em đã cho thấy hiệu ứng vẫn đứng bên trong từng vùng gửi mẫu, tức loại được chuyện một phòng duy nhất. Nhưng còn một "
             "cách khác để mười sáu bộ gen giống nhau, mà em chưa hề kiểm: chúng có thể đơn giản là họ hàng."], top=1.45, height=5.0)


def disclosure(prs):
    s = blank(prs, "Em đã thấy gì rồi, khai trước đã")
    body(s, ["Đây không phải kết quả mù và em không giả vờ ngược lại. Một đợt ở đêm thứ tám đã in sẵn nhãn cụm dòng của từng bộ gen trong số "
             "ấy, và em đọc bảng đó trước khi viết dòng mã nào của tối nay. Nhìn bảng là thấy ngay chúng dồn cụm.",
             "Nên em không đặt dự đoán nào. Cái chưa ai tính, và là cái quyết định chuyện dồn cụm ấy có nghĩa gì, là mẫu số: cụm đó to bao "
             "nhiêu trong cohort. Mười một trên mười sáu chẳng có gì lạ nếu cụm ấy chiếm phần lớn cohort, và rất đáng kể nếu không."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "So với đúng nền, con số là đáng kể")
    table(s, [
        ["Nền đem so mười sáu bộ gen", "Cụm ấy chiếm", "Cơ hội có từ 11 trở lên"],
        ["Cả 1167 bộ gen của cohort", "35,2 phần trăm", "0,007"],
        ["454 bộ gen của 2015 và 2016", "40,5 phần trăm", "0,019"],
        ["120 bộ gen 2015 và 2016 mang nhãn kháng", "19,2 phần trăm", "0,001"],
    ], top=1.3, first_col=6.2, row_h=0.46)
    body(s, ["Mỗi dòng là hai trăm nghìn lần hoán vị. Hàng cuối mới là phép so trung thực, vì nó khớp cả thời kỳ lẫn chính cái nhãn đã chọn ra "
             "mười sáu bộ gen; ở nền ấy cụm nhỏ hơn hẳn, nên kết quả mạnh hơn hẳn.",
             "Ở mức chia cụm mịn hơn, chín trên mười sáu cùng một cụm, xác suất 0,005."], top=3.9, height=2.6)


def sharper(prs):
    s = blank(prs, "Và dòng mạnh hơn thời kỳ")
    table(s, [
        ["Mang nhãn kháng mà không gene", "2015 và 2016", "2017 tới 2022"],
        ["Trong cụm", "10 trên 23", "1 trên 10"],
        ["Ngoài cụm", "5 trên 97", "0 trên 118"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Trong thời kỳ sớm, chênh lệch theo dòng là 10 trên 23 so với 5 trên 97, p một phía 0,000017. Trong cùng một dòng, chênh lệch "
             "theo thời kỳ là 10 trên 23 so với 1 trên 10, p 0,066, tức không đạt, dù thời kỳ muộn chỉ có mười bộ gen của cụm ấy mang nhãn "
             "kháng nên phép so rất yếu.",
             "Vậy cấu trúc chắc chắn ở đây là dòng, không phải thời kỳ. Bài nay nói đúng như thế, chứ không mở đầu bằng cái lô nữa."], top=3.6, height=3.2)


def alternative(prs):
    s = blank(prs, "Cách đọc mà điều này mở ra, và cái chống lại nó")
    body(s, ["Một nhánh mang cơ chế kháng mà danh mục của em không có sẽ sinh ra đúng bức tranh này: các bộ gen có họ hàng, mang nhãn kháng, "
             "không gene nào đã biết. Em không loại trừ được, và bài nay nói thẳng ở phần giới hạn.",
             "Có hai điều chống lại nó. Cụm ấy chính là dòng nhạy lớn của cohort: 33 trên 411 bộ gen của nó mang nhãn kháng, so với 28,4 phần "
             "trăm ở các bộ gen ngoài cụm, và chỉ 24 bộ mang bất kỳ gene kháng nào, so với 30,0 phần trăm. Một nhánh giấu cơ chế thì phải "
             "giàu nhãn kháng, chứ không nghèo gấp bốn. Và đọc thô của mười sáu bộ gen ấy không có gene nào của lớp thuốc, ở bất kỳ độ phủ nào.",
             "Cái khớp hơn là: dòng ấy đơn giản là cái kho mà một bộ gen bị gắn nhầm hay được rút ra nhất, vì nó là dòng trống gene phổ biến "
             "nhất trong cohort."], top=1.45, height=5.2)


def cost(prs):
    s = blank(prs, "Cái giá bài phải trả")
    body(s, ["Bài vẫn trình bày hai đường bằng chứng nội bộ: các bộ gen ấy nằm giữa hàng xóm nhạy, và nay là chúng cùng một dòng. Cả hai đều "
             "tính từ cùng một bảng gene phụ trợ. Chúng là một quan sát nhìn hai lần, và bài thôi đếm chúng riêng ra.",
             "Em báo chuyện này vì nó làm yếu chính lập luận của em. Câu chuyện lô phải nói hẹp lại, một cách đọc em chưa thử nay nằm trong "
             "bài, và một trong các đường bằng chứng hóa ra là bản sao của đường kia. Đường tính lại độc lập nay ở 1294 phép kiểm, không chỗ "
             "nào lệch, và mọi con số trong bản nộp đều truy được về một tệp do máy viết."], top=1.45, height=5.2)


ORDER = [title, why, disclosure, result, sharper, alternative, cost]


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
