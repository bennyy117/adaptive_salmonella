"""Deck 102, tieng Viet: dem thu bon muoi ba va bon muoi bon, quet ca du an va tro trao nhan (31/12/2026, 01/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/102_label_swaps_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Quét cả dự án", "thấy tráo nhãn, không phải tráo bộ gen"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Em quét mọi lượt chạy của dự án FDA mà BV BRC định được MLST. Phép quét tìm lại bộ bị xoay, và thấy sáu cặp lượt chạy gần nhau mà bộ gen "
        "bên này khớp serovar ghi của bên kia.",
        "Em đoán gene sẽ đi theo các cặp tráo ấy như đi theo phép xoay. Không phải vậy: gene khớp kháng sinh đồ của chính bản ghi, tức chỉ nhãn "
        "serovar bị đổi chỗ. Lỗi bản ghi có ít nhất hai kiểu, và chỉ một kiểu làm phép đoán sai.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["31/12/2026 tới 02/01/2027, đêm thứ bốn mươi ba tới bốn mươi lăm"])


def gd_slide(prs):
    s = blank(prs, "Phép quét tìm lại phép xoay")
    table(s, [
        ["Dự án PRJNA292661", "Lượt chạy"],
        ["Lượt chạy của dự án", "11038"],
        ["Định được MLST qua BV BRC", "1730"],
        ["Phân giải được serovar", "1635"],
        ["Trái serovar ghi", "43"],
        ["trong đó thuộc bộ bị xoay", "11"],
    ], top=1.35, first_col=8.0, row_h=0.46)
    body(s, ["GD5 đạt: tìm thấy 11 trên 12 cặp liền nhau của bộ bị xoay. GD1 tới GD4 không phải phép thử, vì em đã đòi 2.000 lượt phân giải được. "
             "Chỉ để mô tả, 32 lượt trái serovar ngoài bộ dồn cụm: 15 lượt nằm trong vòng hai lượt của một lượt khác, so với 2,33 khi hoán vị."],
         top=4.35, height=2.2)


def swaps_slide(prs):
    s = blank(prs, "Sáu cặp gần nhau đổi serovar cho nhau")
    table(s, [
        ["Chủng", "Ghi là", "Bộ gen", "Cách"],
        ["N29354 và N29359", "arizonae, Kentucky", "Kentucky, arizonae", "5"],
        ["N32762 và N32764", "Saintpaul, Kentucky", "Kentucky, Saintpaul", "2"],
        ["N37919 và N37920", "Kentucky, Enteritidis", "Enteritidis, Kentucky", "1"],
        ["N55860 và N55867", "Heidelberg, Enteritidis", "Enteritidis, Heidelberg", "3"],
        ["N55863 và N55864", "Saintpaul, Enteritidis", "Enteritidis, Saintpaul", "1"],
        ["N58646 và N58647", "Reading, Derby", "Derby, Reading", "1"],
    ], top=1.35, first_col=3.4, row_h=0.46)
    body(s, ["Hậu nghiệm. Xáo kiểu bộ gen giữa các lượt trái serovar chỉ cho trung bình 0,24 cặp như vậy, dời các lượt ấy tới chỗ ngẫu nhiên cho "
             "0,07. Hai cặp lồng nhau thành một khối bốn mẫu bị đảo thứ tự."], top=4.75, height=1.8)


def ge_slide(prs):
    s = blank(prs, "Gene đi theo kháng sinh đồ của chính bản ghi")
    body(s, ["Ở các thuốc mà hai bản ghi trong cặp khác kháng sinh đồ, em so gene của mỗi bộ gen với cả hai bản ghi. Gene khớp kháng sinh đồ của "
             "chính bản ghi 10 trên 12 lần, khớp bản ghi kia 2 lần, nên GE1 và GE2 trượt. Bộ gen và kháng sinh đồ là của cùng một chủng; chỉ nhãn "
             "serovar bị đổi.",
             "Ba bản ghi trong số này thuộc cohort của em đều không có ô sai nào, khớp với cách đọc ấy. Ở bộ bị xoay thì ngược lại: gene khớp kháng "
             "sinh đồ của bản ghi kế tiếp 9 trên 9 ô."], top=1.45, height=5.0)


def kinds_slide(prs):
    s = blank(prs, "Hai kiểu lỗi bản ghi")
    table(s, [
        ["", "Bộ bị xoay", "Sáu cặp tráo nhãn"],
        ["Bộ gen trái serovar ghi", "có", "có"],
        ["Gene khớp kháng sinh đồ của chính bản ghi", "không", "có"],
        ["Gene khớp kháng sinh đồ của bản ghi lân cận", "có, 9 trên 9", "không, 2 trên 12"],
        ["Ô sai ở bản ghi thuộc cohort", "9 ô", "không có"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["Phép so serovar bắt cả hai. Chỉ phép xem gene khớp kháng sinh đồ của ai mới tách được lỗi nhãn vô hại khỏi bản ghi mà bộ gen không "
             "phải chủng đem đo."], top=4.3, height=2.0)


def gf_slide(prs):
    s = blank(prs, "Không thấy lệch bộ gen nào khác")
    body(s, ["Một phép kiểm không dùng serovar hỏi bộ gen có ô sai có khớp trọn kháng sinh đồ của lượt chạy bên cạnh không. Ngoài bộ bị xoay, chỉ "
             "bảy bộ gen cohort trong dự án này có ô sai, ít hơn mười như em đã đòi, nên GF1 không phải phép thử. Chỉ để mô tả, một trong bảy khớp "
             "một láng giềng, đúng như cơ hội dự báo, 0,97.",
             "Mô hình cơ hội hiệu chuẩn được ở 100 đối chứng, 55 lần khớp so với kỳ vọng 43,45 (GF2 đạt). Trong phần dự án mà cohort của em phủ, bộ "
             "bị xoay là lệch bộ gen duy nhất em thấy được."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Chín dự đoán, hai sai, năm không phải phép thử")
    table(s, [
        ["Đợt", "Dự đoán", "Đạt", "Trượt", "Không phải phép thử"],
        ["GD, quét cả dự án", "5", "1", "0", "4"],
        ["GE, gene theo cặp tráo", "2", "0", "2", "0"],
        ["GF, láng giềng không dùng serovar", "2", "1", "0", "1"],
    ], top=1.35, first_col=5.4, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới bốn mươi lăm: 610 phép thử thật, 196 sai."], top=3.75, height=0.8)


def conclusion(prs):
    s = blank(prs, "Điều này thêm gì cho bài")
    body(s, ["Khuyến nghị so serovar của bộ gen với bản ghi vẫn đứng như một phép sàng, nhưng nó cũng bắt cả lỗi nhãn không hại gì tới phép đoán kháng "
             "thuốc. Bản ghi gây hại là bản ghi mà bộ gen không phải chủng đem đo, và chúng lộ ra khi gene khớp kháng sinh đồ của bản ghi lân cận hơn "
             "của chính nó.",
             "Chưa điều nào ở đây được phòng thí nghiệm xác nhận."], top=1.45, height=4.0)


ORDER = [title, gd_slide, swaps_slide, ge_slide, kinds_slide, gf_slide, tally, conclusion]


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
