"""Deck 99, tieng Viet: dem thu bon muoi, ban ghi co bo gen thuoc serovar khac (28/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/99_wrong_serovar_records_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bản ghi có bộ gen thuộc serovar khác", "mang ô sai dày gấp bảy lần"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Nếu nhầm mẫu sinh ra phần dư, thì một bản ghi mà bộ gen đem giải trình tự rõ ràng thuộc serovar khác phải hay mang ô sai. Trên cả 2.518 "
        "bộ gen ngoài, bản ghi như vậy dày gấp bảy ở bộ gen có ô sai, và phép thử vẫn đứng khi đã bỏ các bộ gen em biết trước.",
        "Soi kỹ hơn, một cặp bản ghi đứng cạnh nhau đã bị tráo bộ gen, khiến một lần nhầm thành hai ô bỏ sót và hai ô báo nhầm cùng lúc.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["28/12/2026, đêm thứ bốn mươi"])


def fu_slide(prs):
    s = blank(prs, "Bản ghi lệch serovar dồn vào chỗ luật gọi sai")
    table(s, [
        ["Bộ gen ngoài", "Có ô sai", "Không có"],
        ["Số bộ gen", "83", "2435"],
        ["Bộ gen trái serovar của bản ghi, quy tắc đã chốt", "5", "21"],
        ["Như trên, bỏ bộ gen kháng trống allele", "3 trên 70", "21"],
        ["Như trên, quy tắc hậu nghiệm theo mười bộ gen gần nhất", "11", "25"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FU1 đạt, tỉ số chênh 7,37 và p 0,0013, dù không mù hẳn vì em biết trước ba trong năm ca; FU2 mù đạt với p 0,028. Quy tắc đã chốt bỏ "
             "sót những bản ghi che cho nhau, nên một quy tắc hậu nghiệm dùng serovar của mười bộ gen gần nhất tìm ra 36 bản ghi lệch, và 27 trên 125 "
             "ô sai ngoài nằm ở đó, 20 trong số ấy là báo nhầm."], top=4.3, height=2.4)


def swap_slide(prs):
    s = blank(prs, "Hai bản ghi đứng cạnh nhau có vẻ đã bị tráo bộ gen")
    table(s, [
        ["Bản ghi", "Ghi là", "Bộ gen giống", "Ô sai"],
        ["Bản ghi thứ nhất", "Enteritidis", "Saintpaul, mang blaTEM 1 và tet(A)", "2 báo nhầm"],
        ["Bản ghi thứ hai, ngay cạnh", "Saintpaul", "Enteritidis, không gene kháng", "2 bỏ sót"],
        ["Một bản ghi khác", "Heidelberg", "Saintpaul, mang blaCMY 2, sul2, tet(A)", "5 báo nhầm"],
    ], top=1.35, first_col=2.6, row_h=0.46)
    body(s, ["Hai bản ghi đầu đứng cạnh nhau. Chủng Saintpaul, kháng nhờ gene của nó, được giải trình tự dưới bản ghi Enteritidis, nơi kháng sinh đồ ghi "
             "nhạy; chủng Enteritidis nhạy được giải trình tự dưới bản ghi Saintpaul, nơi kháng sinh đồ ghi kháng. Đây là suy luận từ bộ gen và bản "
             "ghi, hậu nghiệm, chưa có xác nhận của phòng thí nghiệm."], top=3.95, height=2.6)


def khoi_slide(prs):
    s = blank(prs, "Bản ghi lệch đi thành chuỗi")
    body(s, ["Bản ghi lệch serovar dồn vào các số hiệu BV BRC liền nhau: 30 cặp cách nhau không quá mười số hiệu, so với 1,93 khi bốc ngẫu nhiên "
             "cùng số bản ghi. Phần lớn nằm trong một khối thu năm 2012, nơi tám trong mười một bản ghi liền nhau bị lệch.",
             "Trong khối ấy, bộ gen của mỗi bản ghi giống serovar ghi của bản ghi kế tiếp ở 7 trên 9 trường hợp và giống chính nó chỉ 3 trên 9, như "
             "thể bộ gen và bản ghi đã trượt nhau một vị trí. Cặp tráo nằm trong khối này. Đây là hậu nghiệm, và nó giống hệt chuỗi số mẫu ở cohort "
             "nội bộ."], top=1.45, height=5.0)


def fv_slide(prs):
    s = blank(prs, "Bộ gen trống gene ở cohort nội bộ là Typhimurium")
    body(s, ["Không bộ nào trong 16 bộ gen nội bộ kháng mà không mang gene kháng có đọc thô kém giống tham chiếu Typhimurium hơn 120 đối chứng; thấp "
             "nhất là 0,840, so với đối chứng thấp nhất 0,528, và không bộ nào có đọc lạ quá mức. FV1 vẫn trượt như đã viết: 8 trên 16 bộ giống tham "
             "chiếu hơn mọi đối chứng, vì đối chứng là bộ gen kháng mang plasmid và đảo gene mà tham chiếu không có. Em đã chọn sai đối chứng cho "
             "thước đo ấy.",
             "Vậy ở nội bộ, chủng khác vẫn là Typhimurium khác, hợp với phép thử dòng ngày 6 tháng 12."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Năm dự đoán, một sai")
    table(s, [
        ["Dự đoán", "Độ tin", "Kết quả"],
        ["FU1, bản ghi lệch dồn vào bộ gen có ô sai", "55", "đạt, p 0,0013"],
        ["FU2, như trên khi bỏ bộ gen kháng trống allele", "35", "đạt, p 0,028"],
        ["FU3, một tới sáu phần trăm bản ghi lệch", "65", "đạt, 1,0 phần trăm"],
        ["FV1, nhóm A trong khoảng đối chứng", "75", "trượt, nằm trên"],
        ["FV2, nhóm A không có đọc lạ quá mức", "85", "đạt"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Cộng đêm thứ hai tới bốn mươi: 586 phép thử thật, 186 sai."], top=4.6, height=0.8)


def conclusion(prs):
    s = blank(prs, "Điều này thêm gì cho bài")
    body(s, ["Một tín hiệu chẳng liên quan gì tới kháng thuốc, bộ gen có khớp serovar trong chính bản ghi của nó không, lại dồn đúng vào chỗ luật tra "
             "gene gọi sai, và theo quy tắc hậu nghiệm một phần năm số ô sai ngoài nằm ở những bản ghi như vậy. Một phần báo nhầm vì thế có thể có "
             "chung nguồn gốc với ô bỏ sót, một canh cấy đem giải trình tự không phải canh cấy đem đo.",
             "Phép xác nhận của phòng thí nghiệm vẫn là mảnh còn thiếu."], top=1.45, height=3.6)


ORDER = [title, fu_slide, swap_slide, khoi_slide, fv_slide, tally, conclusion]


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
