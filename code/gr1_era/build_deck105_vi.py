"""Deck 105, tieng Viet: dem thu nam muoi tu va nam muoi lam, ban ghi trai serovar nao thuc su mang bo gen bi dat nham (11 va 12/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/105_two_kinds_of_error_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Phần lớn nhãn serovar sai", "chỉ là cái nhãn"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Em đoán bộ gen của bản ghi trái serovar sẽ hợp kháng sinh đồ của hàng xóm. Trên cả cơ sở dữ liệu, nó hợp chính bản ghi của mình 478 lần "
        "và hợp hàng xóm 97 lần, tức em đoán ngược chiều.",
        "Bộ gen bị đặt nhầm vẫn là thiểu số có thật: dày gấp bốn lần đối chứng. Dự án mà chúng dồn vào hoá ra không phải một phép xoay, và mọi dự "
        "đoán em đặt cho nó đều trượt.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["11 và 12/01/2027, đêm thứ năm mươi tư và năm mươi lăm"])


def go_design(prs):
    s = blank(prs, "Phép thử, và vì sao nó là phép thử trung tâm")
    body(s, ["Nếu một bản ghi mang bộ gen của bản ghi gần đó, thì ở thuốc nào hai bản ghi cho kết quả khác nhau, gene của bộ gen phải hợp bản kia "
             "chứ không hợp chính nó. Đó là cơ chế của bài, phát biểu sao cho có thể trượt.",
             "Em lấy 936 bản ghi của đợt trước, tìm mọi bản ghi cách không quá hai số lượt chạy mà cũng có kháng sinh đồ, rồi chỉ đếm những thuốc "
             "mà hai bản ghi khác nhau. Ở thuốc như thế, gene hợp đúng một trong hai bên."], top=1.45, height=4.0)


def go_result(prs):
    s = blank(prs, "Câu trả lời, và nó không như em đoán")
    table(s, [
        ["Ô phân biệt", "Hợp chính bản ghi", "Hợp hàng xóm", "Tỉ lệ hợp hàng xóm"],
        ["Trái serovar, 575 ô", "478", "97", "16,9 phần trăm"],
        ["Khớp serovar, 3.275 ô", "3.133", "142", "4,3 phần trăm"],
    ], top=1.35, first_col=4.4, row_h=0.52)
    body(s, ["Em đoán dòng đầu sẽ nghiêng về phía kia. Nó nghiêng năm trên một về phía kết quả của chính bản ghi, nên phần lớn bản ghi trái serovar "
             "vẫn dự báo đúng kiểu hình của mình: sai cái nhãn, không sai bộ gen. GO1 trượt.",
             "Phần dày lên là có thật: 16,9 so với 4,3 phần trăm, tỉ số chênh 4,48, p dưới 0,00001. Nhưng em đặt ngưỡng chênh 15 điểm mà thực tế "
             "là 12,5 nên GO3 cũng trượt. Dòng đối chứng giữ ở 4,3 phần trăm là thứ làm phép so đọc được."],
         top=3.4, height=3.2)


def go_candidates(prs):
    s = blank(prs, "Chín bản ghi trông như bộ gen bị đặt nhầm")
    body(s, ["Đếm theo bản ghi thay vì theo ô: chín trên 112 bản ghi trái serovar hợp hàng xóm ở mọi ô phân biệt, so với sáu trên 550 đối chứng.",
             "Hai trong chín ca là hai lệch bộ gen em đã tìm được bằng tay ở đợt trước, nên phép đo tự tìm lại chúng mà không được mách. Năm trong "
             "chín ca nằm ở một dự án, PRJNA183848, chưa ai mở.",
             "Một trong năm ca ấy có 17 ô phân biệt và hợp hàng xóm cả 17."], top=1.45, height=4.5)


def gp_design(prs):
    s = blank(prs, "Hai phép đo cùng chỉ vào một dự án")
    body(s, ["PRJNA183848 bị chỉ tên hai lần, bởi hai phép phân tích không hề được thiết kế để đồng ý với nhau. Nó có tỉ lệ trái serovar cao nhất "
             "trong các dự án ngoài ba sự cố em đã mô tả, 27 trên 442. Và nó giữ năm trong chín bản ghi ứng viên ở trên.",
             "Nên em quét gene cả 442 bộ gen của nó và đăng ký trước bốn dự đoán, chờ một lô bị trượt một bước cố định như phép xoay năm 2012."],
         top=1.45, height=4.0)


def gp_result(prs):
    s = blank(prs, "Bốn dự đoán, bốn sai")
    table(s, [
        ["Dự đoán", "Kết quả"],
        ["Còn ứng viên ngoài năm ca đã biết", "1, p hoán vị bằng 1,00"],
        ["Một chiều lệch chiếm hai phần ba", "Sáu ứng viên, bốn chiều"],
        ["Chuỗi ba bản ghi liên tiếp", "Chuỗi dài nhất là hai"],
        ["Tỉ lệ ô sai của dự án gấp rưỡi đối chứng", "12,9 so với 13,0 phần trăm"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Đây là kết quả âm sạch nhất của cả khoảng này. Dự án không phải phép xoay, và tỉ lệ sai chung của nó rất bình thường."],
         top=4.4, height=1.6)


def gp_posthoc(prs):
    s = blank(prs, "Thế mà dự án vẫn là một ổ")
    table(s, [
        ["Trong PRJNA183848", "Bản ghi", "Có ô sai"],
        ["Trái serovar", "27", "14, tức 51,9 phần trăm"],
        ["Khớp serovar", "415", "43, tức 10,4 phần trăm"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Tỉ số chênh 9,32, p một phía 4,2 nhân mười mũ trừ bảy. Hậu nghiệm, mở tìm kiếm từ hai vị trí ra mười vị trí, tám trên 27 bản ghi trái "
             "serovar hợp một bản ghi gần đó ở mọi ô phân biệt, với khoảng lệch từ trừ mười tới cộng tám. Cùng phép ấy trên 100 bản ghi khớp serovar "
             "của chính dự án: không ca nào.",
             "Vậy bộ gen ở đây bị đặt nhầm, nhưng không theo bước cố định. Giống dự án bị xáo hơn là giống lô bị xoay."],
         top=3.4, height=3.2)


def meaning(prs):
    s = blank(prs, "Hai đêm này thay đổi điều gì")
    body(s, ["Phép kiểm serovar chỉ ra hai kiểu lỗi, và kiểu vô hại mới là kiểu phổ biến. Bài nào viết ngược lại là sai, và người phản biện sẽ tìm "
             "ra trong một buổi chiều.",
             "Kiểu có hại vẫn còn và vẫn đo được: dày gấp bốn lần ở bản ghi bị gắn cờ, chín ứng viên sạch, và một ổ thứ tư tìm ra bằng phép đo chứ "
             "không bằng tình cờ.",
             "Tỉ lệ sai ở mức dự án không thấy gì trong số này. PRJNA183848 trông bình thường với 12,9 phần trăm trong khi một nửa số bản ghi bị "
             "gắn cờ của nó có ô sai. Đó là lý do phải kiểm từng bản ghi."], top=1.45, height=4.8)


def tally(prs):
    s = blank(prs, "Bảy dự đoán, sáu sai")
    table(s, [
        ["Đợt", "Phép thử thật", "Đạt", "Trượt"],
        ["GO, bộ gen hợp kiểu hình của ai", "3", "1", "2"],
        ["GP, dự án mới có phải phép xoay không", "4", "0", "4"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới năm mươi lăm: 639 phép thử thật, 210 sai. Một phép kiểm toán độc lập trên chữ của bản thảo tìm ra hai mươi vấn "
             "đề ở ba đêm trước đó, đã ghi và sửa hết trong tệp soát lần chín."], top=3.3, height=2.6)


ORDER = [title, go_design, go_result, go_candidates, gp_design, gp_result, gp_posthoc, meaning, tally]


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
