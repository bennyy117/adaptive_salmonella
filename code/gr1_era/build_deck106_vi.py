"""Deck 106, tieng Viet: dem thu nam muoi sau va nam muoi bay, loi nam o dau va phep thu ung vien yeu den dau (13 va 14/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/106_how_weak_the_test_is_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bảy trong chín ứng viên mạnh nhất", "không chứng minh được gì"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Một bộ gen không mang gene kháng nào thì hợp bất kỳ bản ghi nhạy nào. Bảy trong chín bản ghi em gọi là bộ gen bị đặt nhầm đúng là như "
        "thế, nên việc chúng hợp hàng xóm không nói gì về bộ gen nào nằm dưới bản ghi.",
        "Siết tiêu chí lại, đòi có gene và hàng xóm phải kháng, thì còn hai bản ghi so với hai đối chứng. Liên hệ vẫn lặp lại ở một dự án chưa "
        "ai mở; cách giải thích thì không.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["13 và 14/01/2027, đêm thứ năm mươi sáu và năm mươi bảy"])


def gq_biosample(prs):
    s = blank(prs, "Lỗi nằm ở đâu")
    table(s, [
        ["Với chín bản ghi ứng viên", "Số ca"],
        ["BioSample đọc được serovar", "9 trên 9"],
        ["Serovar BioSample trùng bản ghi cơ sở dữ liệu", "7 trên 9"],
        ["Serovar BioSample trùng bộ gen thay vì bản ghi", "0 trên 9"],
    ], top=1.35, first_col=7.4, row_h=0.48)
    body(s, ["Bản ghi BioSample do nơi gửi mẫu nhập và không đi qua cơ sở dữ liệu bộ gen. Không ca nào nó đứng về phía bộ gen, nên lỗi nằm "
             "trước cả hai cơ sở dữ liệu, đúng như lô bị xoay năm 2012 với tám trên tám BioSample còn nguyên.",
             "Hai ca trông như lệch thật ra là cùng một công thức kháng nguyên, một bên có tiền tố phân loài một bên không. Theo luật chuẩn hoá "
             "em đã đăng ký thì cả chín trùng. Em vẫn ghi dự đoán ấy là trượt, vì mã của em chưa làm đúng luật em đã viết."], top=4.1, height=2.8)


def gq_reads(prs):
    s = blank(prs, "Đọc thô đồng ý với bản lắp ráp, và cả hai đều trống")
    table(s, [
        ["Lượt chạy ứng viên", "Số đọc dùng", "Neo một bản sao", "Họ gene kháng tìm thấy"],
        ["Lượt SRR4019217", "539.958", "380 đọc", "không có"],
        ["Lượt SRR1299356", "659.082", "341 đọc", "không có"],
    ], top=1.35, first_col=4.6, row_h=0.50)
    body(s, ["Em đọc thẳng đọc thô của hai ứng viên có nhiều ô phân biệt nhất. Không bộ nào mang họ gene kháng nào từ 15 đọc trở lên, trong khi "
             "neo một bản sao rất chắc ở cả hai. Vậy bộ gen trống gene ngay trong ADN đã giải trình tự, không phải chỉ trống trong bản lắp ráp.",
             "Đó là kết quả sạch, và cũng chính là vấn đề: bộ gen trống gene thì hợp với bất kỳ bản ghi nhạy nào."], top=3.5, height=3.0)


def gq_weak(prs):
    s = blank(prs, "Phép thử ứng viên thật ra đếm cái gì")
    table(s, [
        ["Tiêu chí", "Bản ghi trái", "Đối chứng", "p"],
        ["Hợp một hàng xóm ở mọi ô chung", "12 trên 112", "4 trên 550", "dưới 0,0001"],
        ["Như trên, và bộ gen có gene, và hàng xóm ấy kháng", "2 trên 112", "2 trên 550", "0,13"],
    ], top=1.35, first_col=6.6, row_h=0.52)
    body(s, ["Dòng đầu là phần dày lên rất mạnh, và nó dựa vào sự vắng mặt. Bảy trong chín ca mạnh nhất có bộ gen trống gene, và cả 52 ô hợp "
             "của chúng đều có hàng xóm nhạy.",
             "Dòng sau đòi bằng chứng dương: một gene trong bộ gen khớp đúng cái kháng mà hàng xóm thật sự có. Mỗi bên còn hai ca, và không "
             "phân biệt được.",
             "Vậy dữ liệu công khai chỉ ra được từng ca bộ gen bị đặt nhầm, hai ca em đã kiểm bằng kháng sinh đồ ở đêm trước, nhưng không đo "
             "được có bao nhiêu ca."], top=3.5, height=3.2)


def gr_design(prs):
    s = blank(prs, "Một phép lặp lại có tiền đăng ký")
    body(s, ["Phát hiện hậu nghiệm ở dự án trước phải được kiểm trên dữ liệu em chưa xem. PRJNA183847 có tỉ lệ trái serovar cao thứ hai trong "
             "các dự án từ 200 bản ghi, và em mới quét 61 bộ gen của nó.",
             "Em đăng ký trước bốn dự đoán, rồi quét cả 349 bộ gen."], top=1.45, height=3.6)


def gr_result(prs):
    s = blank(prs, "Liên hệ lặp lại, cách giải thích thì không")
    table(s, [
        ["Trong PRJNA183847", "Bản ghi", "Có ô sai"],
        ["Trái serovar", "21", "9, tức 42,9 phần trăm"],
        ["Khớp serovar", "328", "53, tức 16,2 phần trăm"],
    ], top=1.35, first_col=5.6, row_h=0.50)
    body(s, ["Gấp 2,65 lần, p một phía 0,005, nên dự đoán ấy đạt. Và không bản ghi nào trong 100 bản ghi khớp serovar hợp một bản ghi gần đó ở "
             "mọi ô phân biệt, đúng cái nền của dự án trước: cộng hai dự án là không trên 200.",
             "Nhưng chỉ 2 trên 21 bản ghi trái hợp một bản ghi gần đó, so với ngưỡng 15 phần trăm em đặt và so với 8 trên 27 ở dự án kia, nên "
             "dự đoán ấy trượt. Cả hai ca đều không mang gene khớp một hàng xóm kháng.",
             "Theo đúng quy tắc em viết trước: liên hệ lặp lại, cách giải thích thì không."], top=3.4, height=3.2)


def meaning(prs):
    s = blank(prs, "Bài báo phải sửa những gì")
    body(s, ["Ba câu bị bỏ. Rằng dữ liệu công khai cho thấy lượng dư bộ gen bị đặt nhầm ở mức quần thể. Rằng có chín bản ghi ứng viên. Rằng "
             "bước thứ hai của phép kiểm tách sạch hai kiểu lỗi.",
             "Ba câu được thêm. Phép kiểm có độ đặc hiệu cao, không kêu nhầm ở ca nào trong 200 đối chứng của hai dự án, nhưng độ phủ thấp: "
             "giải thích 2 trên 21 bản ghi ở dự án này và 8 trên 27 ở dự án kia. Các ứng viên trông mạnh nhất là bộ gen trống gene. Và lỗi, "
             "xảy ra ở đâu đi nữa, đã có sẵn trong chính bản ghi BioSample do nơi gửi mẫu nhập.",
             "Một phép kiểm toán độc lập trên chữ của bản thảo tìm 20 vấn đề; phép thứ hai chạy sau khi sửa tìm thêm 18, trong đó ba chỗ do "
             "chính việc sửa sinh ra. Tất cả đã được ghi lại."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Tám dự đoán, bốn sai")
    table(s, [
        ["Đợt", "Phép thử thật", "Đạt", "Trượt"],
        ["GQ, lỗi nằm ở đâu và đọc thô nói gì", "4", "2", "2"],
        ["GR, lặp lại ở dự án chưa mở", "3", "2", "1"],
    ], top=1.35, first_col=6.6, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới năm mươi bảy: 646 phép thử thật, 213 sai. Phép tính lại độc lập nay 1.213 phép kiểm, không chỗ nào lệch."],
         top=3.3, height=2.2)


ORDER = [title, gq_biosample, gq_reads, gq_weak, gr_design, gr_result, meaning, tally]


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
