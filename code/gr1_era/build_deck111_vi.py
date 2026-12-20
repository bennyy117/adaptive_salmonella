"""Deck 111, tieng Viet: dem thu sau muoi, phep doc tho muc protein, hai du doan tien dang ky truot vi mot ly do dang biet (17/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/111_the_wrong_null_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Em hiệu chuẩn so với", "một loại số không sai"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Luận điểm trung tâm của bài là ở phần lớn ô bỏ sót, gene kháng đơn giản không có trong ADN đã giải trình tự. Phản bác hiển nhiên: "
        "phép tìm gene của em chỉ nhận ra gene giống tham chiếu. Nên em dựng bản mức protein và chạy trên đúng chín mươi hai lượt đọc ấy.",
        "Hai trong bốn dự đoán tiền đăng ký trượt. Lý do không phải sinh học. Lý do là em đặt ngưỡng so với chuỗi ngẫu nhiên, mà Salmonella "
        "thật thì không phải chuỗi ngẫu nhiên.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["17/01/2027, đêm thứ sáu mươi"])


def design(prs):
    s = blank(prs, "Phép protein sinh ra để làm gì")
    body(s, ["Phép mà bài đang dựa vào khớp từng đoạn ba mươi mốt base ADN. Một gene trôi đi vừa phải thôi là hết khớp, nên chuyện không khớp "
             "là bằng chứng yếu hơn vẻ ngoài của nó.",
             "Bản protein dịch mỗi đọc theo cả sáu khung rồi đếm từ bảy axit amin. Chuỗi axit amin trôi chậm hơn ADN nhiều, nên nó thấy được "
             "họ hàng mà phép ADN không thấy. Ở mức phân kỳ ba mươi phần trăm, đọc giả lập cho phép protein bốn mươi bảy tới một trăm lẻ ba "
             "đọc ủng hộ, trong khi phép ADN cho không tới mười sáu. Đó đúng là khoảng bài cần che."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "Bốn dự đoán, hai cái trượt")
    table(s, [
        ["Dự đoán", "Chờ đợi", "Thực tế", ""],
        ["Lượt đạt neo một bản sao", "từ 85 phần trăm", "91 trên 92", "đạt"],
        ["Ô bỏ sót không có tín hiệu protein", "từ 85 phần trăm", "24 trên 73", "trượt"],
        ["Ô mà protein thấy còn ADN thì không", "nhiều nhất 7", "49", "trượt"],
        ["Đối chứng kháng có tín hiệu của lớp", "từ 85 phần trăm", "19 trên 19", "đạt"],
    ], top=1.3, first_col=5.6, row_h=0.46)
    body(s, ["Đọc đúng như đã viết, hai chỗ trượt ấy nói rằng một phần đáng kể các ô bỏ sót có mang họ hàng xa của gene kháng đã biết, và bài "
             "phải hạ giọng xuống.",
             "Cách đọc ấy sai, và thứ chứng minh nó sai đã nằm sẵn trong chính thiết kế."], top=4.2, height=2.6)


def controls(prs):
    s = blank(prs, "Không một đối chứng âm nào sạch")
    table(s, [
        ["Họ gene", "Số sinh đôi trống gene có tín hiệu"],
        ["blaCSR", "31 trên 32"],
        ["tetA", "31 trên 32"],
        ["tmexD", "29 trên 32"],
        ["floR", "13 trên 32"],
    ], top=1.35, first_col=6.4, row_h=0.46)
    body(s, ["Ba mươi hai trong chín mươi hai bộ gen là đối chứng âm: sinh đôi nhãn nhạy, không mang gene kháng nào. Trong đó, số bộ không có "
             "tín hiệu họ kháng nào là không.",
             "Cả bốn mươi chín ô gây ra chỗ trượt đều đến từ bốn họ ấy. blaCSR và tmexD là họ nội tại của nhiễm sắc thể mà mọi Salmonella đều "
             "mang, còn tetA bắt chéo với chúng ở mức từ bảy axit amin. Phép đo đang báo về sinh vật, không phải về tính kháng."], top=4.0, height=2.8)


def cause(prs):
    s = blank(prs, "Chỗ sai thật sự nằm ở đâu")
    body(s, ["Em có hiệu chuẩn trước khi khoá ngưỡng, và có chép phần hiệu chuẩn vào tiền đăng ký. Em cho sáu trăm nghìn đọc ngẫu nhiên "
             "chạy qua và thấy ngưỡng bốn lần khớp chỉ cho năm đọc ủng hộ trên mọi họ. Trông như một cái sàn sạch, nên em khoá.",
             "Chuỗi ngẫu nhiên là nền sai. Nó không chứa họ hàng nội tại của bất cứ thứ gì, vì nó không chứa sinh học. Nền đúng vẫn nằm ngay "
             "trong thiết kế từ đầu: những bộ gen thật đã biết là không mang gene kháng. Nếu hiệu chuẩn trên chúng, bốn họ gây nhiễu đã lộ ra "
             "trước khi khoá ngưỡng chứ không phải sau.",
             "Tiền đăng ký cũng thiếu một luật cho tình huống đối chứng âm cũng kêu. Chỗ thiếu ấy nay đã được chép lại."], top=1.45, height=5.2)


def corrected(prs):
    s = blank(prs, "Phép đo chạy được")
    body(s, ["So mỗi họ không phải với một số đọc cố định, mà với số cao nhất mà chính họ ấy đạt được trong ba mươi hai sinh đôi trống gene. "
             "Theo phép ấy, năm trên bảy mươi ba ô bỏ sót vượt nền, và cả năm chỉ vượt 1,06 tới 1,20 lần. Đó là nhiễu.",
             "Nên ở mức protein, ô bỏ sót trông đúng như bộ gen trống gene, trong khi đối chứng kháng thật hiện rõ các họ mắc phải của chúng: "
             "ở mười tám trên mười chín bộ, phép đo tìm lại đủ mọi họ thuộc bốn lớp mà bản lắp ráp đã gọi. Phép đo chạy được. Cái ngưỡng "
             "thì không."], top=1.45, height=5.0)


def standing(prs):
    s = blank(prs, "Em đang nói gì, và không nói gì")
    body(s, ["Luận điểm của bài sống thêm một tầng sâu: chuyện gene của lớp thuốc vắng trong ADN đã giải trình tự không phải là đồ tạo tác "
             "của một phép ADN không nhìn thấy họ hàng xa. Nhưng nó sống nhờ một con số em tính sau khi thấy dữ liệu, chứ không nhờ phép "
             "thử em đã đăng ký, và bản thảo nói đúng như thế.",
             "Em báo cả hai dự đoán là trượt. Em không áp quy tắc đọc đã chốt trước cho cái thứ hai, và em nói rõ vì sao: đối chứng âm bác "
             "nó. Quyết trước cách đọc một kết quả chẳng đáng bao nhiêu nếu em không chịu nói ra lúc chính quyết định ấy hoá ra không dùng được.",
             "Và cái giới hạn không hề nhúc nhích: phép này chỉ thấy họ hàng của gene đã có trong cơ sở dữ liệu tham chiếu. Không có gì "
             "tối nay nói được về một cơ chế chưa ai mô tả."], top=1.45, height=5.2)


ORDER = [title, design, result, controls, cause, corrected, standing]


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
