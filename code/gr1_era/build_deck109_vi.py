"""Deck 109, tieng Viet: dem thu sau muoi ba, khoang tin cho con so giu cho ca bai khoi noi qua, va khoang ay chua khong (21/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/109_the_interval_contains_zero_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Con số giữ cho bài khỏi nói quá", "nay đã có khoảng tin"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Có một con số trong bài tồn tại chỉ để giữ em trung thực: phần bản ghi công khai có ô sai mà cơ chế này giải thích được. Em vẫn ghi "
        "nó là khoảng hai tới ba phần trăm, và không có khoảng tin nào cả.",
        "Nay thì có. Lấy lại mẫu theo bản ghi cho 0,6 tới 3,8 phần trăm. Lấy lại mẫu theo cả dự án cho âm 0,2 tới 5,4 phần trăm, tức chứa cả "
        "không, và quy tắc em viết trước buộc em phải nói ra điều ấy.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["21/01/2027, đêm thứ sáu mươi ba"])


def why(prs):
    s = blank(prs, "Vì sao con số này quan trọng hơn mấy con số lớn")
    body(s, ["Phần lớn con số của dự án này ở đó để cho thấy một chuyện là thật. Con số này ở đó để cho thấy nó nhỏ. Nó là câu chặn người đọc "
             "khỏi kết luận rằng chuyện xuất xứ mẫu giải thích phần chênh còn lại giữa kiểu gen và kiểu hình.",
             "Một con số không có khoảng tin thì không làm được việc ấy. Nếu ai hỏi nó là hai tới ba phần trăm hay không tới tám phần trăm, câu "
             "trả lời trung thực cho tới tối nay là em không biết. Một đợt kiểm toán toàn bản thảo xếp đây là một trong năm thứ người phản biện "
             "chắc chắn sẽ đòi, và họ nói đúng."], top=1.45, height=5.0)


def method(prs):
    s = blank(prs, "Em lấy lại mẫu cái gì, và giữ cố định cái gì")
    body(s, ["Ước lượng này gộp hai thứ: bản ghi bị cờ hay có ô sai hơn bao nhiêu lần, đo trên 936 bản ghi; và bản ghi bị cờ phổ biến đến đâu "
             "trong cơ sở dữ liệu, là một phép đếm trên cả 14.933 bản ghi phân giải được. Em bootstrap thứ nhất và giữ thứ hai cố định, vì nó là "
             "một phép đếm toàn bộ chứ không phải một mẫu, và bài nay nói rõ câu ấy.",
             "Hai mươi nghìn lần lấy lại mẫu, rút riêng trong 180 bản ghi bị cờ và 756 bản ghi khớp. Rồi làm lại lần nữa, nhưng rút cả dự án "
             "thay vì từng bản ghi, vì đêm trước nữa đã cho thấy hiệu ứng không cùng độ lớn ở mọi dự án, nghĩa là bản ghi trong cùng một dự án "
             "không độc lập với nhau."], top=1.45, height=5.0)


def result(prs):
    s = blank(prs, "Hai khoảng tin cho cùng một con số")
    table(s, [
        ["Tỉ lệ bản ghi bị cờ trong cơ sở dữ liệu", "Ước lượng", "Lấy lại theo bản ghi", "Lấy lại theo dự án"],
        ["3,11 phần trăm, ngoài cohort của em", "2,17", "0,64 tới 4,07", "âm 0,19 tới 5,80"],
        ["2,85 phần trăm, cả cơ sở dữ liệu", "2,00", "0,58 tới 3,75", "âm 0,18 tới 5,35"],
        ["4,31 phần trăm, có trọng số theo khả năng được thử", "2,99", "0,88 tới 5,56", "âm 0,27 tới 7,87"],
    ], top=1.3, first_col=5.4, row_h=0.46)
    body(s, ["Mọi số đều là phần trăm. Tỉ số tỉ lệ đứng sau chúng là 1,714, từ 40 trên 180 bản ghi bị cờ so với 98 trên 756 bản ghi đối chứng.",
             "Bốn dự đoán, đạt cả bốn. Rằng khoảng theo bản ghi sẽ không chứa không. Rằng biên trên sẽ dưới sáu phần trăm. Rằng khoảng theo dự "
             "án sẽ rộng hơn. Và, ở độ tin thấp nhất em cho bất cứ điều gì đêm ấy, rằng khoảng theo dự án sẽ chứa không."], top=3.9, height=3.0)


def reading(prs):
    s = blank(prs, "Quy tắc em viết trước khi xem")
    body(s, ["Em ghi hẳn trong tiền đăng ký: nếu khoảng theo dự án chứa không thì bài phải báo điều ấy cạnh con số điểm. Nó chứa không thật, nên "
             "bài nay nói ước lượng hai tới ba phần trăm, biên trên quanh năm phần trăm, và dữ liệu công khai không loại trừ được phần đóng góp "
             "bằng không khi đã tôn trọng cấu trúc dự án.",
             "Đó là một câu yếu hơn câu cũ. Em thích nó hơn, vì hai lẽ. Nó đúng, và nó chặn bài khỏi cách đọc sai mà em lo nhất: từ nay không ai "
             "mang công trình này ra để nói rằng lỗi xuất xứ giải thích phần lớn phần chênh."], top=1.45, height=5.0)


def careful(prs):
    s = blank(prs, "Điều em không hề nói")
    body(s, ["Khoảng theo dự án chứa không không có nghĩa là liên hệ không tồn tại. Liên hệ ấy được đo trực tiếp và nó đứng cả bên trong từng dự "
             "án. Thứ chứa không là ước lượng phần bản ghi có ô sai mà cơ chế này giải thích được, sau khi đã mang theo cả độ bất định giữa các "
             "dự án.",
             "Và ước lượng này vẫn là ước lượng thô. Nó dựa trên luật gene mức lớp thuốc của đợt ấy, thô hơn danh mục đã soát mà bài dùng cho tỉ "
             "lệ sai của chính nó, và nó coi một phép so quan sát như thể là phần quy cho được. Cả hai câu ấy vẫn nằm trong bài."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Sổ sách đang ở đâu")
    table(s, [
        ["Con số sau đêm thứ sáu mươi ba", "Giá trị"],
        ["Phép thử thật đã chấm từ đêm thứ hai", "666"],
        ["Trong đó dự đoán trượt", "214"],
        ["Phép kiểm của đường tính lại độc lập", "1277"],
        ["Chỗ lệch trong đường tính lại ấy", "0"],
    ], top=1.35, first_col=7.6, row_h=0.46)
    body(s, ["Tuần này có hai đợt kiểm toán. Đợt đầu đọc cả bản thảo để nộp lần đầu tiên và tìm ra mười sáu vấn đề. Đợt sau chỉ đọc đúng những "
             "đoạn em vừa sửa, và tìm thêm mười bốn, mười một trong đó do chính các lần sửa của em sinh ra. Cả hai đều đã ghi lại, và bài học đã "
             "chép vào: sửa thì phải sửa cả hai bản của một câu, và mọi con số mới phải truy về console chứ không lấy từ báo cáo kiểm toán."], top=4.0, height=2.8)


ORDER = [title, why, method, result, reading, careful, tally]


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
