"""Deck 101, tieng Viet: dem thu bon muoi hai, phep xoay duoc xac nhan va gioi han (30/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/101_rotation_confirmed_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Phép xoay là thật,", "và là một sự cố riêng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Hai phép kiểm không dùng serovar xác nhận mười ba lượt chạy bị xoay của đêm qua: đọc thô mang đúng các bộ gen bị xoay, và kháng sinh đồ "
        "đi theo phép xoay, kể cả kháng sinh đồ của một bản ghi em chưa từng xem.",
        "Nhưng các bản ghi lệch khác không khớp lượt chạy liền kề hơn cơ hội, nên phép xoay là một sự cố trong một bộ mẫu, không phải nguyên nhân "
        "chung của bản ghi lệch.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["30/12/2026, đêm thứ bốn mươi hai"])


def gb_slide(prs):
    s = blank(prs, "Đọc thô mang đúng các bộ gen bị xoay")
    table(s, [
        ["Lượt chạy", "Nhãn", "Bộ gen nằm dưới nó", "Độ khớp của đọc với tham chiếu Typhimurium"],
        ["SRR3664707", "Heidelberg", "arizonae", "0,199"],
        ["SRR3664702", "Infantis", "arizonae", "0,198"],
        ["SRR3664706", "Enteritidis", "Heidelberg", "0,744"],
        ["SRR3664703", "arizonae", "Heidelberg", "0,743"],
    ], top=1.45, first_col=2.4, row_h=0.50)
    body(s, ["Em đếm thẳng trên đọc, tối đa 800.000 đọc mỗi lượt. Đọc của hai lượt có bộ gen arizonae chỉ chung một phần năm số k mer với tham "
             "chiếu; đọc của hai lượt có bộ gen Heidelberg chung ba phần tư. GB1 và GB2 đạt, nên bản lắp ráp công khai phản ánh đúng đọc đã nộp, "
             "không phải lỗi lắp ráp."], top=4.3, height=2.4)


def gc_slide(prs):
    s = blank(prs, "Kháng sinh đồ đi theo phép xoay")
    table(s, [
        ["Thuốc", "MIC của chủng N39849", "Gene của bộ gen ở lượt trước giải thích"],
        ["Ampicillin", "trên 32", "blaCMY 2"],
        ["Amoxicillin clavulanate", "trên 32", "blaCMY 2"],
        ["Ceftriaxone", "16", "blaCMY 2"],
        ["Cefoxitin", "trên 32", "blaCMY 2"],
        ["Sulfisoxazole", "trên 256", "sul2"],
        ["Tetracycline", "trên 32", "tet(A)"],
        ["Chloramphenicol", "4, nhạy", "không có gene, đúng như đoán"],
    ], top=1.35, first_col=3.6, row_h=0.44)
    body(s, ["Chủng có bản ghi mang bộ gen ấy thì nhạy với mọi thuốc được thử. Ở mọi thuốc mà hai bản ghi liền nhau khác kiểu hình, bộ gen khớp bản ghi kế "
             "tiếp 9 lần và khớp bản ghi của chính nó 0 lần (GC1, GC2)."], top=5.15, height=1.6)


def ga_slide(prs):
    s = blank(prs, "Bản ghi lệch khác không theo láng giềng")
    table(s, [
        ["Bản ghi", "Đủ điều kiện", "Bộ gen khớp lượt liền kề", "Kỳ vọng cơ hội"],
        ["Lệch, ngoài bộ xoay", "22", "6", "4,42"],
        ["Đối chứng, không lệch", "88", "22", "17,71"],
    ], top=1.45, first_col=4.6, row_h=0.50)
    body(s, ["GA1 và GA2 trượt: 6 trên 22 bản ghi lệch khớp serovar của một lượt liền kề, so với 4,42 theo serovar quanh chúng, p 0,24. Mô hình cơ "
             "hội hiệu chuẩn tốt ở đối chứng, tỉ số 1,24 (GA4 đạt). Tính hai láng giềng mỗi phía, bản ghi lệch và đối chứng vượt như nhau, vì các "
             "lượt liền nhau hay cùng nguồn mẫu."], top=3.3, height=3.0)


def khai_slide(prs):
    s = blank(prs, "Hai điều em phải khai")
    body(s, ["Lần chấm đầu của GC đọc ô kiểu hình trống thành nhạy. BV BRC chỉ ghi MIC cho bốn bản ghi này, nên em sửa mã để đọc MIC theo điểm gãy "
             "CLSI mà NARMS dùng, và giữ lại kết quả lỗi. Các MIC ấy là kháng theo mọi bộ điểm gãy thường dùng, nên kết luận không phụ thuộc lựa "
             "chọn đó.",
             "Khi đo tốc độ ENA đang chậm, em đã in ra láng giềng của một bản ghi trước khi chấm. Nó ghi 18:z4,z23, serovar của arizonae, nhưng "
             "quy tắc đã chốt chỉ nhận chữ IIIa hoặc arizonae, nên GA3 chấm trượt."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Tám dự đoán, ba sai")
    table(s, [
        ["Đợt", "Dự đoán", "Đạt", "Trượt"],
        ["GA, khớp láng giềng ở nơi khác", "4", "1", "3"],
        ["GB, đọc thô của bộ xoay", "2", "2", "0"],
        ["GC, kháng sinh đồ theo phép xoay", "2", "2", "0"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới bốn mươi hai: 606 phép thử thật, 194 sai."], top=3.8, height=0.8)


def conclusion(prs):
    s = blank(prs, "Điều này thêm gì cho bài")
    body(s, ["Phép xoay nay đứng trên ba đường độc lập, serovar, đọc thô và kháng sinh đồ, và một phần đã được đoán trước khi thấy dữ liệu. Bài cũng "
             "phải nói rõ giới hạn: phép xoay giải thích ba bộ gen có ô sai trong một lô, còn phần lớn bản ghi lệch khác không theo kiểu láng giềng.",
             "Đọc hay metadata đã lệch, và vì sao, chỉ phòng thí nghiệm mới trả lời được."], top=1.45, height=4.0)


ORDER = [title, gb_slide, gc_slide, ga_slide, khai_slide, tally, conclusion]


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
