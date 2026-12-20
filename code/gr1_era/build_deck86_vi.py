"""Deck 86, tieng Viet: dem thu hai muoi sau, dot EA toi ED (13/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/86_missing_dna_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bộ gen luật bỏ sót thiếu DNA", "mà sinh đôi của nó có"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Mỗi bộ gen luật bỏ sót ngắn hơn trung vị nhóm sinh đôi cùng kiểu gen của chính nó chừng 10 kb, và ít hơn 12 contig. "
        "Mười sáu trên hai mươi ngắn hơn, Wilcoxon p 0,0148. Đó là bản lắp ráp sạch của một bộ gen thiếu đoạn DNA, không phải "
        "bản lắp ráp vỡ che mất gene.",
        "Nó cũng cho dấu hiệu đầu tiên không cần nhãn nào: số contig tách được nhóm bỏ sót ở diện tích ROC 0,761, và 0,866 trong "
        "nhóm không mang gì. Nó sống qua cả hai cách đọc rẻ tiền. Nhưng ở cùng ngân sách đo lại, nó bắt được 2 ô sai còn phép "
        "hậu kiểm bắt 9.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["13/12/2026, đêm thứ hai mươi sáu"])


def ea_slide(prs):
    s = blank(prs, "Ngắn hơn chính sinh đôi của nó")
    table(s, [
        ["21 bộ gen luật bỏ sót, so với trung vị nhóm sinh đôi của chúng", "Kết quả"],
        ["Bộ gen có nhóm sinh đôi từ hai bộ gen khác trở lên", "20 trên 21"],
        ["Trung vị hiệu độ dài lắp ráp", "âm 10.230 bp"],
        ["Ngắn hơn sinh đôi", "16 trên 20"],
        ["Wilcoxon dấu hạng một phía", "p 0,0148"],
        ["Trung vị hiệu số contig", "âm 12,0"],
        ["Ít contig hơn sinh đôi", "17 trên 20"],
    ], top=1.45, first_col=8.0, row_h=0.45)
    body(s, ["Cả bốn dự đoán của đợt EA đạt. Đợt A11 hồi tháng 11 đã cho thấy nhóm này nằm ở phía nhạy, cách 131 kb; đây là phép "
             "so chặt hơn, so với bộ gen mang đúng cùng tập allele, và khoảng cách là 10 kb. Chiều của số contig mới đáng chú ý: "
             "lắp ráp vỡ thì phải nhiều contig hơn, không phải ít hơn. Hình ảnh ở đây là bản lắp ráp sạch của một chủng thật sự "
             "không mang đoạn DNA mà chủng được đo có."], top=4.8, height=2.2)


def eb_slide(prs):
    s = blank(prs, "Một dấu hiệu không cần nhãn")
    table(s, [
        ["Tách 21 bộ gen bị bỏ sót trong nhóm luật gọi âm", "Thô", "Chuẩn hóa trong cụm k150"],
        ["Độ dài lắp ráp", "0,584", "0,651"],
        ["Số contig", "0,761", "0,753"],
        ["N50", "0,712", "0,727"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["EB1, EB2, EB3 đạt. EB4 trượt và trượt một cách có ích: em đoán số contig dưới 0,60, nó đạt 0,761, chiều ít contig "
             "hơn thì dễ bị bỏ sót.",
             "Phải loại hai cách đọc rẻ tiền. Một, nhóm luật gọi âm của một thuốc vẫn có thể mang gene của thuốc khác, nên số "
             "contig có thể chỉ đang đo chuyện có mang yếu tố di động hay không. Chỉ xét bộ gen không mang gì thì tín hiệu mạnh "
             "lên, 0,866 với 16 ca trên 915 bộ gen, còn trong nhóm có mang thì chỉ 0,538. Hai, nó có thể là dấu của lô giải "
             "trình tự: 15 trên 16 ca nằm ở 2015 và 2016. Tính riêng trong từng năm thì vẫn 0,774 và 0,785."],
         top=4.0, height=2.6)


def ec_ed_slide(prs):
    s = blank(prs, "Thật, nhưng không thay được phép kiểm")
    table(s, [
        ["Cùng ngân sách 48 ô đo lại ở cohort nội bộ", "Ô sai bắt được"],
        ["Phép hậu kiểm sinh đôi, bản hạn chế", "9"],
        ["Xếp hạng theo mô hình chín đặc trưng không cần nhãn", "2"],
        ["Nửa mỗi bên", "3"],
    ], top=1.45, first_col=7.4, row_h=0.50)
    body(s, ["Chín đặc trưng không cần nhãn nào, hồi quy L1 với CV lồng nhau, đạt diện tích ROC 0,7510 so với phân vị 95 của đối "
             "chứng hoán vị là 0,6201. Tín hiệu là thật. Nhưng nó không hơn một mình số contig (0,7606), nên EC3 đạt, còn EC1 "
             "trượt đúng một phần nghìn so với vạch 0,75 em đặt.",
             "Cả bốn dự đoán của ED đạt. Ở cùng ngân sách, cách xếp hạng không cần nhãn bắt 2 ô sai còn phép hậu kiểm bắt 9. Dự "
             "án vẫn giao đúng một thứ, và dấu hiệu lắp ráp chỉ nên là một lời cảnh báo mềm trước khi đo."],
         top=3.9, height=2.6)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, hai sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EA, ngắn hơn sinh đôi", "4", "không"],
        ["EB, lắp ráp làm dấu hiệu không cần nhãn", "4", "EB4"],
        ["EC, gộp chín đặc trưng", "4", "EC1"],
        ["ED, có thay được phép kiểm không", "4", "không"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình 61,6 phần trăm dự báo 6,2 lần trượt; em trượt 2. Cả hai chỗ sai đều là đánh giá thấp một hiệu "
             "ứng có thật, đúng chiều em sai suốt phần lớn dự án."], top=4.2, height=1.6)


def conclusion(prs):
    s = blank(prs, "Đêm nay chốt được gì")
    body(s, ["Những ô luật gọi sai là những ô mà bộ gen đã giải trình tự thiếu DNA so với chính sinh đôi của nó. Cùng với đêm "
             "thứ hai mươi tư, đó là một câu chuyện kể hai lần: kiểu gen trong hồ sơ không khớp chủng đã đem đo.",
             "Điều treo số 26 đóng được. Bậc đầu vào kế tiếp không phải một từ vựng mịn hơn mà là chính bản lắp ráp, và dữ liệu "
             "đang có không đi xa hơn được chỗ nói ra điều ấy.",
             "Có một dấu hiệu không cần nhãn nằm ở số contig, đủ mạnh để vượt xa đối chứng hoán vị, và quá yếu để đáng dùng khi "
             "đã có phép hậu kiểm."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Chuyện ấy có đúng ở cohort ngoài không, nơi không có thông số lắp ráp, và giá trị MIC của AUG trên 46 bộ gen "
             "blaCARB ngoài cohort."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ea_slide, eb_slide, ec_ed_slide, tally, conclusion]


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
