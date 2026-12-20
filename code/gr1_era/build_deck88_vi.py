"""Deck 88, tieng Viet: dem thu hai muoi tam, dot EI toi EL (15/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/88_mic_ladder_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Sinh đôi lệch nhãn cách nhau ba bậc,", "không phải một"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Mười bốn đêm vừa rồi em chốt rằng phần sai còn lại của luật là nhãn không lặp lại. Đêm nay em mở chính giá trị MIC ra "
        "xem. Nếu sinh đôi lệch nhãn chỉ vì MIC nằm hai bên vạch, cách nhau một bậc pha loãng, thì cả quy trình thay được bằng "
        "một cờ rẻ hơn nhiều. Không phải vậy. Trung vị khoảng cách là ba bậc trên lưới, và chỉ 3,6 phần trăm số cặp kề nhau.",
        "Nhãn dự án hóa ra đúng bằng một ngưỡng cố định đặt trên MIC, lệch đúng hai ô trong 8.078 ô. Nên mọi chuyện sinh đôi "
        "lệch nhãn đều là chuyện MIC đo ra khác nhau, cách nhau nhiều lần nhân đôi. Và ở chỗ thang còn phân giải, ô mà luật bỏ "
        "sót nằm ở đỉnh thang, không phải ở vạch.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["15/12/2026, đêm thứ hai mươi tám"])


def ei_slide(prs):
    s = blank(prs, "Ba bậc, ở cả hai cohort")
    table(s, [
        ["Cặp sinh đôi lệch nhãn", "Số cặp", "Trung vị bậc lưới", "Tỉ lệ kề nhau"],
        ["Nội bộ, 1.167 bộ gen, một serovar", "29.906", "3", "0,0014"],
        ["Ngoài, 8 serovar, bản ghi MIC phòng thí nghiệm", "2.970", "3", "0,0040"],
        ["Nội bộ, riêng chloramphenicol", "1.820", "2", "0,0000"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["EI1, EI2, EI4 đạt, và EL1, EL3 lặp lại được trên tám serovar. Trong cặp lệch nhãn, bên không kháng nằm ở đáy lưới "
             "của thuốc ấy 74,6 phần trăm số lần. Trên thang đo thật, không một thuốc nào có trung vị dưới hai, và tỉ lệ cặp "
             "kề nhau là 0,14 phần trăm.",
             "EI3 trượt, và slide sau nói vì sao: chính định nghĩa lưới của em thiếu một bậc. EL2 cũng trượt, theo chiều có "
             "ích, vì em đoán cohort ngoài nhiễu hơn mà nó sạch hơn chín lần."], top=4.1, height=2.4)


def label_slide(prs):
    s = blank(prs, "Nhãn là một ngưỡng đặt trên MIC")
    table(s, [
        ["Cả bảy thuốc, 1.167 bộ gen, 8.078 ô", "Kết quả"],
        ["Giá trị MIC mang cả hai nhãn", "1 trên 32"],
        ["Giá trị ấy", "sulfisoxazole ở 256"],
        ["Số bộ gen ở đó được gọi kháng", "207"],
        ["Số bộ gen ở đó được gọi không kháng", "2"],
        ["Thuốc có ngưỡng đổi trong tám năm", "không thuốc nào trong năm thuốc lưới cố định"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["Phần này không nằm trong bản chốt trước. Đợt EI thấy 14 cặp lệch nhãn ở khoảng cách bằng không, điều lẽ ra không "
             "thể có nếu nhãn là hàm của MIC. Lần theo thì đúng hai ô trong cả cohort phá luật, và không tách được theo năm.",
             "Vậy sinh đôi lệch nhãn không phải lệch cách gọi tên trên cùng một phép đo. Chúng là hai phép đo khác nhau, cách "
             "nhau nhiều lần nhân đôi, trên những chủng mà bộ gen giống hệt."], top=4.6, height=2.3)


def correction(prs):
    s = blank(prs, "Em đọc sai chính định nghĩa của mình")
    table(s, [
        ["Cohort nội bộ, cùng 29.906 cặp lệch nhãn", "Lưới ô có nhãn", "Thang MIC đầy"],
        ["Thuốc mất một bậc vì dự án bỏ ô trung gian", "4 trên 7", "không thuốc nào"],
        ["Chloramphenicol, trung vị số bậc", "1", "2"],
        ["Chloramphenicol, tỉ lệ cặp kề nhau", "0,5522", "0,0000"],
        ["Tỉ lệ cặp kề nhau, gộp bảy thuốc", "0,0362", "0,0014"],
        ["Số thuốc có trung vị dưới hai", "1", "0"],
    ], top=1.35, first_col=6.6, row_h=0.47)
    body(s, ["Bản chốt trước dựng lưới của mỗi thuốc từ các ô có nhãn dự án, mà dự án thì bỏ ô trung gian. Bốn thuốc vì thế "
             "mất hẳn một bậc: chloramphenicol mất bậc 16, đúng cái bậc nằm giữa hai giá trị mà cặp lệch nhãn của nó đứng. "
             "Ngoại lệ em sắp báo cáo là sản phẩm của chính định nghĩa ấy.",
             "Chạy lại trên thang đầy thì không có ngoại lệ nào. Mọi thuốc đều có sinh đôi lệch nhãn cách nhau ít nhất hai "
             "bậc, và tỉ lệ kề nhau còn 0,14 phần trăm. Điểm chấm của EI3 giữ nguyên vì luật đọc đã chốt từ trước, nhưng lý do "
             "trượt là lỗi của em chứ không phải chuyện chloramphenicol khác thường."], top=4.6, height=2.4)

def ej_slide(prs):
    s = blank(prs, "Cờ rẻ hơn hóa ra đắt gấp mười chín")
    table(s, [
        ["Cohort nội bộ, 8.078 ô, 49 ô sai", "Ô đánh dấu", "Ô sai bắt được", "Đo lại mỗi ô sai"],
        ["MIC sát vạch", "3.404", "33", "103,2"],
        ["Cờ sinh đôi, bản hạn chế", "48", "9", "5,3"],
        ["Cờ MIC rút xuống còn 48 ô", "48", "0,47 trung bình", "102,3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["EJ1 trượt đúng như đã viết: em nối hai điều kiện bằng chữ và, mà cờ MIC bắt nhiều ô sai hơn trong khi tiêu gấp "
             "bảy mươi lần ngân sách. Phần làm sau hỏi cho đàng hoàng. Bốc ngẫu nhiên 48 ô trong số ô cờ MIC đánh dấu, 5.000 "
             "lần, bắt được trung bình 0,47 ô sai và không một lần nào chạm 9. Muốn bắt 9 ô, nó cần chừng 928 lần đo lại.",
             "Lý do là thang bị kiểm duyệt. NARMS ghi tetracycline chỉ còn ba giá trị, nên sát vạch ôm 83,6 phần trăm số ô, "
             "còn ceftriaxone là 94,1 phần trăm. Trên một thang đã ép lại, sát vạch gần như không còn nghĩa."], top=4.2, height=2.4)


def ek_slide(prs):
    s = blank(prs, "Ô bị bỏ sót là ô kháng mạnh")
    table(s, [
        ["Chỉ hai thuốc có lưới mang nhiều hơn một giá trị kháng", "Kết quả"],
        ["Ô luật bỏ sót ở ceftriaxone và tetracycline", "10"],
        ["Nằm đúng ở giá trị vạch", "0"],
        ["Nằm ở đỉnh thang", "9"],
        ["Tỉ lệ ô luật gọi đúng nằm ở đỉnh thang", "0,7227"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["EK1 và EK3 cùng trượt vì một lý do cấu trúc mà lẽ ra em phải kiểm trước: thang bị ép đến mức ô bỏ sót và ô gọi "
             "đúng có cùng trung vị hạng ở cả bảy thuốc. Không còn độ phân giải nào để phép so chạy.",
             "EK2 em không chấm là đạt. Con số thô của nó, 73,7 phần trăm ô bỏ sót nằm ở vạch, gần như rỗng, vì năm trên bảy "
             "thuốc chỉ có đúng một giá trị MIC mang nhãn kháng. Ở chỗ câu hỏi còn nghĩa thì nó trượt: không ô nào trong 10 ô "
             "nằm ở vạch, và 9 ô nằm ở trần thang."], top=4.5, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, năm sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EI, sinh đôi lệch nhãn cách nhau bao xa", "4", "EI3"],
        ["EJ, cờ sát vạch so với cờ sinh đôi", "4", "EJ1"],
        ["EK, ô bỏ sót nằm đâu trên thang", "4", "EK1, EK3, và EK2 không phải phép thử"],
        ["EL, cohort ngoài và điều kiện serovar", "4", "EL2"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Độ tin trung bình 63,3 phần trăm trên 15 phép thử thật, dự báo 5,5 lần trượt; em trượt 5. Cộng đêm thứ hai tới "
             "hai mươi tám: 460 phép thử thật, 142 sai, nói 61,7 phần trăm so với tỉ lệ đạt 69,1 phần trăm.",
             "EK1 và EK3 là lần thứ tư em chốt một phép so mà chưa đếm đơn vị nó chạy trên. Lần này đơn vị không phải số ca mà "
             "là số bậc của thang đo."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "Đêm nay chốt được gì")
    body(s, ["Chuyện hai bộ gen giống hệt bị gọi khác nhau không phải lỗi đọc ở sát vạch. Đó là hai phép đo cách nhau ít nhất "
             "hai bậc ở mọi thuốc, trong cả hai cohort, và chỉ 0,14 phần trăm số cặp kề nhau.",
             "Cộng với đêm thứ hai mươi sáu, nơi bộ gen bị bỏ sót ngắn hơn sinh đôi của nó 10 kb, chỉ còn một cách đọc đứng "
             "được: chủng đem đo không phải chủng đã giải trình tự, hoặc bản lắp ráp thiếu đúng đoạn mang gene.",
             "Quy trình giao không đổi. Cờ sát vạch rẻ hơn về dữ liệu và đắt gấp mười chín lần về số lần đo lại, còn điều kiện "
             "serovar trong định nghĩa sinh đôi vẫn đáng giữ, dù chỉ hơn 14 phần trăm."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Hai ô sulfisoxazole phá ngưỡng, đáng một lá thư gửi người giữ hồ sơ, và thông số lắp ráp cho cohort ngoài."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, ei_slide, correction, label_slide, ej_slide, ek_slide, tally, conclusion]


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
