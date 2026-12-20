"""Deck 94, tieng Viet: dem thu ba muoi bon, soi doc tho va lap lai (22/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/94_missing_from_reads_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Gene bị thiếu cũng không có", "trong DNA đã giải trình tự"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Em kéo đọc thô của mọi bộ gen mà luật bỏ sót và tìm trong đó mọi gene đã biết thuộc lớp của thuốc ấy. Ở 34 trên 38 ô "
        "nội bộ và 21 trên 21 ô ngoài, ở năm serovar khác, gene đơn giản là không có trong DNA đã đem giải trình tự, ở độ phủ bình "
        "thường và không có cả vết. Bốn ô còn lại là một lỗ hổng của danh mục, không phải đánh rơi.",
        "Vậy không ô bỏ sót nào sinh ra do bản lắp ráp hay bước gọi gene làm rơi gene. NARMS giải trình tự một canh cấy ở phòng "
        "thí nghiệm bang và đo một canh cấy khác ở CDC, và CDC có hẳn một cột cho chủng mất kháng khi đo lại. Phần sai còn lại là "
        "thuộc tính của mẫu, không phải của tin sinh học.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["22/12/2026, đêm thứ ba mươi tư"])


def fg_slide(prs):
    s = blank(prs, "Không có trong bản lắp ráp, cũng không có trong đọc thô")
    table(s, [
        ["Cohort nội bộ, 38 ô bỏ sót trên 21 bộ gen", "Số ô"],
        ["Không có gene nào của lớp thuốc trong đọc thô", "34"],
        ["Có gene, và đó là blaCARB 2 với amoxicillin clavulanate", "4"],
        ["Có vết gene ở 1 tới 20 phần trăm độ phủ một bản sao", "0"],
        ["Bộ gen không mang allele kháng mà đọc thô lại có gene ấy", "0 trên 16"],
        ["Độ phủ của bộ gen bị bỏ sót so với đối chứng", "1,02"],
    ], top=1.35, first_col=8.6, row_h=0.47)
    body(s, ["FG1, FG2, FG4 đạt. FG3 trượt một cách có ích: em đoán nếu tìm thấy gene thì đó là họ danh mục đã có, tức bản lắp "
             "ráp làm rơi nó. Cả bốn là blaCARB 2, mà danh mục không liệt kê cho amoxicillin clavulanate, nên bốn ô ấy là lỗ "
             "hổng danh mục.",
             "Cả mười đối chứng dương có gene của luật ở 0,83 tới 2,61 lần độ phủ một bản sao, và mọi gene bản lắp ráp gọi đều "
             "có trong đọc thô. Dụng cụ chạy đúng."], top=4.55, height=2.4)


def fl_slide(prs):
    s = blank(prs, "Y hệt ở năm serovar khác")
    table(s, [
        ["Cohort ngoài, chốt trước khi thấy kết quả nội bộ", "Kết quả"],
        ["Ô bỏ sót có gene của lớp thuốc trong đọc thô", "0 trên 21"],
        ["Bộ gen không mang allele mà có gene ấy", "0 trên 11"],
        ["Đối chứng dương có gene của luật", "9 trên 9"],
        ["Đối chứng âm có gene của lớp thuốc", "0 trên 13"],
    ], top=1.45, first_col=8.6, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt FL đạt. Các bộ gen bị bỏ sót thuộc Anatum, Enteritidis, Infantis, Newport và Saintpaul. "
             "Một bộ Heidelberg bị loại theo luật đã chốt vì lượt đọc liên kết với nó không có một đọc nào khớp mdsA hay mdsB, thứ gần "
             "như mọi Salmonella enterica đều có; nhiều khả năng bản ghi công khai đã ghép nhầm lượt đọc. Em ghi lại như một ví "
             "dụ về bản ghi không khớp, không dùng nó làm bằng chứng."], top=4.3, height=2.2)


def nhieu_lop_slide(prs):
    s = blank(prs, "Bị bỏ sót ở nhiều lớp thuốc cùng lúc")
    table(s, [
        ["Bộ gen bị bỏ sót mà đọc thô không có gene", "Nội bộ", "Ngoài"],
        ["Số bộ gen", "17", "11"],
        ["Bị bỏ sót ở từ hai lớp thuốc trở lên", "9", "5"],
        ["Bị bỏ sót ở từ ba lớp trở lên", "3", "2"],
        ["Ca lớn nhất", "7 thuốc, 4 lớp", "5 thuốc, 3 lớp"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["Phép đếm này là mô tả, không chốt trước. Một bộ gen không mang gene kháng nào mà đo ra kháng ampicillin, "
             "chloramphenicol, sulfisoxazole và tetracycline cùng lúc là hình dạng của cả một yếu tố đa kháng có ở canh cấy đem "
             "đo mà không có ở canh cấy đem giải trình tự, hoặc của hai chủng khác nhau. Một cơ chế nhiễm sắc thể chưa biết thì "
             "phải che được bốn lớp thuốc không liên quan cùng một lúc."], top=4.3, height=2.2)


def narms_slide(prs):
    s = blank(prs, "Hai canh cấy ở hai phòng thí nghiệm")
    body(s, ["Tài liệu phương pháp NARMS viết rằng phòng thí nghiệm y tế công cộng của bang giải trình tự và định serovar từng "
             "chủng rồi mới gửi sang CDC để làm kháng sinh đồ, và CDC ghép hai bản ghi sau đó. Một buổi hội thảo kỹ thuật NARMS "
             "xác nhận phần lớn chủng người được giải trình tự ở bang rồi gửi vật lý sang.",
             "Bản tải NARMS Now cấp từng chủng có cột Is Lost Resistance On Retest, mà người trình bày của CDC mô tả là đánh dấu "
             "chủng có vẻ đã mất plasmid kháng, điều có thể giải thích chỗ lệch giữa kiểu gen và kiểu hình. Bản dữ liệu của dự án "
             "không có cột ấy. Bản công khai trên Dryad cần đăng nhập, nên em dừng ở đó và để lại một script tự ghép.",
             "Vậy bản thân ý tưởng không mới. Cái mới là đo được dấu vết của nó, và nay xác nhận được trong đọc thô."],
         top=1.45, height=5.2)


def fk_slide(prs):
    s = blank(prs, "Dấu hiệu độ dài chỉ đứng ở bộ gen không mang gene")
    table(s, [
        ["Bộ gen bị bỏ sót so với sinh đôi cùng kiểu gen", "n", "Trung vị hiệu độ dài", "Ngắn hơn", "p một phía"],
        ["Ngoài, gộp", "26", "âm 350 bp", "14", "0,258"],
        ["Ngoài, không mang allele", "13", "âm 56.096 bp", "11", "0,005"],
        ["Ngoài, có mang allele", "13", "dương 24.544 bp", "3", "0,997"],
        ["Nội bộ, không mang allele", "16", "âm 11.516 bp", "13", "0,019"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["FK1 chỉ đạt theo chữ, FK2, FK3, FK4 trượt: gộp lại thì cohort ngoài không lặp lại được đêm 26. Tách theo việc bộ "
             "gen có mang allele kháng nào không thì nhóm không mang gene ngắn hơn ở cả hai cohort. Em nghĩ ra phép tách ấy sau khi "
             "thấy kết quả gộp, nên nó là giả thuyết cho một cohort thứ ba, không phải một phát hiện."], top=4.4, height=2.2)


def nhieu_do_slide(prs):
    s = blank(prs, "Nhiễu đo không thể sinh ra những khoảng cách này")
    table(s, [
        ["Cặp cùng kiểu gen lệch nhãn, nội bộ", "Cách nhau từ hai lần nhân đôi"],
        ["Quan sát, 29.906 cặp ô có nhãn", "0,9993"],
        ["Mô hình nhiễu, lệch một bậc với xác suất 0,025 mỗi phía", "0,0256"],
        ["Mô hình nhiễu, lệch một bậc với xác suất 0,15 mỗi phía", "0,1765"],
        ["Quan sát, cặp có một ô trung gian, tetracycline", "0,0099"],
    ], top=1.45, first_col=8.4, row_h=0.50)
    body(s, ["Một phép tính mô hình, không phải dự đoán. Nếu sinh đôi có cùng MIC thật và chỉ khác nhau do sai số đo cộng trừ một "
             "lần nhân đôi, thì ngay cả khi độ lặp lại kém, cũng chỉ chừng một trên sáu cặp lệch có thể cách nhau hai lần nhân "
             "đôi. Thực tế gần như tất cả đều vậy. Còn ở chỗ có nhiễu một bậc thật, quanh dải trung gian, nó trông đúng như mô hình."],
         top=4.3, height=2.2)


def tally(prs):
    s = blank(prs, "Hai mươi dự đoán, bảy sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["FG, soi đọc thô các ô bỏ sót", "4", "FG3"],
        ["FH, kiểm dụng cụ trên đối chứng", "4", "FH2"],
        ["FJ, bản lắp ráp so với đọc thô trên 50 bộ gen", "4", "FJ3, FJ4"],
        ["FK, dấu hiệu độ dài trên tám serovar", "4", "FK2, FK3, FK4"],
        ["FL, soi đọc thô ở cohort ngoài", "4", "không"],
    ], top=1.35, first_col=6.4, row_h=0.47)
    body(s, ["Độ tin trung bình 62,6 phần trăm dự báo 7,5 lần trượt; em trượt 7. Cộng đêm thứ hai tới ba mươi tư: 552 phép thử "
             "thật, 175 sai. FH2 và FJ3 là lỗi định nghĩa: đối chứng âm của một ô bỏ sót ở bộ gen có mang gene thì mang cùng gene "
             "ấy, và cơ sở dữ liệu tách floR thành hai tên. Lúc gỡ lỗi em đã in kết quả của một đối chứng âm trước khi chấm; mã "
             "chấm viết xong từ trước và không đổi."], top=4.4, height=2.5)


def conclusion(prs):
    s = blank(prs, "Bài báo giờ khẳng định được gì")
    body(s, ["Kháng bị bỏ sót ở bộ gen không mang gene kháng không phải lỗi tin sinh học. Ở cả hai cohort, gene của lớp thuốc vắng "
             "trong chính DNA đã giải trình tự, và không ô bỏ sót nào là do bản lắp ráp hay chú giải làm rơi.",
             "Cộng với việc sinh đôi lệch nhãn cách nhau từ hai lần nhân đôi, việc bị bỏ sót ở nhiều lớp cùng lúc, và quy trình hai "
             "canh cấy ở hai nơi của NARMS, cách đọc hợp lý nhất cho phần sai còn lại là canh cấy đem đo và canh cấy đem giải "
             "trình tự đã khác nhau.",
             "Dấu hiệu độ dài lắp ráp yếu hơn em từng nói: nó chỉ đứng ở bộ gen không mang gene và cần một cohort thứ ba."],
         top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Ghép cột mất kháng khi đo lại của CDC, việc cần tải tay, và một cohort thứ ba cho phép tách theo gene."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, fg_slide, fl_slide, nhieu_lop_slide, narms_slide, fk_slide, nhieu_do_slide, tally, conclusion]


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
