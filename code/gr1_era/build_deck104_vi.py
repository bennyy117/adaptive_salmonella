"""Deck 104, tieng Viet: dem thu nam muoi mot toi nam muoi ba, phep kiem ban ghi di duoc bao xa va phep tim gene co vung khong (08 toi 10/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/104_how_far_it_goes_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Phép kiểm bản ghi đúng ở mọi nơi", "và giải thích được rất ít"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Ngoài cả hai cohort, bản ghi có bộ gen trái serovar mang ô sai nhiều gấp 1,71 lần nhóm đối chứng, tỉ số chênh 1,92, và ô sai của chúng là báo nhầm "
        "nhiều gấp ba. Em đã đoán ít nhất gấp đôi nên dự đoán ấy trượt.",
        "Chuyện đang xảy ra chứ không phải chuyện cũ, và mức độ chênh nhau rất nhiều giữa các dự án. Phép tìm gene của em khớp một chú giải "
        "do nơi khác chạy ở 3.666 trên 3.668 ô lớp.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["08 tới 10/01/2027, đêm thứ năm mươi mốt tới năm mươi ba"])


def gl_design(prs):
    s = blank(prs, "Em thử gì ở ngoài cohort")
    table(s, [
        ["Bản ghi BV BRC công khai, ngoài cả hai cohort", "Bản ghi"],
        ["Phân giải được serovar", "13.080"],
        ["Trái serovar đã ghi", "407"],
        ["Đối chứng khớp serovar bốc ngẫu nhiên", "2.400"],
        ["Có bản lắp ráp và kháng sinh đồ từ năm thuốc trở lên", "936"],
        ["   trong đó trái", "180"],
        ["   trong đó đối chứng", "756"],
    ], top=1.3, first_col=8.0, row_h=0.44)
    body(s, ["Gene lấy bằng phép tìm nhanh: tỉ lệ chữ 31 base của từng allele tham chiếu có mặt trong bản lắp ráp, một họ tính là có khi đạt một "
             "nửa. Trên 76 bộ gen quét bằng cả hai cách, nó khớp phép cửa sổ của bài ở toàn bộ 380 ô lớp."],
         top=4.6, height=2.0)


def gl_result(prs):
    s = blank(prs, "Có thật, đúng chiều, và nhỏ")
    table(s, [
        ["So sánh", "Trái", "Đối chứng", "Tỉ số chênh", "p"],
        ["Có ô sai bất kỳ", "40 trên 180", "98 trên 756", "1,92", "0,0017"],
        ["Như trên, bỏ ba dự án đã biết", "34 trên 136", "78 trên 488", "1,75", "0,012"],
        ["Báo nhầm trong các ô sai", "30 trên 102", "11 trên 124", "4,28", "0,0001"],
    ], top=1.35, first_col=5.2, row_h=0.50)
    body(s, ["Ngưỡng của dòng đầu là gấp đôi, đặt trước khi em mở dữ liệu, nên GL1 tính là trượt dù liên hệ có thật. GL2 và GL3 đạt.",
             "Dòng thứ ba mới là dòng đáng kể. Bản ghi mang bộ gen không phải của mình không chỉ sai nhiều hơn, mà sai theo kiểu khác: bộ gen mang "
             "gene mà chủng được thử thuốc chưa bao giờ thể hiện."], top=3.5, height=3.0)


def gl_size(prs):
    s = blank(prs, "Chuyện này chiếm bao nhiêu phần tàn dư")
    body(s, ["Bản ghi trái chiếm 3,11 phần trăm số bản ghi phân giải được ngoài cohort. Với hai tỉ lệ ở trên, ước lượng thô cho phần đóng góp của chúng vào số "
             "bản ghi có ô sai là khoảng 2 tới 3 phần trăm, không có khoảng tin cậy.",
             "Vậy cơ chế này không phải nơi chứa phần lớn tàn dư. Nó có thật, nó chỉ đúng hướng bài nói, và một chương trình sửa hết những bản ghi "
             "ấy vẫn còn gần như nguyên phần sai của mình.",
             "Cỡ bản lắp ráp không khác nhau rõ rệt, trung vị 4,84 so với 4,87 triệu chữ, Mann Whitney p 0,34, nên liên hệ không do một bên lắp ráp kém hơn."],
         top=1.45, height=4.5)


def gm_year(prs):
    s = blank(prs, "Không phải tàn dư của thực hành cũ")
    table(s, [
        ["Năm thu mẫu", "Bản ghi", "Trái serovar"],
        ["2010", "342", "5,8 phần trăm"],
        ["2016", "584", "0,2 phần trăm"],
        ["2019", "744", "5,9 phần trăm"],
        ["2021 và 2022", "2.184", "3,1 phần trăm"],
    ], top=1.35, first_col=5.0, row_h=0.48)
    body(s, ["Từ 2010 tới 2022 em không phát hiện được xu thế: hệ số logistic là trừ 0,013 mỗi năm với p bằng 0,43, nên GM1 trượt. Tỉ lệ từng năm chạy từ 0,2 tới 5,9 phần trăm nên cũng không phẳng. Tỉ lệ lên xuống theo dự án nào "
             "nộp năm ấy chứ không theo thời gian. Ở hai năm gần nhất vẫn 3,1 phần trăm, nên GM2 đạt và bài phải viết chuyện này ở thì hiện tại."],
         top=4.2, height=2.6)


def gm_project(prs):
    s = blank(prs, "Các dự án chênh nhau rất nhiều")
    table(s, [
        ["Dự án", "Bản ghi", "Trái serovar"],
        ["PRJNA183848", "432", "6,25 phần trăm"],
        ["PRJNA183847", "343", "6,12 phần trăm"],
        ["PRJNA230403", "5.362", "3,10 phần trăm"],
        ["PRJNA319593", "1.916", "0,21 phần trăm"],
        ["PRJEB48506", "328", "không có"],
    ], top=1.3, first_col=5.0, row_h=0.46)
    body(s, ["Ngoài ba dự án đã nêu, năm dự án nhiều bản ghi trái nhất giữ 252 trên 294, so với 211 khi xáo nhãn, p bằng 0,00005 (GM3 đạt), nhưng 166 trong 252 ấy nằm ở một dự án lớn. Đầu "
             "thấp cũng quan trọng không kém: trong các dự án từ 200 bản ghi, tỉ lệ chạy từ 0 trên 328 tới 6,25 phần trăm, và dự án nhỏ còn cao hơn, 6 trên 7 ở một trường hợp; phép kiểm có "
             "sàn thấp chứ không phải báo động khắp nơi."], top=4.5, height=2.4)


def gm_fail(prs):
    s = blank(prs, "Một dự đoán trượt ngược chiều")
    body(s, ["Em đoán bản ghi thiếu nguồn phân lập sẽ hay trái serovar hơn, theo ý nghĩ siêu dữ liệu thưa thì thưa cả gói. Dấu ra ngược lại: 1,96 "
             "phần trăm so với 4,16 phần trăm.",
             "Lý do hậu nghiệm rất rõ. Trường ấy gần như hoặc đầy hết hoặc trống hết trong một dự án: 99,96 phần trăm trống ở một dự án lớn, 0 phần "
             "trăm ở nhiều dự án khác. Chỉ một dự án có cả hai bên đủ lớn. Vậy phép so ấy là so giữa các dự án, và chiều của nó không nói gì về "
             "chất lượng từng bản ghi. GM4 ghi là trượt và chiều của nó không được đọc."], top=1.45, height=4.5)


def gn_slide(prs):
    s = blank(prs, "Một chú giải em không chạy cũng đồng ý")
    table(s, [
        ["Lớp", "Bộ gen", "Số ô khớp"],
        ["Beta lactam", "917", "917"],
        ["Phenicol", "917", "917"],
        ["Tetracycline", "917", "917"],
        ["Sulfonamide", "917", "915"],
    ], top=1.35, first_col=5.0, row_h=0.48)
    body(s, ["BV BRC tự chú giải các bộ gen này bằng đường ống của họ. Giới hạn ở nguồn gene mắc phải, chú giải của họ và của em khớp 3.666 trên "
             "3.668 ô lớp, tức 99,95 phần trăm (GN1 đạt). Mọi kết quả của bài dựa trên phép tìm gene của em nay có một phép kiểm từ bên ngoài.",
             "Hai điều em viết trước: đường ống của họ không phải chân lý, và khớp cao không chứng minh bên nào đúng."], top=4.2, height=2.6)


def gn_two(prs):
    s = blank(prs, "Hai chỗ lệch là cùng một gene bị đứt")
    body(s, ["Cả hai là một chuyện, ở hai bộ gen mang đảo kháng thuốc DT104 quen thuộc. Ba gene khớp tuyệt đối. Gene thứ tư, sul1, chỉ có 0,442 tỉ "
             "lệ chữ, tức khoảng 390 base của một gene dài gần 840, đúng dấu hiệu gene bị cắt ở mép contig.",
             "Luật của em đòi một nửa nên nói không. Luật của họ nói có. Không bên nào sai; hai ngưỡng khác nhau trên cùng một mảnh.",
             "Cả hai bản ghi đều thuộc nhóm đối chứng khớp serovar, và cả hai thật sự kháng sulfisoxazole. Vậy bản lắp ráp đứt gene, chứ không phải "
             "siêu dữ liệu sai, tạo ra hai ô bỏ sót ấy. Đó là một mục mới trong giải phẫu tàn dư, được xác nhận từ bên ngoài."],
         top=1.45, height=4.8)


def tally(prs):
    s = blank(prs, "Chín dự đoán, bốn sai")
    table(s, [
        ["Đợt", "Phép thử thật", "Đạt", "Trượt"],
        ["GL, ô sai ngoài cohort", "3", "2", "1"],
        ["GM, năm, dự án và siêu dữ liệu", "4", "2", "2"],
        ["GN, phép của em so với phép bên ngoài", "2", "1", "1"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới năm mươi ba: 632 phép thử thật, 204 sai. Hai lỗi mã được khai trong bản ghi đêm năm mươi mốt, một lỗi truy vấn "
             "im lặng trong bản ghi đêm năm mươi ba; console sai giữ bên cạnh console đã sửa."],
         top=3.6, height=2.4)


def conclusion(prs):
    s = blank(prs, "Bài báo được thêm gì")
    body(s, ["Ba câu bài chưa nói được trước đây. Phép kiểm bản ghi tìm ra lỗi thật ở ngoài chính những cohort đã sinh ra nó. Chuyện đang xảy ra và "
             "mức độ phụ thuộc vào ai nộp dữ liệu chứ không phải vào năm nào. Và phép tìm gene đứng sau mọi con số khớp với một đường ống độc lập.",
             "Một câu bài cũng phải nói thêm: cơ chế này chiếm khoảng 2 phần trăm số bản ghi công khai có ô sai, nên nó là một mảnh của tàn dư, "
             "không phải cả tàn dư."], top=1.45, height=4.5)


ORDER = [title, gl_design, gl_result, gl_size, gm_year, gm_project, gm_fail, gn_slide, gn_two, tally, conclusion]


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
