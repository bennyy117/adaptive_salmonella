"""Deck 79, tieng Viet: dem thu hai muoi, cac dot CF, CL, CN, CO, CJ, CK va dinh chinh GCN (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck79_en.py.

  python code/gr1_era/build_deck79_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/79_repair_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["GCN của GR1 đã hỏng, và", "thứ nó thiếu là gene kháng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Một thí nghiệm tháng 11 đã thấy đầu ra của mô hình đã công bố bị sụp. Đêm nay, khi được cho các họ gene kháng làm nút, nó ngang bảng "
        "tra gene, và một hồi quy đơn giản trên chính các họ gene ấy cũng vậy.",
        "Cũng đêm nay: bốn đợt của em đã có đáp án trên đĩa, và lợi thế triển khai của bảng tra trước mô hình họ gene là dao động.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ hai mươi"])


def collapse(prs):
    s = blank(prs, "GCN đã công bố có đầu ra bị sụp")
    table(s, [
        ["GCN của GR1 đã công bố, đo hồi tháng 11", "Đơn vị ẩn chết trên 64", "Xác suất cao nhất, cả cohort"],
        ["AMP", "41", "0,5234"],
        ["AUG", "36", "0,5010"],
        ["AXO", "39", "0,0732"],
        ["CHL", "38", "0,4344"],
        ["FOX", "39", "0,1522"],
    ], top=1.45, first_col=5.0, row_h=0.46)
    body(s, ["Ở ba thuốc, không bộ gen nào, kể cả bộ gen huấn luyện, có thể được gọi là kháng. Một thí nghiệm tháng 11 của dự án đã thấy "
             "điều này, và chỉ thêm một bước chuẩn hóa sau phép gộp thì diện tích ROC tập kiểm từ 0,758 lên 0,897. Năm đêm viết về GCN, em "
             "chưa từng đọc thư mục ấy, nên mọi điều em nói về nó là về mô hình hỏng này. BW1 tới BW4 đã có đáp án trên đĩa, nên không "
             "còn tính là phép thử."], top=4.45, height=2.4)


def rediscover(prs):
    s = blank(prs, "Bốn đợt của em đã có đáp án trên đĩa")
    table(s, [
        ["Đợt", "Đã có trên đĩa", "Từ ngày", "Đổi gì"],
        ["CC", "luật blaCARB cho AUG, 64 trên 68 ca trung gian", "06/12", "phần làm sau không mới"],
        ["CI", "ca trung gian ngoài mang blaTEM, Saintpaul", "06/12", "phần làm sau không mới"],
        ["CE", "báo nhầm streptomycin là chuyện breakpoint", "29/11", "CE2 không là phép thử"],
        ["CR", "bảng tra allele đoán MIC hơn GCN hồi quy", "06/12", "CR1, CR2 không là phép thử"],
    ], top=1.45, first_col=1.4, row_h=0.5)
    body(s, ["Một lượt quét mọi thư mục mà các tệp tổng kết của em không trích đã tìm ra chúng, và không thư mục nào lật một kết luận đang "
             "đứng. Thêm một điều cho anh: kịch bản thuyết trình, slide 9, nói chừng 50 mẫu là chỉnh được ngưỡng. Điều đó chỉ đúng ở FIS, với "
             "chú giải sul cũ; ở AXO nó làm hại, nên câu ấy nên được nói hẹp lại."], top=4.6, height=2.1)


def cn_table(prs):
    s = blank(prs, "Chữa xong, GCN của GR1 xếp đúng trong một dòng")
    table(s, [
        ["Diện tích ROC trong cụm dòng, tập kiểm", "Đã công bố", "Chuẩn hóa readout"],
        ["AMP", "0,461", "0,763"],
        ["AUG", "0,249", "0,500"],
        ["AXO", "0,376", "0,556"],
        ["CHL", "0,419", "0,727"],
        ["FOX", "0,408", "0,612"],
        ["Gộp năm thuốc", "0,397", "0,661"],
        ["Phần phương sai điểm do dòng", "0,604", "0,925"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["CN1 đạt: chuyện xếp ngược thuộc về mô hình đã sụp. CN2 trượt theo chiều ngược: dòng giải thích nhiều hơn chứ không ít hơn "
             "điểm của mô hình đã chữa. Điểm của nó vẫn chủ yếu theo dòng, nhưng phần nhỏ còn lại bên trong dòng giờ đi đúng chiều."],
         top=5.0, height=1.7)


def cfcl(prs):
    s = blank(prs, "Họ gene, không phải định danh nút, lấp khoảng cách")
    table(s, [
        ["Tập kiểm, 234 bộ gen mỗi thuốc", "Diện tích ROC", "Trong dòng", "Bỏ sót ở ngân sách của luật, trên 103"],
        ["GCN của GR1 đã công bố", "0,758", "0,397", "59"],
        ["Chuẩn hóa readout, tháng 11", "0,897", "0,661", "36"],
        ["CF, định danh nút", "0,866", "0,535", "36"],
        ["CL, định danh và họ gene", "0,969", "0,918", "5"],
        ["Bảng tra gene", "", "", "5"],
    ], top=1.45, first_col=4.8, row_h=0.46)
    body(s, ["CF1, CF2, CF4 đạt và CF3 trượt: định danh kéo lần chạy đã công bố lên 0,108 nhưng kém bản chuẩn hóa của tháng 11 0,031, và mô "
             "hình AXO của nó vẫn không gọi kháng bộ gen nào. Cả ba dự đoán của CL đạt: có họ gene làm nút thì GCN bỏ sót đúng bằng bảng tra."],
         top=4.45, height=2.2)


def co_table(prs):
    s = blank(prs, "Một hồi quy đơn giản trên cùng họ gene làm được như thế")
    table(s, [
        ["Diện tích ROC, tập kiểm", "CL", "L1, 30 họ gene", "L1, họ gene và protein"],
        ["AMP", "0,987", "0,974", "0,975"],
        ["AUG", "0,968", "0,980", "0,977"],
        ["AXO", "1,000", "1,000", "1,000"],
        ["CHL", "0,947", "0,911", "0,917"],
        ["FOX", "0,944", "0,961", "0,941"],
        ["Trung bình", "0,969", "0,965", "0,962"],
    ], top=1.45, first_col=4.4, row_h=0.42)
    body(s, ["Cả ba dự đoán của CO đạt. Phần GCN được thêm đến từ thông tin, không phải từ đồ thị: khi nó thấy các họ gene kháng, một mô hình "
             "tuyến tính trên đúng 30 cột ấy xếp hạng gần bằng, và thêm protein nào có mặt cũng không thêm gì. Thí nghiệm tháng 11 đã cho thấy "
             "cạnh STRING không mang tín hiệu đo được."], top=4.6, height=2.0)


def cr_table(prs):
    s = blank(prs, "Bảng tra đoán MIC tốt hơn hẳn GCN hồi quy")
    table(s, [
        ["Tập kiểm, mg/L", "RMSE, GCN", "RMSE, bảng tra", "R bình phương, GCN", "R bình phương, bảng tra"],
        ["AMP", "9,44", "2,87", "0,34", "0,94"],
        ["AUG", "6,31", "4,09", "0,40", "0,75"],
        ["AXO", "3,96", "2,26", "0,23", "0,75"],
        ["CHL", "6,09", "3,23", "0,39", "0,83"],
        ["FOX", "5,68", "1,82", "0,28", "0,93"],
    ], top=1.45, first_col=3.0, row_h=0.44)
    body(s, ["Bảng tra đoán hai con số mỗi thuốc: MIC huấn luyện của các bộ gen nó gọi kháng, và của các bộ gen nó không gọi. Nó thắng ở cả năm "
             "thuốc với cả hai thước đo sai số, nhưng dự án đã cho thấy điều này ngày 06/12, nên CR1 và CR2 không tính là phép thử. CR3 trượt: dự đoán của GCN hồi quy không bị nén như của bộ phân loại, nó chỉ "
             "yếu. Bảng tra cũng được lợi từ chỗ chặn trên, vì phần lớn MIC kháng nằm ở đỉnh dải đo."], top=4.3, height=2.4)


def cw_slide(prs):
    s = blank(prs, "Chỗ CL và bảng tra khác nhau là AUG")
    table(s, [
        ["Ô tập kiểm CL và bảng tra gọi khác nhau", "Ô", "CL đúng"],
        ["Nhãn của GCN, trung gian tính là kháng", "15", "13"],
        ["Nhãn dự án, bỏ trung gian", "3", "1"],
    ], top=1.45, first_col=6.8, row_h=0.5)
    body(s, ["Trên 1.170 ô tập kiểm, hai bên khác nhau ở 15 ô, 14 là AUG. Với nhãn của GCN, CL đúng 13 ô, đều là ca trung gian AUG mang blaCARB, "
             "dòng mà danh mục cố ý bỏ ra, nên CW1 đạt. Với nhãn dự án chỉ còn ba bất đồng và bảng tra đúng hai, dưới mức 70 phần trăm em đoán, nên "
             "CW2 trượt trên ba ô. CQ1 không còn tính là phép thử: dự đoán đã lưu đã cho thấy đáp án."], top=3.35, height=2.7)


def cs_slide(prs):
    s = blank(prs, "GCN đã chữa bỏ sót ca kháng lạc dòng")
    table(s, [
        ["Ca kháng tập kiểm, ở ngân sách của luật", "Bộ gen", "Trung vị tỉ lệ kháng của dòng"],
        ["Bản chuẩn hóa bỏ sót", "35", "0,040"],
        ["Bản chuẩn hóa gọi được", "68", "0,598"],
    ], top=1.45, first_col=6.4, row_h=0.5)
    body(s, ["Ở ngân sách gọi kháng của luật, bảng tra bỏ sót 5 trên 103 ca kháng, bản GCN chuẩn hóa bỏ sót 36. Các ca nó bỏ sót nằm trong những dòng "
             "gần như toàn nhạy ở tập huấn luyện, 19 ca dưới 0,05, và chênh lệch vượt xa ngẫu nhiên, nên CS1 đạt. Một bộ gen nhận gene kháng trong "
             "một dòng nhạy đúng là thứ một mô hình đọc dòng không thấy, còn bảng tra thì không thể bỏ qua."], top=3.35, height=2.6)


def cu_table(prs):
    s = blank(prs, "Lợi thế của bảng tra trước mô hình họ gene là dao động")
    table(s, [
        ["Triển khai 2017 tới 2022, 713 bộ gen", "Bỏ sót", "Báo nhầm", "Ô sai dôi ra, khoảng 95 phần trăm"],
        ["Bảng tra gene", "9", "7", ""],
        ["L1 trên 30 họ gene", "16", "6", "6, từ âm 1 tới 15"],
        ["L1 trên ma trận accessory", "64", "30", "78, từ 52 tới 107"],
    ], top=1.45, first_col=4.6, row_h=0.5)
    body(s, ["Em khớp lại triển khai từng năm, lưu mọi dự đoán rồi bootstrap theo bộ gen. Cả hai dự đoán đạt: phần thua của mô hình họ gene nằm "
             "trong dao động, của mô hình accessory thì không; CU2 đã định sẵn bởi các tổng đã biết nên không tính là phép thử. Nên khi triển khai, bảng tra ngang mô hình học tốt nhất và hơn hẳn mô hình "
             "accessory; nó vẫn không cần huấn luyện và không trôi theo thời gian."], top=3.75, height=2.4)


def cj_slide(prs):
    s = blank(prs, "Lời gọi gene một phần hiếm khi làm luật sai")
    table(s, [
        ["Lời gọi kháng của luật có nhãn, hai cohort", "Lời gọi", "Báo nhầm"],
        ["Có ít nhất một lời gọi trọn", "3.410", "125"],
        ["Chỉ gene bị cắt ở đầu contig", "32", "2"],
        ["Chỉ gene cụt giữa contig", "4", "3"],
    ], top=1.45, first_col=6.4, row_h=0.5)
    body(s, ["Em đoán nhiều nhất ba báo nhầm trong 36 lời gọi chỉ một phần, thực tế năm, nên CJ1 trượt. Tách theo kiểu cắt, việc em chỉ làm "
             "sau khi thấy kết quả, gene bị bản lắp ráp cắt đôi xử sự như gene trọn, còn ba trong bốn gene cụt giữa contig, hai sul2 và một "
             "tet(B), là báo nhầm. Bốn ô là một đầu mối, chưa phải phát hiện. Nhánh em đã chốt, bỏ mọi lời gọi chỉ một phần, sẽ bớt 5 báo nhầm nhưng "
             "thêm 31 bỏ sót, nên em không đề xuất nó."],
         top=3.75, height=2.8)


def ck_years(prs):
    s = blank(prs, "Theo từng năm, chuông phần lớn kêu đúng mô hình")
    table(s, [
        ["Năm triển khai", "Bộ gen", "Tỉ số, mô hình hỏng", "Tỉ số, mô hình không hỏng"],
        ["2017", "118", "1,62", "1,39"],
        ["2018", "165", "1,63", "0,99"],
        ["2019", "135", "1,33", "0,30"],
        ["2020", "144", "1,32", "0,28"],
        ["2021", "102", "1,86", "2,81"],
        ["2022", "49", "2,87", "0,84"],
    ], top=1.45, first_col=4.4, row_h=0.42)
    body(s, ["Ở ngưỡng tỉ số 1,5, chuông kêu cho mô hình hỏng ở bốn trên sáu năm và cho mô hình không hỏng một lần, năm 2021, với bảy ô "
             "bất đồng. Cả hai dự đoán đạt."], top=4.75, height=1.5)


def ck_size(prs):
    s = blank(prs, "Chuông đáng tin cần nhiều trăm bộ gen")
    table(s, [
        ["Lô bộ gen mới", "Ngưỡng tỉ số, hỏng", "Ngưỡng tỉ số, không hỏng", "Fisher, hỏng", "Fisher, không hỏng"],
        ["100", "0,557", "0,287", "0,456", "0,068"],
        ["400", "0,660", "0,165", "0,735", "0,041"],
        ["800", "0,736", "0,097", "0,902", "0,030"],
        ["1.500", "0,804", "0,038", "0,986", "0,004"],
    ], top=1.45, first_col=2.6, row_h=0.46)
    body(s, ["CK3 trượt ở cả hai vế khi có một trăm bộ gen. Bản đầu của em nói bốn trăm bộ gen là đủ; một phản biện độc lập chỉ ra em đã rút không "
             "hoàn lại từ chính 713 bộ gen, làm thổi phồng tỉ lệ bắt. Rút lô mới có hoàn lại, việc em làm sau, thì ngưỡng tỉ số đã chốt cần chừng "
             "1.500 bộ gen để bắt mô hình hỏng 0,8 số lần, còn phép Fisher một phía trên số đếm cần chừng 800, chừng bảy năm của cohort này."],
         top=4.05, height=2.6)


def tally(prs):
    s = blank(prs, "Hai mươi chín dự đoán, sáu sai, bốn không phải phép thử")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["CF, CL, CN, CO, sửa GCN", "13", "CF3, CN2", ""],
        ["CQ, CS, CW, so với bảng tra", "6", "CW2", "CQ1"],
        ["CR, CU, hồi quy và triển khai", "5", "CR3", "CR1, CR2, CU2"],
        ["CJ, CK, gene một phần và chuông", "5", "CJ1, CK3", ""],
        ["Chấm lại từ các đêm trước", "", "AE6", "BW1 tới BW4, CE2"],
    ], top=1.45, first_col=4.8, row_h=0.46)
    body(s, ["Đêm thứ hai tới hai mươi nay là 340 dự đoán đã chấm, trong đó 286 phép thử thật và 90 sai. Độ tin em nói trung bình 60,9 phần trăm, "
             "thực tế đạt 68,5 phần trăm, nên em vẫn đặt độ tin quá thấp."], top=4.55, height=1.7)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đính chính đêm nay"], bold=True, spacing=0)
    body(s, ["Các câu về GCN của em từ đêm thứ mười lăm tới mười chín là về một lần chạy đã sụp; bốn đợt tái phát hiện kết quả đã có; chuông cần "
             "nhiều trăm bộ gen."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Có họ gene làm nút thì GCN ngang bảng tra, và một mô hình tuyến tính trên các họ gene ấy cũng vậy; khi triển khai, bảng tra chỉ ngang "
             "mô hình họ gene."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["Gọi lần chạy đã công bố là đã sụp, báo bản đã chữa và bản có họ gene, và so mỗi bản với bảng tra ở đúng ngân sách của nó."],
         top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Đang chạy"], bold=True, spacing=0)
    body(s, ["Huấn luyện lâu hơn mô hình đã công bố, hạt thứ hai, bỏ từng nút gene, và nhánh hồi quy."], top=6.55, height=0.5, spacing=8)


ORDER = [title, collapse, rediscover, cn_table, cfcl, co_table, cw_slide, cs_slide, cr_table, cu_table, cj_slide, ck_years, ck_size, tally, conclusion]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    vi.PAGE["n"] = 0
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides)} slides")


if __name__ == "__main__":
    build()
