"""Deck 64, tieng Viet: dem thu nam, kiem toan doc lap va dot AM toi AQ (08/12/2026).

  python code/gr1_era/build_deck64_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/64_audit_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Kiểm toán không tìm ra lỗi số học nào,",
                                    "nhưng tìm ra mấy kết luận em phải rút"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Mười hai kiểm toán viên được giao tính lại mọi con số đầu đề của bốn đêm trước từ dữ liệu thô, "
        "bằng mã mới. Tám nhóm làm xong. Mọi con số họ ra đều khớp số của em; cái hỏng là điều em suy ra "
        "từ những con số ấy.",
        "Song song là năm đợt mới, mỗi đợt do hai agent viết hai lần mà không nhìn được mã của nhau.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 8 tháng 12 năm 2026, đêm thứ năm"])


def audit(prs):
    s = blank(prs, "Mọi con số đều tái lập, và chỗ sai là cách đọc")
    table(s, [
        ["Nhóm kiểm toán", "Kết quả"],
        ["Danh mục, đợt J tới O, V và AB", "số khớp, ba cách đọc phải hạ giọng"],
        ["Ngưỡng và cỡ dữ liệu, đợt AC và AD", "số khớp, ba kết luận phải rút"],
        ["Sulfisoxazole và ngân sách, đợt AE và AF", "số khớp, hai cách đọc phải hạ giọng"],
        ["Thời kỳ ngoài cohort, đợt AG", "số khớp, kết luận phải rút"],
        ["Kiểu hình, đợt AH và AK", "số khớp, lập luận mức nền phải rút"],
        ["Recall và luật canh báo, đợt AI và AJ", "số khớp, một câu đầu đề phải rút"],
        ["Bỏ từng serovar, đợt AL", "số khớp, dòng danh mục thứ năm phải rút"],
        ["Đợt P tới U, W tới AA, và các con số trên deck", "chưa kiểm, hết hạn mức"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["Các agent phân xử chéo cho từng chỗ lệch cũng hết hạn mức, nên em tự tính lại mọi phát hiện "
             "lớn trước khi sửa tệp nào. Hai chỗ được hai trọng tài xem thì đều đứng."],
         top=5.55, height=1.4)


def baserate(prs):
    s = blank(prs, "Mức nền ngoài cohort không chuyển được")
    table(s, [
        ["Bộ gen có kháng mà trống họ gene", "Trên mỗi bộ gen có kháng", "Trên mỗi bộ gen trống họ gene"],
        ["Ngoài, tám serovar, nhãn MIC", "9 trên 805, 1,12 phần trăm", "9 trên 400, 2,25 phần trăm"],
        ["Nội bộ, 2015 và 2016", "15 trên 120, 12,5 phần trăm", "15 trên 344, 4,36 phần trăm"],
        ["Nội bộ, 2017 tới 2022", "1 trên 128, 0,78 phần trăm", "1 trên 572, 0,17 phần trăm"],
    ], top=1.5, first_col=4.6, row_h=0.5)
    body(s, ["Đêm qua em so cột thứ nhất giữa hai cohort và gọi lô 2015, 2016 là gấp mười sáu lần mức nền. "
             "Mười sáu là tỉ số giữa hai thời kỳ của chính ta, còn mức nền ấy chạy từ 0 trên 112 tới 4 trên "
             "17 tùy serovar.",
             "Nó thấp vì ở nhiều serovar ngoài gần như không bộ gen nào trống họ gene: 1,45 phần trăm ở "
             "Heidelberg, nơi fosA gần như cố định, so với 78,5 phần trăm ở nội bộ. Tính trên mỗi bộ gen "
             "trống họ gene thì cohort của ta không thừa, p bằng 0,52.",
             "Điều đứng qua mọi mẫu số là độ chênh bên trong cohort của ta, mười sáu tới hai mươi lăm lần "
             "giữa hai thời kỳ. Cohort ngoài không nói được thời kỳ nào là thời kỳ lệch."],
         top=3.75, height=3.2)


def cip(prs):
    s = blank(prs, "Nhãn ciprofloxacin gộp bộ gen trung gian vào nhạy")
    table(s, [
        ["MIC ciprofloxacin đo thật, cohort ngoài", "Nhạy", "Trung gian", "Kháng"],
        ["Mang gyrA, không mang họ liệt nào khác", "1", "15", "1"],
        ["Mang qnr, không mang họ liệt nào khác", "0", "7", "1"],
        ["Không mang họ liệt nào", "1.650", "2", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Ở nội bộ, chữ kháng chỉ được ghi khi kết luận là R, nên mọi bộ gen trung gian mang nhãn 0. "
             "Ngoài cohort, cả 694 nhãn ciprofloxacin là chữ lab ghi, và 86 trên 87 bộ gen kháng rơi mất khi "
             "nối nhãn vào ma trận gene.",
             "Nên các báo nhầm đứng sau dòng danh mục thứ năm, bỏ qnr khỏi CIP, là bộ gen trung gian, và em "
             "rút dòng ấy. Bỏ gyrA chỉ đúng khi mục tiêu là kháng so với mọi thứ còn lại.",
             "Và nalidixic acid không thuộc lời cảnh báo ấy: ngoài cohort luật đạt F1 0,90 ở đó."],
         top=3.75, height=3.2)


def ag(prs):
    s = blank(prs, "Mức phạt thời kỳ ngoài cohort là chuyện đổi nguồn nộp")
    table(s, [
        ["Bộ gen Anatum", "Thu năm 2016", "Thu tới năm 2015"],
        ["Cùng một chữ ký đo, agar dilution theo CLSI 2018", "128 trên 128", "0 trên 215"],
        ["Vùng ghi là Oceania", "128 trên 128", "0 trên 50 bộ có ghi"],
        ["Kiểu MLST", "ST64", "ST64"],
        ["Không mang họ nào trong 30 họ gene", "128 trên 128", "64 trên 215"],
        ["Kháng tetracycline", "0 trên 128", "146 trên 215"],
    ], top=1.45, first_col=6.4, row_h=0.46)
    body(s, ["Đợt AQ, bảy dự đoán đạt cả bảy. Nửa muộn của Anatum, thứ gánh mức phạt 0,2109, là một lô nộp "
             "từ Oceania đo bằng phương pháp khác, nên phép chia ấy đo người nộp chứ không đo thời kỳ.",
             "Bỏ 265 bộ gen Oceania rồi chia lại đúng như cũ thì còn 0,0850, và 0,1222 ở chiều khó, ngang "
             "0,116 của nội bộ. Em rút câu gần gấp đôi nội bộ, và câu cohort của ta là ca nhẹ."],
         top=4.5, height=2.5)


def readings(prs):
    s = blank(prs, "Bốn câu nữa em phải rút lại")
    table(s, [
        ["Em đã viết", "Kiểm toán tìm ra"],
        ["Chỗ tụt AP nằm trọn ở recall từ 0,9",
         "bảng của chính em ghi 0,026 ở recall 0,7 và 0,042 ở 0,8; chừng 37 phần trăm nằm trên 0,9"],
        ["Vài chục nhãn của nơi triển khai là đủ để chọn ngưỡng",
         "đợt AC dùng nửa tập kiểm, chừng 220 bộ gen mỗi thuốc; với 20 tới 50 bộ thì tệ hơn ngưỡng 0,5"],
        ["Tập gene G3 mất AP ít hơn hồi quy logistic",
         "so hai thiết kế khác nhau; cùng một thiết kế thì G3 mất ít nhất bằng"],
        ["Hai phần ba của một phần tư cuối là cỡ tập huấn luyện",
         "đúng trên 10 hạt đã chốt; trên 100 hạt thì chừng một nửa"],
    ], top=1.45, first_col=5.2, row_h=0.62)
    body(s, ["Điều còn đứng: L1 cho ma trận accessory rộng, và luật đứng trên mọi mô hình học ở ngân sách "
             "bằng nhau. Điều đổi: với L1, giữ ngưỡng 0,5 thay vì một ngưỡng chọn trên vài nhãn."],
         top=5.2, height=1.7)


def blind(prs):
    s = blank(prs, "Mười hai dự đoán của em không phải phép thử mới")
    table(s, [
        ["Đợt", "Dự đoán mà kết quả đã nằm sẵn trên đĩa"],
        ["AH", "AH3, AH7, AH8 và AH9"],
        ["AL", "AL1, AL2, AL4 và AL5, đợt K đã in ra từ trước"],
        ["AJ", "AJ1, AJ2, AJ3 và AJ6, suy bằng số học từ một tệp viết sáng hôm ấy"],
    ], top=1.5, first_col=2.2, row_h=0.5)
    body(s, ["Không có dấu hiệu em đã nhìn, và em còn đoán sai những dự đoán cùng loại, nhưng đây không phải "
             "phép thử trên dữ liệu mới, và cả mười hai đều đạt.",
             "Bỏ chúng đi thì bốn đêm còn 48 phép thử thật và 18 lần trượt, tức 37,5 phần trăm chứ không phải "
             "30. Năm đợt đêm nay có 36 dự đoán, 10 trượt."], top=3.75, height=2.6)


def am(prs):
    s = blank(prs, "Nửa nhãn em đã loại nói gần như cùng một điều")
    table(s, [
        ["Sáu thuốc, danh mục sửa", "Lab ghi", "Xếp lớp từ MIC", "Gộp"],
        ["Ô kháng", "580", "1.510", "2.090"],
        ["Ô bỏ sót ở bộ gen trống họ gene", "8 trên 20", "17 trên 33", "25 trên 53"],
        ["Tỉ lệ bỏ sót", "0,0345", "0,0219", "0,0254"],
        ["Đặt các ô ấy sang một bên", "0,0210", "0,0107", "0,0136"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Đợt AM, hai trên bảy dự đoán sai. Con số 75,9 phần trăm em trích là của một bảng nhãn cũ: cả "
             "hai nửa ở đây đều là dữ liệu phòng thí nghiệm, trên hai tập bộ gen rời nhau.",
             "Gộp lại, 47,2 phần trăm ô bỏ sót nằm ở bộ gen không mang gene nào, tức chừng một nửa chứ không "
             "phải từ một nửa. Và 131 chủng xuất hiện hai lần trong cohort ngoài, nên nó có 2.387 chủng chứ "
             "không phải 2.518."], top=4.3, height=2.6)


def an(prs):
    s = blank(prs, "Nalidixic acid không tách được hai lời giải thích")
    table(s, [
        ["Kháng nalidixic acid ở nội bộ", "Bộ gen"],
        ["Kháng", "28"],
        ["Mang gyrA hoặc parC", "8"],
        ["Chỉ mang qnr hoặc oqx, phần lớn là qnrB19", "13"],
        ["Không mang họ liệt nào", "7, trong đó 6 thuộc 2015 và 2016"],
        ["Kháng, trong 16 bộ gen trống họ gene", "0"],
    ], top=1.45, first_col=7.0, row_h=0.44)
    body(s, ["Em chọn thuốc này vì một đột biến điểm không thể rời đi theo plasmid. Chỉ 8 trên 28 bộ gen "
             "kháng mang đột biến, nên tiền đề không đứng ở đây, và với 0 trên 16 tỉ số hợp lý nằm giữa 0,21 "
             "và 0,34: không tách được, đúng như em đã ghi trước.",
             "Dự đoán em thua mới là phần có ích. Sáu trên bảy bộ gen không giải thích được thuộc 2015 và "
             "2016, nằm ngoài mười sáu bộ bất thường, và kiểu hình chỉ một chữ nalidixic acid được gene giải "
             "thích ở 6 trên 7 bộ gen về sau nhưng 0 trên 4 bộ gen thời kỳ đầu."], top=4.3, height=2.7)


def ao(prs):
    s = blank(prs, "Các chuỗi là lô gửi, và chúng đi theo thứ tự số mẫu")
    table(s, [
        ["Đợt AO", "Quan sát"],
        ["Cặp liền số mẫu cùng một vùng", "763 trên 769, so với 13,6 phần trăm khi ngẫu nhiên"],
        ["Chuỗi bộ gen bất thường", "4 chuỗi, ở các vùng 2, 4, 5 và 6"],
        ["Bộ gen bất thường dồn vào một vùng", "không, p bằng 0,32"],
        ["Thứ tự số mẫu so với thứ tự giải trình tự, 2016", "Spearman 0,20"],
        ["Bộ gen bất thường liền số mẫu, liền BioSample", "9 và 0"],
    ], top=1.45, first_col=6.4, row_h=0.44)
    body(s, ["Số mẫu chạy thành khối từ một vùng gửi, và hiện tượng lặp lại ở lô của bốn vùng, nên nó xảy "
             "ra sau khi mẫu tới nơi nhận, dọc theo thứ tự số mẫu chứ không theo thứ tự đăng ký giải trình tự.",
             "Một lưu ý em không gỡ được: nếu chủng lưu được hồi sinh để giải trình tự theo thứ tự số mẫu, thì "
             "một sự cố ở bước ấy cũng chạy dọc số mẫu. Câu hỏi gửi phòng lab phải gồm cả hai bước."],
         top=4.3, height=2.6)


def ap(prs):
    s = blank(prs, "Làm sạch nhãn huấn luyện giúp mô hình rõ rệt")
    table(s, [
        ["Ô bỏ sót sạch, L1, ngân sách bằng luật", "Kiểm 2015 và 2016", "Kiểm 2017 tới 2022", "Gộp"],
        ["Huấn luyện như cũ", "12", "49", "61"],
        ["Bỏ 20 bộ gen nghi khỏi tập huấn luyện", "11", "36", "47"],
        ["Giữ lại, nhưng sửa nhãn", "11", "37", "48"],
        ["Luật tra gene", "2", "2", "4"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Năm trên sáu dự đoán sai, cùng một hướng. Phép so công bằng là 4 so với 47 hoặc 48, không phải "
             "4 so với 61; luật vẫn bỏ sót ít hơn chừng mười hai lần.",
             "Bỏ ngẫu nhiên 18 bộ gen cũ khác, 80 lần, không lần nào xuống dưới 45, nên hiệu ứng là của riêng "
             "hai mươi bộ ấy. Một phần cái các đợt trước gọi là mức phạt thời kỳ là nhãn nhiễu dồn vào 2015 "
             "và 2016."], top=4.3, height=2.6)


def conclusion(prs):
    s = blank(prs, "Giờ em bàn giao gì")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Rút lại"], bold=True, spacing=0)
    body(s, ["Lập luận mức nền ngoài cohort, dòng danh mục thứ năm, mức phạt thời kỳ ngoài cohort đọc như một "
             "hiệu ứng thời kỳ, ngưỡng chọn từ vài chục nhãn, và chỗ tụt AP chỉ ở recall cao.",
             "Mười hai dự đoán ra khỏi bảng đếm phép thử, và tỉ lệ bỏ sót còn lại của luật là chừng 0,5 phần "
             "trăm ở nội bộ và 1 tới 2 phần trăm ngoài cohort, không phải một con số đã lặp lại."],
         top=1.8, height=2.4, spacing=8)
    text(s, 0.72, 4.3, 11.9, 0.5, ["Bàn giao"], bold=True, spacing=0)
    body(s, ["Ba dòng danh mục có MIC đo đỡ: bỏ blaHERA khỏi AXO, bỏ aph khỏi GEN, thêm ant vào GEN kèm lời "
             "cảnh báo rằng nó đúng ở một serovar và ngược ở nội bộ. Bỏ gyrA khỏi CIP chỉ khi mục tiêu là kháng.",
             "Mười sáu bộ gen có tên để hỏi phòng giữ chủng, kèm vùng, BioSample và chuỗi, cùng một câu hỏi "
             "phủ cả bước đo kháng sinh đồ lẫn bước hồi sinh chủng để giải trình tự."],
         top=4.75, height=2.3, spacing=8)


ORDER = [title, audit, baserate, cip, ag, readings, blind, am, an, ao, ap, conclusion]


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
