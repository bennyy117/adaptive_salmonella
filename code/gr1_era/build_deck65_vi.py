"""Deck 65, tieng Viet: dem thu sau, dot AR, AS, AT, soat so tren deck va ba bai bao (08/12/2026).

Ma so mau viet "2015AM 3013" (dau cach thay gach noi); ma dung nam trong hoi_lab_bo_gen.csv.

  python code/gr1_era/build_deck65_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/65_donor_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bốn kiểu hình bất thường là của",
                                    "mẫu đứng ngay bên cạnh"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Ba đợt chốt trước, một lần soát bằng máy từng con số trên tám deck gần nhất, và ba bài báo đọc đối "
        "chiếu với các phát hiện.",
        "Nhóm bộ gen bất thường giờ có tên mẫu cho nghi ngờ, ciprofloxacin có một luật chạy được ở chỗ chấm "
        "được, và dòng gentamicin đứng ở ba serovar.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 8 tháng 12 năm 2026, đêm thứ sáu"])


def ar_test(prs):
    s = blank(prs, "Kiểu hình bất thường trùng kiểu gene mẫu cạnh")
    table(s, [
        ["Mẫu lệch số không quá", "Số trùng", "Kỳ vọng tình cờ", "p", "Chỉ cùng vùng, p"],
        ["1", "3", "0,19", "0,0008", "0,0024"],
        ["2, cửa sổ đã chốt", "4", "0,26", "0,0002", "0,0004"],
        ["5", "5", "0,41", "0,0001", "0,0005"],
    ], top=1.5, first_col=4.8, row_h=0.5)
    body(s, ["Với mỗi bộ gen trong mười sáu bộ kháng mà không mang họ gene nào, em tìm một mẫu cách vài số có "
             "kiểu gene trên bảy thuốc trùng đúng kiểu hình của nó, rồi so với cùng các bộ gen ấy đặt ngẫu "
             "nhiên vào các bộ gen không mang gene của cùng năm.",
             "Hai trong bốn ca là giai thoại em đã khai trước khi chạy, và riêng chúng đã cho p bằng 0,025, nên "
             "phép thử ấy không đếm là mới. Phần đếm được là mười bốn bộ còn lại: trùng 2, kỳ vọng 0,25, p "
             "bằng 0,021."], top=3.75, height=3.0)


def ar_pairs(prs):
    s = blank(prs, "Bốn cặp, một cặp trùng cả bảy MIC")
    table(s, [
        ["Bộ gen bất thường", "Kiểu hình", "Mẫu cạnh", "Cụm", "Cách nhau", "Lệch MIC"],
        ["2015AM 3013", "AMP CHL FIS TET", "2015AM 3012", "98 và 75", "833 gene", "0 bậc ở bảy thuốc"],
        ["2019AM 3554", "cả bảy thuốc", "2019AM 3555", "90 và 105", "729 gene", "1 bậc"],
        ["2016AM 2416", "AMP", "2016AM 2415", "90 và 90", "316 gene", "1 bậc"],
        ["2016AM 2417", "AMP", "2016AM 2415", "90 và 90", "328 gene", "3 bậc"],
    ], top=1.5, first_col=2.6, row_h=0.5)
    body(s, ["Mỗi mẫu cạnh là một bộ gen khớp, mang đúng các gene cho kiểu hình mà bộ gen bất thường báo, và "
             "không mẫu nào cùng chủng: cặp gần nhất cách 316 gene, trong khi cùng chủng là không quá 10.",
             "Mẫu 3013 báo đúng bảy MIC của mẫu 3012 tới từng bậc pha loãng, trong khi bộ gen của chính nó "
             "thuộc một dòng khác. Mã đúng của từng mẫu nằm trong hoi_lab_bo_gen.csv."], top=4.2, height=2.6)


def ar_meaning(prs):
    s = blank(prs, "Mất plasmid không giải thích được bốn ca này")
    table(s, [
        ["Lời giải thích", "Nó dự đoán", "Bốn cặp cho thấy"],
        ["Lẫn với mẫu cạnh, ở bước đo hay bước giải trình tự", "trùng với một mẫu cạnh khác chủng",
         "đúng, cách nhau 316 tới 833 gene"],
        ["Mất plasmid ở chính chủng ấy", "chỉ trùng với mẫu cạnh gần như cùng chủng", "không cặp nào trong 10 gene"],
        ["Kết quả bị dời một hàng", "mẫu cho nhận kết quả nhạy", "không báo nhầm nào ở 5 mẫu cho"],
    ], top=1.45, first_col=4.6, row_h=0.62)
    body(s, ["Một bộ gen thuộc dòng 98 không thể mất plasmid mà ra đúng hồ sơ ACSSuT và đúng các MIC của mẫu "
             "dòng 75 bên cạnh. Điều phép này không tách được là bàn đo với bàn giải trình tự, dù mẫu 3554 "
             "được giải trình tự ngay, nên với nó lời giải thích hồi sinh chủng từ kho không áp dụng.",
             "Mười hai trên mười sáu bộ không có mẫu cạnh trùng trong vòng hai số, nên với phần lớn nhóm, mẫu "
             "cho nếu có thì không phải mẫu kề số trong cohort này."], top=4.2, height=2.7)


def papers(prs):
    s = blank(prs, "Một nghiên cứu NARMS làm lại mọi chủng lệch")
    table(s, [
        ["Nguồn, đọc tối nay", "Điều nó báo"],
        ["McDermott và cộng sự 2016, 640 chủng NARMS",
         "chừng 10 phần trăm số chủng lệch ở lần thử đầu; mọi ca được làm lại; sau đó 20 trên 1.727 kết "
         "quả kháng không giải thích được"],
        ["Neuert và cộng sự 2018, 3.491 chủng ở Anh",
         "một chủng có kiểu gene dự đoán nhạy hoàn toàn mà kiểu hình kháng"],
        ["Bảng thuốc của CDC NARMS",
         "AMP, CHL, FOX, AUG thử tới đúng ngưỡng kháng, sulfisoxazole chỉ tới 256 so với ngưỡng 512"],
    ], top=1.45, first_col=4.8, row_h=0.62)
    body(s, ["Lệch giữa bộ gen và kiểu hình ở lần thử đầu là chuyện thường trong quy trình này, và cách xử lý "
             "là thử lại. Lô 2015 và 2016 đã được thử lại hay chưa chính là câu cần hỏi phòng lab.",
             "Bảng thuốc cũng xác nhận đợt AH: ở đó một ô kháng chỉ có thể đọc ra nồng độ cao nhất."],
         top=4.35, height=2.5)


def as_table(prs):
    s = blank(prs, "Đếm yếu tố quinolone đoán được lớp MIC")
    table(s, [
        ["Số yếu tố: đột biến QRDR cộng gene trên plasmid", "Nhạy", "Trung gian", "Kháng"],
        ["Không có", "1.495", "3", "0"],
        ["Đúng một", "1", "14", "1"],
        ["Từ hai", "0", "0", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Trên 1.514 bộ gen ngoài cohort có MIC ciprofloxacin đo thật và đủ dữ liệu QRDR, luật đếm khớp lớp "
             "MIC ở 1.509 bộ. Một yếu tố nghĩa là trung gian, đúng như McDermott ghi ở 17 trên 18 chủng, và mọi "
             "bộ gen có một đột biến QRDR đều kháng nalidixic acid, 9 trên 9.",
             "Độ nhạy cho mục tiêu không nhạy ra 15 trên 18, dưới ngưỡng 0,90 em chốt, sau khi sửa một phép ghép "
             "khóa em phát hiện hỏng tối nay. Cả ba ca hụt đều kháng nalidixic acid với QRDR kiểu dại, và đợt "
             "AU không thấy đổi nào ở gyrB hay parE: một cơ chế nằm ngoài mọi bảng ta có."], top=3.75, height=3.0)


def as_missing(prs):
    s = blank(prs, "Nhóm kháng chính là nhóm ta đánh rơi")
    table(s, [
        ["Bộ gen ngoài cohort được ghi kháng ciprofloxacin", "Bộ gen"],
        ["Tổng, phần lớn Kentucky ST198 và Infantis ST32", "87"],
        ["Có MIC broth; kết quả lab của chúng là vòng vô khuẩn", "0"],
        ["Có chú giải gene thống nhất", "1"],
        ["Có vị trí gyrA 87 trong bảng QRDR", "0"],
        ["Mang gyrA S83F và parC S80I, hậu nghiệm", "70"],
    ], top=1.45, first_col=8.0, row_h=0.46)
    body(s, ["Nên chính mục tiêu kháng không chấm được. Phần residue còn lại gợi ý luật đếm sẽ gọi phần lớn "
             "nhóm này là kháng, nhưng đó là hậu nghiệm, trên dữ liệu thiếu.",
             "Bản bàn giao đổi từ chưa đánh giá được thành: dùng luật đếm cho mục tiêu không nhạy trên nhãn MIC, "
             "không dùng danh sách nhị phân, không dùng chữ lab ghi, và chú giải lại các bộ gen Kentucky, "
             "Infantis trước khi nói gì về mục tiêu kháng."], top=4.5, height=2.4)


def at_ant(prs):
    s = blank(prs, "Dò hai lượt cứu được dòng ant")
    table(s, [
        ["Mang ant và không họ GEN nào khác, sau lượt một", "Chủng", "Kháng"],
        ["Saintpaul", "24", "22"],
        ["Heidelberg", "8", "7"],
        ["Infantis", "2", "2"],
    ], top=1.5, first_col=7.0, row_h=0.48)
    body(s, ["Đợt J tạo tập đơn của ant trong lúc aph vẫn còn được liệt cho gentamicin. Lượt hai, sau khi bỏ "
             "aph, thấy dòng ấy ở ba serovar và giữ nó cả khi bỏ Saintpaul; bỏ từng serovar khi ấy lấy lại "
             "trọn phần cải thiện, 184 ô sai xuống 164.",
             "Còn hai lời cảnh báo: nội bộ 0 trên 3 bộ gen mang gene kháng, và ant đặt MIC ở ngay ngưỡng trong "
             "khi NARMS hiện ghi 8 còn dự án dùng 16. Thêm blaFOX vào AMP và AUG bớt 3 ô bỏ sót mà không tốn gì, "
             "trên đúng 2 bộ gen."], top=3.65, height=3.1)


def deck_check(prs):
    s = blank(prs, "Soát bằng máy 1.454 con số trên tám deck")
    table(s, [
        ["Mọi con số trên deck 57 tới 64, hai thứ tiếng", "Số lượng"],
        ["Con số đem so với đầu ra của chính các đợt", "1.454"],
        ["Không tìm thấy ở đó, đều đã truy tay", "132"],
        ["Chỗ lệch", "2"],
        ["Phần lỗi đánh máy giả lập mà phép soát bắt được", "54 phần trăm"],
    ], top=1.5, first_col=7.4, row_h=0.48)
    body(s, ["Hai chỗ lệch đều nhỏ: deck 58 ghi dưới 0,0870 trong khi một nửa của 0,1732 là 0,0866, và deck 61 "
             "đếm 4.006 cột bị bỏ trên 4.066 trong khi lại nói 4.073.",
             "Bản đầu em so với mọi con số của mọi đầu ra và không thấy gì sai, mà hóa ra là vì nó không bắt "
             "được gì. Đây là em tự soát deck của mình, không phải đợt kiểm toán đã hết hạn mức."],
         top=4.1, height=2.8)


def tally(prs):
    s = blank(prs, "Mười tám dự đoán, bốn sai, tám không mới")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không mới"],
        ["AR, phép thử mẫu cạnh", "6", "0", "3"],
        ["AS, ciprofloxacin", "6", "2", "4"],
        ["AT, danh mục", "4", "1", "1"],
        ["AU, các ca quinolone hụt", "2", "1", "0"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["AR1 đạt, nhưng hai giai thoại em đã khai đã gần như bảo đảm nó. AS1, AS2, AS4, AS5 phần lớn suy "
             "được từ bảng theo họ gene của đêm qua. AT4 gần như chắc nhờ đúng một ô blaFOX em đã biết.",
             "Cộng sáu đêm: 114 dự đoán, 32 sai; chỉ đếm phép thử thật thì 94 và 31 sai, chừng một phần ba."],
         top=4.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Hỏi phòng lab"], bold=True, spacing=0)
    body(s, ["Mười sáu bộ gen có tên, nay kèm mẫu cho nghi ngờ: các mẫu 3013 và 3012, 3554 và 3555, 2415, 2416 "
             "và 2417 có được đo hay giải trình tự cạnh nhau không, và lô 2015, 2016 đã từng được thử lại chưa."],
         top=1.8, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Bàn giao"], bold=True, spacing=0)
    body(s, ["Bỏ blaHERA khỏi AXO và aph khỏi GEN, thêm ant vào GEN, thêm blaFOX vào AMP và AUG, và thay danh "
             "sách ciprofloxacin bằng luật đếm. Thống nhất ngưỡng gentamicin trước."],
         top=3.65, height=1.2, spacing=8)
    text(s, 0.72, 4.95, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Mục tiêu kháng ciprofloxacin cần chú giải lại các bộ gen Kentucky và Infantis. Mười hai trên mười "
             "sáu bộ gen bất thường không có mẫu cho kề số, và ba ca ciprofloxacin chỉ về một cơ chế ngoài mọi bảng ta có."],
         top=5.4, height=1.5, spacing=8)


ORDER = [title, ar_test, ar_pairs, ar_meaning, papers, as_table, as_missing, at_ant, deck_check, tally,
         conclusion]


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
