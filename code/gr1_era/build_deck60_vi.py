"""Deck 60, tieng Viet: muc phat thoi ky la chuyen cho cat, khong phai mat tri thuc (08/12/2026).

Thay cho deck 59.

  python code/gr1_era/build_deck60_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/60_threshold_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mức phạt thời kỳ là chuyện chỗ cắt,",
                                    "không phải mô hình mất tri thức"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 58 cho thấy mô hình accessory mất nửa độ nhạy khi đoán ngược về quá khứ. Em thử bốn lời "
        "giải thích và chôn cả bốn, rồi phát hiện một trong số đó em chôn bằng thống kê sai.",
        "Deck này thay cho deck 59, chỗ em dừng ở câu chưa tìm được nguyên nhân.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026"])


def failed(prs):
    s = blank(prs, "Bốn lời giải thích, và một bản án sai")
    table(s, [
        ["Em tưởng chuyện là thế này", "Nó chết ra sao"],
        ["Thời kỳ cho mô hình một mức nền miễn phí", "chỉ 3 trên 7 thuốc chênh tỉ lệ kháng"],
        ["Nó nhớ dòng nào thì kháng", "mô hình chỉ dùng dòng bỏ sót 0,53 so với 0,17"],
        ["Các dấu nó học được phai đi qua thời kỳ", "chúng bền ngang các cột cơ chế"],
        ["Đợt cũ nằm ngoài vùng với tới của đợt mới", "nó nằm gần hơn 26 phần trăm, không xa hơn"],
    ], top=1.6, first_col=5.4, row_h=0.52)
    body(s, ["Bản án đầu tiên sai, và lỗi là của em: em đếm số thuốc. Ba thuốc có chênh là ampicillin, "
             "sulfisoxazole và tetracycline, và chúng chiếm 290 trên 413 ô kháng của thời kỳ cũ, tức 70 "
             "phần trăm.",
             "Đếm thuốc là thống kê sai cho câu hỏi đó, nên giả thuyết mức nền đáng lẽ không bị chôn. Phần "
             "còn lại của deck này là nó quay về."], top=4.3, height=2.2)


def ranking(prs):
    s = blank(prs, "Thứ tự xếp hạng gần như không dịch")
    body(s, ["Nếu mô hình mất tri thức thì thứ tự nó xếp các bộ gen phải vỡ. Không hề."],
         top=1.5, height=0.6)
    table(s, [
        ["Gộp 7 thuốc, kiểm trên thời kỳ cũ", "Chia ngẫu nhiên", "Khác thời kỳ", "Đổi"],
        ["Average precision", "0,9328", "0,8910", "giảm 0,0418"],
        ["Diện tích dưới đường ROC", "0,9743", "0,9566", "giảm 0,0177"],
        ["Bỏ sót, ở ngưỡng 0,5", "0,1477", "0,2639", "tăng 0,1162"],
    ], top=2.3, first_col=5.6, row_h=0.5)
    body(s, ["AP giảm 0,042 và diện tích ROC giảm 0,018, trong khi tỉ lệ bỏ sót ở ngưỡng tăng 0,116. Mô "
             "hình vẫn biết bộ gen nào là bộ gen kháng. Thứ nó mất là chỗ kẻ vạch.",
             "Nhánh ngẫu nhiên xê dịch chừng 0,01 giữa các lần chia phần, nên deck 58 ghi 0,1489 còn deck "
             "này ghi 0,1477 cho cùng một đại lượng."], top=4.3, height=2.0)


def oracle(prs):
    s = blank(prs, "Ba phần tư là chuyện cắt ở đâu")
    body(s, ["Cho một ngưỡng thần chọn trên chính tập kiểm, lấy F1 lớn nhất. Đó không phải một phương pháp, "
             "nó đọc đáp án. Nó là chặn trên cho phần mà chỗ cắt có thể đáng giá."],
         top=1.45, height=1.0)
    table(s, [
        ["Bỏ sót, gộp 7 thuốc, thời kỳ cũ", "Chia ngẫu nhiên", "Khác thời kỳ", "Khoảng cách"],
        ["Ở ngưỡng 0,5", "0,1477", "0,2639", "0,1162"],
        ["Ở ngưỡng thần", "0,1259", "0,1550", "0,0291"],
    ], top=2.7, first_col=5.6, row_h=0.5)
    body(s, ["Khoảng cách tụt từ 0,116 xuống 0,029, tức 75 phần trăm mức phạt thời kỳ là chuyện đặt ngưỡng.",
             "Đính chính sau đợt AC: 0,029 còn lại ở đây cũng không thật. Nó đem mô hình huấn luyện trên "
             "713 bộ gen so với mô hình huấn luyện trên khoảng 933. So với nhánh cắt đúng cỡ thì còn "
             "0,0099 với khoảng chứa số không, và với L1 thì âm 0,0010. Deck 61 có phép đo ấy.",
             "Câu của deck 58, rằng mô hình học một thứ có hình dáng thời kỳ rồi mất nó, em rút lại."],
         top=4.4, height=2.5)


def undercall(prs):
    s = blank(prs, "Nó gọi thiếu ở thời kỳ cũ, chỉ có vậy")
    table(s, [
        ["Huấn luyện khác thời kỳ", "Gọi là kháng", "Kháng thật", "Báo nhầm"],
        ["Kiểm trên 2015 và 2016", "0,1024", "0,1312", "19 ô"],
        ["Kiểm trên 2017 tới 2022", "0,1029", "0,1023", "87 ô"],
    ], top=1.6, first_col=5.0, row_h=0.5)
    body(s, ["Nó gọi kháng ở gần như cùng một tỉ lệ theo cả hai chiều, khoảng 0,103, vì đó là tỉ lệ nó được "
             "huấn luyện. Ở thời kỳ mới thì đúng. Ở thời kỳ cũ, nơi kháng chạy ở 0,131, nó gọi thiếu, và "
             "phần thiếu chính là các ca bỏ sót.",
             "Báo nhầm thì ngược chiều, 19 so với 87, cũng là một sự thật đó nhìn từ phía kia. Một mô hình "
             "mất tri thức thật thì phải sai cả hai chiều cùng lúc.",
             "Luật tra gene không dính chuyện này, vì nó không có ngưỡng học được để mang theo."],
         top=4.0, height=2.6)


def gcn(prs):
    s = blank(prs, "GCN là cùng một bệnh, ở mức tận cùng")
    body(s, ["Chính các tệp dự đoán GCN đã công bố của dự án, 234 bộ gen tập kiểm, chia ngẫu nhiên. Không "
             "phải chạy lại."], top=1.45, height=0.7)
    table(s, [
        ["GCN đã công bố", "Xác suất cao nhất", "Số lần gọi kháng", "Diện tích ROC"],
        ["Ceftriaxone", "0,067", "0 trên 234", "0,669"],
        ["Cefoxitin", "0,152", "0 trên 234", "0,649"],
        ["Chloramphenicol", "0,434", "0 trên 234", "0,848"],
        ["Ampicillin", "0,523", "12 trên 234", "0,789"],
        ["Amoxicillin clavulanic", "0,501", "4 trên 234", "0,835"],
    ], top=2.3, first_col=4.4, row_h=0.46)
    body(s, ["Ở ba thuốc nó không bao giờ vượt 0,5 với bất kỳ bộ gen nào, tức nó là một bộ phân loại hằng, "
             "và F1 bằng không chỉ là phép tính. Chuyện F1 gần không thì ngày 07/12 đã biết. Cái mới là vì "
             "sao: diện tích ROC 0,65 tới 0,85 nói rằng thứ tự nó xếp có thông tin thật, mà chỗ cắt 0,5 vứt đi.",
             "Huấn luyện lại khác thời kỳ, cả hai chiều, nó vẫn làm đúng một việc: gọi kháng 0 lần ở chiều "
             "này và 20 lần ở chiều kia, trên diện tích ROC trung bình 0,73 và 0,71 so với 0,76 đã công bố. "
             "Chia theo thời kỳ lấy của nó 0,03 tới 0,05, cỡ bằng chỗ nó lấy của hồi quy logistic. Nó vốn đã "
             "không dùng được ở ngưỡng cố định."], top=5.2, height=2.1)


def sparse(prs):
    s = blank(prs, "L1 là mô hình tốt hơn, không chỉ cắt khéo hơn")
    table(s, [
        ["Thời kỳ cũ, huấn luyện khác thời kỳ", "L2, đang chạy", "L1, C bằng 1"],
        ["Bỏ sót ở 0,5", "0,2639", "0,1259"],
        ["Bỏ sót ở ngưỡng thần", "0,1550", "0,1017"],
        ["Average precision", "0,8910", "0,9537"],
        ["Báo nhầm", "19 ô", "8 ô"],
        ["Số cột có trọng số khác 0", "4.066", "60"],
    ], top=1.6, first_col=5.6, row_h=0.48)
    body(s, ["L1 hơn L2 ngay cả khi L2 được trao chỗ cắt tốt nhất có thể, 0,126 so với 0,155, và AP của nó "
             "cao hơn 0,063. Nên đây không chỉ là hiệu chỉnh: mô hình thưa thật sự xếp hạng tốt hơn, trên "
             "60 cột thay vì 4.066.",
             "Chia ngẫu nhiên thì nó cũng hơn, 0,1041 so với 0,1477. Một chữ trong mã, không đổi gì khác."],
         top=4.6, height=2.0)


def fixit(prs):
    s = blank(prs, "Chỗ cắt chữa được, nhưng không từ dữ liệu")
    body(s, ["Ngưỡng thần ở trên đọc đáp án, nên nó là chặn trên chứ không phải phương pháp. Em thử hai thứ "
             "không đọc đáp án."], top=1.45, height=0.7)
    table(s, [
        ["Thời kỳ cũ, huấn luyện khác thời kỳ", "Bỏ sót", "Báo nhầm"],
        ["Ngưỡng 0,5, cách đang làm", "0,2639", "19 ô"],
        ["Chỉnh theo tỉ lệ do chính EM ước", "0,2615", "17 ô"],
        ["Chỉnh theo tỉ lệ thật của nơi triển khai", "0,2470", "22 ô"],
        ["Gọi kháng đúng tỉ lệ thật, không chỉnh thang", "0,1453", "60 ô"],
        ["Để đối chiếu, chia ngẫu nhiên ở 0,5", "0,1477", ""],
    ], top=2.3, first_col=6.4, row_h=0.47)
    body(s, ["EM đọc tỉ lệ kháng của nơi triển khai từ chính điểm số. Ước lượng của nó gần sự thật hơn tỉ lệ "
             "tập huấn luyện, và chỉnh theo nó lấy lại 0,002 trên 0,119 có thể lấy. Cho hẳn tỉ lệ thật thì "
             "chỉnh thang cũng chỉ lấy lại 0,017: các bộ gen bị bỏ sót có điểm thấp hẳn dưới 0,5, co giãn "
             "thang không đưa được chúng qua.",
             "Thứ ăn thua lại thô hơn. Bỏ qua thang, gọi kháng đúng chừng ấy phần trăm điểm cao nhất, thì "
             "mức phạt biến mất: 0,1453 so với 0,1477 của chia ngẫu nhiên. Ngưỡng tương ứng là 0,093.",
             "Giá: 41 ô báo nhầm thêm, đổi lấy 49 ca kháng bắt lại, trên 454 bộ gen."], top=5.1, height=2.2)


def still(prs):
    s = blank(prs, "Nó vẫn không hơn được luật tra gene")
    table(s, [
        ["Gộp 7 thuốc", "Bỏ sót, thời kỳ cũ", "Bỏ sót, thời kỳ mới"],
        ["Luật tra gene, không huấn luyện gì", "0,0702", "0,0177"],
        ["L1 accessory, khác thời kỳ", "0,1259", "0,1634"],
        ["L2 accessory, khác thời kỳ", "0,2639", "0,1654"],
    ], top=1.6, first_col=5.6, row_h=0.5)
    body(s, ["Và đây không phải chuyện ngưỡng nói. Cho mô hình đúng bằng ngân sách gọi kháng mà luật dùng, "
             "việc này không cần một nhãn nào, thì nó vẫn thua: 60 ô bỏ sót so với 50 ô ở cohort ngoài, "
             "0,162 so với 0,070 ở thời kỳ cũ.",
             "Thứ ngân sách đó cho thấy là biên độ đã bị thổi bao nhiêu: ở cohort ngoài, chỗ mô hình thua co "
             "từ 76 ô xuống 10 ô, tức 87 phần trăm chưa bao giờ là tri thức.",
             "Còn chênh lệch giữa hai thời kỳ của chính luật là trọn vẹn 20 bộ gen kháng mà trống gene: bỏ "
             "chúng ra thì nó bỏ sót 2 trên 371 ở thời kỳ cũ và 2 trên 499 ở thời kỳ mới."],
         top=4.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã chắc"], bold=True, spacing=0)
    body(s, ["Mức phạt thời kỳ là ba phần tư chuyện ngưỡng. Thứ tự xếp hạng sống qua ranh giới thời kỳ gần "
             "như nguyên vẹn, AP chỉ giảm 0,042, và mô hình chỉ đơn giản mang theo mức nền nó được huấn luyện.",
             "Hai việc phải đổi, đều nhỏ: chuyển mô hình accessory từ L2 sang L1 ở C bằng 1, và thôi báo các "
             "mô hình này ở một ngưỡng 0,5 cố định. F1 bằng không của GCN ở ba thuốc là tạo tác của ngưỡng, "
             "nằm trên một diện tích ROC 0,65 tới 0,85."], top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Không còn gì ở một phần tư cuối: đợt AC truy ra 0,0191 trong 0,029 ấy là cỡ tập huấn "
             "luyện, phần còn lại không đo được. Xem deck 61.",
             "Một cách biết tỉ lệ kháng của nơi triển khai mà không cần ai nói cho. EM đọc nó từ điểm số và "
             "chưa đủ tốt, nên tạm thời con số đó phải lấy từ giám sát dịch tễ.",
             "Và câu hỏi rẻ nhất của cả dự án, hỏi sang đợt thứ tư liên tiếp: hỏi người giữ cohort xem năm "
             "2015 và 2016 đã xảy ra chuyện gì."], top=4.7, height=2.2, spacing=10)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, 'Đính chính sau kiểm toán đêm thứ năm')
    body(s, ['Mọi con số trên các slide sau đều tái lập được. Những cách đọc dưới đây thì không; chi tiết ở deck 64.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Đính chính'], ['10', 'Luật được chấm bằng danh mục dò trên cả cohort trong khi mô hình bỏ từng serovar; danh mục công bằng thì luật bỏ sót 72, mô hình 82, và 81,5 phần trăm chỗ thua là chỗ cắt'], ['11', 'Cỡ tập huấn luyện giải thích chừng một nửa của một phần tư cuối trên 100 hạt, không phải hai phần ba'], ['mọi slide', 'Các đợt W, Y, Z, AA đứng sau deck này chưa được kiểm toán; số của chúng chỉ có phép kiểm của em']], top=1.75, first_col=1.5, row_h=0.5)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): ban kiem toan nhom nguong da chay tu dem thu nam, xem deck 73."""
    s = blank(prs, "Đính chính của đêm thứ mười bốn")
    body(s, ["Số slide đếm theo deck như trước khi thêm slide này. Chi tiết ở deck 73."], top=1.2, height=0.5)
    table(s, [["Slide", "Đính chính"],
              ["2", "Các đợt W tới AA thật ra đã được kiểm toán; kết quả nằm đó không ai đọc tới đêm thứ mười bốn"],
              ["3", "Đứng ở 2.000 trên 2.000 lần rút, nhưng đo theo hiệu thì ô kháng cũ mất gần gấp đôi"],
              ["5 và 11", "75 phần trăm thành 77 nếu khớp ngân sách, 48 nếu giữ báo nhầm bằng nhau, 40 nếu đếm tổng lỗi"],
              ["8", "L1 hơn ở AP và báo nhầm; riêng bỏ sót thì nằm trong nhiễu"],
              ["9", "Chưa hết: nhánh ngẫu nhiên vẫn ở 0,5; cùng cắt theo tỉ lệ thật thì còn 0,0295"],
              ["9 và 11", "Tỉ lệ ước được: EM sau hiệu chỉnh sai 0,011, nhưng thêm báo nhầm ở nơi tỉ lệ giảm"]],
          top=1.75, first_col=1.5, row_h=0.56)


ORDER = [title, dinh_chinh, failed, ranking, oracle, undercall, gcn, sparse, fixit, still, conclusion, dinh_chinh_14]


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
