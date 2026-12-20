"""Deck 61, tieng Viet: dem thu hai, dot AC toi AG (08/12/2026).

  python code/gr1_era/build_deck61_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/61_closing_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Những chỗ còn lại là phép đo,",
                                    "không phải cơ chế"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Năm đợt nữa. Bốn trên bảy điều treo đóng lại, và một trong số đó đóng vì khoảng cách em không "
        "giải thích được hóa ra là phép so của chính em.",
        "Luật tra gene ra khỏi đêm nay mạnh hơn lúc vào.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026"])


def residual(prs):
    s = blank(prs, "Một phần tư cuối là phép so của em")
    table(s, [
        ["Bỏ sót ở ngưỡng thần, thời kỳ cũ, 7 thuốc", "Bộ gen huấn luyện", "Bỏ sót"],
        ["Chia ngẫu nhiên, đủ cỡ", "khoảng 933", "0,1259"],
        ["Chia ngẫu nhiên, cắt đúng cỡ", "713", "0,1450"],
        ["Huấn luyện khác thời kỳ", "713", "0,1550"],
    ], top=1.55, first_col=6.4, row_h=0.5)
    body(s, ["Deck 60 gọi 0,029 sống qua ngưỡng thần là phần thật và chưa giải thích được. Đợt P vốn đã "
             "có sẵn một nhánh cắt cỡ, dựng ra đúng để làm việc này, mà em lại đem so với nhánh đủ cỡ.",
             "So với nhánh cắt cỡ, khoảng cách còn 0,0099, khoảng từ 0,0034 dưới không tới 0,0242 trên "
             "không, tức có chứa số không. Với L1 thì nó âm 0,0010, tức không còn gì.",
             "Vậy: 75 phần trăm mức phạt là chỗ cắt, 16 phần trăm nữa là cỡ tập huấn luyện, phần còn "
             "lại không đo được. Chạy 100 hạt thì ước lượng dịch 0,005, đúng bằng cỡ thứ đang đo."],
         top=3.75, height=2.9)


def honest(prs):
    s = blank(prs, "Vài chục nhãn hơn cả biết tỉ lệ kháng")
    body(s, ["Ngưỡng thần đọc đáp án. Ngưỡng này thì không: chọn trên một nửa số ô của thời kỳ cũ rồi "
             "đọc trên nửa kia, hai mươi lần mỗi hạt."], top=1.45, height=0.9)
    table(s, [
        ["Bỏ sót, thời kỳ cũ, ngưỡng chọn trên nửa tập kiểm", "L2", "L1"],
        ["Chia ngẫu nhiên, đủ cỡ", "0,1587", "0,1297"],
        ["Chia ngẫu nhiên, cắt đúng cỡ", "0,1742", "0,1357"],
        ["Huấn luyện khác thời kỳ", "0,1895", "0,1323"],
    ], top=2.6, first_col=6.8, row_h=0.5)
    body(s, ["Với L2, mức phạt còn lại là 0,0153. Với L1, nhánh khác thời kỳ còn tốt hơn nhánh cắt cỡ, "
             "tức không còn gì.",
             "Đây là bản rẻ hơn trong hai cách chữa. Cắt ở phân vị theo tỉ lệ kháng địa phương thì cần "
             "số liệu giám sát dịch tễ; cách này chỉ cần vài chục nhãn ở nơi mô hình chạy."],
         top=4.9, height=1.9)


def anatum(prs):
    s = blank(prs, "Một năm lấy mẫu xóa sạch mô hình")
    table(s, [
        ["Anatum, tetracycline, cohort ngoài", "Bộ gen", "Kháng", "Mang gene tet", "Luật bỏ sót"],
        ["Nửa sớm, 2002 tới 2015", "215", "146", "143", "4"],
        ["Nửa muộn, gần hết là 2016", "130", "1", "1", "0"],
    ], top=1.55, first_col=4.6, row_h=0.56)
    body(s, ["Tỉ lệ kháng là 67,9 phần trăm ở nửa sớm và 0,77 phần trăm ở nửa muộn, mà nửa muộn là 128 "
             "bộ gen của riêng năm 2016.",
             "Huấn luyện trên lô ấy thì mô hình học được rằng Anatum nhạy. Nó gọi kháng không bộ gen nào "
             "và bỏ sót cả 146 ô. Luật đọc cùng dữ liệu ấy bỏ sót 4 ô.",
             "Đây là mức nền, giả thuyết em đã chôn ở P5 bằng cách đếm thuốc thay vì đếm ô. Nó cũng là "
             "lý lẽ mạnh nhất của cả dự án cho một luật không huấn luyện."], top=3.5, height=3.0)


def outside(prs):
    s = blank(prs, "Ngoài cohort còn tệ hơn, và toàn là chỗ cắt")
    body(s, ["Bảy serovar ngoài, chia ở trung vị năm của chính nó, năm serovar có ô chấm được. Chia ở "
             "mốc 2016 cố định thì hóa ra chia theo serovar."], top=1.45, height=0.9)
    table(s, [
        ["Bỏ sót, gộp, hai chiều", "Chiều khó", "Chiều dễ"],
        ["Chia ngẫu nhiên trong serovar", "0,0481", "0,0247"],
        ["Khác thời kỳ, ngưỡng 0,5", "0,3508", "0,0899"],
        ["Khác thời kỳ, ngưỡng thần", "0,0438", "0,0180"],
        ["Luật tra gene, không huấn luyện", "0,0311", "0,0135"],
    ], top=2.55, first_col=6.0, row_h=0.47)
    body(s, ["Em đoán mô hình 30 cột họ gene ở đây chịu dưới 0,05 như trong cohort nội bộ. Nó chịu "
             "0,2109, gần gấp đôi mức mà mô hình 4.073 cột chịu ở nội bộ. Mức phạt không phải chuyện số "
             "cột, và cohort của chúng ta là trường hợp nhẹ.",
             "Ngưỡng thần xóa 98 phần trăm ở chiều khó và 100 phần trăm ở chiều dễ. Ngoài cohort, mức "
             "phạt thời kỳ gần như toàn bộ là chỗ cắt."], top=5.0, height=2.0)


def geneset(prs):
    s = blank(prs, "Tập gene G3 mắc đúng bệnh ấy")
    table(s, [
        ["Tập gene G3, 5 thuốc", "AP", "Bỏ sót ở 0,5", "Ngưỡng thần", "Luật"],
        ["Chia ngẫu nhiên, 234 bộ gen giữ lại", "0,9055", "0,1653", "0,1570", "0,1818"],
        ["Huấn luyện thời kỳ mới, kiểm thời kỳ cũ", "0,8777", "0,2454", "0,1599", "0,2230"],
        ["Huấn luyện thời kỳ cũ, kiểm thời kỳ mới", "0,8825", "0,2107", "0,1662", "0,1306"],
    ], top=1.55, first_col=5.2, row_h=0.5)
    body(s, ["Khác GCN, đây là một bộ phân lớp thật: xác suất lên tới 1,0 và F1 từ 0,81 trở lên. Các mô "
             "hình đã công bố của nó chưa bao giờ được chấm trên 234 bộ gen giữ lại, nên đây là lần đầu.",
             "AP tụt 0,0278, ít hơn hồi quy logistic, nên mô hình to hơn không bị đau hơn. Ngưỡng thần "
             "xóa 96,4 phần trăm khoảng cách bỏ sót, so với 75 phần trăm ở hồi quy logistic.",
             "Luật vẫn bỏ sót ít hơn ở cả hai chiều, 60 so với 66 và 44 so với 71, mà luật ở đây còn bị "
             "chấm trên bảng nhãn gộp trung gian vào kháng, tức bảng bất lợi cho nó."],
         top=3.75, height=2.9)


def union(prs):
    s = blank(prs, "Mô hình không giúp nổi luật một ô nào")
    body(s, ["Dự án luôn hỏi mô hình có thay được luật không, chưa bao giờ hỏi nó có cộng thêm được gì "
             "không. Giữ mọi ô luật gọi kháng, rồi thêm k ô điểm cao nhất trong nhóm luật gọi nhạy."],
         top=1.45, height=1.0)
    table(s, [
        ["Thời kỳ cũ, 29 ô luật bỏ sót", "Gọi thêm", "Vớt được", "Báo nhầm"],
        ["Ngân sách bằng số ô luật báo nhầm", "4", "0", "4"],
        ["Gấp năm lần ngân sách ấy", "20", "0", "20"],
        ["Trong 27 ô không mang gene nào", "20", "0", "20"],
    ], top=2.8, first_col=6.4, row_h=0.5)
    body(s, ["Mọi ô gọi thêm đều là báo nhầm. Không một ô bỏ sót nào quay về, ở cả hai ngân sách.",
             "Vậy các ô luật bỏ sót cũng không mang cơ chế nào mà ma trận accessory 4.073 cột nhìn thấy. "
             "Chúng là câu hỏi sinh học, hoặc lỗi kiểu hình, không phải câu hỏi mô hình."],
         top=5.05, height=1.9)


def central(prs):
    s = blank(prs, "Kết luận trung tâm đứng vững với mô hình tốt nhất")
    table(s, [
        ["Cohort nội bộ, huấn luyện khác thời kỳ", "Bỏ sót, thời kỳ cũ", "Bỏ sót, thời kỳ mới"],
        ["Luật tra gene, không huấn luyện gì", "29 ô", "9 ô"],
        ["L1 ở đúng ngân sách gọi kháng của luật", "42 ô", "57 ô"],
        ["L2 ở đúng ngân sách gọi kháng của luật", "67 ô", "81 ô"],
        ["L2 ở ngưỡng 0,5, thứ đang chạy", "109 ô", "84 ô"],
    ], top=1.55, first_col=6.4, row_h=0.48)
    body(s, ["Đợt AB đi tới kết luận này bằng L2, mà L1 hơn L2 ở mọi con số, nên phải làm lại bằng L1.",
             "Ở ngân sách gọi kháng bằng nhau, thứ không cần một nhãn nào, L1 vẫn bỏ sót 42 ô so với 29 "
             "ô của luật, và 57 so với 9. L1 đóng được hai phần ba chỗ thua của L2 và không đóng hết.",
             "Trên 413 ca kháng ở thời kỳ cũ và 508 ở thời kỳ mới. Kết luận đứng, và giờ nó đứng trước "
             "cấu hình tốt nhất đã biết chứ không phải cấu hình đang nằm trong pipeline."],
         top=3.7, height=2.9)


def sulfa(prs):
    s = blank(prs, "Sulfisoxazole là bốn bộ gen trong một serovar")
    table(s, [
        ["Giữ lại một serovar, cohort ngoài", "AP mô hình", "AP luật", "Hiệu"],
        ["Montevideo", "0,9614", "0,8002", "0,1611"],
        ["Infantis", "0,9955", "0,9718", "0,0237"],
        ["Heidelberg", "0,9846", "0,9618", "0,0228"],
        ["Saintpaul", "0,9930", "0,9744", "0,0186"],
        ["Newport", "0,9772", "0,9845", "luật hơn"],
    ], top=1.5, first_col=5.6, row_h=0.44)
    body(s, ["Một ô mang 0,1611 trong khi trung bình sáu ô là 0,0365, tức Montevideo chiếm 73 phần trăm "
             "chỗ hơn duy nhất mà mô hình còn giữ được trong mười thuốc. Gentamicin trước đây cũng chỉ "
             "là Infantis như thế.",
             "Ở đó luật không bỏ sót ô nào và báo nhầm đúng 4 bộ gen mang sul mà kiểu hình nhạy. Mô hình "
             "cho chúng 0,776, 0,776, 0,956 và 0,956 so với 0,897 tới 0,996 của nhóm kháng, và nó tách "
             "được là nhờ đếm số họ kháng thuốc khác chúng mang theo. Vì thế một thang đếm tái lập được "
             "62 phần trăm, và vì thế không có hiệu ứng liều nào: một allele sul đã cho 95,6 phần trăm."],
         top=4.35, height=2.5)


def narrow(prs):
    s = blank(prs, "Một trong hai khuyến nghị của em quá rộng")
    table(s, [
        ["Ở ngân sách gọi kháng bằng nhau", "Ô bỏ sót", "Ô báo nhầm"],
        ["Cohort ngoài, 30 cột họ gene, L2", "60", "83"],
        ["Cohort ngoài, 30 cột họ gene, L1", "79", "102"],
        ["Nội bộ, 4.073 cột accessory, L2", "67", "42"],
        ["Nội bộ, 4.073 cột accessory, L1", "42", "17"],
    ], top=1.55, first_col=6.4, row_h=0.48)
    body(s, ["Em đoán L1 với L2 lệch dưới năm ô trên ma trận họ gene. Chúng lệch 19 ô, và L1 là bên tệ "
             "hơn.",
             "Trên 4.073 cột, L1 giữ 60 cột và bỏ 4.006 cột, đó là chỗ nó có ích. Trên 30 cột thì cột "
             "nào cũng mang một cơ chế, cắt đi là mất thật.",
             "Khuyến nghị đúng bây giờ: L1 ở C bằng 1 cho ma trận accessory, và giữ L2 cho ma trận họ "
             "gene."], top=3.7, height=2.6)


def conclusion(prs):
    s = blank(prs, "Chỗ này để lại gì")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Đã chốt"], bold=True, spacing=0)
    body(s, ["Mức phạt thời kỳ ở tỉ lệ bỏ sót là chỗ cắt cộng cỡ tập huấn luyện, không còn gì đo được, "
             "và điều đó đúng ở một họ mô hình thứ hai và một cohort thứ hai.",
             "Luật tra gene mới là sản phẩm. Nó hơn mọi cấu hình học ở ngân sách bằng nhau, nó không "
             "được thêm gì khi gắn mô hình vào, và một lô mẫu của một năm đủ phá một mô hình thì gần như "
             "không chạm được vào nó.",
             "Hai thay đổi, cả hai đều hẹp: L1 ở C bằng 1, chỉ cho ma trận accessory, và một ngưỡng lấy "
             "từ vài chục nhãn của nơi triển khai thay cho 0,5."], top=1.8, height=2.5, spacing=8)
    text(s, 0.72, 4.45, 11.9, 0.5, ["Còn treo khi dựng deck này, nay đã đóng ở deck 62"],
         bold=True, spacing=0)
    body(s, ["Vì sao ma trận accessory không thấy gì ở 27 ô kháng mà không mang gene nào. Đợt AH: vì "
             "năm đường đọc độc lập đều nói các bộ gen ấy nhạy thuốc. Luật bỏ sót 4 trên 870 ô, không "
             "phải 38 trên 921.",
             "Nửa AP của mức phạt. Đợt AI: nó thật, nhưng nằm gọn ở recall từ 0,9 trở lên; tại recall "
             "0,50 khoảng cách là 0,0004.",
             "Và câu rẻ nhất của dự án, hỏi lần thứ năm: hỏi người giữ cohort về lô 2015 và 2016, và về "
             "128 bộ gen Anatum của năm 2016."], top=4.9, height=2.3, spacing=6)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, 'Đính chính sau kiểm toán đêm thứ năm')
    body(s, ['Mọi con số trên các slide sau đều tái lập được. Những cách đọc dưới đây thì không; chi tiết ở deck 64.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Đính chính'], ['3', 'Cỡ tập huấn luyện là 0,0191 trong 0,0291 trên 10 hạt đã chốt; trên 100 hạt là 0,0138, chừng một nửa'], ['4', 'Chưa từng thử ở vài chục nhãn: ngưỡng chọn trên nửa tập kiểm, chừng 220 bộ gen mỗi thuốc, và với L1 nó thua ngưỡng 0,5'], ['5 và 6', 'Nửa muộn của Anatum là một lô nộp từ Oceania; bỏ lô ấy thì mức phạt ngoài cohort là 0,0850, chiều khó 0,1222, ngang nội bộ'], ['7', 'G3 mất AP ít hơn hồi quy logistic là so hai thiết kế; cùng một thiết kế thì nó mất ít nhất bằng'], ['10', 'Bốn bộ gen Montevideo là hai chủng bị đếm đôi, và 62 phần trăm phụ thuộc việc chấm luật và mô hình bằng hai quy ước phá hòa'], ['11', 'L1 tệ hơn 19 ô là một ô, AMP Infantis; ở ngưỡng 0,5 L1 bỏ sót ít hơn L2 31 ô'], ['12', 'Rút: ngưỡng từ vài chục nhãn, năm đường độc lập, và chỗ tụt AP chỉ ở recall từ 0,9']], top=1.75, first_col=1.5, row_h=0.48)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): ban kiem toan nhom nguong da chay tu dem thu nam, xem deck 73."""
    s = blank(prs, "Đính chính của đêm thứ mười bốn")
    body(s, ["Số slide đếm theo deck như trước khi thêm slide này. Chi tiết ở deck 73."], top=1.2, height=0.5)
    table(s, [["Slide", "Đính chính"],
              ["3 và 7", "75 phần trăm tùy cách khớp chỗ cắt: 48 nếu giữ báo nhầm bằng nhau, 40 nếu đếm tổng lỗi"],
              ["4 và 12", "Tỉ lệ không nhất thiết lấy từ giám sát: EM sau hiệu chỉnh đọc được, sai 0,011"],
              ["4 và 12", "Cắt theo tỉ lệ ấy là một cuộc đổi, chừng hai tới ba báo nhầm cho mỗi ca bắt lại"],
              ["tất cả", "Với L1 đang khuyến nghị, mức phạt ở chiều xuôi thời gian là mất xếp hạng, 0,0650"]],
          top=1.75, first_col=1.5, row_h=0.56)


ORDER = [title, dinh_chinh, residual, honest, anatum, outside, geneset, union, central, sulfa, narrow, conclusion, dinh_chinh_14]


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
