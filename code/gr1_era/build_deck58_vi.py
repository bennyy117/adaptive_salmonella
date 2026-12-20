"""Deck 58, tieng Viet: chia theo thoi ky thay vi chia ngau nhien (08/12/2026).

  python code/gr1_era/build_deck58_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/58_era_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Cách chia ngẫu nhiên của ta là lạc quan,",
                                    "ở một chỗ và với một mô hình"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Thời kỳ phân lập đọc được từ nội dung gene với AUC 0,959, nên mọi phép chia ngẫu nhiên đều "
        "đang nói cho mô hình biết bộ gen thuộc đợt nào. Em đo xem việc đó đáng giá bao nhiêu.",
        "Tám dự đoán viết trước, và bốn trong số đó sai.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026"])


def setup(prs):
    s = blank(prs, "Bốn cách chọn tập huấn luyện")
    body(s, ["1.167 bộ gen Typhimurium, 454 phân lập năm 2015 hoặc 2016 và 713 từ 2017 trở đi. Em chấm cả "
             "bốn nhánh trên cùng một thời kỳ giữ lại, nên tập kiểm không hề đổi."], top=1.5, height=0.9)
    table(s, [
        ["Nhánh", "Huấn luyện trên gì"],
        ["Ngẫu nhiên", "CV 5 phần trên cả 1.167, nên tập huấn luyện có cùng thời kỳ"],
        ["Ngẫu nhiên cắt cỡ", "y hệt, nhưng cắt xuống đúng cỡ của thời kỳ kia"],
        ["Khác thời kỳ", "chỉ thời kỳ kia"],
        ["Luật tra gene", "không huấn luyện gì"],
    ], top=2.6, first_col=3.4, row_h=0.5)
    body(s, ["Nhánh ngẫu nhiên là cách mọi con số nội bộ của dự án được tạo ra.",
             "Có nhánh cắt cỡ vì thời kỳ cũ chỉ có 454 bộ gen, nên một phần thiệt hại chỉ là do ít dữ liệu, "
             "và em muốn tách phần đó ra.",
             "Luật không huấn luyện gì, nên nó đo độ khó thật của tập kiểm."], top=5.1, height=2.0)


def main(prs):
    s = blank(prs, "Một ô trong bốn gãy, và gãy nặng")
    table(s, [
        ["Bỏ sót, gộp 7 thuốc, 10 lần chia phần", "Kiểm trên 2015 và 2016", "Kiểm trên 2017 tới 2022"],
        ["Accessory, 4.073 cột, ngẫu nhiên", "0,1489", "0,1596"],
        ["Accessory, khác thời kỳ", "0,2639", "0,1654"],
        ["Họ gene, 30 cột, ngẫu nhiên", "0,0809", "0,0392"],
        ["Họ gene, khác thời kỳ", "0,0944", "0,0630"],
        ["Luật tra gene, không huấn luyện gì", "0,0702", "0,0177"],
    ], top=1.6, first_col=5.6, row_h=0.47)
    body(s, ["Cùng bộ gen, cùng nhãn, cùng tập kiểm. Trong bốn ô có học chỉ một ô dịch nhiều: mô hình 4.073 "
             "cột khi phải đoán ngược về thời kỳ cũ, từ bỏ sót 0,149 lên 0,264.",
             "Nhánh cắt cỡ dừng ở 0,1792 và 0,2008, nên ít dữ liệu giải thích được một phần chứ không giải "
             "thích được hình dáng. Luật có mặt trong bảng vì nó không huấn luyện, và nó là dòng tốt nhất."],
         top=4.6, height=2.2)


def stability(prs):
    s = blank(prs, "Bao nhiêu trong đó chỉ là cách chia phần")
    body(s, ["Nhánh khác thời kỳ không có gì ngẫu nhiên, nó huấn luyện trên trọn một thời kỳ. Nên mọi dao "
             "động đều đến từ cách các phần rơi. Em chạy lại nhánh kia mười lần."], top=1.45, height=0.9)
    table(s, [
        ["Số ca bỏ sót thêm so với nhánh ngẫu nhiên", "Gộp", "Qua 10 lần chia"],
        ["Accessory, đoán ngược về thời kỳ cũ", "0,1150", "0,0969 tới 0,1259"],
        ["Accessory, đoán xuôi tới thời kỳ mới", "0,0057", "cắt qua 0"],
        ["Họ gene, đoán ngược về thời kỳ cũ", "0,0136", "0,0121 tới 0,0145"],
        ["Họ gene, đoán xuôi tới thời kỳ mới", "0,0238", "0,0217 tới 0,0276"],
    ], top=2.5, first_col=6.0, row_h=0.5)
    body(s, ["Em tự sửa: lần đầu em báo khoảng cách này là 0,1732, đó là trung bình không trọng số của bảy "
             "tỉ lệ theo thuốc từ một lần chia, đặt ngay cạnh một bảng đếm ô gộp. Hai thống kê khác nhau, bị "
             "trộn. Gộp theo ca kháng thì là 0,115, không trọng số thì là 0,161.",
             "Đoán xuôi tới thời kỳ mới thì khoảng cách cắt qua 0, tức chiều đó không bị phạt gì, với cả hai "
             "mô hình."], top=5.15, height=2.0)


def lookup(prs):
    s = blank(prs, "Luật không huấn luyện gì mà vẫn hơn")
    table(s, [
        ["F1, gộp 7 thuốc", "2015 và 2016", "2017 tới 2022"],
        ["Luật tra gene, danh mục đã sửa", "0,9588", "0,9842"],
        ["Họ gene, khác thời kỳ", "0,9433", "0,9597"],
        ["Accessory, khác thời kỳ", "0,8261", "0,8322"],
    ], top=1.6, first_col=5.6, row_h=0.5)
    body(s, ["Em tự sửa: lần đầu em đặt hai con số đếm cạnh nhau rồi đọc chúng như thể thời kỳ cũ không khó "
             "hơn. Nó có khó hơn. 29 trên 413 là 0,0702 còn 9 trên 508 là 0,0177, tức luật bỏ sót gấp bốn lần.",
             "Phần còn đúng là phát biểu hẹp hơn, mỗi lần một tập kiểm. Trên thời kỳ cũ, luật bỏ sót 0,0702, "
             "mô hình bỏ sót 0,1489 khi chia ngẫu nhiên và 0,2639 khi vượt thời kỳ. Luật không huấn luyện, "
             "nên bước cuối đó là của mô hình."], top=4.0, height=2.4)


def not_twenty(prs):
    s = blank(prs, "Không phải do hai mươi bộ gen lạ")
    body(s, ["18 trong 20 bộ gen kháng mà trống gene nằm ở đợt 2015 và 2016, nên phỏng đoán hiển nhiên là "
             "chúng giải thích tất cả. Không phải."], top=1.5, height=0.9)
    table(s, [
        ["Khoảng cách về thời kỳ cũ, trung bình theo thuốc, một lần chia", "Giá trị"],
        ["Cả 1.167 bộ gen", "0,1732"],
        ["Bỏ hẳn 20 bộ gen đó", "0,1411"],
        ["Phải tụt xuống đâu thì kết luận mới đổi", "dưới 0,0870"],
    ], top=2.6, first_col=7.4, row_h=0.5)
    body(s, ["Bỏ mọi bộ gen mà ta vốn đã nghi ngờ nhãn thì khoảng cách vẫn cao hơn một nửa rất nhiều, nên "
             "chúng không phải thứ mô hình đang đọc.",
             "Chú thích thật thà: một lần chia phần làm khoảng cách này xê dịch chừng 0,05, nên chênh lệch "
             "giữa 0,1732 và 0,1411 là thứ em không phân giải được. Chỉ kết luận còn đứng, con số 18 phần "
             "trăm thì không."], top=4.9, height=1.9)


def labels(prs):
    s = blank(prs, "Với luật thì đúng là hai mươi bộ gen đó")
    body(s, ["Nếu thời kỳ cũ khó hơn thì khó hơn vì cái gì. Em bỏ 20 bộ gen kháng mà trống gene, 18 trong "
             "số đó ở đợt cũ, rồi chấm lại chính luật đó."], top=1.45, height=0.9)
    table(s, [
        ["Luật tra gene bỏ sót", "2015 và 2016", "2017 tới 2022", "Tỉ số"],
        ["Cả 1.167 bộ gen", "0,0702, 29 trên 413", "0,0177, 9 trên 508", "4,0"],
        ["Đã bỏ 20 bộ gen đó", "0,0054, 2 trên 371", "0,0040, 2 trên 499", "1,4"],
    ], top=2.5, first_col=5.0, row_h=0.5)
    body(s, ["Với một luật đọc cơ chế, hai mươi bộ gen đó là toàn bộ chênh lệch giữa hai thời kỳ. Bỏ chúng "
             "ra thì hai thời kỳ bằng nhau, mỗi bên bỏ sót hai ô.",
             "Với mô hình accessory thì chúng chỉ là 18,5 phần trăm khoảng cách. Nên phần do nhãn thì đã "
             "biết, đã gọi tên và nhỏ, còn phần còn lại là của mô hình."], top=4.4, height=2.0)


def who(prs):
    s = blank(prs, "Nó đánh rơi cả những ca có gene bày ra")
    body(s, ["Em lấy đúng 109 ô mà mô hình accessory bỏ sót ở thời kỳ cũ rồi hỏi luật tra gene nghĩ gì. Phần "
             "này em chạy sau khi đã thấy các bảng trước, không phải trước."], top=1.5, height=1.0)
    table(s, [
        ["Trong 413 ô kháng của thời kỳ cũ", "Ô"],
        ["Mô hình accessory vượt thời kỳ bỏ sót", "109"],
        ["Trong đó, luật tra gene gọi đúng là kháng", "80"],
        ["Không mang một họ gene nào, không ai bắt được", "26"],
        ["Cùng mô hình, cùng tập kiểm, chia ngẫu nhiên", "61"],
    ], top=2.8, first_col=7.4, row_h=0.48)
    body(s, ["Ba phần tư số ca nó đánh rơi là bộ gen có cơ chế viết sẵn trên mình, và điểm của nó ở các ca "
             "đó có trung vị 0,047, tức nó không lưỡng lự mà sai hẳn.",
             "Nó không học rằng mang gene thì kháng. Nó học một thứ có hình dáng thời kỳ, và khi đổi thời kỳ "
             "thì thứ đó mất, kéo theo cả những ca hiển nhiên."], top=5.2, height=1.9)


def lineage(prs):
    s = blank(prs, "Em tưởng nó nhớ dòng. Không phải")
    body(s, ["Nội dung accessory gần như là chữ ký của dòng, nên phỏng đoán tự nhiên là mô hình chỉ tra xem "
             "họ hàng của bộ gen có kháng không. Em viết điều đó ra rồi kiểm."], top=1.45, height=1.0)
    table(s, [
        ["Bỏ sót, gộp 7 thuốc, chia ngẫu nhiên", "Thời kỳ cũ", "Thời kỳ mới"],
        ["Accessory, 4.073 cột", "0,1477", "0,1634"],
        ["Chỉ danh tính dòng, 150 cụm", "0,4431", "0,4961"],
        ["Chỉ danh tính dòng, 300 cụm", "0,5036", "0,5197"],
    ], top=2.6, first_col=6.0, row_h=0.5)
    body(s, ["Mô hình chỉ biết bộ gen thuộc dòng nào thì bỏ sót hơn một nửa số ca kháng ngay cả khi chia "
             "ngẫu nhiên, nên mô hình lớn rõ ràng đang dùng thông tin bên trong dòng, và chính thứ đó mới "
             "không qua được ranh giới.",
             "Em cũng đoán các dòng mang kháng sẽ thay đổi giữa hai thời kỳ. Chỉ 12,8 phần trăm bộ gen kháng "
             "thời kỳ cũ nằm ở cụm không có ca kháng nào ở thời kỳ mới."], top=4.6, height=2.2)


def wrong(prs):
    s = blank(prs, "Bốn chỗ em đoán sai")
    table(s, [
        ["Viết trước", "Thực tế"],
        ["Bốn trên bảy thuốc chênh tỉ lệ kháng giữa hai thời kỳ", "ba thuốc"],
        ["Mô hình chỉ dùng dòng ngang mô hình lớn khi chia ngẫu nhiên", "0,53 so với 0,17"],
        ["Mô hình chỉ dùng dòng gãy ít nhất bằng, khi vượt thời kỳ", "nó tốt lên"],
        ["Một phần tư dòng kháng cũ biến mất ở thời kỳ mới", "0,128, và 0,296 ở 300 cụm"],
    ], top=1.6, first_col=6.6, row_h=0.52)
    body(s, ["Chuyện mức nền chỉ phủ được ampicillin, sulfisoxazole và tetracycline, ba thuốc đi cùng nhau "
             "trên plasmid cổ điển, và không phủ được gì thêm. Chuyện nhớ dòng thì chết hẳn.",
             "Nên em chỉ ra được mức phạt là thật, nó nằm ở đâu và lớn chừng nào, mà vẫn không nói được mô "
             "hình đang đọc gì ở đợt cũ. Loại được hai lời giải thích, chưa có lời nào đứng."],
         top=4.6, height=2.2)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã chắc"], bold=True, spacing=0)
    body(s, ["Con số nội bộ trên đặc trưng accessory với cách chia ngẫu nhiên là lạc quan khi tập kiểm là "
             "thời kỳ 2015 và 2016: bỏ sót 0,149 ca kháng thành 0,264, ổn định qua mười lần chia phần.",
             "Chiều ngược lại thì không bị phạt gì, và trên 30 cột họ gene mức phạt dưới 0,024 ở cả hai "
             "chiều. Luật tra gene không dịch chút nào và hơn mọi nhánh học ở cả hai thời kỳ.",
             "Việc chia theo thời gian làm hỏng kết quả thì không mới, sổ tay 04 đã có trên cohort khác. Cái "
             "mới là thiệt hại nằm gọn ở một góc, tỉ lệ với số chiều, và không thể đụng tới luật, vì luật không "
             "có gì để mất."],
         top=1.9, height=2.6, spacing=10)
    text(s, 0.72, 4.6, 11.9, 0.5, ["Tiếp theo"], bold=True, spacing=0)
    body(s, ["Chạy lại GCN và tập gene G3 dưới cách chia theo thời kỳ, vì cả hai mới chỉ được chấm trên phần "
             "chia ngẫu nhiên và cả hai sống trong đúng không gian đã gãy.",
             "Tiếp tục tìm xem mô hình accessory đọc được gì ở đợt cũ, khi cả mức nền lẫn nhớ dòng đều đã "
             "bị loại.",
             "Và vẫn là câu hỏi rẻ nhất: hỏi người giữ cohort về đợt 2015 và 2016."], top=5.1, height=2.0,
         spacing=10)


ORDER = [title, setup, main, stability, lookup, not_twenty, labels, who, lineage, wrong, conclusion]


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
