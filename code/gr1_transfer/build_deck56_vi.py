"""Deck 56 ban tieng Viet."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/56_catalog_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Chỗ duy nhất mô hình thắng",
                                    "là một lỗi trong catalog"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Saintpaul cuối cùng cũng có nhãn, nên phép so chuyển serovar làm lại được trên tám serovar. "
        "Mô hình hơn luật tra gene ở đúng một thuốc, và chỗ đó hoá ra có nguyên nhân.",
        "Dự đoán viết trước mỗi lượt chạy. Không tải gì, không huấn luyện lại.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 7 tháng 12 năm 2026"])


def setup(prs):
    s = blank(prs, "Nhãn mở rộng cho phép làm lại gì")
    table(s, [
        ["Giữ lại một serovar", "Với nhãn ngày 29 tháng 11", "Với nhãn mở rộng"],
        ["Ô đủ lực", "21", "32"],
        ["Serovar đánh giá được", "6", "8"],
        ["Saintpaul", "không có nhãn nào", "4 thuốc"],
        ["Luật bỏ sót", "0,023", "0,020"],
        ["Mô hình bỏ sót", "0,081", "0,041"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["Cùng giao thức ngày 18 tháng 11, không sửa: hồi quy logistic trên họ gene thống nhất, mỗi ô ít "
             "nhất mười ca kháng và mười ca nhạy.",
             "Luật vẫn bỏ sót bằng một nửa mô hình, ở mọi thuốc. Đây là lần thứ ba kết luận đó lặp lại, nhưng "
             "là lần đầu có Saintpaul trong tập đánh giá."], top=4.8, height=1.8)


def axo(prs):
    s = blank(prs, "Mô hình chỉ hơn luật ở đúng một thuốc")
    table(s, [
        ["Average precision", "Ô", "Mô hình hơn", "Luật hơn", "Khoảng tin cậy"],
        ["AXO", "5", "0,0996", "", "0,0069 tới 0,2004"],
        ["CHL", "2", "0,0374", "", "0,0000 tới 0,0747"],
        ["FIS", "6", "0,0368", "", "0,0023 tới 0,0930"],
        ["TET", "8", "", "0,0041", "chứa 0"],
        ["FOX", "4", "", "0,0159", "0,0030 tới 0,0357"],
        ["AMP", "7", "", "0,0199", "0,0006 tới 0,0456"],
    ], top=1.6, first_col=3.2, row_h=0.45)
    body(s, ["Gộp cả 32 ô, mô hình hơn 0,0175 nhưng khoảng tin cậy chứa 0, tức không phân định. AXO là thuốc "
             "duy nhất mô hình thắng rõ.",
             "Đó cũng là thuốc duy nhất luật có 25 ô báo nhầm. Mọi thuốc khác chỉ 4 tới 10.",
             "Số nằm ở cột mô hình nghĩa là mô hình xếp hạng tốt hơn ở thuốc đó."], top=4.9, height=2.0)


def hera(prs):
    s = blank(prs, "Nguyên nhân: blaHERA bị xếp nhầm thuốc")
    body(s, ["17 bộ gen ngoài mang blaHERA và không mang beta lactamase nào khác. Kết quả đo của chúng:"],
         top=1.5, height=0.6)
    table(s, [
        ["Bộ gen chỉ mang blaHERA", "AMP", "AXO", "FOX"],
        ["Có nhãn đo thật", "17", "17", "17"],
        ["Kháng", "17", "0", "0"],
    ], top=2.3, first_col=5.0, row_h=0.45)
    body(s, ["Vậy blaHERA gây kháng ampicillin chứ không gây kháng cephalosporin, nhưng catalog của dự án liệt "
             "kê nó là họ gây kháng ceftriaxone. Luật gọi 17 bộ gen đó là kháng AXO, phòng thí nghiệm nói không.",
             "Bỏ nó khỏi danh sách của AXO và giữ ở AMP, đó là cách sửa đúng về dược lý.",
             "Em không sửa canon.py. Nó là đường chạy của mọi con số đã công bố, nên phép sửa được đo ở đây rồi "
             "bàn giao."], top=4.0, height=2.4)


def fixed(prs):
    s = blank(prs, "Sửa catalog thì phần thắng biến mất")
    table(s, [
        ["Average precision, mô hình so với luật", "Catalog gốc", "Bỏ blaHERA khỏi AXO"],
        ["AXO, 5 ô", "mô hình hơn 0,1009, khoảng 0,0057 tới 0,2119", "chứa 0, luật hơn 0,0039"],
        ["Cả 32 ô", "mô hình hơn 0,0175, chứa 0", "chứa 0, mô hình hơn 0,0008"],
        ["Ô báo nhầm AXO của luật", "25", "2"],
    ], top=1.6, first_col=4.6, row_h=0.55)
    body(s, ["Với catalog đúng, mô hình và luật không phân định được về xếp hạng ở bất cứ đâu, và luật vẫn bỏ "
             "sót bằng một nửa.",
             "Cách đọc trung thực: trên dữ liệu này, thứ mô hình học mua được so với một bảng tra gene chính là "
             "các lỗi của catalog. Nó có giá trị, nhưng không phải sinh học, và chăm catalog thì rẻ hơn.",
             "Một thuốc, một họ gene, một cohort. Em không nói catalog nói chung là sai."], top=4.0, height=2.4)


def narms(prs):
    s = blank(prs, "Cột dự đoán của NARMS chính là luật tra gene")
    body(s, ["Bảng mẫu đi kèm bài báo có cột tên là Predictive Resistance Pattern. Dự án vẫn coi nó là ý kiến "
             "độc lập thứ hai. Nó không phải."], top=1.5, height=1.0)
    table(s, [
        ["Trùng với luật tra gene của em, 1.167 bộ gen", "Số ô lệch"],
        ["AMP, AXO, CHL, FIS, FOX, TET, STR", "0"],
        ["GEN, COT", "mỗi thuốc 2 ô, một allele hiếm"],
        ["AUG, so với riêng blaCMY", "1"],
    ], top=2.7, first_col=6.0, row_h=0.5)
    body(s, ["Vậy mọi phép so trong dự án giữa luật tra catalog và dự đoán chính thức của NARMS là so một thứ "
             "với chính nó. Deck 53 slide 9 và bản tóm tắt ngày 29 tháng 11 đều có phép so đó.",
             "76 ô lệch trên 11.670 ô."], top=4.8, height=1.8)


def aug(prs):
    s = blank(prs, "Và cột đó đã biết sẵn về mức trung gian")
    table(s, [
        ["Dự đoán AUG của NARMS so với gene bộ gen mang", "Số bộ gen"],
        ["Trùng với có mang blaCMY", "1.166 trên 1.167"],
        ["Bộ gen chỉ mang blaCARB, bị gọi là không kháng", "73"],
        ["Ca AUG trung gian, tất cả bị gọi là không kháng", "68"],
    ], top=1.6, first_col=6.4, row_h=0.5)
    body(s, ["Deck 54 trình bày việc blaCARB cho mức trung gian như một phát hiện mới. Con số đúng và độ chính "
             "xác ba mức 0,988 là mới, nhưng bản thân quy tắc đã nằm trong bảng nguồn từ ngày đầu, ở một cột "
             "không ai đọc.",
             "Thứ deck 54 thêm được thật sự: phép đo, và việc bắt ra hai nhánh code đọc nhãn khác nhau. Không "
             "phải quy tắc."], top=4.0, height=2.2)


def era(prs):
    s = blank(prs, "Một đường rò rỉ chưa ai đo")
    table(s, [
        ["Đoán phân lập năm 2015 hoặc 2016 từ 4.073 cột accessory", "AUC"],
        ["Chia ngẫu nhiên 5 phần", "0,959"],
        ["Giữ trọn dòng ra ngoài", "0,930"],
    ], top=1.6, first_col=7.4, row_h=0.5)
    body(s, ["Thời kỳ đọc được gần như hoàn hảo từ nội dung gene, và vẫn đọc được khi giữ trọn dòng, nên nó "
             "không chỉ là cấu trúc quần thể.",
             "Điều đó quan trọng vì thời kỳ gắn với chất lượng nhãn: đợt 2015 và 2016 chứa 18 trong 20 bộ gen "
             "kháng mà không có gene nào giải thích.",
             "Vậy mọi phép chia ngẫu nhiên đều cho mô hình biết bộ gen thuộc thời kỳ nào. Điều đó có làm đổi con "
             "số đã công bố nào không thì chưa đo, và đó là việc tiếp theo."], top=3.3, height=2.6)


def streptomycin(prs):
    s = blank(prs, "Streptomycin, sau khi bỏ các năm không đo")
    table(s, [
        ["Cohort nội bộ, 153 ca kháng", "Bộ gen", "Bỏ sót", "Báo nhầm", "F1"],
        ["Luật, cả tám năm, như deck 53", "1.167", "29", "38", "0,787"],
        ["Mô hình học, cả tám năm, như deck 53", "1.167", "58", "28", "0,688"],
        ["Luật, chỉ 2015 tới 2019", "872", "29", "7", "0,873"],
        ["Mô hình học, chỉ 2015 tới 2019", "872", "32", "6", "0,864"],
    ], top=1.6, first_col=4.8, row_h=0.5)
    body(s, ["Deck 53 báo mô hình học bỏ sót 61 ca. Trên các năm thật sự có kết quả, nó bỏ sót 32. Ba năm không "
             "đo bị tính thành nhạy.",
             "Kết luận không đổi: mô hình vẫn không hơn luật, 32 ca so với 29.",
             "Đây là sửa mẫu số, không phải sửa phát hiện."], top=4.1, height=2.2)


def conclusion(prs):
    s = blank(prs, "Chốt lại")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã rõ"], bold=True, spacing=0)
    body(s, ["Trên nhãn đo sạch và catalog đã sửa, mô hình học và luật tra gene không phân định được về xếp "
             "hạng, còn luật thì bỏ sót bằng một nửa.",
             "Cột dự đoán chính thức của NARMS chính là luật tra gene của dự án, nên vài phép so trong dự án là "
             "so một thứ với chính nó.",
             "Saintpaul, lần đầu có nhãn, là một serovar bình thường, và thêm nó vào tập huấn luyện mua được "
             "khoảng 0,006 average precision."], top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Tiếp theo"], bold=True, spacing=0)
    body(s, ["Bàn giao hai phép sửa catalog cho người giữ canon.py: blaHERA không gây kháng ceftriaxone, và họ "
             "aac(6')II có gây kháng gentamicin.",
             "Đo xem đường rò rỉ thời kỳ có đáng kể không, bằng cách chia theo thời kỳ thay vì chia ngẫu nhiên.",
             "Và vẫn là câu hỏi rẻ nhất: hỏi người giữ cohort về đợt 2015 và 2016."], top=4.7, height=2.0, spacing=10)


ORDER = [title, setup, axo, hera, fixed, narms, aug, era, streptomycin, conclusion]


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
