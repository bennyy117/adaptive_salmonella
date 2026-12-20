"""Deck 84, tieng Viet: dem thu hai muoi tu, dot DO toi DT (11/12/2026).

  python code/gr1_era/build_deck84_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/84_same_genome_other_label_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Chỗ bảng tra còn sai", "là chỗ nhãn không lặp lại được"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.0, 11.9, 2.3, [
        "Hai bộ gen cùng serovar và mang đúng cùng tập allele kháng thuốc lệch nhãn chừng một phần trăm số cặp, gấp ba sàn kỹ "
        "thuật. Trong nhóm thật sự có mang gene thì con số ấy là 0,0036, tức đúng bằng sàn. Toàn bộ chỗ lệch nằm ở nhóm không "
        "mang gene nào.",
        "Và đó đúng là chỗ bảng tra hỏng: 81 phần trăm ca nó bỏ sót có một bộ gen giống hệt mang nhãn khác. Bỏ những ô ấy ra thì "
        "luật bỏ sót 2 trên 859 ca kháng nội bộ, thay vì 38 trên 921.",
        "Tăng độ phân giải lên mức allele không đổi được gì. Ở nhóm luật bỏ sót, 42 cột allele còn kém 30 cột họ gene, và vẫn bắt "
        "được 0 trên 41.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["11/12/2026, đêm thứ hai mươi tư"])


def do_slide(prs):
    s = blank(prs, "Cùng kiểu gen, khác nhãn, chừng một phần trăm")
    table(s, [
        ["Cặp cùng serovar và cùng đúng tập allele", "Mọi bộ gen", "Chỉ bộ gen có mang gene"],
        ["Cohort ngoài", "0,00987", "0,00357"],
        ["Cohort nội bộ", "0,01021", "0,00354"],
        ["Sàn kỹ thuật, đợt AZ", "0,0033", ""],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Đợt AZ đo sàn 0,0033 từ 131 BioSample có hai khóa và cùng một bản lắp ráp. Sàn ấy chỉ thấy được chỗ lệch sinh ra "
             "sau khi lấy mẫu. Ghép mọi bộ gen với mọi bộ gen khác cùng serovar và cùng đúng tập allele thì ra chừng một phần "
             "trăm, gấp ba. DO1 và DO2 đạt.",
             "DO3 trượt, và trượt một cách có ích. Em đoán bỏ nhóm không mang gene ra thì tỉ lệ sẽ tăng; nó giảm xuống 0,0036, "
             "tức đúng sàn kỹ thuật. Trong nhóm có mang gene kháng, kiểu gen giống hệt thì nhãn giống hệt. Toàn bộ phần dôi nằm "
             "ở nhóm không mang gì."], top=4.0, height=2.6)


def dp_slide(prs):
    s = blank(prs, "Luật hỏng đúng ở chỗ ấy")
    table(s, [
        ["Cohort ngoài, bảy thuốc", "Bỏ sót có sinh đôi lệch", "Bỏ sót không có", "Tỉ số chênh"],
        ["Mọi bộ gen", "44", "10", "16,1"],
        ["Chỉ bộ gen có mang gene", "19", "10", "28,6"],
        ["Tỉ lệ lệch nền của nhóm ấy", "", "", "0,0036"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["Cả bốn dự đoán của đợt DP đạt. Em phải tự ghi một hạn chế trong thiết kế của mình: với nhóm không mang gene, chuyện "
             "có sinh đôi lệch nhãn gần như là cách nói khác của chuyện bị luật bỏ sót, nên phép thử như đã chốt là gần tự đúng. "
             "Hàng hạn chế mới là hàng có nội dung, và nó vẫn mạnh: 19 trên 29 ca bỏ sót có một bộ gen giống hệt mang nhãn khác, "
             "trong khi tỉ lệ lệch nền của nhóm ấy chỉ 0,0036."], top=4.2, height=2.2)


def dt_slide(prs):
    s = blank(prs, "Lọc những ô ấy ra thì luật gần như không sai")
    table(s, [
        ["Bảy thuốc chính", "Số ô", "Kháng", "Bỏ sót", "Báo nhầm", "Tỉ lệ bỏ sót"],
        ["Nội bộ, trước khi lọc", "8.078", "921", "38", "11", "0,0413"],
        ["Nội bộ, sau khi lọc", "1.638", "859", "2", "5", "0,0023"],
        ["Ngoài cohort, trước", "12.071", "2.143", "54", "48", "0,0252"],
        ["Ngoài cohort, sau", "9.453", "2.021", "10", "40", "0,0049"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["Cả bốn dự đoán đạt. Bỏ những ô mà nhãn bị một bộ gen giống hệt phản bác thì vẫn giữ 93 phần trăm số ca kháng nội bộ "
             "mà đưa luật từ 38 ca bỏ sót xuống 2. Trên tập kiểm nội bộ, ở ngân sách gọi kháng, cả luật lẫn mô hình họ gene đều "
             "đi từ 5 ca bỏ sót xuống 0.",
             "Đây là chọn mẫu theo nhãn, nên con số sau khi lọc không phải sai số trên quần thể; nó là sai số trên nhóm ô có nhãn "
             "lặp lại được. Đọc đúng như thế thì nó chặn được phần sinh học còn lại."], top=4.4, height=2.4)


def ds_slide(prs):
    s = blank(prs, "Một phép hậu kiểm dùng được, chỉ cho bỏ sót")
    table(s, [
        ["Cohort ngoài", "Tỉ lệ ô bị bật", "Bắt được ca bỏ sót", "Bắt được ca báo nhầm", "Độ chính xác"],
        ["Mọi bộ gen", "0,2169", "0,8148", "0,1667", "0,0199"],
        ["Chỉ bộ gen có mang gene", "0,0644", "0,6552", "0,1667", "0,0529"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["Cờ bật khi một bộ gen chung serovar và chung đúng tập allele với một bộ gen khác mang nhãn khác cho cùng thuốc. Nó "
             "cần chính nhãn của ô ấy, nên là phép chạy sau khi đã thử, không phải phép dự đoán. DS1, DS2, DS4 đạt; DS3 trượt vì "
             "nó chỉ bắt được một phần sáu số ca báo nhầm, nên phải gọi nó là cờ cho bỏ sót. Ở cohort nội bộ bản không hạn chế "
             "bật tới 80 phần trăm số ô, nên bản đáng giao là bản hạn chế: bật 2,85 phần trăm số ô, bắt 3 trên 5 ca bỏ sót."],
         top=3.9, height=2.6)


def dq_slide(prs):
    s = blank(prs, "Mức allele không phá được trần")
    table(s, [
        ["Nhóm luật họ gene gọi nhạy", "Kháng", "30 cột họ gene", "42 cột allele"],
        ["AMP", "11", "0,440", "0,419"],
        ["FIS", "11", "0,614", "0,500"],
        ["TET", "19", "0,428", "0,450"],
        ["Diện tích ROC gộp", "41", "0,481", "0,455"],
        ["Bắt được ở ngân sách", "41", "0", "0"],
    ], top=1.45, first_col=6.0, row_h=0.45)
    body(s, ["Đợt O đã đẩy danh mục lên mức allele từ ngày 08/12 và thấy đúng một họ trộn, aac cho gentamicin, nên em không hỏi "
             "lại chuyện ấy. Chỗ còn mở là allele có giúp được ở chỗ luật họ gene hỏng không. Không: DQ1 và DQ4 đạt, DQ2 và DQ3 "
             "trượt, ma trận allele còn kém ma trận họ một chút mà vẫn bắt được con số không. Điều treo số 26 hẹp lại: bậc đầu "
             "vào kế tiếp không phải allele."], top=4.7, height=2.2)


def dr_slide(prs):
    s = blank(prs, "GCN nút allele không hơn, và kém vững hơn")
    table(s, [
        ["Trung bình năm thuốc, tập kiểm nội bộ", "Hạt 42", "Hạt 7", "Hạt 2026", "Biên độ ba hạt"],
        ["Nút họ gene, đợt CX", "0,9609", "0,9611", "0,9614", "0,0005"],
        ["Nút allele, đợt DR", "0,9368", "0,9616", "0,9609", "0,0248"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Cùng kiến trúc, cùng phép chia, đổi 30 nút họ gene lấy 42 nút allele. Hai trên ba hạt rơi đúng mức của bản họ gene; "
             "hạt 42 sập ở AXO, 0,8750 so với 1,0000, và kéo trung bình xuống. DR3 đạt còn DR1, DR2, DR4 trượt. Cách đọc trung "
             "thực là từ vựng mịn hơn không thêm gì mà làm mô hình kém vững đi năm mươi lần qua hạt."], top=3.8, height=2.0)


def tally(prs):
    s = blank(prs, "Hai mươi tư dự đoán, tám sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["DO, cùng kiểu gen khác nhãn", "4", "DO3, DO4"],
        ["DP, chỗ luật hỏng", "4", "không"],
        ["DQ, allele ở chỗ luật hỏng", "4", "DQ2, DQ3"],
        ["DR, GCN nút allele", "4", "DR1, DR2, DR4"],
        ["DS, cờ hậu kiểm", "4", "DS3"],
        ["DT, lọc ô không đáng tin", "4", "không"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Độ tin trung bình của em là 65,8 phần trăm và nó dự báo 8,2 lần trượt; em trượt 8. Đó là lần sát nhất trong hai "
             "mươi tư đêm. Đêm thứ hai tới hai mươi tư nay là 397 phép thử thật và 128 sai, 61,5 phần trăm nói so với 67,8 phần "
             "trăm đạt."], top=4.9, height=1.8)


def conclusion(prs):
    s = blank(prs, "Đêm nay thêm được gì")
    body(s, ["Phần sai còn lại của bảng tra không phải sinh học mà danh mục bỏ sót. Bốn phần năm số ca nó bỏ sót nằm ở những ô mà "
             "một bộ gen giống hệt mang nhãn ngược lại, và bỏ những ô ấy ra thì nó đi từ 38 ca bỏ sót nội bộ xuống 2.",
             "Điều ấy khép lại với đêm qua: không có gì để học ở chỗ luật hỏng, vì chính cái nhãn ở đó không lặp lại được.",
             "Mức allele, bậc đầu vào hiển nhiên tiếp theo, không thêm gì cả, dù trong hồi quy hay trong GCN.",
             "Thứ dự án giao được là một phép kiểm chứ không phải một mô hình: đánh dấu mọi ô mà bộ gen của nó có một bản giống "
             "hệt mang kết quả khác, đo lại những ô ấy, và chờ lấy lại chừng bốn phần năm số ca luật có vẻ bỏ sót."],
         top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Bậc đầu vào kế tiếp thật sự là gì, vì allele thì không, và giá trị MIC của AUG trên 46 bộ gen blaCARB ngoài cohort."],
         top=6.0, height=0.5, spacing=6)


ORDER = [title, do_slide, dp_slide, dt_slide, ds_slide, dq_slide, dr_slide, tally, conclusion]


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
