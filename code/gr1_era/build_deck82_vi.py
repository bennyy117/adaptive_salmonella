"""Deck 82, tieng Viet: dem thu hai muoi hai, dot CX toi DH (09/12/2026).

Moi con so chep tu part_cx, part_cy, part_cz, part_da, part_da2, part_db, part_dc, part_dd, part_de,
part_de_pha_loang, part_dg, part_dh console.

  python code/gr1_era/build_deck82_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/82_same_genomes_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mô hình họ gene gọi đúng", "những bộ gen mà bảng tra gọi"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 3.9, 11.9, 2.4, [
        "Ở đúng ngân sách gọi kháng của bảng tra, mô hình chọn đúng cùng 98 bộ gen ở cả năm thuốc tại hạt 42 và bỏ sót đúng cùng "
        "năm ca, nên nó là một bản dựng lại của bảng tra, không phải một đường thứ hai đi tới đáp án.",
        "Bỏ hết 810 nút protein mất 0,008. Rút lại phép chia làm chính con số ấy đổi 0,0486. Và ở cohort thứ hai, xếp hạng qua "
        "được còn chỗ cắt thì không: mô hình hỏng đúng ở gene cơ chế nó gặp quá ít khi huấn luyện, 22 bộ gen mang blaHERA và 21 "
        "mang blaCTX M, hai họ chỉ có mặt ở một và hai bộ gen huấn luyện.",
        "Huấn luyện nó trên một cohort có mang các họ ấy thì AMP về lại 12 ca bỏ sót so với 11 của luật, nên thứ hỏng là dữ liệu "
        "huấn luyện chứ không phải kiến trúc.",
    ])
    text(s, 0.72, 6.6, 11.9, 0.4, ["09/12/2026, đêm thứ hai mươi hai"])


def cy_slide(prs):
    s = blank(prs, "Từng bộ gen một, mô hình chính là bảng tra")
    table(s, [
        ["Ở ngân sách của luật, gộp năm thuốc", "Chồng với tập luật gọi", "Mô hình bỏ sót", "Hợp bỏ sót"],
        ["GCN của GR1 đã công bố", "44 trên 98", "59", "5"],
        ["Định danh nút, không họ gene", "66 trên 98", "36", "4"],
        ["Định danh cộng họ gene", "98 trên 98", "5", "5"],
        ["Chỉ nút họ gene", "98 trên 98", "5", "5"],
        ["Chính bảng tra", "98 trên 98", "5", ""],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["Bảng tra bỏ sót 5 trên 103 ca kháng của tập kiểm. Hai mô hình được cho họ gene bỏ sót đúng năm ca ấy, và không bộ gen "
             "nào chỉ một bên gọi, nên CY2 và CY4 trượt: em đã đoán hai tập bỏ sót sẽ khác nhau. Đây là một phép tách thật, không "
             "phải hiệu ứng phá đồng điểm: ở cả mười ô mô hình nhân thuốc, điểm nhỏ nhất của nhóm mang họ danh mục cao hơn điểm lớn "
             "nhất của nhóm còn lại, khoảng cách hẹp nhất là 0,0428. Qua tám tổ hợp mô hình nhân hạt, chồng nằm trong khoảng 96 tới "
             "98 trên 98, nên câu đúng là dựng lại trong phạm vi một hai bộ gen. Chỗ bù nhau duy nhất trong bốn mô hình là bản định danh, nó bắt "
             "được một bộ gen AUG mà luật bỏ sót, giá 32 lần gọi thêm."], top=4.7, height=2.1)


def cx_table(prs):
    s = blank(prs, "Bỏ hết nút protein mất tám phần nghìn")
    table(s, [
        ["Diện tích ROC, tập kiểm", "Không họ gene", "Có nút protein", "Chỉ họ gene"],
        ["AMP", "0,886", "0,987", "0,976"],
        ["AUG", "0,851", "0,968", "0,980"],
        ["AXO", "0,919", "1,000", "1,000"],
        ["CHL", "0,890", "0,947", "0,878"],
        ["FOX", "0,786", "0,944", "0,970"],
        ["Trung bình", "0,866", "0,969", "0,961"],
        ["Trong dòng k150", "0,535", "0,918", "0,896"],
    ], top=1.45, first_col=3.6, row_h=0.40)
    body(s, ["Đọc lại mã cho thấy nút họ gene chỉ có tự vòng, nên nó chưa từng chạm vào đồ thị protein. Bỏ cả 810 nút protein và mọi "
             "cạnh STRING vẫn còn 0,961, và ở ngân sách của luật vẫn bỏ sót 5 trên 103. CX4 trượt: em đoán bỏ đi sẽ khá lên, vì phép "
             "gộp trung bình pha loãng chính tín hiệu duy nhất có ích. Biên độ ba hạt của bản này là 0,0005, so với 0,007 của bản đủ. "
             "Trong cả deck này, diện tích ROC tính trên nhãn của bài báo, tức gộp trung gian vào kháng ở AUG, CHL và FOX, còn mọi con số "
             "ngân sách và bỏ sót tính trên nhãn dự án, như các đêm trước."],
         top=4.9, height=2.1)


def df_table(prs):
    s = blank(prs, "Chỗ hơn của nút protein đổi dấu theo phép chia")
    table(s, [
        ["Trung bình năm thuốc", "Có nút protein", "Chỉ họ gene", "Chỗ hơn"],
        ["Phép chia đã công bố", "0,9691", "0,9609", "cộng 0,0083"],
        ["Chia 2026093", "0,9579", "0,9336", "cộng 0,0243"],
        ["Chia 2026094", "0,9756", "0,9822", "âm 0,0066"],
    ], top=1.45, first_col=5.2, row_h=0.47)
    body(s, ["Chạy lại bản đầy đủ trên hai phép chia mới của đợt DC trả lời nốt câu mà con số 0,008 của đợt CX để ngỏ. Cả bốn dự "
             "đoán đạt, trong đó DF4: ở phép chia thứ hai, bản không có nút protein nào lại là bản tốt hơn. Vậy 810 nút protein "
             "và mọi cạnh STRING nằm trong dao động của chuyện bộ gen nào rơi vào tập kiểm, và báo cáo phải nói như thế chứ "
             "không ghi công cho chúng. Hai phép chia được chọn theo chính kết quả của CX, một tệ nhất một tốt nhất, nên đây là "
             "phép soát biên chứ không phải khoảng tin cậy."], top=4.2, height=2.4)


def cz_table(prs):
    s = blank(prs, "Chừng bốn trăm bộ gen có nhãn mới bắt kịp")
    table(s, [
        ["Cỡ tập huấn luyện", "50", "100", "200", "400", "816"],
        ["Trung bình năm thuốc, ba hạt", "0,692", "0,946", "0,933", "0,957", "0,961"],
        ["AMP", "0,928", "0,976", "0,954", "0,976", "0,975"],
        ["AUG", "0,518", "0,973", "0,979", "0,980", "0,981"],
        ["AXO", "0,608", "0,936", "0,895", "0,979", "1,000"],
        ["CHL", "0,736", "0,896", "0,888", "0,883", "0,880"],
        ["FOX", "0,669", "0,948", "0,947", "0,969", "0,970"],
    ], top=1.45, first_col=4.0, row_h=0.40)
    body(s, ["Chỉ cắt tập huấn luyện; validation và tập kiểm giữ nguyên. Bảng tra không cần nhãn nào. CZ4 và CZ5 trượt: đường cong "
             "không đơn điệu, 100 bộ gen hơn 200, và cỡ nhỏ nhất nằm trong vòng 0,01 của bản đủ là 400, không phải 200 như em đoán. "
             "Đo bằng số ô bỏ sót ở ngân sách của luật thì trung bình ba hạt là 30,0 rồi 11,0 rồi 13,0 rồi 7,7 rồi 5,7 so với 5 của "
             "luật, nên bốn trăm bộ gen mua được diện tích ROC còn số ô bỏ sót thì chưa bao giờ bắt kịp."],
         top=4.9, height=2.0)


def dc_table(prs):
    s = blank(prs, "Biên độ phép chia rộng hơn biên độ hạt rất nhiều")
    table(s, [
        ["Diện tích ROC", "Đã công bố", "2026090", "2026091", "2026092", "2026093", "2026094"],
        ["AMP", "0,976", "0,951", "0,974", "0,972", "0,965", "0,963"],
        ["AUG", "0,980", "0,998", "0,949", "0,999", "0,962", "0,999"],
        ["AXO", "1,000", "1,000", "0,999", "1,000", "0,869", "1,000"],
        ["CHL", "0,878", "0,920", "0,960", "0,880", "0,909", "0,981"],
        ["FOX", "0,970", "0,969", "0,833", "0,938", "0,963", "0,969"],
        ["Trung bình", "0,961", "0,967", "0,943", "0,958", "0,934", "0,982"],
    ], top=1.45, first_col=2.6, row_h=0.40)
    body(s, ["Năm phép chia mới, cùng cỡ, phân tầng theo nhãn, hạt mô hình giữ 42. Biên độ qua chúng là 0,0486 so với 0,0005 qua ba "
             "hạt, ô thuốc tệ nhất đổi 0,1372, và phép chia đã công bố không phải phép chia tốt nhất trong sáu. Mọi con số GCN trong "
             "báo cáo cần biên độ phép chia, không phải biên độ hạt."], top=4.9, height=1.7)


def da_table(prs):
    s = blank(prs, "Ở cohort thứ hai xếp hạng qua được, chỗ cắt thì không")
    table(s, [
        ["2.518 bộ gen, tám serovar", "Có nhãn", "Kháng", "Diện tích ROC", "Nội bộ", "Luật bỏ sót", "Mô hình bỏ sót"],
        ["AMP", "2.121", "526", "0,956", "0,976", "11", "60,0"],
        ["AUG", "428", "53", "1,000", "0,980", "1", "1,0"],
        ["AXO", "1.807", "177", "0,984", "1,000", "8", "19,0"],
        ["CHL", "2.099", "99", "0,986", "0,878", "2", "6,0"],
        ["FOX", "1.797", "159", "0,992", "0,970", "2", "2,0"],
        ["Gộp", "", "1.014", "0,983", "0,961", "24", "88,0"],
    ], top=1.45, first_col=3.2, row_h=0.40)
    body(s, ["DA4 trượt: diện tích ROC ngoài cohort cao hơn nội bộ, không phải thấp hơn. Nhưng ở ngân sách của luật, luật bỏ sót 24 "
             "còn mô hình 88, và gần hết chỗ lệch là AMP. Qua các serovar, diện tích ROC của mô hình trải 0,413. Lượt đầu em lấy danh "
             "mục từ chính nhãn cohort ngoài, điều ấy thiên vị luật; với danh mục sửa trên cohort nội bộ thì mô hình bỏ sót 85,0 và "
             "luật báo nhầm tăng từ 26 lên 49, nên cách đọc không đổi."], top=4.9, height=2.0)


def cy_ngoai(prs):
    s = blank(prs, "Chỗ trùng khít vỡ ở cohort thứ hai")
    table(s, [
        ["Ở ngân sách của luật, 1.016 lần gọi", "Chồng", "Lần gọi tiêu vào bộ gen không mang gì", "Mô hình bỏ sót"],
        ["Gộp trung bình, tập kiểm nội bộ", "98 trên 98", "0", "5"],
        ["Gộp trung bình, cohort ngoài", "947 trên 1.016", "69", "88"],
        ["Gộp tổng, cohort ngoài", "902 trên 1.016", "114", "135"],
    ], top=1.45, first_col=6.0, row_h=0.47)
    body(s, ["Chỗ hỏng có hình dạng rõ. Mô hình không xếp sai bên trong nhóm mang gene; nó tiêu 69 lần gọi cho bộ gen không mang họ "
             "nào trong danh mục, và đúng 69 bộ gen mang họ bị đẩy khỏi ngân sách. 51 trong 69 ấy là AMP. Gộp tổng thay vì chia "
             "trung bình làm chỗ tiêu hoang tăng lên 114."], top=4.2, height=1.9)


def de_slide(prs):
    s = blank(prs, "Một tương quan trông nặng mà hóa ra không cắn")
    table(s, [
        ["Bộ gen kháng ngoài cohort", "Số họ mỗi bộ gen", "Spearman, số họ với điểm", "Trong từng serovar"],
        ["AMP", "4,08", "âm 0,673", "7 trên 7 ô âm"],
        ["AUG", "4,74", "âm 0,954", "1 trên 1 ô âm"],
        ["AXO", "4,44", "âm 0,748", "4 trên 4 ô âm"],
        ["CHL", "6,59", "âm 0,748", "2 trên 2 ô âm"],
        ["FOX", "4,34", "âm 0,595", "4 trên 4 ô âm"],
    ], top=1.45, first_col=4.6, row_h=0.44)
    body(s, ["Mang thêm gene kháng thì điểm thấp đi, mọi giá trị p đều làm tròn thành không, và cả 18 ô serovar nhân thuốc có ít "
             "nhất 15 ca kháng đều âm, trung vị âm 0,785. Lần đầu em đọc đó là phép gộp trung bình chia cho số nút, và cách đọc ấy "
             "sai. Giữ đúng một họ cơ chế rồi cộng thêm tới 29 họ ngoài danh mục thì điểm gần như không đổi: AMP đi từ 1,0000 "
             "xuống 0,9977 ở 24 họ, AXO xuống 0,9968 ở 27 họ. Tương quan nằm trong vùng bão hòa từ 0,95 tới 1,00, nơi nó không đổi "
             "được quyết định nào. DE1 và DE4 trượt, và phần làm sau em viết trong chính đêm nay cũng phải đính chính."],
         top=4.4, height=2.5)


def de_hiem(prs):
    s = blank(prs, "Nó hỏng đúng ở gene cơ chế nó gặp quá ít")
    table(s, [
        ["AMP, 515 ca kháng ngoài cohort mang họ danh mục", "Số bộ gen", "Số bộ gen huấn luyện mang họ ấy"],
        ["Điểm dưới 0,5: blaHERA", "22", "1"],
        ["Điểm dưới 0,5: blaCTX M", "21", "2"],
        ["Điểm dưới 0,5: blaTEM", "6", "33"],
        ["Điểm từ 0,5: blaTEM", "328", "33"],
        ["Điểm từ 0,5: blaCMY", "164", "45"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["Đây mới là cơ chế của chỗ cắt bị mất. 43 trên 44 bộ gen điểm thấp ấy mang blaHERA hoặc blaCTX M, và trong 47 ca kháng "
             "mang một trong hai họ ấy thì 43 ca có điểm dưới 0,5. CHL lặp lại ở quy mô nhỏ hơn: bốn ca điểm thấp mang cmlA và cat, "
             "có mặt ở 3 và 5 bộ gen huấn luyện, còn 90 ca điểm cao mang floR, có mặt ở 77. Bảng tra không có khái niệm gene hiếm, "
             "nên nó bắt hết. Cách giải thích này mạnh nhưng không phủ hết: ở AXO cả tám ca kháng mang họ danh mục hiếm đều được "
             "gọi đúng, và 19 ca bỏ sót của thuốc ấy đến từ bộ gen không mang gì chiếm mất chỗ trong ngân sách. Dự đoán DE4 của em "
             "nói đúng ý ấy mà em đo trên mọi họ bộ gen mang, nơi tet và sul lấn át."], top=4.7, height=2.5)


def di_slide(prs):
    s = blank(prs, "Cho nó một cohort có mang các họ ấy thì AMP chữa được")
    table(s, [
        ["Bỏ một serovar ra ngoài, trên cohort ngoài", "Kháng", "Luật bỏ sót", "Mô hình bỏ sót", "Huấn luyện nội bộ"],
        ["AMP, tám serovar bị bỏ ra", "526", "11", "12,0", "60,0"],
        ["CHL, tám serovar bị bỏ ra", "99", "2", "26,0", "6,0"],
        ["Gộp", "625", "13", "38,0", "66,0"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Huấn luyện trên bảy serovar của cohort ngoài, nơi có mang blaHERA và blaCTX M, đưa AMP từ 60 ca bỏ sót xuống 12 so "
             "với 11 của luật, và số ca mang họ hiếm có điểm dưới 0,5 đi từ 43 xuống 14. Đó là xác nhận trực tiếp cho cách giải "
             "thích bằng độ hiếm, và DI1, DI2, DI3 đạt. Chỗ trùng khít của đợt CY quay lại cùng nó: ở AMP mô hình bỏ sót đúng "
             "những gì luật bỏ sót ở bảy trên tám serovar, chỉ Enteritidis lệch, 3 so với 2.",
             "CHL thì đi ngược, từ 6 ca bỏ sót lên 26, trong đó 19 ô là Infantis, và DI4 trượt vì chỗ ấy. Cả 33 ca kháng CHL của "
             "Infantis đều mang floR nên luật bắt hết. Nhưng trong bảy serovar huấn luyện, floR đi cùng blaCMY tới 0,867 số lần, "
             "còn ở Infantis chỉ 0,378 và aac với aadA thế chỗ. Mô hình học cả băng gene chứ không học từng gene. Nhưng nhánh CHL "
             "mỏng: cả cohort chỉ có 99 ca kháng và F1 kém ở mọi serovar, nên hãy đọc đó là một bảng nhỏ."],
         top=4.2, height=2.8)


def dg_table(prs):
    s = blank(prs, "Phép sửa của chính em làm tệ hơn")
    table(s, [
        ["Bản chỉ có nút họ gene", "Gộp trung bình", "Gộp tổng"],
        ["Tập kiểm nội bộ, trung bình năm thuốc", "0,961", "0,960"],
        ["Diện tích ROC ngoài cohort, trung bình năm thuốc", "0,983", "0,953"],
        ["Diện tích ROC ngoài cohort của AMP", "0,956", "0,839"],
        ["Bỏ sót ngoài cohort ở ngân sách của luật", "88,0", "134,7"],
        ["Số thuốc có tương quan số họ với điểm dương", "0", "2"],
    ], top=1.45, first_col=6.6, row_h=0.47)
    body(s, ["Gộp tổng thay vì chia trung bình xóa được dấu vết pha loãng ở AMP, tương quan đi từ âm 0,673 xuống âm 0,051, mà diện "
             "tích ROC ngoài cohort của AMP vẫn tụt hơn một phần mười và bỏ sót gộp tăng từ 88 lên 135. DG1, DG2 và DG4 trượt. Lý "
             "do nằm ở hai slide trước: pha loãng chưa bao giờ là bệnh, nên một phép chữa nhắm vào nó chỉ có thể làm hại. Báo cáo "
             "nên nêu lỗi và bỏ phép chữa này."], top=4.8, height=1.9)


def dh_slide(prs):
    s = blank(prs, "Tổ hợp gene lạ giải thích một phần phần còn lại")
    table(s, [
        ["Bộ gen kháng ngoài cohort", "Kháng", "Bỏ sót", "Tỉ lệ bỏ sót"],
        ["Tổ hợp đã thấy khi huấn luyện", "334", "19", "0,057"],
        ["Tổ hợp chưa từng thấy", "680", "69", "0,102"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["816 bộ gen huấn luyện chỉ chứa 56 tới 64 tổ hợp họ gene khác nhau, vì 78,5 phần trăm trong số chúng không mang gì. "
             "78,4 phần trăm ca bỏ sót ngoài cohort mang một tổ hợp chưa từng xuất hiện khi huấn luyện, và nhóm ấy bỏ sót gấp 1,78 "
             "lần nhóm đã thấy. DH3 trượt, em đoán gấp ít nhất ba lần, và DH4 trượt vì lệch bốn tổ hợp. Vậy chuyện tổ hợp lạ là một "
             "phần câu trả lời, không phải cả câu; cơ chế còn lại vẫn chưa tìm ra. Bảng tra đọc từng gene một nên không có khái niệm "
             "tổ hợp lạ."], top=3.5, height=2.6)


def dd_table(prs):
    s = blank(prs, "Dò từng họ một thì nó chỉ đúng gene cần chỉ")
    table(s, [
        ["Bộ gen tổng hợp chỉ mang một họ", "Họ đứng đầu", "Xác suất", "Trung vị ngoài danh mục"],
        ["AMP", "blaCMY, rồi blaCARB và blaTEM", "1,000", "0,000"],
        ["AUG", "blaCMY, rồi blaCARB", "1,000", "0,002"],
        ["AXO", "blaCMY, rồi aac", "1,000", "0,000"],
        ["CHL", "floR, rồi cat", "1,000", "0,016"],
        ["FOX", "blaCMY, rồi aac", "1,000", "0,000"],
    ], top=1.45, first_col=4.4, row_h=0.44)
    body(s, ["DD3 và DD4 đạt ở cả năm thuốc. DD1 và DD2 trượt: nhúng của các họ cùng trị một thuốc không gần nhau hơn, p hoán vị "
             "0,619. Em phải ghi rằng phép đo ấy gần như không hỏi được, vì ba trên năm thuốc chỉ có đúng một họ danh mục đủ điều "
             "kiện nên không có cặp nào, cả phép thử chạy trên bốn cặp. Tệ chốt trước của em không thấy trước điều ấy. Họ xếp thứ hai "
             "cũng đáng đọc: aac là họ aminoglycoside, nên con số 1,000 của nó ở AXO và FOX là một thói đi kèm mô hình học được, "
             "không phải cơ chế."], top=4.4, height=2.4)


def db_slide(prs):
    s = blank(prs, "Câu hỏi blaCARB cần giá trị MIC")
    table(s, [
        ["AUG nội bộ, cột kết luận của NARMS", "Nhạy", "Trung gian", "Kháng"],
        ["Mang blaCARB", "5", "64", "4"],
        ["Không mang", "1.023", "4", "67"],
    ], top=1.45, first_col=6.6, row_h=0.47)
    body(s, ["Điều treo số 20 đòi một phép kiểm ngoài mẫu cho dòng blaCARB vào AUG. Trong 428 bộ gen ngoài có nhãn AUG, không bộ nào "
             "mang blaCARB, nên DB1 trượt và DB2 với DB3 thành không phải phép thử theo luật rỗng em viết trước. blaCARB có trong 46 "
             "bộ gen ngoài, 43 trong số đó là Newport, và không một bộ nào trong 46 ấy được đo AUG.",
             "Bảng trên nói vì sao chuyện này là cấu trúc. blaCARB sống gần như trọn trong dải trung gian, 64 trên 68 bộ gen. Nhãn "
             "của bài báo gộp trung gian vào kháng, và đó là điều làm blaCARB trông như một gene gây kháng AUG. Nhãn cohort ngoài bỏ "
             "trung gian, nên nó xóa đúng cái ổ ấy. Điều treo này cần giá trị MIC của AUG trên 46 bộ gen kia, không phải thêm nhãn "
             "nhạy và kháng.",
             "Một con số sạch từ chính 428 bộ gen ấy: mang bất kỳ họ beta lactamase nào thì 53 trên 89 kháng; không mang họ nào thì "
             "0 trên 339."], top=3.4, height=3.3)


def tally(prs):
    s = blank(prs, "Năm mươi tư dự đoán, mười bảy sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["CX, bỏ hết nút protein", "6", "CX4"],
        ["CY, có cùng bộ gen không", "5", "CY2, CY4"],
        ["DF, nút protein trên phép chia khác", "4", "không"],
        ["CZ, cần bao nhiêu nhãn", "5", "CZ4, CZ5"],
        ["DC, biên độ phép chia", "4", "không"],
        ["DA, cohort thứ hai", "5", "DA4"],
        ["DE, vì sao chỗ cắt hỏng", "4", "DE1, DE4"],
        ["DI, huấn luyện nơi có gene", "4", "DI4"],
        ["DG, gộp tổng thay trung bình", "5", "DG1, DG2, DG4"],
        ["DH, tổ hợp chưa từng thấy", "4", "DH3, DH4"],
        ["DD, nhúng học được gì", "4", "DD1, DD2"],
        ["DB, blaCARB vào AUG", "4", "DB1, và hai cái không phải phép thử"],
    ], top=1.1, first_col=6.4, row_h=0.34)
    body(s, ["52 phép thử thật, 17 sai, số lần sai nhiều nhất trong một đêm và cũng là lần độ tin của em sát nhất: nó dự báo "
             "20,8 lần trượt so với 17 thật, độ tin trung bình 59,9 phần trăm so với tỉ lệ đạt 0,673. Ba chỗ em phải tự đính "
             "chính ngay trong đêm nằm ở slide sau."], top=6.1, height=1.0, spacing=8)


def conclusion(prs):
    s = blank(prs, "Báo cáo phải nói gì sau đêm nay")
    body(s, ["Mô hình GCN có họ gene không phải một đường thứ hai đi tới đáp án. Ở ngân sách của bảng tra nó gọi đúng những bộ gen "
             "ấy và bỏ sót đúng năm ca ấy, nên phải tả nó là một bản dựng lại của danh mục, không phải một mô hình trùng ý với danh mục.",
             "Đồ thị protein góp 0,008 ở phép chia đã công bố, cộng 0,0243 ở một phép chia mới và âm 0,0066 ở một phép chia khác, "
             "tức nó đổi dấu, nên không được nói nó góp.",
             "Ở cohort thứ hai mô hình giữ xếp hạng mà mất chỗ cắt, và lý do là độ hiếm: nó bỏ sót gene cơ chế chỉ gặp một hai "
             "lần khi huấn luyện, blaHERA và blaCTX M, trong khi gọi đúng blaTEM và blaCMY. Bảng tra không có khái niệm gene hiếm.",
             "Nhưng huấn luyện trên bảy serovar của chính cohort ấy, nơi có mang các họ hiếm, thì AMP về lại 12 ca bỏ sót so với "
             "11 của luật, nên lỗi nằm ở cohort huấn luyện chứ không phải kiến trúc. CHL không theo, vì mô hình học cả băng gene.",
             "Mô hình cần chừng bốn trăm bộ gen có nhãn để bằng diện tích ROC của bản đủ, và ngay cả ở 816 thì số ô bỏ sót vẫn "
             "chưa bắt kịp luật."], top=1.4, height=3.6)
    text(s, 0.72, 5.6, 11.9, 0.4, ["Đã đính chính ngay trong đêm"], bold=True, spacing=0)
    body(s, ["Danh mục của đợt DA sửa bằng chính nhãn chấm, lời giải pha loãng bị bác, trùng khít chỉ đúng ở hạt 42."],
         top=5.95, height=0.4, spacing=6)
    text(s, 0.72, 6.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Vì sao CHL không theo AMP, và giá trị MIC của AUG trên 46 bộ gen blaCARB ngoài cohort."], top=6.65, height=0.35, spacing=6)


ORDER = [title, cy_slide, cx_table, df_table, cz_table, dc_table, da_table, cy_ngoai, de_slide, de_hiem, di_slide,
         dg_table, dh_slide, dd_table, db_slide, tally, conclusion]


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
