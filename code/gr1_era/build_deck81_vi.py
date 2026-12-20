"""Deck 81, tieng Viet: hai muoi dem xac lap duoc gi (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck81_en.py.

  python code/gr1_era/build_deck81_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/81_twenty_nights_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Hai mươi hai đêm soát xét", "đã xác lập được gì"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Với nhãn dự án, bảng tra gene ngang hoặc hơn mọi mô hình học; nhãn của bài báo lật một thuốc; và GCN của GR1 đã công bố là một lần chạy "
        "hỏng, khi chữa thì chủ yếu đọc dòng cho tới khi được cho gene.",
        "Mỗi kết luận ở đây đã qua một phép thử chốt trước, một phép tính lại độc lập, hoặc cả hai; những kết luận không qua cũng được liệt kê.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["09/12/2026"])


def read_first(prs):
    s = blank(prs, "Ba điều phải đọc trước mọi con số")
    body(s, ["Nhãn nào. Nhãn dự án tính kháng so với phần còn lại và bỏ trung gian. Nhãn bài báo gộp trung gian vào kháng ở AUG, CHL "
             "và FOX. Kết luận trung tâm đổi theo lựa chọn này ở một thuốc.",
             "Dải đo nào. MIC công khai của NARMS bị chặn ở đỉnh dải với năm trong bảy thuốc nội bộ, nên mọi câu hỏi bộ gen cách ngưỡng "
             "bao xa đều không hỏi được ở cohort nội bộ.",
             "Nguồn nào. Ở cohort ngoài, nhãn ghi bằng chữ của phòng thí nghiệm mang chừng gấp đôi sai số của luật so với nhãn dựng từ "
             "MIC: tỉ lệ báo nhầm 0,0563 so với 0,0292."], top=1.5, height=5.2)


def lookup(prs):
    s = blank(prs, "Khi triển khai, bảng tra ngang mô hình họ gene")
    table(s, [
        ["Triển khai từng năm, 2017 tới 2022, 508 ca kháng", "Bỏ sót", "Báo nhầm"],
        ["Bảng tra gene", "9", "7"],
        ["L1 trên 30 họ gene", "16", "6"],
        ["L1 trên accessory cộng họ gene", "23", "9"],
        ["L1 trên ma trận accessory", "64", "30"],
        ["L2 trên ma trận accessory", "84", "51"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["Mỗi mô hình được huấn luyện lại hằng năm trên mọi năm trước đó rồi thử ở năm sau, nhãn dự án. Bootstrap theo bộ gen, sáu "
             "ô sai dôi ra của mô hình họ gene nằm trong dao động, từ âm 1 tới 15, còn 78 ô sai dôi ra của mô hình accessory thì không. Ở "
             "cohort ngoài, bảng tra cũng thắng ở cả hai thời kỳ và khi bỏ từng serovar."], top=4.6, height=1.9)


def paper_labels(prs):
    s = blank(prs, "Với nhãn bài báo, một thuốc lật ở cả hai cohort")
    table(s, [
        ["Tổng lỗi, tính trung gian là kháng", "Bảng tra gene", "Mô hình họ gene"],
        ["Nội bộ, năm thuốc", "106", "49"],
        ["Ngoài, chín thuốc", "302", "251"],
        ["AUG bỏ sót, nội bộ, trên 139", "73", "5"],
        ["AUG bỏ sót, ngoài, trên 270", "108", "53"],
    ], top=1.45, first_col=6.6, row_h=0.5)
    body(s, ["Các bộ gen trung gian AUG mang một beta lactamase mà clavulanate chặn được một phần: blaCARB ở 64 trên 68 ca nội bộ, "
             "blaTEM ở 93 trên 108 ca bỏ sót ngoài cohort, phần lớn là Saintpaul. Thêm blaCARB vào dòng AUG thì bảng tra lại đứng đầu ở "
             "nội bộ, 43 lỗi; dự án đã thấy điều đó ngày 06/12, em chỉ tái phát hiện, và không còn cohort nào chưa dùng để kiểm."], top=4.25, height=2.3)


def catalog(prs):
    s = blank(prs, "Danh mục gene dựng được bằng máy")
    body(s, ["Đọc cột Subclass của danh mục tham chiếu NCBI ở mức allele tái tạo đủ năm dòng em đã sửa tay, và chạy đúng trên bảy "
             "thuốc chưa từng dùng để sửa nó. Bản hai thêm spectinomycin, không bỏ sót, không báo nhầm, và siết dòng macrolide.",
             "Streptomycin trông như thuốc yếu nhất của danh mục, nhưng 50 trong 56 báo nhầm của nó đến từ nhãn chữ, và 18 trong 24 ca có "
             "MIC ghi lại nằm ở 32, ngay ngưỡng. Đó là chuyện gán nhãn, không phải chuyện danh mục.",
             "Chín allele không có Subclass dùng được, trong đó oqxA, oqxB và hai biến thể catB, nên danh mục máy vẫn cần một danh sách "
             "tay ngắn đi kèm."], top=1.5, height=5.2)


def models_fail(prs):
    s = blank(prs, "Mô hình học hỏng qua thời gian theo hai cách khác nhau")
    table(s, [
        ["Mức phạt xếp hạng ở chỗ cắt bằng nhau", "Giá trị"],
        ["L2 trên accessory, thử ở thời kỳ cũ", "0,0295"],
        ["L2 trên accessory, thử ở thời kỳ mới", "0,0256"],
        ["L1 trên accessory, xuôi thời gian", "0,0650"],
        ["L1 thêm 30 cột họ gene, ba thuốc", "thấp hơn 0,0005"],
    ], top=1.45, first_col=8.6, row_h=0.47)
    body(s, ["Với L2, phần lớn mức phạt cũ là chỗ cắt: tỉ lệ kháng đổi giữa hai thời kỳ. Với L1 đó là xếp hạng, học từ các cột đánh "
             "dấu plasmid, và cho mô hình các cột họ gene thì nó mất. Cắt theo tỉ lệ kháng của nơi triển khai là một cuộc đổi, hai tới "
             "ba báo nhầm cho mỗi ca bắt lại, không phải cách chữa."], top=4.15, height=2.3)


def alarm(prs):
    s = blank(prs, "Chuông báo không cần nhãn cần nhiều trăm bộ gen")
    table(s, [
        ["Bất đồng giữa mô hình và bảng tra, chia mức CV khi huấn luyện", "Tỉ số"],
        ["Mô hình accessory, xuôi thời gian, mô hình hỏng", "1,627"],
        ["Accessory cộng họ gene, xuôi thời gian", "1,033"],
        ["Mô hình accessory, ngược thời gian", "0,660"],
    ], top=1.45, first_col=9.0, row_h=0.5)
    body(s, ["Chuông tăng đúng chỗ mô hình hỏng và nằm yên chỗ không hỏng, không cần nhãn nào. Nhưng ngưỡng tỉ số cố định 1,5 kêu nhầm "
             "0,29 số lần ở một trăm bộ gen, vì mức nền của mô hình không hỏng chỉ có 11 ô bất đồng. Một phép Fisher một phía trên số "
             "đếm, rút lô mới có hoàn lại, việc em làm sau, giữ báo nhầm dưới 0,07 và bắt được mô hình hỏng 0,90 số lần ở tám trăm bộ gen; ngưỡng tỉ "
             "số cố định cần chừng 1.500."],
         top=3.75, height=2.8)


def gcn(prs):
    s = blank(prs, "GCN của GR1: lần chạy hỏng, rồi dòng, rồi gene")
    table(s, [
        ["Tập kiểm, 234 bộ gen mỗi thuốc", "Diện tích ROC", "Trong dòng", "Bỏ sót ở ngân sách của luật, trên 103"],
        ["Lần chạy đã công bố, đầu ra sụp", "0,758", "0,397", "59"],
        ["Chuẩn hóa readout, tháng 11", "0,897", "0,661", "36"],
        ["Có định danh nút", "0,866", "0,535", "36"],
        ["Có định danh và họ gene", "0,969", "0,918", "5"],
        ["L1 trên 30 họ gene", "0,965", "", ""],
        ["Bảng tra gene", "", "", "5"],
    ], top=1.45, first_col=4.8, row_h=0.42)
    body(s, ["Huấn luyện mô hình đã công bố tới khi hội tụ giúp một chút, từ 0,758 lên 0,799, nhưng các đơn vị đầu ra đã chết không bao giờ sống lại "
             "và nó vẫn xếp ngược trong dòng, 0,424. Chỉ khi cho mô hình các gene kháng thì khoảng cách mới lấp: lúc ấy "
             "nó bỏ sót đúng năm bộ gen mà bảng tra bỏ sót, một mô hình tuyến tính trên cùng họ gene xếp hạng ngang, và đồ thị STRING không thêm "
             "gì đo được. Bỏ từng nút họ gene cho thấy nó dựa vào blaCMY ở các thuốc beta lactam và blaCARB ở ca trung gian AUG, và một hạt thứ "
             "hai làm nó đổi 0,007. Đêm thứ hai mươi hai đi xa hơn: ở ngân sách của bảng tra, mô hình gọi đúng 98 bộ gen mà bảng tra gọi; bỏ hết 810 "
             "nút protein cho một chỗ hơn đổi dấu theo phép chia; và ở cohort thứ hai nó mất chỗ cắt ở đúng gene cơ chế nó gặp quá ít khi huấn "
             "luyện."], top=4.55, height=2.4)


def residual(prs):
    s = blank(prs, "Bảng tra còn sai ở đâu")
    body(s, ["Chừng 0,5 phần trăm ô nội bộ và 1 tới 2 phần trăm ô ngoài cohort. Lỗi dồn theo bộ gen: sai ở chín thuốc cũ đoán được sai ở "
             "bảy thuốc mới với tỉ số chênh 33. Phần lớn ca bỏ sót nội bộ nằm ở 20 bộ gen trống gene của 2015 và 2016, ở đỉnh dải đo chứ "
             "không sát ngưỡng, giống chuyện xử lý mẫu hơn là chuyện sinh học.",
             "Nhãn chữ làm tỉ lệ sai gấp đôi, nên phép soát rẻ nhất là tìm MIC mỗi khi bảng tra bất đồng với một nhãn chữ. Lời gọi chỉ dựa "
             "trên gene một phần thì hiếm, 36 trên 3.446, và gene bị cắt ở đầu contig xử sự như gene trọn; vài gene cụt giữa contig trông "
             "như báo nhầm, quá ít để làm gì."], top=1.5, height=5.2)


def traps(prs):
    s = blank(prs, "Những cái bẫy trong dữ liệu đã cắn hơn một lần")
    body(s, ["Khóa bộ gen bị đọc thành số mất số 0 cuối: 263 khóa đổi và 13 cặp đụng nhau, lặng lẽ làm rơi bộ gen khỏi mọi phép ghép "
             "theo khóa chuỗi.",
             "MIC bị chặn: với năm trong bảy thuốc nội bộ, giá trị công khai dừng ở đỉnh dải, và ô kháng của sulfisoxazole ghi 256, thấp "
             "hơn chính ngưỡng 512.",
             "Hai phiên bản AMRFinderPlus trong một bảng. Trong cùng serovar, cơ sở dữ liệu mới gọi thêm 0,198 allele mỗi bộ gen, không "
             "phải 0,892; lô có nhiều báo nhầm là một lô kiểu hình, không phải gọi thêm gene.",
             "Bộ giải lbfgs ở dung sai mặc định dừng sớm. Nó đổi một ô ở bước hiệu chỉnh.",
             "Nhãn ciprofloxacin gộp trung gian vào nhạy ở cả hai cohort, nên CIP không đánh giá được như nhãn đang có."],
         top=1.5, height=5.2)


def withdrawn(prs):
    s = blank(prs, "Những kết luận em đã rút")
    body(s, ["Ca bỏ sót chỉ cô lập so với tập huấn luyện: lỗi mã, chúng cô lập cả trong thời kỳ của chính chúng.",
             "Biết tỉ lệ thật thì mức phạt thời kỳ biến mất: em đã so hai chỗ cắt khác nhau.",
             "Đừng ước tỉ lệ từ dữ liệu: sau hiệu chỉnh Platt, EM đọc lại được nó.",
             "Thiếu cột beta lactamase giải thích mức phạt: thêm cột thì mức phạt đổi đúng 0.",
             "GCN của GR1 chỉ nhận ra dòng và xếp ngược bên trong dòng: đó là bản đã công bố với đầu ra đã sụp, và khi chữa thì nó xếp đúng.",
             "Đó là GCN của bài báo: là kiến trúc GR1 trên dữ liệu của bài báo."], top=1.5, height=5.2)


def waiting(prs):
    s = blank(prs, "Việc chờ người khác")
    body(s, ["Phòng giữ chủng: câu hỏi về 16 bộ gen nội bộ, 21 bộ gen ngoài và 24 bộ gen của lô chú giải mới, liệt kê trong các tệp "
             "hoi_lab.",
             "Chú giải: chạy lại toàn bộ bằng một phiên bản AMRFinderPlus, dựng nhãn CIP từ MIC, và áp danh mục bản hai vào canon.py.",
             "Nhãn: ưu tiên MIC mỗi khi bộ gen có cả MIC lẫn nhãn chữ, và ghi chuẩn cùng năm kèm mọi nhãn chữ.",
             "Một cohort thứ ba, để kiểm ba điều em chỉ thấy sau khi nhìn: blaCARB trong dòng AUG, luật cảnh báo, và bỏ gene cụt giữa "
             "contig."], top=1.5, height=5.2)


def calibration(prs):
    s = blank(prs, "Em đặt độ tin quá thấp, và vẫn quá thấp")
    table(s, [
        ["Độ tin đã nói", "Phép thử thật", "Đạt", "Tỉ lệ đạt"],
        ["50 tới 59 phần trăm", "107", "64", "0,60"],
        ["60 tới 69 phần trăm", "133", "97", "0,73"],
        ["70 tới 79 phần trăm", "67", "50", "0,75"],
        ["80 tới 89 phần trăm", "24", "24", "1,00"],
    ], top=1.45, first_col=5.0, row_h=0.48)
    body(s, ["Đêm thứ hai tới hai mươi hai: 409 dự đoán đã chấm, 56 trong số ấy không phải phép thử thật, và 109 trên 353 phép thử thật sai. Em nói "
             "trung bình 61,2 phần trăm, thực tế đạt 69,1 phần trăm. Đêm thứ hai mươi hai là lần sát nhất: chính độ tin của nó dự báo 20,8 lần "
             "trượt và em trượt 17. 45 dự đoán của đêm thứ nhất, 11 sai, chỉ có độ tin bằng chữ."], top=4.15, height=2.4)


def conclusion(prs):
    s = blank(prs, "Em sẽ đưa gì vào báo cáo")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Kết luận trung tâm"], bold=True, spacing=0)
    body(s, ["Với nhãn dự án, bảng tra gene ngang mô hình học tốt nhất khi triển khai và hơn rõ các mô hình accessory; với nhãn của bài báo, "
             "AUG cần một dòng blaCARB."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["GCN của GR1"], bold=True, spacing=0)
    body(s, ["Nói rằng lần chạy đã công bố bị sụp. Được cho họ gene thì nó ngang bảng tra, và một mô hình tuyến tính trên các họ gene ấy cũng "
             "vậy, nên bản thân đồ thị không thêm gì đo được."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Chờ người khác"], bold=True, spacing=0)
    body(s, ["Một cohort thứ ba, câu trả lời của phòng giữ chủng, một phiên bản AMRFinderPlus cho mọi thứ, và nhãn CIP dựng từ MIC."],
         top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Về hồ sơ của chính em"], bold=True, spacing=0)
    body(s, ["Hai lần em khẳng định điều mà những thư mục chưa đọc đã trả lời; mọi dự đoán nằm trong du_doan_tat_ca.csv."],
         top=6.55, height=0.5, spacing=8)


ORDER = [title, read_first, lookup, paper_labels, catalog, models_fail, alarm, gcn, residual, traps, withdrawn, waiting,
         calibration, conclusion]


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
