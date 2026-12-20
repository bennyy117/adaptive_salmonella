"""Deck 96, tieng Viet: dem thu ba muoi sau, doc tho cua moi o sai, va ban soat doc lap ban thao (24/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/96_every_wrong_cell_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Gene của ô bỏ sót thì vắng, gene của ô báo nhầm thì có,", "đôi khi chỉ ở một phần canh cấy"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm nay em đọc thô mọi ô sai còn lại của luật ở cả hai cohort. Ở chiều bỏ sót, 74 trên 86 ô đã soi không có một gene đã biết nào của "
        "lớp thuốc. Ở chiều báo nhầm, 66 trên 77 ô mang gene của luật ở độ phủ một bản sao, nên chỗ sai nằm ở kiểu hình hoặc ở danh mục.",
        "Điều bất ngờ nằm ở cohort nội bộ: 7 trong 11 ô báo nhầm mang gene ở 12 tới 44 phần trăm độ phủ một bản sao, như thể một plasmid chỉ "
        "có ở một phần canh cấy đem giải trình tự, hoặc DNA đã bị nhiễm. Trước đó, một phép soát độc lập tìm ra chừng hai mươi chỗ sai trong bản nháp của em.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["24/12/2026, đêm thứ ba mươi sáu"])


def giai_phau(prs):
    s = blank(prs, "Đọc thô nói gì về mọi ô sai")
    table(s, [
        ["Ô sai của luật tra gene", "Nội bộ, bỏ sót", "Nội bộ, báo nhầm", "Ngoài, bỏ sót", "Ngoài, báo nhầm"],
        ["Không có gene đã biết nào của lớp thuốc", "34", "", "40", ""],
        ["Có gene của lớp, danh mục không liệt cho thuốc ấy", "4", "", "5", ""],
        ["Gene của luật ở độ phủ một bản sao", "", "4", "", "62"],
        ["Gene dưới độ phủ một bản sao", "", "7", "1", "4"],
        ["Có trong đọc thô, bản lắp ráp không gọi", "", "", "2", ""],
        ["Chưa soi được", "", "", "6", "5"],
    ], top=1.3, first_col=4.6, row_h=0.43)
    body(s, ["Đây là Hình 4 của bài. Cả 49 ô sai nội bộ và 125 ô sai ngoài nay đều được xếp theo những gì DNA đã giải trình tự chứa. Chiều "
             "bỏ sót do gene vắng chiếm phần lớn ở cả hai cohort; chiều báo nhầm do gene đủ bản sao chiếm phần lớn, và cả 23 ô báo nhầm "
             "AXO của blaHERA đều có gene ở độ phủ một bản sao, nên đó là chuyện danh mục."], top=5.15, height=1.7)


def ba_bo_gen(prs):
    s = blank(prs, "Ba bộ gen nội bộ mang gene dưới mức một bản sao")
    table(s, [
        ["Mẫu", "Gene gây báo nhầm, độ phủ so với một bản sao", "NARMS có gọi không"],
        ["2016AM 3081", "sul2 0,13, tet(A) 0,12", "không gene nào"],
        ["2016AM 3206", "sul2 0,19, tet(A) 0,13", "không gene nào trong hai"],
        ["2017AM 0246", "tet(A) 0,44, sul1 0,40, blaTEM 0,27", "chỉ sul1"],
    ], top=1.45, first_col=2.6, row_h=0.50)
    body(s, ["Trong mỗi bộ gen, các gene có độ phủ gần nhau, đúng hình một plasmid chỉ có ở một phần tế bào, dù DNA bị nhiễm cũng sẽ trông "
             "như vậy. Pipeline của chính chương "
             "trình bỏ qua 6 trên 7 gene ấy, khớp với kiểu hình nhạy, trong khi chú giải công khai thì gọi. Đây là cách đọc hậu nghiệm. Nó "
             "là ảnh gương của ô bỏ sót: ở đó canh cấy đem giải trình tự thiếu một yếu tố mà canh cấy đem đo có, ở đây canh cấy đem giải "
             "trình tự có một phần yếu tố mà canh cấy đem đo không thể hiện. Báo độ phủ của từng gene so với gene một bản sao sẽ chỉ ra "
             "được những lời gọi như vậy."], top=3.7, height=3.0)


def fp_slide(prs):
    s = blank(prs, "Ô bỏ sót ở đây phần lớn cũng trống")
    table(s, [
        ["Ô bỏ sót ngoài ở bộ gen có mang gene kháng khác", "Số ô"],
        ["Không có gene của lớp thuốc trong đọc thô", "19"],
        ["Có gene của lớp mà danh mục không liệt cho thuốc ấy", "5"],
        ["Chỉ có vết", "1"],
        ["blaVIM ở 7,04 lần một bản sao, bản lắp ráp không gọi", "2"],
    ], top=1.45, first_col=9.0, row_h=0.50)
    body(s, ["Cả ba dự đoán của đợt FP trượt. Trong năm ô không được liệt, hai ô là AmpC họ FOX với ampicillin và amoxicillin clavulanate, "
             "một lỗ hổng danh mục có lý, ba ô là blaTEM với ceftriaxone, mà TEM 1 thường không giải thích được. Bộ gen mang blaVIM, một "
             "Kentucky, là ca đánh rơi duy nhất trong mọi ô đã soi, và ở độ phủ ấy em không tách được plasmid nhiều bản sao bị bỏ khỏi bản "
             "lắp ráp với chuyện nhiễm mẫu."], top=4.3, height=2.4)


def audit(prs):
    s = blank(prs, "Một phép soát độc lập bắt được lỗi của chính em")
    table(s, [
        ["Bản nháp viết", "Tệp nguồn nói"],
        ["GCN xếp hạng ô dư với ROC 0,481", "Đó là hồi quy logistic L1"],
        ["Phép thử mẫu đứng cạnh dẫn bằng p mạnh nhất", "Hai trùng khớp đã thấy trước; phải dẫn bằng 2 trên 14"],
        ["Tỉ lệ dòng 0,07 cho 16 bộ gen bỏ sót", "Đó là 11 bộ gen theo định nghĩa cũ"],
        ["Giải trình tự sau khi đo nhiều năm, hồi sinh từ tủ đông", "Đăng ký sau khi thu nhiều năm; tủ đông chưa kiểm"],
        ["Báo nhầm là 71 trên 100 ô sai ở cohort ngoài", "71 trên 125; 71 trên 100 chỉ ở bộ gen có mang gene"],
    ], top=1.35, first_col=6.0, row_h=0.47)
    body(s, ["Em đưa cho một agent riêng bản nháp và tệp nguồn, không đưa kết luận của em, rồi kiểm lại từng điểm nó nêu trước khi sửa. "
             "Gần như điểm nào cũng đúng, kể cả lỗi làm tròn và một câu nói ngược nghĩa nguồn. Em đã sửa hết, cả deck 95."],
         top=4.85, height=1.9)


def tally(prs):
    s = blank(prs, "Tám dự đoán, sáu sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["FO, ô báo nhầm trong đọc thô", "5", "FO1, FO2, FO5"],
        ["FP, ô bỏ sót ngoài ở bộ gen có mang gene", "3", "FP1, FP2, FP3"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình 64,4 phần trăm dự báo 2,85 lần trượt; em trượt 6, tức đêm nay em tự tin quá, ngược với đêm qua. Cộng đêm "
             "thứ hai tới ba mươi sáu: 567 phép thử thật, 182 sai. Giả định tệ nhất của em là báo nhầm nghĩa là có đủ một bản gene; em đã "
             "không nghĩ tới chuyện một pipeline nhạy gọi được plasmid chỉ có ở một phần canh cấy."], top=3.1, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bài báo giờ nói gì về phần dư")
    body(s, ["Với kháng bị bỏ sót, DNA đã giải trình tự không có gene đã biết nào của lớp thuốc ở 74 trên 86 ô đã soi của hai cohort, và "
             "bằng chứng nội bộ chỉ về chủng khác. Với báo nhầm, gene thường có đủ một bản, nên chỗ sai là kiểu hình hoặc danh mục, trừ gene "
             "dưới mức một bản sao ở ba bộ gen nội bộ.",
             "Vậy cả hai chiều có thể đều mang dấu hiệu lệch giữa hai canh cấy, theo hai hướng ngược nhau, và chỉ nhìn thấy được ở mức đọc "
             "thô. Một phép soát độc lập thứ hai trên toàn bản thảo bắt thêm vài chỗ nói quá, đã sửa."],
         top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Cột mất kháng khi đo lại của CDC, việc cần tải tay, và nguồn gốc của các đọc blaVIM."], top=5.7, height=0.6, spacing=6)


ORDER = [title, giai_phau, ba_bo_gen, fp_slide, audit, tally, conclusion]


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
