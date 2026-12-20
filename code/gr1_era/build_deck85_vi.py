"""Deck 85, tieng Viet: dem thu hai muoi lam, dot DU toi DX (12/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/85_what_to_hand_over_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Danh mục không nhúc nhích,", "và phép kiểm có giá đo được"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đổi cả bốn ngưỡng của phép soát danh mục qua 81 tổ hợp vẫn để luật ở 38 ô bỏ sót và 11 ô báo nhầm trên cohort nội bộ, ở "
        "từng tổ hợp một, và chỉ rút ra được hai danh mục khác nhau. Cùng với phép rút lại mẫu đêm qua, đó là hai phép soát độ "
        "bền độc lập, cả hai đều phẳng.",
        "Phép hậu kiểm của đêm qua tốn chừng 19 lần đo lại cho mỗi ô sai lấy lại được ở cohort ngoài và 5 lần ở cohort nội bộ, "
        "nếu chỉ chạy trên bộ gen có mang gene. Cách xếp hạng ô nào đo trước mà em nghĩ ra thì không chạy.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["12/12/2026, đêm thứ hai mươi lăm"])


def du_slide(prs):
    s = blank(prs, "Tám mươi mốt bộ ngưỡng, một câu trả lời")
    table(s, [
        ["81 tổ hợp của bốn ngưỡng soát danh mục", "Kết quả"],
        ["Luật bỏ sót trên cohort nội bộ", "38 ở cả 81"],
        ["Luật báo nhầm", "11 ở cả 81"],
        ["Số danh mục khác nhau rút được", "2"],
        ["Bốn chỗ đổi hiện tại có mặt ở", "81 trên 81"],
        ["Cặp duy nhất thay đổi", "NAL qnr, 9 trên 81"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["N MIN chạy qua 5, 10 và 20; ngưỡng liệt sai qua 0,15, 0,25 và 0,35; ngưỡng thiếu qua 0,65, 0,75 và 0,85; ngưỡng nền "
             "qua 0,15, 0,25 và 0,35. Cả bốn dự đoán của đợt DU đạt. Cùng với đợt DJ, nơi một nghìn lần rút lại cohort cũng không "
             "làm đổi gì, danh mục không nhạy với cả cách rút dữ liệu lẫn những lựa chọn em đặt ra khi dựng phép soát. Báo cáo "
             "được trích con số của luật mà không cần biên độ ngưỡng, miễn là chỉ nói về bảy thuốc chính."], top=4.7, height=2.2)


def dv_slide(prs):
    s = blank(prs, "Tra chéo cohort thì vẫn chạy, nhưng vừa đủ")
    table(s, [
        ["Chấm ô ở", "Tra vào", "Tỉ lệ ô bị bật", "Bắt được ca bỏ sót", "Độ chính xác"],
        ["Ngoài cohort", "Nội bộ", "0,3496", "0,5370", "0,0111"],
        ["Nội bộ", "Ngoài cohort", "0,6934", "0,8947", "0,0062"],
        ["Ngoài cohort, chỉ bộ gen mang gene", "Nội bộ", "0,0081", "0,1379", "0,3438"],
        ["Nội bộ, chỉ bộ gen mang gene", "Ngoài cohort", "0,0724", "0,2000", "0,0164"],
    ], top=1.45, first_col=4.2, row_h=0.47)
    body(s, ["Cả bốn dự đoán của đợt DV đạt, và hai hàng cuối nói vì sao đó chưa phải cả câu chuyện. Trong cùng một cohort, bản "
             "hạn chế bắt được 66 phần trăm ca bỏ sót; tra chéo thì còn 14. Gần như toàn bộ chỗ ghép chéo là hai bộ gen cùng "
             "không mang gì, một nghĩa rất yếu của chữ giống hệt. Cách mô tả trung thực: một phòng xét nghiệm chạy được phép này "
             "trên kho của chính mình, không chạy được trên kho của người khác."], top=4.6, height=2.2)


def dw_slide(prs):
    s = blank(prs, "Phép kiểm tốn bao nhiêu")
    table(s, [
        ["Số lần đo lại cho mỗi ô sai lấy lại được", "Mọi bộ gen", "Chỉ bộ gen có mang gene"],
        ["Cohort ngoài", "50,3", "18,9"],
        ["Cohort nội bộ", "153,3", "5,3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["DW1, DW2 và DW4 đạt: bản hạn chế rẻ hơn hẳn ở cả hai cohort, và ở cohort nội bộ nó chỉ tốn 48 lần đo lại để lấy "
             "lại 9 ô sai.",
             "DW3 trượt hẳn. Em đề nghị xếp hạng ô bị bật theo chuyện nhãn thiểu số trong nhóm sinh đôi của nó nhỏ tới đâu, rồi "
             "đo nhóm nhỏ nhất trước. Đo lại một phần tư số ô theo cách ấy chỉ lấy lại 5,8 phần trăm số ô sai, tức tệ hơn đo "
             "ngẫu nhiên. Em bỏ cách xếp hạng ấy và giao bản phẳng: chạy phép kiểm trên bộ gen có mang gene và đo lại trọn nhóm "
             "bị bật."], top=3.8, height=2.4)


def dx_slide(prs):
    s = blank(prs, "Bảng điểm vận hành, sau khi lọc")
    table(s, [
        ["Cohort ngoài, sau khi lọc", "Kháng", "Bỏ sót", "Tỉ lệ bỏ sót", "Bỏ sót mỗi nghìn"],
        ["AMP", "494", "3", "0,0061", "2,1"],
        ["AUG", "53", "1", "0,0189", "2,3"],
        ["AXO", "171", "2", "0,0117", "1,4"],
        ["CHL", "89", "0", "0,0000", "0,0"],
        ["FIS", "236", "1", "0,0042", "0,7"],
        ["FOX", "152", "1", "0,0066", "0,6"],
        ["TET", "826", "2", "0,0024", "1,5"],
    ], top=1.3, first_col=4.6, row_h=0.37)
    body(s, ["Bootstrap theo bộ gen, 2.000 lần, khoảng nằm trong bảng đầy đủ. DX1, DX2, DX4 đạt và DX3 trượt: thuốc tệ nhất là "
             "AUG ở cohort nội bộ và AXO ở cohort ngoài. Trước khi lọc có tám ô thuốc nhân cohort mà khoảng không chứa 0; sau khi "
             "lọc thì cohort nội bộ không còn ô nào, còn ngoài cohort rộng nhất là AUG, 0,0000 tới 0,0625. Các khoảng này là chặn "
             "dưới vì bộ gen cùng dòng không độc lập."], top=4.9, height=2.2)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, hai sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["DU, độ nhạy theo ngưỡng", "4", "không"],
        ["DV, phép kiểm tra chéo cohort", "4", "không"],
        ["DW, phép kiểm tốn bao nhiêu", "4", "DW3"],
        ["DX, bảng điểm vận hành", "4", "DX3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình của em là 63,1 phần trăm và nó dự báo 5,9 lần trượt; em trượt 2, nên lại dè dặt quá tay sau hai "
             "đêm hiệu chỉnh tốt. Đêm thứ hai tới hai mươi lăm nay là 413 phép thử thật và 130 sai, 61,5 phần trăm nói so với "
             "68,5 phần trăm đạt."], top=4.2, height=1.8)


def conclusion(prs):
    s = blank(prs, "Giao cái gì")
    body(s, ["Dùng bảng tra gene. Nó không nhúc nhích khi rút lại cohort một nghìn lần, và cũng không nhúc nhích khi đổi cả bốn "
             "ngưỡng soát qua tám mươi mốt bộ.",
             "Trích sai số của nó từ bảng đã lọc: sau khi bỏ những ô mà một bộ gen giống hệt phản bác nhãn, không thuốc nào ở "
             "cohort nội bộ còn khoảng tỉ lệ bỏ sót không chứa 0.",
             "Chạy phép kiểm sinh đôi trên bộ gen có mang gene kháng, tra vào kho của chính mình, và đo lại trọn nhóm bị bật. "
             "Dự trù chừng 19 lần đo cho mỗi ô sai ở cohort ngoài và 5 lần ở cohort nội bộ.",
             "Đừng xếp hạng ô bị bật theo chuyện nhãn thiểu số hiếm tới đâu. Em đã thử và nó tệ hơn ngẫu nhiên."],
         top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Bậc đầu vào kế tiếp thật sự là gì, và giá trị MIC của AUG trên 46 bộ gen blaCARB ngoài cohort."],
         top=6.0, height=0.5, spacing=6)


ORDER = [title, du_slide, dv_slide, dw_slide, dx_slide, tally, conclusion]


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
