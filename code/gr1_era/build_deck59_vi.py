"""Deck 59, tieng Viet: vi sao co muc phat thoi ky, va mot chu sua duoc (08/12/2026).

  python code/gr1_era/build_deck59_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/59_sparse_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Đổi một chữ trong mô hình",
                                    "là mất đi bốn phần năm mức phạt"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 58 cho thấy mô hình accessory thua nặng khi phải đoán ngược về quá khứ. Em dành cả đêm "
        "tìm lời giải thích, hỏng ba lần, rồi vẫn tìm ra cách chữa.",
        "Chín dự đoán nữa viết trước, bốn trong số đó sai.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026"])


def failed(prs):
    s = blank(prs, "Ba lời giải thích, không cái nào đứng")
    table(s, [
        ["Em tưởng chuyện là thế này", "Nó chết ra sao"],
        ["Thời kỳ cho mô hình một mức nền miễn phí", "chỉ 3 trên 7 thuốc chênh tỉ lệ kháng"],
        ["Nó nhớ dòng nào thì kháng", "mô hình chỉ dùng dòng bỏ sót 0,53 so với 0,17"],
        ["Các dấu nó học được phai đi qua thời kỳ", "chúng bền ngang các cột cơ chế"],
    ], top=1.6, first_col=5.4, row_h=0.55)
    body(s, ["Mỗi cái đều được viết ra kèm một ngưỡng bằng số trước khi đo, và mỗi cái đều trả lời không.",
             "Thứ còn lại là một mô tả chứ chưa phải nguyên nhân: mô hình đặt trọng số dương lên 1.450 tới "
             "2.120 cột trong 4.073, bộ gen kháng thời kỳ cũ mang ít cột trong số đó hơn, và những ca mang "
             "ít nhất thì rơi xuống dưới ngưỡng."], top=4.0, height=2.4)


def markers(prs):
    s = blank(prs, "Dấu không phai, dấu vắng mặt")
    body(s, ["Em lấy 20 cột gắn với kháng mạnh nhất ở thời kỳ mới rồi đo lại chúng ở thời kỳ cũ. Có đối "
             "chứng chọn trên một nửa thời kỳ mới và chấm trên nửa kia, để trừ phần hồi quy về trung bình."],
         top=1.45, height=1.1)
    table(s, [
        ["Sức gắn giữ lại được ở thời kỳ cũ", "Thô", "Đối chứng", "Tỉ số"],
        ["Cột accessory", "0,777", "0,942", "0,823"],
        ["Cột họ gene", "0,806", "0,978", "0,827"],
    ], top=2.8, first_col=6.0, row_h=0.5)
    body(s, ["0,823 so với 0,827. Hai tầng từ vựng giữ dấu bền như nhau, nên giả thuyết đó chết.",
             "Nhưng dấu hiếm hơn hẳn trong nhóm kháng thời kỳ cũ, ở cả 7 trên 7 thuốc: chloramphenicol từ "
             "0,515 xuống 0,184, ampicillin từ 0,387 xuống 0,247. Ở đâu còn dấu thì nó vẫn chạy. Chỉ là "
             "thường không có ở đó."], top=4.6, height=2.2)


def dilution(prs):
    s = blank(prs, "Mô hình rải cược lên hai nghìn cột")
    body(s, ["Ma trận accessory có chứa chính các gene kháng: ba cột mạnh nhất của tetracycline là tet(A), "
             "tetR(A) và sul2. Vậy sao mô hình vẫn bỏ sót?"], top=1.45, height=0.9)
    table(s, [
        ["Trung vị trọng số dương thu được", "Kháng, mới", "Kháng, cũ", "Các ca bị bỏ sót"],
        ["Ampicillin", "22,50", "20,78", "15,52"],
        ["Ceftriaxone", "18,80", "16,07", "12,58"],
        ["Cefoxitin", "19,25", "15,18", "11,85"],
        ["Tetracycline", "22,25", "21,61", "14,74"],
    ], top=2.5, first_col=5.0, row_h=0.48)
    body(s, ["Cột cơ chế vẫn bật. Chỉ là nó không đủ một mình, vì nó chỉ mang một phần điểm, còn các bạn "
             "đồng hành mang phần kia thì không có mặt.",
             "Chỉ là lời đáp một phần: ở cefoxitin và sulfisoxazole, các ca bị bỏ sót mang nhiều cột đầu "
             "bảng ngang ai khác. Em không nhận đây là toàn bộ câu chuyện."], top=4.9, height=2.0)


def sparse(prs):
    s = blank(prs, "Làm nó thưa lại thì mức phạt gần như hết")
    body(s, ["Mã viết là LogisticRegression(C=1.0), tức phạt L2 và không thưa chút nào. Em quét L1 đặt cạnh "
             "nó, cùng dữ liệu, cùng cách chia."], top=1.45, height=0.9)
    table(s, [
        ["Gộp 7 thuốc, thời kỳ cũ", "Ngẫu nhiên", "Khác thời kỳ", "Khoảng cách", "Số cột"],
        ["L2, C bằng 1, đang chạy", "0,1477", "0,2639", "0,1162", "4.066"],
        ["L1, C bằng 1", "0,1041", "0,1259", "0,0218", "60"],
        ["L1, C bằng 0,1", "0,2252", "0,3075", "0,0823", "14"],
        ["L1, C bằng 0,01", "0,4770", "0,6828", "0,2058", "2"],
    ], top=2.5, first_col=5.0, row_h=0.48)
    body(s, ["L1 ở C bằng 1 hơn mô hình hiện nay ở mọi con số, không phải đánh đổi: bỏ sót ít hơn khi chia "
             "ngẫu nhiên, bỏ sót ít hơn khi vượt thời kỳ, 7 ô báo nhầm so với 19, và 60 cột thay vì 4.066. "
             "Mức phạt tụt 81 phần trăm.",
             "Siết quá tay thì hỏng, nên đây không phải chuyện càng thưa càng tốt. Chỉ là mức mặc định đang "
             "nằm sai chỗ trên đường cong."], top=5.05, height=2.2)


def still(prs):
    s = blank(prs, "Nó vẫn không hơn được luật tra gene")
    table(s, [
        ["Gộp 7 thuốc", "Bỏ sót, cũ", "Bỏ sót, mới", "F1, cũ", "F1, mới"],
        ["Luật tra gene, không huấn luyện", "0,0702", "0,0177", "0,9588", "0,9842"],
        ["L1 accessory, khác thời kỳ", "0,1259", "0,1614", "0,9245", "0,8838"],
        ["L2 accessory, khác thời kỳ", "0,2639", "0,1654", "0,8261", "0,8322"],
    ], top=1.6, first_col=5.0, row_h=0.5)
    body(s, ["Thứ tự không đổi. Một chữ trong mã làm mô hình học bớt khó coi đi nhiều mà vẫn đứng sau một "
             "bảng tra không huấn luyện gì.",
             "Thứ nó có đổi: các con số chia ngẫu nhiên đã công bố cho mô hình này không chỉ lạc quan, mà "
             "còn tệ hơn mức đáng lẽ phải có."], top=4.1, height=2.0)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Làm cái này"], bold=True, spacing=0)
    body(s, ["Đổi hồi quy logistic trên đặc trưng accessory từ L2 sang L1 ở C bằng 1. Một chữ, không cần dữ "
             "liệu mới, không cần nhãn mới, và nó cải thiện mọi con số ta đang báo cho mô hình đó, đồng thời "
             "hạ mức phạt thời kỳ từ 0,116 xuống 0,022."], top=1.9, height=1.4, spacing=10)
    text(s, 0.72, 3.3, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Vì sao đợt cũ không đọc được từ đợt mới. Ba lời giải thích đã thử và đã chôn; thứ còn lại là "
             "một mô tả, chưa phải nguyên nhân.",
             "GCN và tập gene G3 cư xử giống mô hình L2 hay giống L1, vì cả hai sống trong cùng không gian "
             "rộng đó.",
             "Và câu hỏi rẻ nhất của cả dự án, hỏi sang đợt thứ tư liên tiếp: hỏi người giữ cohort xem năm "
             "2015 và 2016 đã xảy ra chuyện gì."], top=3.8, height=2.4, spacing=10)


ORDER = [title, failed, markers, dilution, sparse, still, conclusion]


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
