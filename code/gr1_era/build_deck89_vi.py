"""Deck 89, tieng Viet: dem thu hai muoi chin, dot EM toi EP (16/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/89_intermediate_band_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Nhiễu ở sát vạch có thật,", "và dự án vứt nó đi trước khi nhìn"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm qua em thấy sinh đôi lệch nhãn không bao giờ kề nhau trên thang MIC, và kết luận rằng lệch nhãn không phải nhiễu "
        "đọc. Đêm nay em nhìn 91 ô mà dự án vứt đi vì phòng thí nghiệm kết luận trung gian. Trong cặp có một bên là ô như thế, "
        "61,5 phần trăm kề nhau, riêng tetracycline là 99 phần trăm.",
        "Vậy cả hai cách đọc đều đúng. Trong phần dữ liệu còn lại sau khi lọc, lệch nhãn nghĩa là chủng khác. Trong dải bị lọc "
        "bỏ, lệch nhãn đúng là nhiễu một bậc pha loãng. Và luật tra gene không gọi được dải ấy: nó gọi kháng 5 trên 91 ô, và "
        "không ô nào trong 68 ô của amoxicillin clavulanate.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["16/12/2026, đêm thứ hai mươi chín"])


def em_slide(prs):
    s = blank(prs, "Về kiểu gen, dải ấy là dải nhạy")
    table(s, [
        ["Bốn thuốc có ô trung gian", "Số ô", "Luật gọi kháng", "Mang gene trong danh mục"],
        ["Ô trung gian", "91", "0,0549", "0,0549"],
        ["Ô nhãn kháng", "444", "0,9595", "0,9595"],
        ["Ô nhãn không kháng", "4.133", "0,0010", "0,0010"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt EM đạt. Ô trung gian nằm giữa hai nhóm kia nhưng lệch hẳn về phía nhạy. Năm ô mà luật gọi "
             "kháng đều là cefoxitin. Riêng amoxicillin clavulanate, cả 68 ô trung gian không mang một gene nào trong danh mục.",
             "Điều ấy đáng chú ý vì phòng thí nghiệm kết luận trung gian ở đúng bậc MIC ngay dưới vạch kháng, tức đúng bậc mà "
             "dự án xóa khỏi lưới."], top=4.2, height=2.2)


def en_slide(prs):
    s = blank(prs, "Hai cohort vênh nhau, và cái vênh ấy có giá")
    table(s, [
        ["Danh mục soát ở một chính sách rồi áp sang chính sách kia", "Số ô", "Ô sai", "Tỉ lệ sai"],
        ["Vứt ô trung gian, như cohort nội bộ đang làm", "8.078", "49", "0,0061"],
        ["Gộp vào kháng, như cohort ngoài và bài báo", "8.169", "135", "0,0165"],
        ["Riêng trong 91 ô ấy", "91", "86", "0,9451"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt EN2 đạt. Gộp làm 86 trên 91 ô thành ô sai, tức gấp 155,8 lần tỉ lệ sai của các ô đã có "
             "nhãn, và làm tổng số ô sai của luật tăng gần ba lần. Riêng amoxicillin clavulanate đóng 68 ô.",
             "Đây là câu mà báo cáo cần có: luật tra gene không dùng được ở nơi gộp trung gian vào kháng, trừ khi nói trước "
             "rằng mọi ô trung gian sẽ bị gọi nhầm. Mọi con số của dự án đều đo dưới chính sách vứt."], top=4.2, height=2.4)


def eo_slide(prs):
    s = blank(prs, "Một nửa sự bất ổn nằm trong dải ấy")
    table(s, [
        ["Cohort nội bộ, bốn thuốc, so theo ba lớp", "Tỉ lệ"],
        ["Cặp có ô trung gian, trên toàn bộ cặp", "0,0078"],
        ["Cặp có ô trung gian, trên cặp lệch", "0,5085"],
        ["Mức giảm của tỉ lệ lệch khi bỏ ô trung gian", "0,5046"],
        ["Kề nhau trên thang, cặp có ô trung gian", "0,6145"],
        ["Kề nhau trên thang, cặp hai bên đều có nhãn", "0,0014"],
    ], top=1.45, first_col=8.2, row_h=0.47)
    body(s, ["EO2 đạt, EO4 trượt: em đoán bỏ dải ấy chỉ đổi tỉ lệ lệch dưới 10 phần trăm, thực tế nó giảm một nửa. Hai dòng "
             "cuối khép lại vòng với đêm qua. Nhiễu ở sát vạch có thật, nó chính là dải này, và dự án xóa nó trước khi ai kịp "
             "nhìn.",
             "EO1 và EO3 em không chấm. Cả hai nói cặp có trung gian lệch nhiều hơn, mà chính định nghĩa ba lớp đã quy định "
             "sẵn điều đó: ô trung gian hiếm nên 92,7 phần trăm cặp chứa một ô như thế là lệch theo cấu trúc."],
         top=4.6, height=2.3)


def ep_slide(prs):
    s = blank(prs, "Quy trình sống qua chính sách kia")
    table(s, [
        ["Bảy năm, bản hạn chế", "Số ô", "Ô sai trước", "Đo lại", "Ô sai còn", "Đo lại mỗi ô sai"],
        ["Chính sách vứt", "1.379", "15", "23", "9", "3,8"],
        ["Chính sách gộp", "1.435", "66", "54", "36", "1,8"],
    ], top=1.45, first_col=5.2, row_h=0.50)
    body(s, ["EP1 và EP4 đạt, EP2 và EP3 trượt cùng một chiều. Em mặc định phép kiểm sẽ xấu đi dưới chính sách gộp. Nó lại rẻ "
             "hơn tính trên mỗi ô sai lấy lại được, 1,8 so với 3,8, vì ô sai mà chính sách ấy sinh ra rơi đúng vào chỗ phép "
             "kiểm nhìn. Nhưng tổng chi phí thì cao hơn, 54 lần đo lại so với 23.",
             "EP4: soát lại danh mục trên nhãn gộp của cohort nội bộ thêm ba cặp mà phép soát ngoài không có, và hai trong ba "
             "cặp ấy chính là cặp mà bản sửa đã cố ý loại tháng trước. Soát trên nhãn gộp kéo danh mục rộng ra."],
         top=4.1, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, ba sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EM, luật nói gì về dải trung gian", "4", "không"],
        ["EN2, giá của chỗ vênh chính sách", "4", "không"],
        ["EO, sự bất ổn nằm ở đâu", "4", "EO4, và EO1, EO3 không phải phép thử"],
        ["EP, quy trình dưới chính sách gộp", "4", "EP2, EP3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Độ tin trung bình 63,0 phần trăm trên 14 phép thử thật, dự báo 5,2 lần trượt; em trượt 3. Cộng đêm thứ hai tới "
             "hai mươi chín: 474 phép thử thật, 145 sai, nói 61,7 phần trăm so với tỉ lệ đạt 69,4 phần trăm.",
             "EO1 và EO3 lặp lại đúng lỗi của đêm qua, chỉ một đêm sau. Đếm đơn vị thôi chưa đủ. Câu phải hỏi trước khi chốt "
             "là định nghĩa có cho phép mệnh đề này sai được không."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "Đêm nay chốt được gì")
    body(s, ["Dải trung gian là dải nhạy về kiểu gen, là nơi phép đo thật sự không lặp lại, và là chỗ hai cohort của dự án "
             "vênh nhau.",
             "Vứt nó đi như cohort nội bộ đang làm thì luật sai 0,61 phần trăm. Gộp nó vào kháng như cohort ngoài và bài báo "
             "thì luật sai 1,65 phần trăm, và 86 trên 91 ô bị gọi nhầm.",
             "Khuyến nghị của đêm thứ hai mươi bảy không đổi, nhưng bản giao thêm một dòng bắt buộc: ghi rõ chính sách trung "
             "gian, vì mọi con số dự án từng làm ra đều đo dưới chính sách vứt."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Một luật ba lớp có gọi được dải ấy không, điều cần một cơ chế mà danh mục hiện không có."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, em_slide, en_slide, eo_slide, ep_slide, tally, conclusion]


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
