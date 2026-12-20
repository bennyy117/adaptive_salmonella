"""Deck 97, tieng Viet: dem thu ba muoi bay, ti le nen gene duoi mot ban sao va phep tim DNA la (25/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/97_background_and_foreign_reads_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Gene ở mức vết là dấu của báo nhầm,", "và không có DNA lạ quá mức"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm qua phép soát để lại hai câu hỏi. Gene dưới mức một bản sao có riêng ở báo nhầm không, hay lời gọi nào cũng hay gặp? Và phần "
        "quần thể mang gene ở những bộ gen ấy có thật ra là DNA của một loài khác lẫn vào không?",
        "Trong 190 ô gọi kháng đúng bốc ngẫu nhiên, không ô nào có gene ở mức vết, so với 4 trong 11 ô báo nhầm nội bộ. Và ba bộ gen ấy có ít "
        "đọc lạ hơn gần như mọi đối chứng, nên chuyện nhiễm một loài khác khó xảy ra, dù chưa loại được chuyện lẫn một chủng Salmonella khác.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["25/12/2026, đêm thứ ba mươi bảy"])


def fq_slide(prs):
    s = blank(prs, "Lời gọi đúng gần như luôn mang đủ một bản gene")
    table(s, [
        ["Ô", "Đủ một bản", "Một phần", "Vết hoặc vắng"],
        ["Gọi đúng, nội bộ, 151 ô trên 40 bộ gen", "142", "9", "0"],
        ["Gọi đúng, ngoài, 39 ô trên 20 bộ gen", "38", "1", "0"],
        ["Báo nhầm, nội bộ, đêm 36", "4", "3", "4"],
        ["Báo nhầm, ngoài, đêm 36", "62", "3", "1"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt FQ đạt. Ở nội bộ, báo nhầm nằm dưới mức một bản sao thường hơn hẳn gọi đúng, 7 trên 11 so với 9 trên "
             "151, p 6,0 nhân mười mũ âm sáu; ở cohort ngoài thì không khác. Mức một phần cũng có ở lời gọi đúng, ví dụ một bộ gen nội bộ mang "
             "blaCMY, floR và tet(A) cùng quanh 0,4 mà vẫn đo ra kháng, nên chỉ mức vết là riêng của báo nhầm."], top=4.3, height=2.4)


def fr_slide(prs):
    s = blank(prs, "Bộ gen đích không có đọc lạ quá mức")
    table(s, [
        ["Tỉ lệ đọc gần như không có k mer chung với Salmonella LT2", "Tỉ lệ"],
        ["40 đối chứng nội bộ, trung vị", "0,076"],
        ["2016AM 3081, báo nhầm ở mức vết", "0,027"],
        ["2016AM 3206, báo nhầm ở mức vết", "0,024"],
        ["2017AM 0246, báo nhầm ở mức một phần", "0,041"],
        ["Bộ gen Kentucky có blaVIM trong đọc thô", "0,150"],
        ["Hai bộ gen Kentucky khác, trung vị", "0,168"],
    ], top=1.3, first_col=9.0, row_h=0.43)
    body(s, ["FR1 và FR2 đạt. Hai trong ba bộ gen nội bộ có ít đọc lạ hơn mọi bộ trong 40 đối chứng, bộ thứ ba nằm ở phía thấp, nên DNA của loài "
             "khác không giải thích được phần gene ít ỏi của chúng. Bộ gen Kentucky trông như các bộ gen Kentucky khác, nên các đọc blaVIM nhiều "
             "khả năng đến từ một plasmid nhiều bản sao mà bản lắp ráp không giữ."], top=4.85, height=1.9)


def tally(prs):
    s = blank(prs, "Bảy dự đoán, một sai")
    table(s, [
        ["Dự đoán", "Độ tin", "Kết quả"],
        ["FQ1 tới FQ4, tỉ lệ nền của gene dưới một bản sao", "55 tới 75", "đều đạt"],
        ["FR1, FR2, không có DNA lạ ở bốn bộ gen đích", "55 tới 60", "đạt"],
        ["FR3, trung vị đối chứng dưới 5 phần trăm", "80", "trượt, 7,6 phần trăm"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình 66,4 phần trăm dự báo 2,35 lần trượt; em trượt 1. FR3 trượt vì em đoán con số nền từ đúng một bộ gen thử, trong khi "
             "cohort nội bộ mang nhiều DNA mà LT2 không có, như plasmid lớn và phage. Cộng đêm thứ hai tới ba mươi bảy: 574 phép thử thật, 183 sai."],
         top=3.6, height=2.4)


def conclusion(prs):
    s = blank(prs, "Bài báo giờ nói được gì về báo nhầm")
    body(s, ["Phần lớn ô báo nhầm mang đủ một bản gene, nên chỗ sai nằm ở kiểu hình hoặc danh mục. Vài ô nội bộ mang gene ở mức vết, mức mà lời "
             "gọi đúng không bao giờ có, trong những bộ gen không có DNA lạ quá mức, nên nhiều khả năng chỉ một phần canh cấy Salmonella mang "
             "plasmid.",
             "Điều này trả lời hai câu mà người phản biện sẽ hỏi. Nó không thay được phép xác nhận của phòng thí nghiệm mà chỉ dữ liệu đo lại "
             "của CDC mới cho được."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Cột mất kháng khi đo lại của CDC, việc cần tải tay, và liên hệ với phòng thí nghiệm NARMS."], top=5.7, height=0.6, spacing=6)


ORDER = [title, fq_slide, fr_slide, tally, conclusion]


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
