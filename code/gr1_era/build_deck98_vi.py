"""Deck 98, tieng Viet: dem 38 va 39, luu tru va plasmid, dong cua cohort ngoai tren nhiem sac the (26 va 27/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/98_storage_and_lineage_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Chủng lưu trữ không rơi plasmid, và", "ca bỏ sót ở cohort ngoài nằm giữa các chủng nhạy"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Hai đêm, hai đợt có chốt trước. Nếu lưu trữ làm chủng rơi plasmid, bộ gen gọi kháng đúng của lô hồi cứu phải hay mang gene dưới mức một "
        "bản sao; không bộ nào trong 59 như vậy, so với 8 trên 61 bộ giải trình tự ngay.",
        "Đo trên 200.000 k mer nhiễm sắc thể, 8 trên 11 bộ gen ngoài kháng mà không mang gene kháng nào nằm giữa các chủng nhạy, và một bản ghi "
        "Saintpaul kháng thật ra là bộ gen của một Enteritidis nhạy. Cả hai đều nghiêng về nhầm mẫu hơn là mất plasmid.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["26 và 27/12/2026, đêm thứ ba mươi tám và ba mươi chín"])


def fs_slide(prs):
    s = blank(prs, "Không có dấu mất plasmid ở lô hồi cứu")
    table(s, [
        ["Bộ gen nội bộ gọi kháng đúng", "Hồi cứu", "Giải trình tự ngay"],
        ["Số bộ gen", "59", "61"],
        ["Có gene của luật dưới mức một bản sao", "0", "8"],
        ["Trung vị độ phủ gene của luật", "1,264", "0,943"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["FS1 và FS2 trượt, theo chiều ngược với điều mất plasmid khi lưu trữ sẽ đoán; hậu nghiệm, khác biệt có p 0,0061. Hai trong ba bộ gen "
             "báo nhầm nội bộ có gene ở mức vết thuộc lô 2016, mà không bộ gen gọi đúng nào của lô ấy có gene dưới mức một bản sao. Lô, thời kỳ và "
             "nơi giải trình tự trùng nhau, nên đây là đi cùng, không phải nguyên nhân."], top=3.7, height=2.6)


def ft_slide(prs):
    s = blank(prs, "Trên nhiễm sắc thể, ca bỏ sót ngoài trông như chủng nhạy")
    table(s, [
        ["Serovar", "Hàng xóm kháng của bộ gen Q, trung vị", "Của bộ gen P, trung vị", "Bộ gen Z giống chủng nhạy"],
        ["Anatum", "10", "0", "1 trên 2"],
        ["Enteritidis", "9", "2", "5 trên 5"],
        ["Newport", "9,5", "1", "2 trên 2"],
        ["Saintpaul", "10", "0", "0 trên 2"],
    ], top=1.45, first_col=2.6, row_h=0.50)
    body(s, ["Cả ba dự đoán của đợt FT đạt: 4 trên 6 serovar tách được dòng, 8 trên 11 bộ gen kháng trống allele ở đó giống chủng nhạy, và trên cả 13 "
             "bộ, số hàng xóm kháng thấp hơn bộ gen kháng ở cả 1.000 lần rút. Hai ngoại lệ Saintpaul hoàn toàn không phải Saintpaul: mỗi bộ cách mọi "
             "bộ gen Saintpaul chừng 20 phần trăm."], top=4.3, height=2.4)


def mixup_slide(prs):
    s = blank(prs, "Một bản ghi Saintpaul kháng mang bộ gen Enteritidis")
    body(s, ["Một bản ghi ở cohort ngoài ghi Saintpaul, kháng bốn thuốc. Bộ gen của nó chỉ khác 121 trên 200.000 k mer nhiễm sắc thể với một bộ "
             "gen Enteritidis nhạy. Ở đêm thứ chín, đợt BD đã thấy bản ghi đứng ngay cạnh, ghi là Enteritidis, mang đúng bốn gene của kiểu hình ấy; bộ gen của chính nó hóa ra là Saintpaul. DNA "
             "đem giải trình tự cho bản ghi này đến từ một serovar khác.",
             "Đây là hậu nghiệm. Chừng 3 phần trăm bộ gen ngoài bình thường, 14 trên 443, cũng nằm xa mọi bộ gen của serovar ghi trong bản ghi, so "
             "với 2 trên 13 bộ gen kháng trống allele, và hai bản ghi Heidelberg hoàn toàn không phải Salmonella."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Bảy dự đoán, hai sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["FS, độ phủ plasmid ở lô hồi cứu", "4", "FS1, FS2"],
        ["FT, dòng của cohort ngoài trên nhiễm sắc thể", "3", "không"],
    ], top=1.35, first_col=6.4, row_h=0.50)
    body(s, ["Em còn phải báo hai lỗi của chính mình. Máy ngủ từ 03:12 tới 14:28 dù đã xin giữ thức, nên FS dừng sau 29 bộ gen, và em đã chấm 29 bộ "
             "ấy một lần trước khi nhận ra; kết quả tạm cùng chiều với kết quả cuối. Sau khi máy thức, các tiến trình treo trên kết nối chết tới khi "
             "em chạy lại. Cộng đêm thứ hai tới ba mươi chín: 581 phép thử thật, 185 sai."], top=3.1, height=3.0)


def conclusion(prs):
    s = blank(prs, "Phần cơ chế giờ nói được gì")
    body(s, ["Bộ gen bị bỏ sót là chủng khác, nay ở cả hai cohort với độ phân giải nhiễm sắc thể, và phép thử duy nhất có thể nghiêng về mất plasmid "
             "khi lưu trữ lại chỉ theo chiều ngược. Một bản ghi ở cohort ngoài thuộc serovar khác với canh cấy mà nó mô tả.",
             "Điều còn thiếu là phép xác nhận của phòng thí nghiệm: cột mất kháng khi đo lại của CDC, hoặc chính phòng thí nghiệm NARMS."],
         top=1.45, height=3.6)


ORDER = [title, fs_slide, ft_slide, mixup_slide, tally, conclusion]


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
