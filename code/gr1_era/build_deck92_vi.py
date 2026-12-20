"""Deck 92, tieng Viet: dem thu ba muoi hai, dot EY toi FB (19/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/92_narrowing_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Cần gạt cuối cùng có thật,", "và nó không chuyển được"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Thu hẹp danh mục là thứ duy nhất còn lại để thử. Trên cohort ngoài, bỏ đúng một cặp, ceftriaxone với blaHERA, xóa 23 "
        "trong 71 ô báo nhầm mà không tốn gì: không một bộ gen kháng nào cần họ gene ấy để được gọi đúng. Tổng ô sai đi từ 100 "
        "xuống 77, và không phép bỏ nào khác còn giúp được.",
        "Rồi tới phép thử chuyển. Cohort nội bộ lại muốn bỏ một cặp khác, ampicillin với blaHERA, đáng đúng một ô. Hai tập "
        "không chung cặp nào, và đem tập của nội bộ sang thì cohort ngoài xấu đi 17 ô. Cùng một họ gene làm việc khác nhau ở "
        "hai quần thể.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["19/12/2026, đêm thứ ba mươi hai"])


def ey_slide(prs):
    s = blank(prs, "Một phép bỏ, và nó không tốn gì")
    table(s, [
        ["Bỏ một cặp khỏi danh mục, chấm lại 7.742 ô", "Thêm ô bỏ sót", "Bớt ô báo nhầm", "Lãi ròng"],
        ["ceftriaxone, blaHERA", "0", "23", "23"],
        ["ceftriaxone, blaSHV", "1", "1", "0"],
        ["ampicillin, blaCTX M", "21", "0", "âm 21"],
        ["tetracycline, tet", "836", "10", "âm 826"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["EY1, EY2, EY3 đạt. Đúng một trong hai mươi cặp có lãi ròng dương, và nó không thêm một ô bỏ sót nào: trong 7.742 "
             "ô, không bộ gen kháng ceftriaxone nào cần blaHERA, còn 23 bộ gen mang nó thì không kháng.",
             "EY4 trượt, lệch ba ô. Em đoán không phép bỏ đơn lẻ nào đáng hơn hai mươi ô. Thuật toán tham lam đi đúng bước ấy "
             "rồi dừng, 100 ô sai xuống 77, và đó là trần của cách này khi được nhìn chính dữ liệu đang chấm."],
         top=4.3, height=2.3)


def fa_slide(prs):
    s = blank(prs, "Mỗi cohort muốn bỏ một cặp khác")
    table(s, [
        ["Số ô sai", "Nền", "Thu hẹp trong mẫu", "Thu hẹp học ở cohort kia"],
        ["Ngoài, 7.742 ô", "100", "77", "117"],
        ["Nội bộ, 8.078 ô", "49", "48", "49"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["FA1, FA2, FA4 đều trượt, và đó chính là kết quả. Tham lam ở cohort nội bộ bỏ ampicillin với blaHERA, đáng một ô. "
             "Tham lam ở cohort ngoài bỏ ceftriaxone với blaHERA, đáng 23 ô. Hai tập không chung cặp nào.",
             "Đem phép bỏ của nội bộ ra ngoài thì mất 17 ô, vì ngoài ấy blaHERA thật sự gánh kháng ampicillin cho 17 bộ gen. "
             "Đem phép bỏ của ngoài vào trong thì không đổi gì, vì danh mục nền nội bộ đã bỏ sẵn cặp ấy từ bản sửa tháng "
             "trước. Không có danh mục nào vừa hẹp hơn vừa đúng hơn theo nghĩa phổ quát."], top=3.9, height=2.6)


def fb_slide(prs):
    s = blank(prs, "Cả quy trình kết thúc ở đâu")
    table(s, [
        ["Danh mục dùng trên tập ô ngoài", "Sai trước", "Đo lại", "Bắt được", "Sai còn lại", "Tỉ lệ cắt"],
        ["Nền, soát trên cohort nội bộ", "100", "265", "21", "79", "0,2100"],
        ["Thu hẹp học ở nội bộ, chuyển sang", "117", "265", "21", "96", "0,1795"],
        ["Thu hẹp học ngay tại đây, trong mẫu", "77", "265", "21", "56", "0,2727"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["FB1 và FB2 trượt, là hệ quả trực tiếp của FA. FB3 em chấm trượt dù máy chấm cho đạt: em đoán giá mỗi ô sai sẽ "
             "tăng trên 12,6, mà nó là 12,619 ở cả ba hàng, không hề đổi, vì cờ không đọc danh mục và số ô bắt được vẫn là 21. "
             "Mốc em đặt chính là con số nền đã làm tròn, nên phép thử chỉ đo được chữ số thập phân.",
             "Hàng cuối mới là hàng đáng đọc. Được soát trên chính quần thể sẽ áp dụng thì quy trình kết thúc ở 56 thay vì 79, "
             "tốt hơn 29 phần trăm. Mà đó đúng là thứ không làm được khi sang quần thể mới."], top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, tám sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EY, bỏ từng cặp một", "4", "EY4"],
        ["EZ, thu hẹp tham lam trong mẫu", "4", "EZ4"],
        ["FA, phép thu hẹp có chuyển được không", "4", "FA1, FA2, FA4"],
        ["FB, cả quy trình sau khi thu hẹp", "4", "FB1, FB2, FB3"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Độ tin trung bình 59,8 phần trăm trên 16 phép thử thật, dự báo 6,4 lần trượt; em trượt 8. Cộng đêm thứ hai tới "
             "ba mươi hai: 520 phép thử thật, 165 sai, nói 61,6 phần trăm so với tỉ lệ đạt 68,3 phần trăm.",
             "Em mặc định danh mục có những cặp thừa theo nghĩa chung, bỏ ở đâu cũng tốt. Mỗi cohort có phần thừa của riêng nó "
             "và chúng không giao nhau. FB3 dạy một điều hẹp hơn: đừng bao giờ đặt mốc so sánh bằng chính con số nền đã làm "
             "tròn, vì khi ấy phép thử đo phép làm tròn chứ không đo điều mình hỏi."], top=4.3, height=2.4)


def conclusion(prs):
    s = blank(prs, "Điều treo cuối cùng đóng ở đây")
    body(s, ["Thu hẹp danh mục chỉ ăn ở nơi đo được nó và không ăn ở đâu khác. Một phép bỏ đáng 23 ô trên cohort ngoài và "
             "không tốn gì ở đó, còn phép bỏ cùng loại học ở nội bộ thì mất 17 ô khi đem sang.",
             "Nên bản giao nói: soát danh mục trên chính quần thể sẽ áp dụng, nếu có nhãn của quần thể ấy. Nếu không có thì "
             "dùng danh mục nền và chấp nhận ô báo nhầm, vì mọi cách sửa thử trong hai đêm vừa rồi hoặc không nổ hoặc không "
             "chuyển được.",
             "Đó là điều treo số 37, và nó đóng với câu trả lời không."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Dự án đang đứng ở đâu"], bold=True, spacing=0)
    body(s, ["Thứ giao được là một danh mục gene cộng một phép hậu kiểm sinh đôi, đã đo trên cả hai cohort, với giới hạn nay "
             "được gọi tên chứ không còn phải đoán."], top=5.7, height=0.6, spacing=6)


ORDER = [title, ey_slide, fa_slide, fb_slide, tally, conclusion]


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
