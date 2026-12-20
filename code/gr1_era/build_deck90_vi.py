"""Deck 90, tieng Viet: dem thu ba muoi, dot EQ toi ET (17/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/90_eight_serovars_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Trên tám serovar, quy trình vẫn chạy,", "và cắt được một nửa so với trước"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm thứ hai mươi bảy đo bản giao trên một serovar và 1.379 ô. Đêm nay nó chạy trên 7.742 ô của 2.463 bộ gen, tám "
        "serovar, từ 2002 tới 2024, theo đúng thứ tự thời gian, với danh mục soát ở cohort kia nên không rò rỉ. Nó cắt 21 phần "
        "trăm số ô sai chứ không phải 40, và tốn 12,6 lần đo lại mỗi ô sai chứ không phải 3,8.",
        "Lý do hiện ra ngay khi tách loại lỗi. Nó bắt 58,6 phần trăm ô mà luật bỏ sót và 5,6 phần trăm ô báo nhầm, mà ở cohort "
        "ngoài thì báo nhầm chiếm 71 trên 100 ô sai, so với 11 trên 49 ở nội bộ. Nó là phép kiểm cho một loại lỗi, và ở đây "
        "loại kia mới là đa số.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["17/12/2026, đêm thứ ba mươi"])


def eq_slide(prs):
    s = blank(prs, "Cờ chuyển được sang cohort khác")
    table(s, [
        ["Chạy theo thứ tự thời gian, bản hạn chế", "Nội bộ, một serovar", "Ngoài, tám serovar"],
        ["Số ô được chấm", "1.379", "7.742"],
        ["Tỉ lệ ô bị đánh dấu", "0,0167", "0,0342"],
        ["Ca luật bỏ sót bắt được", "14 trên 16", "17 trên 29"],
        ["Đo lại mỗi ô sai lấy lại được", "3,8", "12,6"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Cả bốn dự đoán của đợt EQ đạt. Sáu trên tám serovar lấy lại được ít nhất một ô sai, đúng bằng ngưỡng em đặt.",
             "Một điều về cách chấm cần nói thẳng. Mọi con số ngoài của các đêm trước đều dùng danh mục soát trên chính cohort "
             "ngoài, tức chấm một luật trên chính dữ liệu đã dạy nó. Ở đây danh mục soát trên cohort nội bộ. Làm cho đúng tốn "
             "100 ô sai thay vì 77."], top=4.4, height=2.2)


def er_slide(prs):
    s = blank(prs, "Nó là phép kiểm cho một loại lỗi")
    table(s, [
        ["Chạy đủ bảy bước", "Nội bộ", "Ngoài"],
        ["Ô sai trước", "15", "100"],
        ["Lần đo lại", "23", "265"],
        ["Ô sai còn lại", "9", "79"],
        ["Tỉ lệ cắt", "0,4000", "0,2100"],
        ["Tỉ lệ ô báo nhầm trong tổng ô sai", "0,2245", "0,7100"],
    ], top=1.45, first_col=7.4, row_h=0.47)
    body(s, ["ER2 và ER3 đạt. ER1 và ER4 trượt: em đoán cắt được ít nhất 30 phần trăm và ít nhất một serovar sạch, thực tế là "
             "21 phần trăm và không serovar nào. Dòng cuối giải thích tất cả. Phép kiểm sinh đôi tìm ô có bộ gen giống hệt một "
             "bộ gen được gọi khác, mà đó đúng là hình dạng của ô bỏ sót. Ô báo nhầm, nơi danh mục gọi một gene không gây "
             "kháng trong nền ấy, không để lại dấu vết như thế.",
             "Đáng lẽ em phải đếm thành phần của lỗi trước khi chốt mức cắt, chứ không chỉ đếm số lỗi."], top=4.6, height=2.3)


def es_slide(prs):
    s = blank(prs, "Giữ điều kiện serovar")
    table(s, [
        ["Cùng tập ô, cùng danh mục", "Ô đánh dấu", "Ô sai bắt được", "Đo lại mỗi ô sai"],
        ["Sinh đôi phải cùng serovar", "265", "21", "12,6"],
        ["Bỏ điều kiện serovar", "348", "21", "16,6"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["ES2 và ES3 đạt, ES1 và ES4 trượt ở chỗ độ lớn: em đoán bản rộng đánh dấu nhiều hơn một nửa, thực tế nhiều hơn 31 "
             "phần trăm.",
             "Câu trả lời thực dụng sắc hơn câu mà đêm thứ hai mươi tám rút ra từ cặp. Bỏ điều kiện serovar tốn thêm 83 lần đo "
             "lại và lấy lại được đúng không ô sai nào. Giữ nó."], top=4.0, height=2.2)


def et_slide(prs):
    s = blank(prs, "Ở đây soát lại hằng năm có giúp, chút ít")
    table(s, [
        ["7.742 ô, 24 năm được chấm", "Ô sai"],
        ["Danh mục cố định, soát trên cohort nội bộ", "100"],
        ["Soát lại mỗi năm trên kho ngoài", "94"],
        ["Số cặp khác nhau giữa hai danh mục, gộp mọi năm", "1"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["ET1, ET2, ET4 đạt. Em đã đổi chiều dự đoán so với đêm thứ hai mươi bảy, vì kho ngoài lớn hơn và có tám serovar, "
             "và đổi đúng. ET3 em không chấm: luật rỗng của chính bản chốt đòi từ năm cặp khác nhau, mà chỉ có một.",
             "Cặp duy nhất ấy là ceftriaxone với blaHERA, danh mục nội bộ giữ còn kho ngoài thì bỏ. Toàn bộ phần hơn sáu ô đến "
             "từ đúng họ gene ấy. Bản sửa danh mục tháng trước cũng loại đúng cặp này khi soát trên cohort ngoài, nên ba đường "
             "độc lập cùng chỉ vào một chỗ."], top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, bốn sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EQ, cờ trên tám serovar", "4", "không"],
        ["ER, cả quy trình từ đầu tới cuối", "4", "ER1, ER4"],
        ["ES, điều kiện serovar, theo thời gian", "4", "ES1, ES4"],
        ["ET, soát lại danh mục hằng năm", "4", "ET3 không phải phép thử"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Độ tin trung bình 59,5 phần trăm trên 15 phép thử thật, dự báo 6,1 lần trượt; em trượt 4. Cộng đêm thứ hai tới "
             "ba mươi: 489 phép thử thật, 149 sai, nói 61,6 phần trăm so với tỉ lệ đạt 69,5 phần trăm.",
             "ER1 là lần thứ năm em chốt một phép so mà chưa đếm thứ nó chạy trên. Lần này thứ phải đếm không phải số lỗi mà "
             "là thành phần của lỗi."], top=4.3, height=2.2)


def conclusion(prs):
    s = blank(prs, "Bản giao giờ phải nói gì")
    body(s, ["Trích cả hai cặp số. Trên một serovar với danh mục soát ở nơi khác, quy trình cắt ô sai từ 15 xuống 9 với 23 lần "
             "đo lại. Trên tám serovar, nó cắt 100 xuống 79 với 265 lần đo lại.",
             "Nói rõ nó là gì. Nó là phép kiểm cho ô mà luật bỏ sót, nơi nó lấy lại được chừng ba trên năm. Nó gần như không "
             "động tới ô báo nhầm, mà tỉ lệ báo nhầm lại lớn lên khi mang danh mục sang quần thể mới.",
             "Giữ điều kiện serovar, vì bỏ nó tốn 83 lần đo lại mà không lấy lại được gì. Chỉ soát lại danh mục ở nơi kho lớn "
             "và nhiều serovar, và ngay ở đó cũng chỉ nên chờ đợi chênh lệch bằng đúng một họ gene."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Có thứ gì bắt được ô báo nhầm không, điều chưa đêm nào của dự án tìm ra."], top=5.7, height=0.6, spacing=6)


ORDER = [title, eq_slide, er_slide, es_slide, et_slide, tally, conclusion]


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
