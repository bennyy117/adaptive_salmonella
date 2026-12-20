"""Deck 91, tieng Viet: dem thu ba muoi mot, dot EU toi EX (18/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/91_false_alarms_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Không thứ gì bắt được ô báo nhầm,", "và giờ em biết vì sao"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm qua để lại đúng một lỗ hổng. Phép hậu kiểm lấy lại 58,6 phần trăm ô mà luật bỏ sót và 5,6 phần trăm ô báo nhầm, "
        "mà trên tám serovar thì báo nhầm chiếm 71 trên 100 ô sai. Đêm nay em đi tìm thứ bắt được chúng. Em không tìm ra, và "
        "lý do mới chính là kết quả.",
        "84,5 phần trăm ô báo nhầm nằm trên bộ gen mà serovar và tập allele của nó chưa từng xuất hiện trước đó. Phép kiểm "
        "không mù vì kho đồng ý với nhãn. Nó mù vì không có kho. Mọi công cụ của dự án đều cần kho có bằng chứng về chính kiểu "
        "gen hoặc chính họ gene ấy.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["18/12/2026, đêm thứ ba mươi mốt"])


def eu_slide(prs):
    s = blank(prs, "Chúng tập trung vào vài chỗ")
    table(s, [
        ["Thuốc và họ gene", "Số ô báo nhầm", "Tỉ lệ trong 71"],
        ["ceftriaxone, blaHERA", "23", "0,3239"],
        ["sulfisoxazole, sul", "12", "0,1690"],
        ["tetracycline, tet", "10", "0,1409"],
        ["chloramphenicol, floR", "7", "0,0986"],
        ["cefoxitin, blaCMY", "6", "0,0845"],
    ], top=1.45, first_col=6.4, row_h=0.47)
    body(s, ["Cả bốn dự đoán của đợt EU đạt. Ba cặp đứng đầu chiếm 63,4 phần trăm. Tỉ lệ báo nhầm chênh 5,61 lần giữa các "
             "serovar, và 98,6 phần trăm số ô ấy mang đúng một họ gene trong danh mục, nên không phải chuyện nhiều cơ chế "
             "chồng lên nhau.",
             "Cặp đứng đầu là ceftriaxone với blaHERA, cũng chính là cặp duy nhất mà phép soát hằng năm của đêm qua bỏ đi. Hai "
             "đường độc lập chỉ vào cùng một họ gene."], top=4.4, height=2.2)


def ev_slide(prs):
    s = blank(prs, "Em đoán sai cơ chế")
    table(s, [
        ["Trạng thái nhóm trong kho của bộ gen ấy", "Ô báo nhầm", "Ô bỏ sót", "Mọi ô"],
        ["Rỗng, chưa từng có bộ gen nào như thế", "0,8451", "0,4138", "0,3104"],
        ["Nhất quán, cả nhóm cùng nhãn với ô ấy", "0,0986", "0,0000", "0,6554"],
        ["Có nhãn khác, tức ô bị đánh dấu", "0,0563", "0,5862", "0,0342"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["Em đoán phép kiểm mù vì kho đồng ý với nhãn. Ba trên bốn dự đoán của đợt EV trượt, và dòng đầu bảng là lý do: "
             "kho rỗng ở 84,5 phần trăm ô báo nhầm, so với 41,4 phần trăm ô bỏ sót. Luật gọi quá tay đúng trên kiểu gen "
             "mà nó chưa từng thấy.",
             "Chỗ sai nằm ở thủ tục. Em dựng ba dự đoán quanh một cơ chế em tự nghĩ ra và không dựng dự đoán nào cho cơ chế "
             "đối thủ nằm ngay cạnh nó trong cùng một bảng."], top=4.4, height=2.3)


def ew_ex_slide(prs):
    s = blank(prs, "Hai cách sửa cùng hỏng vì một lý do")
    table(s, [
        ["Cách thử", "Số ô đánh dấu hoặc soát lại", "Ô báo nhầm sửa hoặc bắt được"],
        ["Danh mục riêng theo serovar, học từ quá khứ của chính nó", "6.212 ô được soát lại", "2 trên 71"],
        ["Cờ gene yếu, họ gene thường đi cùng nhãn không kháng", "2 ô đánh dấu", "2 trên 71"],
        ["Cờ sinh đôi, để so", "265 ô đánh dấu", "4 trên 71"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["EW2, EW3, EX1, EX2, EX4 đều trượt. Danh mục riêng theo serovar đưa tổng ô sai từ 100 xuống 98. Cờ gene yếu nổ "
             "đúng hai lần trên 7.742 ô, vì nó đòi kho phải có mười bộ gen mang họ ấy trong chính serovar ấy mới dám gọi họ "
             "ấy là yếu.",
             "Cả hai đều cần kho có bằng chứng về chính thứ đang được phán, mà ô báo nhầm lại dồn đúng vào chỗ kho không có "
             "gì. EX3 em không chấm: một con số giá tính trên hai ô đánh dấu không phải phép đo."], top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, tám sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EU, ô báo nhầm là của ai", "4", "không"],
        ["EV, vì sao phép hậu kiểm mù với chúng", "4", "EV2, EV3, EV4"],
        ["EW, danh mục riêng theo serovar", "4", "EW2, EW3"],
        ["EX, một cờ dựng riêng cho ô báo nhầm", "4", "EX1, EX2, EX4, và EX3 không phải phép thử"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Tỉ lệ đạt 0,4667, thấp thứ tư trong ba mươi đêm. Độ tin trung bình 61,5 phần trăm trên 15 phép thử thật, dự báo "
             "5,8 lần trượt; em trượt 8. Cộng đêm thứ hai tới ba mươi mốt: 504 phép thử thật, 157 sai, nói 61,6 phần trăm so "
             "với tỉ lệ đạt 68,9 phần trăm.",
             "Cả tám chỗ sai cùng một hình dạng. Em thiết kế hai công cụ trước khi mô tả xong dữ liệu mà chúng phải làm việc "
             "trên. Đáng lẽ phải đọc kỹ đợt EU và EV rồi mới chốt EW và EX."], top=4.3, height=2.3)


def conclusion(prs):
    s = blank(prs, "Bản giao phải nói gì")
    body(s, ["Nói thẳng. Quy trình lấy lại được chừng ba trên năm ô mà luật bỏ sót, và không có gì lấy lại được ô báo nhầm.",
             "Ô báo nhầm là giá phải trả khi mang một danh mục gene sang quần thể nó chưa từng thấy. 84,5 phần trăm trong số "
             "đó rơi vào kiểu gen không có tiền lệ trong kho, mà đó đúng là chỗ mọi công cụ ở đây hóa mù.",
             "Cần gạt duy nhất còn lại là thu hẹp danh mục, và việc ấy đổi ô báo nhầm lấy ô bỏ sót. Ceftriaxone với blaHERA là "
             "họ gene duy nhất mà phép đổi ấy trông đáng làm, theo hai đường đếm độc lập."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Thu hẹp danh mục để bỏ blaHERA cho ceftriaxone có đáng không, tính trên cả hai cohort."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, eu_slide, ev_slide, ew_ex_slide, tally, conclusion]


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
