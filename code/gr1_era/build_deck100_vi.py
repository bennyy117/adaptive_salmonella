"""Deck 100, tieng Viet: dem thu bon muoi mot, muoi ba luot giai trinh tu bi xoay mot vi tri (29/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/100_rotated_runs_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mười ba lượt giải trình tự", "bị xoay một vị trí"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm qua các bản ghi lệch trông như thể bộ gen và bản ghi đã trượt nhau một chỗ. Đêm nay em dùng mô hình ấy để đoán bộ gen của hai bản "
        "ghi em chưa từng mở, và cả hai ra đúng như đoán. Danh sách lượt chạy của dự án sau đó cho thấy mười ba lượt liền nhau của một lô FDA "
        "năm 2012 mà bộ gen lượt nào cũng khớp serovar ghi của lượt kế tiếp, lượt cuối khớp lượt đầu. Thư viện hay bản ghi đã lệch, dữ liệu công khai "
        "không cho biết.",
        "Hai bộ gen em từng gọi là không phải Salmonella hóa ra là Salmonella phân loài arizonae.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["29/12/2026, đêm thứ bốn mươi mốt"])


def fw_slide(prs):
    s = blank(prs, "Mô hình trượt đoán đúng hai bộ gen chưa mở")
    table(s, [
        ["Dự đoán", "Độ tin", "Kết quả"],
        ["FW1, bộ gen của bản ghi chưa mở thứ nhất là Enteritidis", "50", "đạt"],
        ["FW2, bộ gen của bản ghi chưa mở thứ hai là Enteritidis", "50", "đạt"],
        ["FW3, bản ghi chưa mở thứ nhất ghi Saintpaul", "40", "trượt, ghi Typhimurium"],
    ], top=1.45, first_col=6.6, row_h=0.50)
    body(s, ["Mỗi dự đoán đạt chỉ có chừng năm phần trăm cơ hội đúng vì may, bằng tỉ lệ Enteritidis trong các bản ghi quanh nó. FW3 trượt theo "
             "đúng chữ đã chốt, nhưng vì một lý do ủng hộ mô hình: bộ gen đứng trước nó là bộ gen Typhimurium, mà quy tắc tám serovar của em chỉ "
             "gọi được là Saintpaul, và bản ghi chưa mở ấy quả thật ghi Typhimurium."], top=3.7, height=2.8)


def rot_slide(prs):
    s = blank(prs, "Bộ gen mỗi lượt khớp bản ghi kế tiếp")
    rows = [["Lượt", "Bản ghi ghi là", "Bộ gen", "Lượt kế tiếp ghi là"],
            ["1", "Infantis", "arizonae", "arizonae"],
            ["2", "arizonae", "Heidelberg", "Heidelberg"],
            ["3", "Heidelberg", "Typhimurium", "Typhimurium"],
            ["4", "Typhimurium", "Enteritidis", "Enteritidis"],
            ["5", "Enteritidis", "Heidelberg", "Heidelberg"],
            ["6", "Heidelberg", "arizonae", "arizonae"],
            ["7", "arizonae", "arizonae", "arizonae"],
            ["8", "arizonae", "Enteritidis", "Enteritidis"],
            ["9", "Enteritidis", "Saintpaul", "Saintpaul"],
            ["10", "Saintpaul", "Enteritidis", "Enteritidis"],
            ["11", "Enteritidis", "Kentucky", "Kentucky"],
            ["12", "Kentucky", "Heidelberg", "Heidelberg"],
            ["13", "Heidelberg", "Infantis", "Infantis, lượt đầu"]]
    table(s, rows, top=1.25, first_col=1.6, row_h=0.36)


def fy_slide(prs):
    s = blank(prs, "Bộ gen và bản ghi lệch nhau một vị trí")
    body(s, ["Cả 13 trên 13 bộ gen khớp serovar ghi của lượt kế tiếp, tính lượt cuối với lượt đầu, và chỉ một bộ gen khớp bản ghi của chính nó, do "
             "hai chủng arizonae đứng liền nhau. Lượt đầu là một chủng từ sườn heo nằm ngoài dãy số của các lượt còn lại, và lượt ngay sau nhóm bỏ "
             "qua một số chủng, nên mười ba mẫu này được xử lý như một bộ. Các lượt ngay ngoài bộ khớp bản ghi của chính chúng, 8 trên 8.",
             "Cơ sở dữ liệu không làm lệch gì: tám lượt chạy được kiểm đều thuộc đúng BioSample của chúng, và tám BioSample ấy ghi cùng serovar với "
             "BV BRC (FY1, FY2). Gene kháng đi theo bộ gen, nên bộ gen Saintpaul mang blaTEM 1 và tet(A) nằm dưới một chủng Enteritidis mà kháng "
             "sinh đồ nói nhạy. Hoặc mỗi thư viện chứa DNA của chủng kế tiếp, hoặc bảng metadata trượt một hàng; dữ liệu công khai không phân biệt "
             "được, và chưa có gì được xác nhận ở phòng thí nghiệm."], top=1.45, height=5.2)


def fx_slide(prs):
    s = blank(prs, "MLST đồng ý với phép gọi k mer")
    table(s, [
        ["Bản ghi ngoài", "MLST phân giải được", "Lệch theo MLST"],
        ["Lệch, quy tắc đã chốt", "10", "10"],
        ["Lệch, quy tắc đa số hậu nghiệm", "14", "14"],
        ["Không lệch", "2377", "4"],
    ], top=1.45, first_col=5.6, row_h=0.50)
    body(s, ["FX1 tới FX3 đạt. FX4 trượt: bản ghi lệch theo MLST không dày hơn ở bộ gen có ô sai, 1 trên 68 so với 13 trên 2.319, vì phần lớn bản "
             "ghi lệch có ô sai mang ST của serovar ngoài tám serovar, ST19 Typhimurium và ST869 arizonae, mà quy tắc dựng từ chính cohort không "
             "phân giải được."], top=3.7, height=2.8)


def fz_slide(prs):
    s = blank(prs, "Hai bộ gen lạ là Salmonella arizonae")
    body(s, ["Hai bản ghi mang một bộ gen chỉ chứa 18 phần trăm k mer của bộ gen tham chiếu Typhimurium. Em đoán đó là Escherichia coli, có khi là "
             "chủng kiểm chuẩn của kháng sinh đồ, và cả hai lần đoán đều trượt: chúng chứa 1,5 phần trăm k mer của E. coli và 80 phần trăm k mer "
             "của một bộ gen tham chiếu Salmonella arizonae. Cả hai là ST869, như hai bộ gen nữa trong bộ bị xoay.",
             "Điều này đính chính đêm thứ ba mươi tư và ba mươi chín, vốn gọi chúng là không phải Salmonella: ngưỡng của em đo khoảng cách tới phân "
             "loài enterica, không tới loài. Bốn bản ghi khác của chủng Enteritidis hoặc Heidelberg, ba chủng nhạy và một chủng kháng ba thuốc, mang bộ "
             "gen kiểu Typhimurium có gene kháng, tổng cộng 15 ô báo nhầm."], top=1.45, height=5.2)


def tally(prs):
    s = blank(prs, "Mười bốn dự đoán, năm sai")
    table(s, [
        ["Đợt", "Dự đoán", "Đạt", "Trượt", "Không phải phép thử"],
        ["FW, mô hình trượt trên bản ghi chưa mở", "5", "2", "1", "2"],
        ["FX, MLST so với phép gọi k mer", "4", "3", "1", "0"],
        ["FY, chuỗi metadata", "3", "2", "1", "0"],
        ["FZ, bộ gen lạ là gì", "2", "0", "2", "0"],
    ], top=1.35, first_col=5.4, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới bốn mươi mốt: 598 phép thử thật, 191 sai."], top=4.3, height=0.8)


def conclusion(prs):
    s = blank(prs, "Điều này thêm gì cho bài")
    body(s, ["Lần đầu tiên, một cơ chế cụ thể của chuyện canh cấy đem giải trình tự không phải canh cấy đem đo được chỉ ra tới từng lượt chạy, và "
             "được kiểm bằng dự đoán trên bản ghi em chưa mở. Trong lô ấy nó giải thích ba bộ gen có ô sai, chín ô sai, và cùng kiểu bản ghi ấy giải "
             "thích thêm 15 ô báo nhầm ở nơi khác.",
             "Phép kiểm thực tế rất đơn giản: so serovar hoặc ST suy từ bộ gen với serovar ghi trong bản ghi trước khi ghép bộ gen với kháng sinh đồ."],
         top=1.45, height=4.0)


ORDER = [title, fw_slide, rot_slide, fy_slide, fx_slide, fz_slide, tally, conclusion]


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
