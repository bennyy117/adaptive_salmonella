"""Deck 78, tieng Viet: dem thu muoi chin, cac dot CG, CH, CI (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck78_en.py.

  python code/gr1_era/build_deck78_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT / "code/gr1_era"))
import dinh_chinh_20_vi as _DC20  # noqa: E402
import dinh_chinh_20b_vi as _DC20B  # noqa: E402
OUT = ROOT / "slides/78_sources_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Tính trung gian là kháng thì", "một thuốc lật ở cả hai cohort"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Ở cả cohort ngoài, tính trung gian là kháng thì mô hình thắng bảng tra ở amoxicillin clavulanate, lần này qua blaTEM ở Saintpaul.",
        "Cũng đêm nay: nhãn chữ mang chừng gấp đôi sai số của luật, và trong cùng một dòng luật phân biệt tốt nhất.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười chín"])


def ci_table(prs):
    s = blank(prs, "Ngoài Typhimurium, trung gian cũng lật AUG")
    table(s, [
        ["Cohort ngoài, chín thuốc", "Luật, tổng lỗi", "Mô hình họ gene, tổng lỗi"],
        ["Nhãn dự án, bỏ trung gian", "157", "150"],
        ["Tính trung gian là kháng", "302", "251"],
        ["Trong đó AUG bỏ sót, trên 270 ca dương", "108", "53"],
    ], top=1.5, first_col=5.6, row_h=0.55)
    body(s, ["Tính trung gian còn đưa vào 1.410 bản ghi MIC AUG mà nhãn dự án chưa từng dùng, và trên đó luật bỏ sót 108 ca dương. Nên sự "
             "phụ thuộc vào định nghĩa nhãn không phải chuyện riêng của Typhimurium.",
             "Hai trong ba dự đoán của em rỗng do cách dựng: trên các ô có cả hai nhãn, hai cách gán trùng nhau, vì chỉ ô trung gian là khác. "
             "Em đếm chúng là dự đoán nhưng không là phép thử."], top=4.0, height=2.8)


def ci_genes(prs):
    s = blank(prs, "Ở đây ca trung gian mang blaTEM, phần lớn ở Saintpaul")
    table(s, [
        ["Ca dương AUG luật bỏ sót, cohort ngoài", "Ca bỏ sót mang", "Ca âm mang"],
        ["blaTEM", "93", "199"],
        ["blaHERA", "17", "6"],
        ["blaCARB", "1", "1"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["93 trên 108 ca có MIC 16, đúng mức trung gian; 83 là Saintpaul và 19 là Heidelberg. Trong cohort Typhimurium nội bộ, vai ấy do "
             "blaCARB đóng. Clavulanate ức chế cả hai enzym, nên cả hai cho mức trung gian chứ không cho kháng.",
             "Nhưng ở đây blaTEM không phải dấu sạch: 199 bộ gen âm tính cũng mang nó. Và dòng blaCARB không kiểm ngoài mẫu được, vì chỉ hai bộ "
             "gen ngoài mang nó có MIC AUG."], top=3.8, height=2.8)


def cg_table(prs):
    s = blank(prs, "Nhãn chữ mang chừng gấp đôi sai số của luật")
    table(s, [
        ["Chín thuốc, cohort ngoài", "Luật gọi kháng", "Tỉ lệ báo nhầm", "Ca kháng", "Tỉ lệ bỏ sót"],
        ["Nhãn từ chữ phòng thí nghiệm ghi", "746", "0,0563", "730", "0,0356"],
        ["Nhãn từ MIC", "1.746", "0,0292", "1.733", "0,0219"],
    ], top=1.5, first_col=4.0, row_h=0.55)
    body(s, ["Mẫu hình của streptomycin đúng về hướng, không đúng về độ lớn: báo nhầm gấp 1,93, bỏ sót gấp 1,63. Dự đoán ít nhất gấp đôi của em "
             "trượt trong gang tấc.",
             "Gentamicin là ca rõ nhất, 22 báo nhầm trên 77 lời gọi trên nhãn chữ so với 17 trên 221 ở nhãn MIC, rồi tới chloramphenicol; nalidixic "
             "acid thì ngược lại. Một phép soát rẻ: ô nào luật bất đồng với nhãn chữ thì tìm MIC trước khi tin nhãn."], top=3.6, height=2.9)


def ch_table(prs):
    s = blank(prs, "Trong một dòng, luật phân biệt tốt nhất, sát nút")
    table(s, [
        ["Diện tích ROC trong cụm dòng, bảy thuốc, 52.645 cặp", "Giá trị"],
        ["Bảng tra gene", "0,895"],
        ["L1 trên ma trận accessory", "0,865"],
        ["L1 trên 30 họ gene", "0,834"],
        ["Để so, GCN của GR1 trên tập kiểm của nó", "0,397"],
    ], top=1.5, first_col=8.6, row_h=0.5)
    body(s, ["Luật thắng trong dòng ở sáu trên bảy thuốc, nhưng không tới 0,93 như em đoán. Bảng tra cho điểm 0 hoặc 1, nên mỗi bộ gen kháng nó "
             "bỏ sót trong một dòng lớn thành cả một loạt cặp hòa."], top=4.3, height=1.8)


def tally(prs):
    s = blank(prs, "Chín dự đoán, bốn sai, hai rỗng")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["CG, nguồn nhãn", "3", "CG1", "không"],
        ["CH, phân biệt trong dòng", "3", "CH1, CH3", "không"],
        ["CI, trung gian ở cohort ngoài", "3", "CI1", "CI2, CI3 rỗng"],
        ["Mười chín đêm, mọi đợt", "311", "88", "45"],
        ["Chỉ tính phép thử thật", "266", "84", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Hai thí nghiệm với GCN của GR1 vẫn đang huấn luyện khi em viết: một bản cho mỗi nút một định danh, bản kia thêm cả các họ gene kháng "
             "làm nút. Chúng thuộc về deck sau."], top=4.85, height=1.8)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Nói hẹp lại đêm nay"], bold=True, spacing=0)
    body(s, ["Kết luận trung tâm phụ thuộc định nghĩa nhãn ở cả hai cohort, lần nào cũng qua amoxicillin clavulanate."],
         top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Nhãn chữ làm sai số của luật gấp đôi, một đích rẻ cho việc soát nhãn. Trong dòng, luật phân biệt tốt nhất."],
         top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["So bảng tra với mô hình theo cả hai cách gán nhãn, và nói gene nào gây ra chỗ khác."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Đang chạy"], bold=True, spacing=0)
    body(s, ["GCN của GR1 có định danh nút, và có thêm họ gene kháng làm nút."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "78")


def dinh_chinh_20b(prs):
    """Them dem thu hai muoi: phan lam sau cua CC, CI va CE2 la tai phat hien."""
    _DC20B.slide(prs, blank, body, "78")


ORDER = [title, dinh_chinh_20, dinh_chinh_20b, ci_table, ci_genes, cg_table, ch_table, tally, conclusion]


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
