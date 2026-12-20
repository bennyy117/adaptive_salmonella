"""Deck 77, tieng Viet: dem thu muoi tam, cac dot CC, CD, CE (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck77_en.py.

  python code/gr1_era/build_deck77_vi.py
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
OUT = ROOT / "slides/77_labels_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Với chính nhãn của bài báo,", "luật thua ở một thuốc"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Tính trung gian là kháng, như tệp nhãn của bài báo, thì mô hình học thắng bảng tra ở amoxicillin clavulanate. Lý do là một "
        "họ gene mà danh mục cố ý bỏ ra.",
        "Cũng đêm nay: chỗ GCN của GR1 xếp ngược trong dòng lặp lại được, và báo nhầm streptomycin hóa ra là chuyện ngưỡng của nhãn.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười tám"])


def cc_table(prs):
    s = blank(prs, "Tính cả trung gian, mô hình thắng ở một thuốc")
    table(s, [
        ["Năm thuốc, 1.167 bộ gen", "Ca dương", "Luật: bỏ sót, báo nhầm", "L1 accessory ở 0,5", "L1 họ gene ở 0,5"],
        ["Nhãn dự án, chỉ kháng", "519", "22, 2", "53, 11", "30, 1"],
        ["Nhãn bài báo, tính trung gian", "606", "104, 2", "69, 25", "43, 6"],
        ["Trong đó amoxicillin clavulanate", "139", "73, 0", "7, 11", "5, 5"],
    ], top=1.5, first_col=4.0, row_h=0.55)
    body(s, ["Ở bốn thuốc kia luật vẫn thắng với cả hai cách gán nhãn. Ở amoxicillin clavulanate nó bỏ sót 73 trên 139 ca dương trong "
             "khi hai mô hình chỉ bỏ sót năm tới bảy, nên tính tổng lỗi thì mô hình hơn, 94 và 49 so với 106.",
             "Hai dự đoán của em trượt vì thước đo em chọn hỏng: luật chỉ gọi 66 bộ gen cho 139 ca dương, nên ở ngân sách của luật mọi "
             "phương pháp đều bỏ sót ít nhất 73."], top=4.0, height=2.8)


def cc_carb(prs):
    s = blank(prs, "Ca trung gian mang blaCARB, thứ danh mục bỏ ra")
    table(s, [
        ["Amoxicillin clavulanate, kết luận NARMS", "Trung gian, 68", "Kháng, 71", "Nhạy mà mang"],
        ["blaCARB", "64", "4", "5"],
        ["blaCMY", "0", "66", "0"],
        ["blaTEM", "2", "1", "45"],
    ], top=1.5, first_col=4.6, row_h=0.52)
    body(s, ["CARB bị clavulanate ức chế nên cho mức trung gian chứ không cho kháng, và danh mục bỏ nó khỏi lời gọi kháng là đúng. Với "
             "nhãn tính cả trung gian, mô hình chỉ đơn giản học blaCARB. Đoán đầu của em, blaTEM, sai: hai trên 68.",
             "Thêm blaCARB vào dòng AUG thì với nhãn bài báo tổng lỗi của luật còn 43, dưới 49 và 94. Điều đó tìm ra sau khi nhìn, nên "
             "cohort ngoài sẽ kiểm nó tiếp."], top=3.8, height=2.8)


def cd_table(prs):
    s = blank(prs, "Qua thời kỳ, chỗ xếp ngược vẫn còn, dòng vẫn thắng")
    table(s, [
        ["Diện tích ROC vượt thời kỳ, trung bình hai chiều", "GCN của GR1", "Bảng tra dòng"],
        ["Ampicillin", "0,807", "0,886"],
        ["Amoxicillin clavulanate", "0,802", "0,917"],
        ["Ceftriaxone", "0,656", "0,886"],
        ["Chloramphenicol", "0,660", "0,889"],
        ["Cefoxitin", "0,663", "0,845"],
    ], top=1.5, first_col=7.0, row_h=0.48)
    body(s, ["Trong dòng, GCN vượt thời kỳ lại xếp ngược, 0,454 trên 17.950 cặp. Và em đoán dòng không mang sang được qua thời kỳ; nó "
             "mang sang được, vì chỉ 6 tới 20 phần trăm bộ gen kiểm nằm ở cụm vắng mặt ở thời kỳ kia, và bảng tra hơn GCN ở mọi thuốc."],
         top=4.6, height=2.0)


def ce_table(prs):
    s = blank(prs, "Báo nhầm streptomycin là chuyện ngưỡng của nhãn")
    table(s, [
        ["Bộ gen luật gọi kháng", "Số bộ gen", "Nhãn nhạy", "Tỉ phần"],
        ["Nhãn từ chữ phòng thí nghiệm ghi", "203", "50", "0,246"],
        ["Nhãn từ MIC", "428", "6", "0,014"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["Trong 24 ô báo nhầm có MIC ghi được, 21 ô ở 16 hoặc 32 mg/L, riêng 32 là mười tám ô, mức mà chính ngưỡng MIC của dự án gọi "
             "kháng. Phòng thí nghiệm ghi nhạy đã dùng một ngưỡng cao hơn.",
             "Nên dòng aadA vào streptomycin đứng. Nhãn chữ cần ghi chuẩn và năm, và khi có cả hai thì nên tin MIC. Mười ba ô báo nhầm "
             "streptomycin của lô 4.2.7 thuộc về chuyện này."], top=3.6, height=2.8)


def tally(prs):
    s = blank(prs, "Chín dự đoán, bốn cái sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["CC, nhãn của bài báo", "4", "CC2, CC3, CC4", "không"],
        ["CD, GCN vượt thời kỳ", "2", "CD2", "không"],
        ["CE, báo nhầm streptomycin", "3", "không", "không"],
        ["Mười tám đêm, mọi đợt", "302", "84", "43"],
        ["Chỉ tính phép thử thật", "259", "80", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Độ tin đêm nay khớp: kỳ vọng sai 3,75, thực tế sai 4. Hai đoán làm sau cũng sai và được sửa ngay trong đêm: ca trung gian "
             "mang blaCARB chứ không mang blaTEM."], top=4.85, height=1.8)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Nói hẹp lại đêm nay"], bold=True, spacing=0)
    body(s, ["Kết luận trung tâm đứng với nhãn của dự án. Với nhãn của bài báo nó thua ở amoxicillin clavulanate, vì blaCARB."],
         top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Nhãn chữ streptomycin trái với nhãn MIC ở 32 mg/L. Chỗ GCN của GR1 xếp ngược trong dòng đứng cả khi qua thời kỳ."],
         top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["Ghi rõ định nghĩa nhãn cạnh mọi câu nói bảng tra hơn mô hình."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Tiếp theo"], bold=True, spacing=0)
    body(s, ["Kiểm dòng blaCARB ngoài mẫu trên cohort ngoài."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "77")


def dinh_chinh_20b(prs):
    """Them dem thu hai muoi: phan lam sau cua CC, CI va CE2 la tai phat hien."""
    _DC20B.slide(prs, blank, body, "77")


ORDER = [title, dinh_chinh_20, dinh_chinh_20b, cc_table, cc_carb, cd_table, ce_table, tally, conclusion]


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
