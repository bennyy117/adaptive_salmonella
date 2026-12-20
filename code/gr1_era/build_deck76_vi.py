"""Deck 76, tieng Viet: dem thu muoi bay, dinh chinh GR1 va cac dot BZ, CA, CB (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck76_en.py.

  python code/gr1_era/build_deck76_vi.py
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
OUT = ROOT / "slides/76_inside_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Trong cùng một dòng,", "GCN của GR1 xếp ngược"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Đêm nay mở đầu bằng một đính chính: GCN là kiến trúc của GR1 chuyển sang dữ liệu của bài báo, không phải mô hình "
        "của bài báo. Rồi ba đợt về tín hiệu trong dòng, triển khai từng năm với mô hình tốt nhất, và chuông báo khi đổi "
        "serovar.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười bảy"])


def correction(prs):
    s = blank(prs, "Trước hết, GCN là của GR1, không phải của bài báo")
    body(s, ["Deck 74 và 75 gọi nó là GCN của bài báo. Ghi chép của chính dự án nói khác: đó là kiến trúc GR1, vốn dùng protein "
             "đã lọc kháng thuốc và độc lực trên Klebsiella, áp vào dữ liệu Salmonella của bài báo. Bài báo cung cấp dữ liệu, "
             "không cung cấp mô hình.",
             "Điều đó tách phát hiện đêm qua làm hai. Đồ thị không có gene kháng thu nhận nào là do cách chuyển dữ liệu, vì dữ "
             "liệu này không cho lọc kháng thuốc và bộ protein tham chiếu không chứa gene plasmid. Nút không có định danh mới là "
             "thiết kế của GR1. Cả hai deck nay có slide đính chính; mọi con số vẫn đứng."], top=1.5, height=5.0)


def bz_table(prs):
    s = blank(prs, "Trong một dòng, thứ tự của nó chỉ ngược chiều")
    table(s, [
        ["Diện tích ROC trong cùng cụm dòng", "Cụm thô, 1.872 cặp", "Cụm mịn, 830 cặp"],
        ["GCN của GR1", "0,397", "0,309"],
        ["Năm con số đồ thị", "0,376", "0,302"],
        ["Cùng nút, có tên", "0,649", "0,571"],
        ["Ma trận accessory", "0,900", "0,818"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["Không phải tung đồng xu mà tệ hơn: trong một dòng, GCN xếp bộ gen kháng thấp hơn bộ gen nhạy, trong khi dòng giải "
             "thích 60 phần trăm phương sai điểm của nó.",
             "Em đoán bộ gen kháng có ít nút hơn và đoán sai: từng con số đồ thị riêng lẻ đều quanh 0,5 trong cụm. Chỗ đảo chiều "
             "nằm ở tổ hợp mà mô hình học được."], top=4.3, height=2.4)


def ca_table(prs):
    s = blank(prs, "Huấn luyện lại hằng năm, mô hình họ gene chỉ kém bảy ô")
    table(s, [
        ["Năm kiểm", "Ca kháng", "Luật: bỏ sót, báo nhầm", "Chỉ 30 họ", "Accessory cộng họ"],
        ["2017", "98", "1, 3", "4, 3", "5, 3"],
        ["2018", "130", "1, 1", "4, 1", "7, 3"],
        ["2019", "116", "7, 1", "8, 1", "8, 1"],
        ["2020 tới 2022", "164", "0, 2", "0, 1", "3, 2"],
        ["Sáu năm", "508", "9, 7", "16, 6", "23, 9"],
    ], top=1.5, first_col=2.4, row_h=0.5)
    body(s, ["Chỉ được cho đúng đầu vào của luật, mô hình thưa bỏ sót 16 so với 9 của luật và báo nhầm ít hơn một ô. Thêm ma trận "
             "accessory làm nó tệ đi, 23, lại là chuyện cột đánh dấu của đêm qua.",
             "Nên mô hình tốt nhất dự án có đến gần bảng tra mà không vượt được, và bảng tra không cần huấn luyện."],
         top=4.7, height=2.2)


def cb_table(prs):
    s = blank(prs, "Khi đổi serovar, chuông kêu đúng chỗ mô hình hỏng")
    table(s, [
        ["Serovar giữ lại", "Bất đồng nền", "Triển khai", "Tỉ số", "Mức phạt serovar"],
        ["Infantis", "0,0013", "0,0203", "16,3", "0,0273"],
        ["Heidelberg", "0,0040", "0,0127", "3,2", "0,0119"],
        ["Anatum", "0,0023", "0,0043", "1,9", "không"],
        ["Năm serovar khác", "0,0027 tới 0,0033", "0 tới 0,0024", "0 tới 0,8", "không"],
    ], top=1.5, first_col=3.2, row_h=0.5)
    body(s, ["Gộp lại chuông kêu 1,94 lần, và to nhất đúng ở hai serovar mô hình hỏng. Nhưng hệ số tương quan hạng em chốt là 0,37, "
             "dưới ngưỡng 0,5: sáu serovar không có mức phạt nào để xếp, và Anatum kêu mà không có mức phạt. CB2 trượt, và em giữ "
             "nguyên phép đo đã chọn."], top=4.2, height=2.2)


def tally(prs):
    s = blank(prs, "Mười một dự đoán, ba cái sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BZ, tín hiệu trong dòng", "4", "không", "không"],
        ["CA, triển khai từng năm với họ gene", "4", "CA2, CA4", "không"],
        ["CB, chuông khi đổi serovar", "3", "CB2", "không"],
        ["Mười bảy đêm, mọi đợt", "293", "80", "43"],
        ["Chỉ tính phép thử thật", "250", "76", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Độ tin lần này gần hơn: theo độ tin em ghi thì kỳ vọng sai chừng 4,65, thực tế sai 3. CA4 trượt vì hòa ở 0, điều đáng "
             "lẽ em phải thấy trước."], top=4.85, height=1.6)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đính chính đêm nay"], bold=True, spacing=0)
    body(s, ["GCN là kiến trúc GR1 trên dữ liệu của bài báo, không phải mô hình của bài báo; deck 74 và 75 có slide đính chính."],
         top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Trong một dòng, GCN của GR1 xếp ngược. Huấn luyện lại hằng năm, mô hình thưa trên đúng đầu vào của luật bỏ sót 16 so "
             "với 9. Chuông báo chỉ đúng các serovar mô hình hỏng."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["Tách riêng hai phát hiện về GCN: thiếu gene kháng là do cách chuyển dữ liệu, thiếu định danh nút là do thiết kế GR1."],
         top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Các bộ gen đánh dấu gửi phòng giữ chủng, và một phiên bản chú giải."], top=6.55, height=0.5, spacing=8)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "76")


ORDER = [title, correction, dinh_chinh_20, bz_table, ca_table, cb_table, tally, conclusion]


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
