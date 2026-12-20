"""Deck 74, tieng Viet: dem thu muoi lam, cac dot BT, BU, BV (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck74_en.py.

  python code/gr1_era/build_deck74_vi.py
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
OUT = ROOT / "slides/74_markers_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mức phạt chiều xuôi là cột đánh dấu,",
                                    "và luật vẫn thắng mọi năm"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Đêm nay giải thích vì sao mô hình em khuyến nghị mất xếp hạng ở chiều xuôi thời gian, chạy lại một lần "
        "triển khai từng năm một, và cuối cùng trao cho GCN của bài báo đúng ngân sách gọi kháng của luật.",
        "Mười ba dự đoán có chốt trước và không cái nào sai, điều nghe thì hay hơn thực chất.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười lăm"])


def bt_cross(prs):
    s = blank(prs, "Có họ gene thì mức phạt chiều xuôi biến mất")
    table(s, [
        ["Chiều xuôi, chỗ cắt bằng nhau, bỏ sót: vượt thời kỳ so với ngẫu nhiên", "Accessory", "Cộng 30 họ",
         "30 họ một mình"],
        ["Chloramphenicol, sulfisoxazole, tetracycline", "40 so với 18", "7,9 so với 8,0", "8,4 so với 9,0"],
        ["Bốn thuốc beta lactam", "25 so với 14", "15 so với 10", "10,8 so với 11,0"],
        ["Cả bảy thuốc", "65 so với 32", "22,9 so với 18,0", "19,3 so với 20,0"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["Ba thuốc ở hàng đầu là phép thử thật: gene cơ chế của chúng vốn đã có trong ma trận accessory, và "
             "chúng mang mức phạt chiều xuôi lớn nhất. Có thêm ba mươi cột họ gene thì nó đi từ 0,0800 về không.",
             "Bốn thuốc beta lactam đã được thông tin sẵn từ bảng của đợt BN, và chúng giảm một nửa đúng như bảng "
             "ấy gợi ý, từ 0,0472 xuống 0,0215, vừa lọt ngưỡng. Gộp bảy thuốc, mức phạt từ 0,0650 xuống 0,0096."],
         top=4.0, height=2.6)


def bt_markers(prs):
    s = blank(prs, "Mô hình thưa đã tựa vào cái gì")
    table(s, [
        ["Học trên 2015 và 2016", "Hệ số lớn nhất trên ma trận accessory"],
        ["Chloramphenicol", "CE329_21105 4,75, group_1740 2,75, GR980_004837 2,39"],
        ["Sulfisoxazole", "GR980_004996 4,39, CFE76_24815 2,81, tet(A) 2,76"],
        ["Tetracycline", "L4W31_004113 4,79, tet(B) 3,85, tetR(A) 3,43"],
    ], top=1.5, first_col=3.6, row_h=0.52)
    body(s, ["Mã locus của plasmid đi kèm gene kháng trong các dòng 2015 và 2016, một mã có mặt ở cả ba thuốc, và "
             "một gene kháng tetracycline làm dấu cho sulfisoxazole. Sang thời kỳ mới các dấu ấy rời khỏi cơ chế.",
             "Có cột họ gene thì mô hình đặt hệ số dương vào họ của chính thuốc ở 7 trên 7 thuốc. Và 56 trên 65 ô "
             "bỏ sót chiều xuôi là bộ gen mang một gene mà bảng tra bắt được."], top=3.8, height=2.8)


def bu_table(prs):
    s = blank(prs, "Huấn luyện lại mỗi năm, mức phạt giảm nửa mà vẫn thua")
    table(s, [
        ["Năm kiểm", "Ca kháng", "Luật bỏ sót", "L1 bỏ sót", "L2 bỏ sót", "Phạt L1, chỗ cắt bằng nhau"],
        ["2017", "98", "1", "13", "9", "0,0204"],
        ["2018", "130", "1", "22", "38", "0,0731"],
        ["2019", "116", "7", "18", "19", "0,0086"],
        ["2020", "81", "0", "3", "2", "0,0370"],
        ["2021", "52", "0", "4", "8", "0,0000"],
        ["2022", "31", "0", "4", "8", "0,0000"],
        ["Sáu năm", "508", "9", "64", "84", "0,0305"],
    ], top=1.45, first_col=1.8, row_h=0.44)
    body(s, ["Học trên mọi năm đã có rồi kiểm năm kế tiếp thì mức phạt chiều xuôi của L1 từ 0,0650 còn 0,0305, và còn "
             "0,0183 khi cửa sổ đã đủ năm năm. Nó không thu hẹp được khoảng cách tới bảng tra, vốn bỏ sót ít hơn ở "
             "từng năm một: ba năm cuối là 0 so với 11."], top=5.25, height=1.5)


def bv_table(prs):
    s = blank(prs, "Có đúng ngân sách của luật, GCN vẫn bỏ sót 59 trên 103")
    table(s, [
        ["234 bộ gen tập kiểm đã công bố, năm thuốc, chỉ nhãn R", "Bỏ sót trên 103"],
        ["Bảng tra gene, gọi 98, không báo nhầm", "5"],
        ["L1, 98 bộ gen điểm cao nhất", "7"],
        ["GCN đã công bố, 98 bộ gen điểm cao nhất", "59"],
        ["GCN đã công bố ở 0,5, gọi 14", "94"],
    ], top=1.5, first_col=8.4, row_h=0.5)
    body(s, ["Đợt Q cho thấy F1 bằng không của GCN là chuyện ngưỡng, trên diện tích ROC 0,65 tới 0,85. Trao đúng số "
             "lần gọi của luật thì thứ tự ấy bắt được 44 trên 103 ô kháng, so với 98 của luật và 96 của mô hình thưa.",
             "Huấn luyện lại vượt thời kỳ thì nó bỏ sót 134 so với 15 của luật ở thời kỳ cũ, và 220 so với 7 ở thời "
             "kỳ mới. Thứ tự có thông tin; nó không lại gần được một bảng tra."], top=4.25, height=2.6)


def tally(prs):
    s = blank(prs, "Mười ba dự đoán, không cái nào sai, và đó là lời cảnh báo")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BT, vì sao L1 mất xếp hạng chiều xuôi", "5", "không", "BT2, BT5 biết sẵn"],
        ["BU, triển khai từng năm một", "4", "không", "không"],
        ["BV, GCN ở ngân sách của luật", "4", "không", "không"],
        ["Mười lăm đêm, mọi đợt", "270", "75", "43"],
        ["Chỉ tính phép thử thật", "227", "71", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Theo chính độ tin em ghi, em đáng lẽ sai chừng bốn trên mười ba. Không sai cái nào nghĩa là em đặt độ "
             "tin quá thấp, nhất là ở BV, nơi một bảng tra bỏ sót 5 trên 103 thì kiểu gì cũng thắng.",
             "Hai cái đạt sát nút: BU2 ở 0,0305 so với ngưỡng 0,03, và BT2 ở 0,0215 so với 0,0236."],
         top=4.9, height=2.2)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Giải thích đêm nay"], bold=True, spacing=0)
    body(s, ["Chỗ mất xếp hạng chiều xuôi của mô hình đang khuyến nghị: dấu plasmid đi cùng gene ở thời kỳ này mà "
             "không ở thời kỳ sau. Ba mươi cột họ gene xóa được nó."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Đổi đêm nay"], bold=True, spacing=0)
    body(s, ["Nếu dùng mô hình học thì phải cho nó cột họ gene: 22 bỏ sót chiều xuôi trên 508, 17 nếu chỉ dùng họ "
             "gene, so với 9 của luật."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Đo đêm nay"], bold=True, spacing=0)
    body(s, ["Huấn luyện lại hằng năm cắt mức phạt một nửa mà vẫn thua luật mọi năm. GCN của bài báo, ở ngân sách "
             "của luật, bỏ sót 59 trên 103 so với 5."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Một phiên bản chú giải. Dải đo bị chặn. Các câu hỏi cho phòng giữ chủng."],
         top=6.55, height=0.5, spacing=8)


def dinh_chinh_17(prs):
    """Them dem thu muoi bay (08/12/2026): GCN la cua GR1, khong phai cua bai bao."""
    s = blank(prs, "Đính chính, thêm vào đêm thứ mười bảy")
    body(s, ["Slide 1 và 8 gọi mô hình là GCN của bài báo. Đó là GCN của GR1: kiến trúc của đồ án GR1, chuyển sang dữ "
             "liệu Salmonella của bài báo. Bài báo cung cấp dữ liệu, không cung cấp mô hình.",
             "Mọi con số trên các slide vẫn đứng và nói về GCN của GR1 trên dữ liệu Salmonella. Deck 75 nói vì sao điều "
             "này quan trọng: quy trình GR1 lọc protein kháng thuốc và độc lực cho Klebsiella, một bước mà dữ liệu này "
             "không cho phép làm."], top=1.5, height=5.0)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "74")


ORDER = [title, dinh_chinh_17, bt_cross, bt_markers, bu_table, bv_table, tally, conclusion, dinh_chinh_20]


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
