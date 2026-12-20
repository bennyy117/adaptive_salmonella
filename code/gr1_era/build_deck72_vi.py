"""Deck 72, tieng Viet: dem thu muoi ba, cac dot BN, BO, BP (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck72_en.py.

  python code/gr1_era/build_deck72_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/72_refuted_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Lời giải thích đêm qua không sống nổi",
                                    "một đêm kiểm"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Thêm tám cột beta lactamase vào ma trận đặc trưng đổi mức phạt thời kỳ đúng bằng không. Biến em "
        "đọc là nguyên nhân thật ra đang đứng thay cho một biến khác.",
        "Nhưng chuyện thời kỳ vẫn khép lại, từ phía kia: mức phạt lớn chỉ tồn tại ở đúng một tổ hợp, và "
        "ra khỏi cohort nội bộ thì nó chỉ còn một phần ba.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười ba"])


def bn_cross(prs):
    s = blank(prs, "Một thiết kế chéo, và một lời từ chối phẳng")
    table(s, [
        ["Mức phạt, bốn thuốc beta lactam, L2, thời kỳ cũ", "Có cột bla", "Không có"],
        ["Nhiều chiều, chừng 4.000 cột", "+0,1754", "+0,1754"],
        ["Ít chiều, 30 hoặc 22 cột", "+0,0000", "+0,0409"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["Thêm tám cột vào ma trận accessory làm mức phạt nhúc nhích không tới một phần vạn, cả ở bốn "
             "thuốc beta lactam lẫn ở bảy thuốc gộp. Dự đoán trượt, và trượt phẳng chứ không sát.",
             "Thiết kế chéo còn cân hai hiệu ứng với nhau: số chiều đáng +0,1550 còn cơ chế đáng +0,0205. "
             "Số chiều áp đảo bảy lần một, đúng cách đọc mà đợt P có từ đầu."], top=3.8, height=2.8)


def bn_why(prs):
    s = blank(prs, "Thứ em tưởng là nguyên nhân")
    table(s, [
        ["Thuốc", "Ca kháng, thời kỳ cũ", "Mức phạt", "Cột cơ chế"],
        ["cefoxitin", "21", "0,2381", "0"],
        ["ceftriaxone", "26", "0,3077", "0"],
        ["amoxicillin với clavulanate", "27", "0,2963", "0"],
        ["chloramphenicol", "49", "0,0612", "1"],
        ["tetracycline", "93", "0,0968", "3"],
        ["ampicillin", "97", "0,0928", "0"],
        ["sulfisoxazole", "100", "0,0700", "2"],
    ], top=1.45, first_col=4.8, row_h=0.47)
    body(s, ["Bốn thuốc beta lactam cũng chính là bốn thuốc ít ca kháng nhất. Tương quan hạng với mức phạt "
             "là trừ 0,679 với số ca kháng và trừ 0,571 với số cột cơ chế, trên bảy điểm không thể tách "
             "chúng ra.",
             "Phép thử thì tách được. Phát hiện đêm qua về ma trận đặc trưng vẫn là một sự thật về dữ liệu; "
             "cách đọc nó như một nguyên nhân thì rút, và deck 71 nay có một slide đính chính."],
         top=5.45, height=1.85)


def bn_left(prs):
    s = blank(prs, "Thứ sống sót sau lần bị bác")
    body(s, ["Ma trận accessory thật sự chỉ có một cột beta lactamase trong 18.125, do một bộ gen duy nhất "
             "mang và bị phép lọc tần suất loại. Điều đó vẫn đúng và vẫn đáng sửa.",
             "Ở không gian ít chiều thì cơ chế có vai trò: bỏ tám cột khỏi ba mươi làm mức phạt bốn thuốc "
             "beta lactam tăng từ không lên 0,0409. Đó là một hiệu ứng thật, chỉ nhỏ, và nhỏ hơn cái 0,05 "
             "em đã chốt.",
             "Mô hình thưa vẫn chọn các cột ấy khi chúng có mặt: blaTEM 6,91 cho ampicillin, blaCMY 4,32, "
             "3,94 và 5,04 cho ba thuốc còn lại. Nhưng mô hình thưa vốn đã gần như không bị phạt, nên khẩu "
             "vị tốt của nó chẳng cứu được ai.",
             "Mức phạt vẫn đúng là thứ mà các đợt AY, BB và BG đã nói: tính chất của L2 trên một không gian "
             "nhiều chiều, biểu hiện chủ yếu thành một cái ngưỡng đặt sai chỗ."], top=1.45, height=5.4)


def bo_table(prs):
    s = blank(prs, "Ra ngoài, mức phạt chỉ còn một phần ba")
    table(s, [
        ["Cohort ngoài, cắt ở trung vị năm 2013", "Thời kỳ cũ", "Thời kỳ mới"],
        ["Mô hình L2 ở C bằng 1", "+0,0245", "+0,0307"],
        ["Mô hình L1, C chọn trung thực", "+0,0291", "+0,0219"],
        ["Mô hình L2, C chọn trung thực", "+0,0239", "+0,0219"],
        ["Cohort nội bộ, không gian accessory, để so", "+0,1186", "+0,0079"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["1.327 bộ gen trước và 1.136 sau. Mức phạt lớn nhất ở cohort ngoài là 0,0307, so với 0,1186 ở "
             "nội bộ, và bất đối xứng chạy ngược chiều.",
             "Nên mức phạt thời kỳ lớn sống ở đúng một tổ hợp: cohort nội bộ, không gian accessory nhiều "
             "chiều, và phạt L2. Đổi bất cứ cái nào trong ba thì nó xuống dưới 0,04."], top=4.3, height=2.3)


def bo_rule(prs):
    s = blank(prs, "Luật thắng trên cả trục thời gian")
    table(s, [
        ["Ô sai, gộp chín thuốc, cohort ngoài", "Thời kỳ cũ", "Thời kỳ mới"],
        ["Danh mục máy", "122", "34"],
        ["Mô hình L2 ở C bằng 1", "180", "43"],
        ["Mô hình L1, C chọn trung thực", "181", "41"],
        ["Mô hình L2, C chọn trung thực", "177", "39"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["Đợt BL cho luật thắng khi giữ lại một serovar. Đây là trục còn lại của cùng cohort ấy, và nó "
             "cũng thắng, ở cả hai chiều thời gian.",
             "Hai dự đoán trượt sát và cả hai là lỗi của em: tỉ lệ kháng chênh 0,0220 trong khi em nói ít "
             "nhất 0,03, và tỉ lệ bỏ sót của chính danh mục chênh 0,0210 giữa hai thời kỳ trong khi em nói "
             "dưới 0,02. Thời kỳ cũ ở cohort ngoài cũng khó hơn, chỉ là ít hơn nhiều so với nội bộ."],
         top=4.3, height=2.4)


def bp_table(prs):
    s = blank(prs, "Spectinomycin hóa ra hoàn hảo")
    table(s, [
        ["Cohort ngoài", "Có nhãn", "Kháng", "Bỏ sót v1", "Bỏ sót v2", "Báo nhầm v2"],
        ["spectinomycin", "264", "16", "16", "0", "0"],
        ["azithromycin", "1.342", "3", "0", "0", "4, từ 7 xuống"],
        ["streptomycin, đối chứng", "1.438", "608", "33", "33", "56, không đổi"],
    ], top=1.5, first_col=4.6, row_h=0.52)
    body(s, ["Bản hai thêm hai dòng: tính một gene cho spectinomycin khi Subclass của nó ghi STREPTOMYCIN "
             "và gốc họ là aadA hoặc ant(3''), và bắt azithromycin phải gọi đúng tên azithromycin hoặc "
             "erythromycin thay vì mọi macrolide.",
             "Trong 264 bộ gen có nhãn spectinomycin, đúng 16 bộ mang aadA, và 16 bộ ấy chính là 16 bộ "
             "kháng. Luật gọi đúng từng ô. Phép siết macrolide bỏ estX, một esterase của tylosin, và xóa ba "
             "ô báo nhầm.",
             "Cả hai dòng đều do chính sai số của đợt AW gợi ra, nên phần lợi là chặn trên. Phần em không "
             "thể biết trước là chi phí báo nhầm, và nó bằng không."], top=3.9, height=2.8)


def tally(prs):
    s = blank(prs, "Mười ba đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BN, kiểm lời giải thích đêm qua", "6", "BN1, BN2, BN5", "không"],
        ["BO, trục thời gian ở cohort ngoài", "6", "BO4, BO6", "không"],
        ["BP, hai dòng danh mục còn thiếu", "6", "BP4", "BP2 biết trước"],
        ["Mười ba đêm, mọi đợt", "240", "71", "31"],
        ["Chỉ tính phép thử thật", "209", "69", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Sáu sai trên mười tám, và cái đáng kể là BN1: một câu em nói khá chắc hai mươi bốn giờ trước, "
             "bị chính phương pháp đã sinh ra nó kiểm và bác.",
             "BP4 trượt vì sổ sách của chính em. Tập mười sáu thuốc của đợt BA không chứa spectinomycin, vì "
             "lúc ấy nó chưa có luật, nên phần lợi ở đó chỉ ba ô. Tính cả spectinomycin thì là mười chín."],
         top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Rút đêm nay"], bold=True, spacing=0)
    body(s, ["Lời giải thích bằng beta lactamase cho mức phạt thời kỳ. Deck 71 nay có slide đính chính và "
             "bản bàn giao đã ghi là rút."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Đóng đêm nay"], bold=True, spacing=0)
    body(s, ["Câu chuyện thời kỳ. Mức phạt lớn chỉ có khi cohort nội bộ, không gian accessory và phạt L2 "
             "cùng có mặt. Đổi một cái thì nó xuống dưới 0,04."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Danh mục bản hai: dòng spectinomycin và dòng macrolide đã siết. Gộp mười bảy thuốc, ô sai từ "
             "297 xuống 278, và spectinomycin từ mười sáu ô bỏ sót thành đúng không."], top=4.95,
         height=1.3, spacing=8)
    text(s, 0.72, 6.3, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Một phiên bản chú giải. Chuyện dải đo bị chặn. 21 bộ gen."], top=6.75, height=0.5, spacing=8)


def dinh_chinh_14(prs):
    """Them dem thu muoi bon (08/12/2026): cau mot to hop chi dung o chieu kiem thoi ky cu, xem deck 73."""
    s = blank(prs, "Đính chính, thêm vào đêm sau")
    body(s, ["Câu ở slide 1, 6 và 10, rằng mức phạt thời kỳ lớn chỉ sống ở đúng một tổ hợp, chỉ đúng với mô "
             "hình kiểm trên thời kỳ cũ. Học trên 2015 và 2016 rồi kiểm xuôi thời gian, mô hình thưa L1 bị phạt "
             "0,0472 ở 0,5 ngay trong bảng của đợt BN, và 0,0650 khi hai nhánh cùng gọi kháng đúng bằng số ca "
             "kháng thật: 65 bỏ sót trên 508 so với 32.",
             "Nên mức phạt lớn sống ở hai chỗ, L2 ở chiều ngược thời gian, phần lớn là chỗ cắt đặt lệch, và L1 ở "
             "chiều xuôi thời gian, phần lớn là mất xếp hạng. Câu gần như không bị phạt ở slide 5 chỉ đúng ở chiều "
             "ngược. Các slide khác vẫn đứng; chi tiết ở deck 73."], top=1.5, height=5.0)


ORDER = [title, dinh_chinh_14, bn_cross, bn_why, bn_left, bo_table, bo_rule, bp_table, tally, conclusion]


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
