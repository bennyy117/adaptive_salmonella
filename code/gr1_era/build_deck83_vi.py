"""Deck 83, tieng Viet: dem thu hai muoi ba, dot DJ toi DN (10/12/2026).

Moi con so chep tu part_dj, part_dj_muoi_thuoc, part_dk, part_dk_dan_ap, part_dk_to_hop, part_dl, part_dm, part_dn console.

  python code/gr1_era/build_deck83_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/83_the_ceiling_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Em tấn công bảng tra và nó đứng,", "còn lời giải thích hôm qua thì sai"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.0, 11.9, 2.3, [
        "Rút lại cohort một nghìn lần và dựng lại danh mục mỗi lần thì số ô sai của luật trên cohort nội bộ không nhúc nhích ở "
        "bất kỳ lần nào, 38 bỏ sót và 11 báo nhầm, và mọi chỗ không vững đều thuộc ba thuốc ngoài bảy thuốc em chấm.",
        "Ở đúng chỗ luật hỏng thì không có gì học được: mô hình huấn luyện trên nhóm luật gọi âm của cohort này và kiểm trên "
        "nhóm ấy của cohort kia bắt được 0 trên 41 ở ngân sách, diện tích ROC gộp 0,481. Bảng tra là trần.",
        "Và cách đọc băng gene em viết hôm qua bị bác. floR một mình cho 1,0000; phải có cả tet lẫn aac mới đẩy nó xuống "
        "0,0001.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["10/12/2026, đêm thứ hai mươi ba"])


def dj_slide(prs):
    s = blank(prs, "Rút lại mẫu không làm danh mục nhúc nhích")
    table(s, [
        ["1.000 lần rút lại cohort ngoài", "Số lần trên 1.000", "Thấy trên toàn cohort"],
        ["AXO blaHERA bị bỏ", "1.000", "có"],
        ["CIP gyrA bị bỏ", "1.000", "có"],
        ["GEN aph bị bỏ", "1.000", "có"],
        ["GEN ant được thêm", "957", "có"],
        ["NAL qnr bị bỏ", "132", "không"],
        ["CIP qnr bị bỏ", "6", "không"],
    ], top=1.45, first_col=6.4, row_h=0.42)
    body(s, ["Chấm từng danh mục trong một nghìn danh mục ấy trên cohort nội bộ: luật bỏ sót 38 và báo nhầm 11 ở mọi lần rút, "
             "biên độ đúng bằng không. DJ1, DJ3, DJ4 đạt; DJ2 trượt vì em đoán ít nhất ba cặp khác sẽ đổi mà chỉ có một. Tính trên "
             "cả mười thuốc thì biên độ là 12 và 19, và toàn bộ chỗ ấy nằm ở CIP, NAL và GEN, ba thuốc vốn đã có điều treo riêng. "
             "Hai mươi hai đêm so luật với mô hình đứng trên bảy thuốc mà danh mục không hề nhúc nhích."], top=4.6, height=2.3)


def dm_slide(prs):
    s = blank(prs, "Ở chỗ luật hỏng thì không có gì học được")
    table(s, [
        ["Chỉ nhóm luật gọi âm", "Kháng, nội bộ", "Kháng, ngoài cohort", "Diện tích ROC", "Bắt được ở ngân sách"],
        ["AMP", "12", "11", "0,440", "0"],
        ["FIS", "7", "11", "0,614", "0"],
        ["TET", "9", "19", "0,428", "0"],
        ["Gộp", "28", "41", "0,481", "0 trên 41"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["Chỗ duy nhất một mô hình có thể thêm giá trị là nhóm luật gọi nhạy mà thật ra kháng. Huấn luyện L1 trên nhóm ấy ở "
             "một cohort rồi kiểm trên chính nhóm ấy ở cohort kia cho diện tích ROC gộp dưới mức may rủi và bắt được đúng con "
             "số không. DM1 và DM3 đạt, DM2 và DM4 trượt. Đây là lời đáp cho câu hỏi cả dự án đi vòng quanh: trên 30 họ gene này, "
             "bảng tra không chỉ ngang ngửa, nó là trần."], top=4.5, height=2.3)


def dk_slide(prs):
    s = blank(prs, "Không phải băng gene: hai họ triệt tiêu một gene")
    table(s, [
        ["Mô hình CHL huấn luyện không có Infantis, bộ gen tổng hợp", "Xác suất"],
        ["chỉ floR", "1,0000"],
        ["floR cộng blaCMY", "1,0000"],
        ["floR cộng aac và aadA", "1,0000"],
        ["floR cộng tet và aac", "0,0001"],
        ["floR aph sul aac aadA, bỏ tet", "0,9991"],
        ["floR aph sul tet aadA, bỏ aac", "0,9996"],
        ["floR aph sul tet aac aadA, hồ sơ Infantis", "0,0131"],
    ], top=1.4, first_col=8.0, row_h=0.40)
    body(s, ["Hôm qua em viết rằng mô hình học cả băng gene, vì floR đi cùng blaCMY ở các serovar huấn luyện. Cách đọc ấy sai, và "
             "cả bốn dự đoán của đợt DK trượt theo nó. Mô hình biết floR rất rõ khi nó đứng một mình và không cần blaCMY. Phải có "
             "cả tet lẫn aac mới triệt tiêu được nó, và trong 29 họ còn lại chỉ blaCARB làm nổi chuyện tương tự một mình, mà "
             "Infantis thì không mang blaCARB."], top=4.8, height=2.1)


def dk_why(prs):
    s = blank(prs, "Một quy luật từ 150 bộ gen, ba phản ví dụ")
    table(s, [
        ["Bộ gen có nhãn CHL", "Bảy serovar huấn luyện", "Kháng", "Infantis", "Kháng"],
        ["Mang tet và aac, không floR", "147", "5", "", ""],
        ["Mang tet và aac", "150", "6", "", ""],
        ["Mang floR mà không đủ cả hai", "57", "56", "5", "4"],
        ["Mang cả floR, tet và aac", "3", "1", "32", "29"],
    ], top=1.45, first_col=5.4, row_h=0.47)
    body(s, ["Trong bảy serovar nó học, tet đi với aac nghĩa là nhạy ở 96 phần trăm số lần, và chỉ có ba bộ gen mang đủ cả floR, "
             "tet lẫn aac để dạy nó điều ngược lại. Ở Infantis thì chính cái ô hiếm ấy là ô thường: 32 bộ gen, 29 kháng. Vậy đây "
             "vẫn là chuyện hiếm, nhưng hiếm của một tổ hợp chứ không phải của một gene, và nó cắn mạnh vì một quy luật học "
             "được từ 150 bộ gen đè lên quy luật đúng."], top=4.6, height=2.2)


def dl_table(prs):
    s = blank(prs, "Bỏ ngẫu nhiên chữa một thuốc, làm hỏng thuốc kia")
    table(s, [
        ["Bỏ sót ở ngân sách của luật, tám serovar bỏ ra", "Không bỏ", "Bỏ 0,3"],
        ["AMP", "12,0", "19,0"],
        ["CHL", "26,0", "12,0"],
        ["Gộp", "38,0", "31,0"],
        ["CHL ở Infantis, diện tích ROC", "0,579", "0,973"],
        ["Bảng tra, gộp", "13", "13"],
    ], top=1.45, first_col=7.0, row_h=0.47)
    body(s, ["Bỏ mỗi họ bộ gen mang với xác suất 0,3 khi huấn luyện, không dùng chút kiến thức nào về danh mục, xóa đúng quy luật "
             "giả tet với aac: CHL ở Infantis đi từ 0,579 lên 0,973 và CHL gộp từ 26 ca bỏ sót xuống 12. Nhưng chính phép bỏ ấy "
             "cũng bỏ cả gene cơ chế, nên AMP, nơi tín hiệu là một gene, đi từ 12 lên 19. DL1, DL2, DL4 đạt còn DL3 trượt. Đó là "
             "một cuộc đổi chứ không phải phép chữa, và con số gộp 31 vẫn xa 13 của luật."], top=4.7, height=2.2)


def dn_table(prs):
    s = blank(prs, "Đường cong ấy đo dao động chạy, không đo cỡ")
    table(s, [
        ["AMP, cỡ tập huấn luyện", "100", "250", "500", "1.000", "đủ"],
        ["Bỏ sót ở ngân sách của luật, gộp", "37,9", "34,0", "49,0", "20,0", "12,0"],
        ["Riêng Kentucky", "0", "0", "21", "0", "0"],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["Ba trên bốn dự đoán của đợt DN trượt, và lý do nằm ở hàng thứ hai: toàn bộ chỗ dôi ở cỡ 500 đến từ một serovar mà "
             "lần rút tập huấn luyện của nó tình cờ sập. Tệ chốt trước của em chỉ xin một hạt mỗi cỡ, trong khi đợt CZ đã dùng ba, "
             "nên đường cong này không tách được cỡ khỏi may rủi. Em ghi đó là lỗi thiết kế của chính em chứ không đọc một con số "
             "ra từ nó. DN4 đạt: không cỡ nào thắng được 11 của luật."], top=4.2, height=2.2)


def tally(prs):
    s = blank(prs, "Hai mươi dự đoán, mười một sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["DJ, danh mục có vững không", "4", "DJ2"],
        ["DK, băng gene hay gene", "4", "cả bốn"],
        ["DL, bỏ ngẫu nhiên có chữa được không", "4", "DL3"],
        ["DM, chỗ luật hỏng có gì không", "4", "DM2, DM4"],
        ["DN, cần bao nhiêu bộ gen của mình", "4", "DN1, DN2, DN3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình của em là 60,5 phần trăm và nó dự báo 7,9 lần trượt; em trượt 11, nên lần đầu tiên em tự tin quá "
             "tay chứ không phải quá dè. Cả đợt DK sai vì em tin lời giải thích của chính mình từ đêm trước thay vì đem nó ra đo, "
             "đúng cái mà tệ chốt trước sinh ra để chặn mà lần này không chặn được."], top=4.6, height=1.9)


def conclusion(prs):
    s = blank(prs, "Đêm nay chốt được gì")
    body(s, ["Bảng tra gene là trần của cách tiếp cận này, không chỉ là một mốc mạnh. Nó không nhúc nhích khi rút lại cohort, "
             "và nhóm nó bỏ sót không mang tín hiệu nào mà mô hình tìm được trong 30 họ gene.",
             "Chỗ hỏng của mô hình là chỗ ô huấn luyện hiếm. Ở AMP là một gene hiếm, ở CHL là một tổ hợp hiếm, và cả hai lần cho "
             "nó một cohort có chứa ô ấy thì chữa được.",
             "Cả hai phép chữa em đã thử đều là cuộc đổi. Gộp tổng làm tệ hơn; bỏ ngẫu nhiên chữa bệnh tổ hợp mà làm nặng bệnh "
             "gene đơn.",
             "Hôm qua em sai về chuyện băng gene, và em chỉ tìm ra vì đem mô hình ra dò chứ không đọc bảng đi kèm. Báo cáo nên "
             "mang phép dò, đừng mang bảng ấy."], top=1.45, height=4.0)
    text(s, 0.72, 5.65, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Một cohort huấn luyện có phủ được cả hai kiểu hỏng cùng lúc không, và giá trị MIC của AUG trên 46 bộ gen blaCARB "
             "ngoài cohort."], top=6.0, height=0.5, spacing=6)


ORDER = [title, dj_slide, dm_slide, dk_slide, dk_why, dl_table, dn_table, tally, conclusion]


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
