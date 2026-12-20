"""Deck 66, tieng Viet: dem thu bay, cac dot AV, AW, AX (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck66_en.py.

  python code/gr1_era/build_deck66_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/66_subclass_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Năm dòng danh mục em sửa tay đều",
                                    "nằm sẵn trong một cột NCBI công bố"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Em dựng danh mục máy móc từ cột Subclass của AMRFinderPlus, không nhìn một nhãn nào, rồi chấm nó "
        "cạnh danh mục sửa tay.",
        "Sau đó em viết luật cho chín thuốc chưa đêm nào chấm, đoán trước tỉ lệ bỏ sót, rồi mới đọc nhãn; và "
        "đo xem ngưỡng gentamicin hiện hành đổi những gì.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ bảy"])


def av_scores(prs):
    s = blank(prs, "Danh mục máy làm bằng danh mục sửa tay")
    table(s, [
        ["Ô sai, gộp chín thuốc", "Gốc", "Sửa", "Sửa cộng blaFOX", "Máy"],
        ["Cohort ngoài, 2.463 ô kháng", "501", "160", "158", "157"],
        ["Cohort nội bộ, 962 ô kháng", "173", "83", "82", "82"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["Ô sai là một ô bỏ sót hoặc một ô báo nhầm. Danh mục máy đọc Class và Subclass của từng allele "
             "trong các tệp AMRFinderPlus đã có trên máy, áp một bảng luật em viết từ chính những chữ ấy, và "
             "không hỏi đến một kiểu hình nào.",
             "Nó rơi vào trong một ô so với danh mục mà sáu đêm dò nhãn mới ra, và nó bớt được 69 phần trăm ô "
             "sai của danh mục gốc ở cohort ngoài, hơn một nửa ở nội bộ. Hai ngưỡng chốt trước đều đạt, nên "
             "mối lo danh mục được dò rồi chấm trên cùng cohort không còn."], top=3.3, height=3.2)


def av_build(prs):
    s = blank(prs, "Bảng allele được dựng thế nào")
    table(s, [
        ["Trong 114 allele hai cohort mang", "Số", "Ví dụ"],
        ["Class và Subclass đọc thẳng từ ba tệp", "79", "blaCMY 2 là CEPHALOSPORIN"],
        ["Đột biến điểm, gán theo luật em viết", "11", "gyrA D87Y là QUINOLONE"],
        ["Gene gán theo gốc họ", "15", "aac(6') Ib4 lấy GENTAMICIN"],
        ["Không gán được", "9", "oqxA, oqxB, catB3, ramR"],
    ], top=1.45, first_col=5.6, row_h=0.52)
    body(s, ["Chỉ một allele bị ba tệp ghi khác nhau: aac(6') Ib hai lần GENTAMICIN và một lần AMIKACIN "
             "KANAMYCIN TOBRAMYCIN, và luật chốt trước lấy giá trị xuất hiện nhiều hơn.",
             "Chín allele không gán được là mất mát thật, không phải chuyện làm tròn: oqxA và oqxB mang nalidixic "
             "acid trong danh mục sửa, catB mang chloramphenicol, và danh mục máy bỏ cả hai."],
         top=4.3, height=2.6)


def av_diff(prs):
    s = blank(prs, "Hai danh mục khác nhau ở đâu")
    table(s, [
        ["Allele", "Bộ gen", "Chỗ khác"],
        ["grdA", "13", "máy tính cho GEN, canon không có họ này"],
        ["blaPSE", "3", "máy tính cho AMP"],
        ["oqxA và oqxB", "2", "sửa tính cho NAL, máy không gán được"],
        ["catB3 và catB11", "3", "sửa tính cho CHL, máy không gán được"],
        ["gyrB E466D và S464F", "2", "máy tính cho NAL"],
        ["blaOXA 1", "1", "máy tính cho AXO qua gốc họ, và gán sai"],
    ], top=1.45, first_col=2.9, row_h=0.46)
    body(s, ["Trên cả hai cohort và chín thuốc, chỉ mười ô có nhãn đổi kết quả, và danh mục máy đúng ở ba ô, "
             "sai ở bảy ô.",
             "Nên hai danh mục gần như không phân biệt được bằng số. Chúng khác nhau ở chỗ một bên viết tay, một "
             "bên đọc từ một cột được tuyển chọn, và vì thế em giao bên thứ hai."], top=5.0, height=2.0)


def av_cip(prs):
    s = blank(prs, "Ciprofloxacin là ngoại lệ duy nhất")
    table(s, [
        ["Ô sai, ciprofloxacin", "Gốc", "Sửa", "Máy"],
        ["Cohort ngoài", "97", "4", "98"],
        ["Cohort nội bộ", "35", "29", "34"],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Danh mục máy tính mọi đột biến kháng quinolone cho ciprofloxacin, hệt danh mục gốc, nên nó gánh "
             "nguyên cái lỗi đợt AS đã chỉ ra: nhãn của cả hai cohort gộp các chủng trung gian vào nhạy.",
             "94 trong 98 ô sai của cohort ngoài là bộ gen mang một thay thế gyrA mà MIC đo được thật sự cao hơn "
             "kiểu dại. Lời đáp cho thuốc này là luật đếm của đợt AS, không phải một danh sách nhị phân nào."],
         top=3.3, height=3.0)


def aw_table(prs):
    s = blank(prs, "Luật đứng được trên bảy thuốc chưa chấm")
    table(s, [
        ["Thuốc", "Ô nhãn", "Kháng", "Bỏ sót", "Báo nhầm", "Tỉ lệ sót", "Tỉ lệ nhầm"],
        ["ceftiofur", "1.803", "168", "2", "4", "0,0119", "0,0024"],
        ["cefotaxime", "299", "19", "0", "1", "0,0000", "0,0036"],
        ["trimethoprim với sulfa", "1.809", "36", "1", "10", "0,0278", "0,0056"],
        ["trimethoprim", "299", "10", "0", "5", "0,0000", "0,0173"],
        ["azithromycin", "1.342", "3", "0", "7", "không", "0,0052"],
        ["kanamycin", "584", "27", "2", "3", "0,0741", "0,0054"],
        ["meropenem", "267", "0", "0", "0", "không", "0,0000"],
        ["spectinomycin", "264", "16", "16", "0", "1,0000", "0,0000"],
    ], top=1.38, first_col=3.4, row_h=0.44)
    body(s, ["Nhãn lấy từ chữ phòng thí nghiệm ghi, và lấy từ MIC đo được xếp lớp theo ngưỡng NARMS ở những ô "
             "không có chữ. Luật viết từ Subclass và chốt trước khi đọc bất kỳ nhãn nào trong số này.",
             "Gộp tám thuốc mới: 21 ô bỏ sót trên 279 ô kháng, tức 0,0753, và 30 ô báo nhầm trên 6.388 ô nhạy, "
             "tức 0,0047. Cả hai nằm trong điều em đã đoán."], top=5.7, height=1.6)


def aw_hole(prs):
    s = blank(prs, "Một thuốc không có luật nào")
    body(s, ["16 trong 21 ô bỏ sót là spectinomycin, và chúng không phải bỏ sót sát sao. Không allele nào trong "
             "114 allele có chữ SPECTINOMYCIN trong Subclass: NCBI xếp các gene aadA vào streptomycin. Nên nói "
             "cho đúng thì luật tra gene không có luật cho spectinomycin, chứ không phải có mà kém. 15 trong 16 "
             "ô ấy là Infantis và đều mang aadA1.",
             "Bỏ thuốc ấy ra thì bảy thuốc còn lại cho 5 ô bỏ sót trên 263 ô kháng, tức 0,0190, báo nhầm giữ "
             "nguyên ở 0,0049. Cả hai con số là hậu nghiệm, em không chốt trước.",
             "Và có một con số đi ngược lại. Bỏ 131 bản trùng BioSample trước khi chấm, để mỗi chủng chỉ tính một "
             "lần, thì tỉ lệ bỏ sót gộp thành 20 trên 249, tức 0,0803, vừa quá cái 0,08 em đã chốt. Dự đoán đạt "
             "trên cohort như nó được giao, và trượt sát nút nếu đếm theo chủng, nên cả hai con số đều phải vào "
             "sổ."], top=1.5, height=5.3)


def aw_alleles(prs):
    s = blank(prs, "Báo nhầm chỉ về bảng của NCBI")
    table(s, [
        ["Thuốc", "Báo nhầm", "Allele gây ra", "Nó nói gì"],
        ["trimethoprim với sulfamethoxazole", "10", "dfrA51 ở 6 ô, dfrA14 ở 2 ô",
         "dfrA51 gán theo gốc họ, không phải từ NCBI"],
        ["trimethoprim", "5", "dfrA14 ở cả 5 ô", "cả năm là Infantis, một dòng"],
        ["azithromycin", "7", "estX ở 3 ô, ere(A) ở 2 ô", "estX bị xếp vào TYLOSIN, một macrolide khác"],
        ["kanamycin", "3", "aph(3') Ia ở cả 3 ô", "cả ba là Infantis"],
        ["streptomycin, không mới", "56", "aadA1 một mình ở 41 ô", "đã biết từ đêm 29/11"],
    ], top=1.45, first_col=3.9, row_h=0.56)
    body(s, ["Luật em viết nhận mọi allele có chữ MACROLIDE trong Class, nên nó lôi cả một esterase của tylosin "
             "vào. Đó là một luật cần siết, và thấy được mà không cần nhìn một kiểu hình nào.",
             "Trong hai ô bỏ sót của ceftiofur, một bộ gen Infantis mang đúng beta lactamase cùng tám allele "
             "khác, bộ còn lại không mang allele kháng thuốc nào, hệt nhóm bất thường của đợt AM và AR."],
         top=5.25, height=1.95)


def aw_internal(prs):
    s = blank(prs, "Ceftiofur, chín trên chín, ở cohort nội bộ")
    table(s, [
        ["Cohort nội bộ, ceftiofur", "Giá trị"],
        ["Số năm có chữ Tio trong kiểu hình kháng", "1, là năm 2015"],
        ["Bộ gen trong năm ấy", "217"],
        ["Bộ gen mang chữ Tio", "9"],
        ["Luật bắt được", "9"],
        ["Báo nhầm", "0"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Cả chín đều mang blaCMY 2, beta lactamase lớp C mà NCBI xếp là cephalosporinase, và không bộ gen "
             "nào khác của năm 2015 mang nó. Đây là một phép thử nhỏ, và nó sạch.",
             "Ngoài năm 2015 chữ ấy không bao giờ xuất hiện, nên em không chấm gì ở đó: một thuốc không có trong "
             "bảng thử trông y hệt một thuốc không ai kháng."], top=4.8, height=2.3)


def ax_change(prs):
    s = blank(prs, "Ngưỡng gentamicin đổi 40 ô")
    table(s, [
        ["Ô có nguồn là MIC đo được", "Kháng, mới", "Nhạy, mới", "Bỏ, mới"],
        ["Kháng ở ngưỡng cũ", "208", "0", "0"],
        ["Nhạy ở ngưỡng cũ", "0", "1.165", "6"],
        ["Bỏ vì trung gian ở ngưỡng cũ", "34", "0", "0"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["Trang NARMS hiện ghi kháng từ 8, còn bảng nhãn của dự án dựng trên 16. Xếp lại 1.413 ô bằng ngưỡng "
             "cũ thì ra đúng từng ô nhãn đang có, nên bảng ấy thật sự là ngưỡng cũ, không phải ngưỡng nào khác.",
             "Em đoán không quá 30 ô sẽ thành kháng. Câu trả lời là 34, nên dự đoán ấy sai: em nhớ rằng 20 trên "
             "21 ô kháng của tập đơn nằm đúng ở 16 và suy ra ít chủng đậu ở 8. Cột GEN từ 2.056 ô có nhãn với "
             "266 kháng lên 2.084 ô với 300 kháng."], top=3.75, height=2.9)


def ax_mic(prs):
    s = blank(prs, "MIC gentamicin trả lời điều còn treo")
    table(s, [
        ["Họ mang", "đến 0,25", "0,5", "1", "2", "4", "8", "16", "hơn 16"],
        ["ant", "1", "0", "0", "1", "0", "18", "27", "4"],
        ["aac không ant", "0", "4", "0", "5", "6", "16", "36", "136"],
        ["chỉ aph", "64", "136", "19", "1", "0", "0", "1", "0"],
        ["không họ nào trong ba", "335", "538", "57", "4", "0", "0", "1", "3"],
    ], top=1.42, first_col=3.6, row_h=0.46)
    table(s, [
        ["Tập đơn", "Ngưỡng cũ", "Ngưỡng mới"],
        ["ant, dò một lượt", "24 bộ gen, 21 kháng", "37 bộ gen, 34 kháng"],
        ["ant, dò hai lượt", "39 bộ gen, 36 kháng", "57 bộ gen, 54 kháng"],
        ["aph, dò một lượt", "317 bộ gen, 16 kháng", "322 bộ gen, 21 kháng"],
    ], top=3.95, first_col=3.6, row_h=0.45)
    body(s, ["Cả hai dòng sống qua lần đổi ngưỡng và vững hơn, số ô bỏ sót của cột gentamicin không đổi một ô "
             "nào ở cả hai ngưỡng, còn báo nhầm xuống từ 39 còn 33.",
             "aph một mình đậu thấp hơn cả hai ngưỡng bốn tới sáu bậc pha loãng. Đó là lập luận cơ chế, giờ nằm "
             "trong MIC đo được."], top=5.95, height=1.2)


def tally(prs):
    s = blank(prs, "Bảy đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không mới"],
        ["AV, danh mục máy", "4", "0", "AV1"],
        ["AW, chín thuốc mới", "7", "0", "AW6"],
        ["AX, ngưỡng gentamicin", "4", "AX3", "không"],
        ["Bảy đêm, mọi đợt", "129", "33", "22"],
        ["Chỉ tính phép thử thật", "107", "32", ""],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["AV1 em đã khai trước là không phải phép thử mới: em biết quy ước của NCBI đủ rõ để đoán cột "
             "Subclass sẽ tách những họ nào. AW6 chỉ nhắc lại một kết quả của đêm 29/11.",
             "AX3 là một phát sai sạch sẽ về một con số em đã có thể tra trong dữ liệu sẵn có, và đây là lần thứ "
             "hai trong tuần một con số sát ngưỡng làm em bất ngờ.",
             "Qua bảy đêm, chừng một phần ba các dự đoán thật sự bị sai, đúng cái mức khiến những câu hỏi này "
             "còn đáng hỏi."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Giao, đổi trong đêm nay"], bold=True, spacing=0)
    body(s, ["Lấy danh mục từ cột Subclass của NCBI ở mức allele, và giữ năm dòng sửa tay chỉ như một phép kiểm "
             "chéo. Thêm một luật cho chín allele mà cột ấy không gán được, và giữ luật đếm cho ciprofloxacin."],
         top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.15, 11.9, 0.5, ["Không còn chặn nữa"], bold=True, spacing=0)
    body(s, ["Ngưỡng gentamicin. Hai dòng danh mục đứng vững ở cả hai ngưỡng, nên sửa cột được ngay, còn ngưỡng "
             "thì thống nhất trước khi công bố bất kỳ con số gentamicin nào."], top=3.6, height=1.1, spacing=8)
    text(s, 0.72, 4.8, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Spectinomycin không có luật gene. Luật macrolide cần siết lại quanh các esterase của tylosin. "
             "Bản trùng BioSample phải bỏ trước mọi phép chia, và chúng đã đẩy một con số gộp qua ngưỡng của nó. "
             "Mười sáu bộ gen bất thường và ba ca ciprofloxacin vẫn như cũ."], top=5.25, height=1.8, spacing=8)


ORDER = [title, av_scores, av_build, av_diff, av_cip, aw_table, aw_hole, aw_alleles, aw_internal,
         ax_change, ax_mic, tally, conclusion]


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
