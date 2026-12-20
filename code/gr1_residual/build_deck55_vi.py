"""Deck 55 ban tieng Viet. Cung bo cuc voi build_deck55_en.py.

  python code/gr1_residual/build_deck55_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/55_phan_du.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Phần luật tra gene không giải thích được",
                                    "Và nó không phải sinh học"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Một bảng tra thắng mọi mô hình của dự án, nên thứ duy nhất còn đáng mô hình hoá là vài phần trăm "
        "mà nó bỏ sót. Deck này nói về các ca đó, và về thứ nằm dưới breakpoint.",
        "Dự đoán viết trước mỗi lượt chạy. Không tải gì, không huấn luyện lại.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 6 tháng 12 năm 2026"])


def overview(prs):
    s = blank(prs, "Ba câu hỏi, và câu trả lời hoá ra là gì")
    table(s, [
        ["Câu hỏi", "Em đoán", "Dữ liệu nói"],
        ["Bộ gen kháng mà trống gene có phải chủng đã mất plasmid", "Chắc là không", "Không. Chúng giống chủng nhạy bình thường"],
        ["Dưới breakpoint có gì để học không", "Không, chỉ là nhiễu theo đợt", "Có, theo dòng, nhưng gần như vô dụng"],
        ["Cohort ngoài có thêm được nhãn đo thật không", "Chưa ai hỏi", "Có, nhiều gấp ba tới bốn lần"],
    ], top=1.6, first_col=4.6, row_h=0.62)
    body(s, ["Mỗi câu trả lời kéo theo một đính chính cho thứ đã viết trước đó, kể cả cho deck em dựng chiều nay. "
             "Hai slide cuối là các đính chính đó.",
             "Mã ở code/gr1_residual, số ở results/gr1_residual_20261206."], top=4.6, height=1.4)


def lineage(prs):
    s = blank(prs, "Các bộ gen đó nằm ở dòng của chủng nhạy")
    body(s, ["11 bộ gen kháng từ hai lớp thuốc trở lên mà không có gene nào. Nếu chúng đã mất một nguyên tố di "
             "động thì dòng của chúng phải giống dòng của chủng kháng có gene."], top=1.5, height=1.0)
    table(s, [
        ["Tỉ lệ bộ gen theo cụm dòng", "Chủng kháng có gene", "Chủng nhạy, trống gene", "11 ca bất đồng"],
        ["Cụm 90", "0,04", "0,41", "0,55"],
        ["Cụm 98", "0,02", "0,28", "0,27"],
        ["Cụm 105 và 75, nơi kháng thuốc sống", "0,65", "0,01", "0,09"],
    ], top=2.7, first_col=5.2, row_h=0.45)
    body(s, ["Ước lượng tỉ lệ giống dòng chủng kháng: 0,07, khoảng 0,00 tới 0,28. Đối chứng rút từ chủng kháng cho "
             "1,00 và rút từ chủng nhạy cho 0,00, nên phép thử có hiệu lực.",
             "Trong 10 hàng xóm gần nhất của chúng, trung bình chỉ 0,18 bộ gen kháng. Chủng nhạy là 0,20, chủng "
             "kháng thật là 7,83."], top=4.7, height=2.0)


def batch(prs):
    s = blank(prs, "Chúng là một đợt, giải trình tự muộn nhiều năm")
    table(s, [
        ["Năm phân lập", "Bộ gen", "Giải trình tự muộn", "Kháng mà trống gene", "Có gene mà nhạy"],
        ["2015", "217", "214", "12", "0"],
        ["2016", "237", "201", "6", "1"],
        ["2017 tới 2022", "713", "1", "2", "9"],
    ], top=1.5, first_col=3.4, row_h=0.45)
    body(s, ["18 trên 416 bộ gen giải trình tự muộn so với 2 trên 751 giải trình tự ngay, tỉ số chênh 16,9. Lỗi "
             "theo chiều ngược lại không đi theo đợt chút nào.",
             "Chúng còn đi thành chuỗi số mẫu liền nhau: 9 trên 20 bộ gen nằm cách một bộ gen cùng loại không quá "
             "hai số, trong khi ngẫu nhiên chỉ cho 1,1.",
             "Năm trong tám cặp liền nhau là chủng khác hẳn, nên đây không phải một chủng giải trình tự hai lần. "
             "Mất plasmid là chuyện của từng chủng, không đi theo số mẫu."], top=3.6, height=2.6)


def consequence(prs):
    s = blank(prs, "Sàn ba phần trăm là của riêng đợt đó")
    table(s, [
        ["Luật trên cả 1.167 bộ gen", "Ô kháng", "Bỏ sót", "Tỉ lệ bỏ sót"],
        ["Phân lập 2015 và 2016", "413", "29", "0,070"],
        ["Phân lập 2017 tới 2022", "508", "11", "0,022"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["9 trong 11 ca bỏ sót về sau thuộc đúng hai bộ gen, và một trong hai là ca quần thể hỗn hợp mà read "
             "thô đã thấy hôm 29 tháng 11.",
             "Thứ khớp với mọi dấu vết: tế bào được đo kháng sinh đồ và tế bào được giải trình tự không phải cùng "
             "một quần thể, theo một chiều, theo lô, đúng thời kỳ hai việc cách nhau vài năm.",
             "Thứ em không tách được: nuôi cấy lẫn, nhiễm chéo lúc đo, và gán kết quả nhầm mẫu đều cho hình ảnh "
             "giống hệt nhau. Muốn chốt thì phải quay lại chủng lưu."], top=3.3, height=2.8)


def streptomycin(prs):
    s = blank(prs, "Streptomycin ngừng được đo từ năm 2020")
    table(s, [
        ["Cohort nội bộ, luật so với NARMS", "Bộ gen", "Bắt đúng", "Bỏ sót", "Báo nhầm", "Tỉ lệ báo nhầm"],
        ["Cả tám năm, như đã báo ngày 29 tháng 11", "1.167", "124", "29", "38", "0,0375"],
        ["Chỉ 2015 tới 2019, các năm có kết quả", "872", "124", "29", "7", "0,0097"],
    ], top=1.6, first_col=4.6, row_h=0.5)
    body(s, ["Không bộ gen nào của 2020, 2021, 2022 có kết quả streptomycin, nhưng 31 bộ gen trong đó mang gene. "
             "Chúng bị tính thành báo nhầm.",
             "Vậy câu luật hỏng cả hai chiều ở nội bộ là sai: nội bộ luật chỉ bỏ sót. Và tỉ lệ kháng theo tổ hợp "
             "gene đổi, 0,77 và 0,80 thành 0,98 và 0,98.",
             "17 bộ gen chỉ kháng streptomycin rải đều theo năm và theo dòng, đúng hình ảnh chủng hoang dã đọc sát "
             "breakpoint. Deck 54 nói ngược lại, câu đó quá tay."], top=3.6, height=2.6)


def below(prs):
    s = blank(prs, "Dưới breakpoint có dấu vết của dòng")
    body(s, ["919 bộ gen không mang gene kháng nào. Trong nhóm đó, MIC chính xác đi theo đợt đo hay theo bộ gen? "
             "AUC qua kiểm định chéo, nhãn dòng hoán vị bên trong từng năm."], top=1.5, height=1.0)
    table(s, [
        ["Chỉ ô không kháng", "Chỉ năm", "Chỉ dòng", "Cả hai", "Dòng thêm"],
        ["CHL, 8 so với 4 trở xuống", "0,564", "0,664", "0,705", "0,141"],
        ["FOX, từ 4 so với 2 trở xuống", "0,607", "0,658", "0,718", "0,111"],
        ["AMP, 2 so với 1", "0,564", "0,661", "0,685", "0,122"],
        ["FIS, từ 32 so với 16", "0,752", "0,558", "0,775", "0,023"],
    ], top=2.7, first_col=4.4, row_h=0.45)
    body(s, ["Cụm 98 đọc CHL bằng 8 ở 82 phần trăm số bộ gen, cụm 90 chỉ 42 phần trăm, và cao hơn ở cả tám năm. "
             "Cụm 84 đọc FOX cao ở 90 phần trăm. FIS thì ngược lại, gần như toàn là đợt đo.",
             "Nhưng nó gần như vô dụng: đoán đúng bậc từ tổ hợp gene đạt 0,814, thêm năm 0,826, thêm dòng 0,830, "
             "và EA không nhúc nhích."], top=4.9, height=1.9)


def labels(prs):
    s = blank(prs, "19.210 kết quả MIC đo thật chưa ai dùng")
    body(s, ["Ngày 29 tháng 11 chỉ giữ bản ghi lab có chữ kháng hoặc nhạy. Phần còn lại là MIC broth dilution với "
             "cột kiểu hình bỏ trống, trong đó có toàn bộ bộ gen Saintpaul."], top=1.5, height=1.0)
    table(s, [
        ["Bộ gen có nhãn đo thật", "Ngày 29 tháng 11", "Thêm MIC", "Gấp"],
        ["AMP", "826", "2.275", "2,8"],
        ["CHL", "823", "2.253", "2,7"],
        ["AXO", "505", "1.954", "3,9"],
        ["FIS", "423", "1.761", "4,2"],
        ["Saintpaul, thuốc bất kỳ", "0", "350", ""],
    ], top=2.5, first_col=4.4, row_h=0.42)
    body(s, ["Lớp suy từ breakpoint CLSI, đối chiếu với 2.613 bản ghi có cả MIC lẫn kiểu hình; ô nào có cả hai thì "
             "hai nguồn trùng nhau 100 phần trăm. AUG và CIP trượt phép đối chiếu nên giữ nhãn cũ.",
             "Ô chỉ có nhãn máy từ 75,9 phần trăm xuống 33,2 phần trăm. Trên 1.510 ô kháng mới, luật bỏ sót 2,2 "
             "phần trăm và báo nhầm 0,75 phần trăm, không kém nhãn cũ."], top=5.25, height=1.9)


def curve(prs):
    s = blank(prs, "Đường cong 18 tháng 11, đo lại được")
    table(s, [
        ["Số bộ gen huấn luyện", "175", "350", "700", "1.215", "1.626"],
        ["Average precision", "0,951", "0,950", "0,951", "0,952", "0,954"],
        ["Tỉ lệ bỏ sót", "0,211", "0,118", "0,065", "0,062", "0,060"],
    ], top=1.6, first_col=3.6, row_h=0.45)
    body(s, ["Cùng mã của ngày 18 tháng 11, không sửa một dòng, trên chú giải thống nhất và 34 ô đủ lực.",
             "Xếp hạng phẳng từ 175 bộ gen, nên câu bão hoà đo lại được. Bỏ sót ca kháng thì không phẳng: nó cần "
             "khoảng 700 bộ gen rồi mới đứng yên.",
             "Vậy câu 175 bộ gen là đủ đúng cho xếp hạng và sai cho con số lâm sàng, tức con số quan trọng. Và luật "
             "không huấn luyện bỏ sót 0,030 so với 0,060 của mô hình ở mọi cỡ."], top=3.3, height=2.8)


def corrections(prs):
    s = blank(prs, "Đính chính cho những gì em viết chiều nay")
    table(s, [
        ["Ở đâu", "Đã viết", "Phải sửa thành"],
        ["Deck 54, slide 10", "1.451 bộ gen ngoài, đúng ba mức 0,933", "1.615 bộ gen, 0,929. Khoá bộ gen bị đọc bằng số thực"],
        ["Deck 54, slide 7", "Ca bỏ sót STR không phải chủng hoang dã ở 32", "Chưa chứng minh. 17 trên 29 ca đúng hình ảnh chủng hoang dã"],
        ["Deck 54, slide 12", "Một bảng tra thắng mọi mô hình của dự án", "Đúng, nhưng ngày 17 và 21 tháng 11 đã cho thấy. Mới là phần năm thuốc"],
        ["29 tháng 11, mục 3", "Streptomycin báo nhầm 38", "7, sau khi bỏ các năm không đo"],
        ["29 tháng 11, mục 1", "Saintpaul không có nhãn lab nào", "Có 4.614 MIC broth dilution không ghi kiểu hình"],
    ], top=1.5, first_col=2.6, row_h=0.70)
    body(s, ["Dòng đính chính đã gắn vào các tệp cũ, bản đầy đủ ở results/gr1_residual_20261206."],
         top=5.9, height=0.8)


def next_steps(prs):
    s = blank(prs, "Chốt lại")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã rõ"], bold=True, spacing=0)
    body(s, ["Các bộ gen kháng mà trống gene là chuyện xử lý mẫu ở đợt 2015 và 2016, không phải sinh học chưa "
             "biết, và sàn ba phần trăm chính là đợt đó.",
             "Dưới breakpoint, MIC có đi theo dòng, nhưng chỉ đáng 1,6 điểm đúng bậc và không đổi EA.",
             "Cohort ngoài có nhiều gấp ba tới bốn lần nhãn đo thật so với điều dự án vẫn nghĩ, kể cả Saintpaul."],
         top=1.9, height=2.2, spacing=10)
    text(s, 0.72, 4.2, 11.9, 0.5, ["Tiếp theo"], bold=True, spacing=0)
    body(s, ["Hỏi người giữ cohort xem chủng 2015 và 2016 có được nuôi cấy lại trước khi giải trình tự không, và "
             "các số mẫu liền nhau có cùng một đĩa không. Một câu hỏi đó đóng được cả phần này.",
             "Chạy lại mọi con số streptomycin nội bộ, chỉ trên 2015 tới 2019.",
             "Chạy lại nhánh chuyển serovar trên nhãn mở rộng, nơi Saintpaul lần đầu có kết quả đo."],
         top=4.7, height=2.0, spacing=10)


ORDER = [title, overview, lineage, batch, consequence, streptomycin, below, labels, curve, corrections, next_steps]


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
