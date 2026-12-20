"""Deck 54: nghien cuu moi tu cac lo hong cua deck 53 (06/12/2026).

Cung kieu deck 53: chu den nen trang, Helvetica Neue. Theo yeu cau ngay 06/12:
chi hai co chu (30 cho tieu de, 16 cho moi thu con lai), khong gach ngang, khong cham noi.
So lieu lay tu results/gr1_newgap_20261206/ (chay code/gr1_reads/newgap_20261206.py).

  python code/gr1_reads/build_newgap_deck.py
"""
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "slides/54_nghien_cuu_moi_tu_lo_hong.pptx"
BLACK = RGBColor(0, 0, 0)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Helvetica Neue"
BIG, BODY = 30, 16
BANNED = ["**", "`", "-", "‐", "‑", "‒", "–", "—", "−", "­",
          "…", "...", "·", "•"]
PAGE = {"n": 0}


def clean(t):
    for b in BANNED:
        if b in t:
            raise ValueError(f"ky tu cam {b!r} trong: {t!r}")
    return t


def text(s, left, top, width, height, lines, size=BODY, bold=False, spacing=10,
         align=PP_ALIGN.LEFT):
    f = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height)).text_frame
    f.word_wrap = True
    for i, line in enumerate(lines):
        p = f.paragraphs[0] if i == 0 else f.add_paragraph()
        p.alignment = align
        p.space_after = Pt(spacing)
        r = p.add_run()
        r.text = clean(line)
        r.font.size, r.font.bold, r.font.name = Pt(size), bold, FONT
        r.font.color.rgb = BLACK


def blank(prs, title=None):
    PAGE["n"] += 1
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid()
    s.background.fill.fore_color.rgb = WHITE
    text(s, 11.9, 6.95, 0.7, 0.35, [f"{PAGE['n']:02d}"], align=PP_ALIGN.RIGHT, spacing=0)
    if title:
        text(s, 0.72, 0.38, 12.0, 0.8, [title], size=BIG, bold=True, spacing=0)
    return s


def table(s, rows, top, first_col=4.0, left=0.72, width=11.9, row_h=0.40):
    sh = s.shapes.add_table(len(rows), len(rows[0]), Inches(left), Inches(top),
                            Inches(width), Inches(row_h * len(rows)))
    t = sh.table
    t.first_row = False
    t.horz_banding = False
    other = (width - first_col) / (len(rows[0]) - 1)
    t.columns[0].width = Emu(int(Inches(first_col)))
    for c in range(1, len(rows[0])):
        t.columns[c].width = Emu(int(Inches(other)))
    for r, row in enumerate(rows):
        t.rows[r].height = Emu(int(Inches(row_h)))
        for c, v in enumerate(row):
            cell = t.cell(r, c)
            cell.text = ""
            cell.fill.solid()
            cell.fill.fore_color.rgb = WHITE
            cell.margin_left = Pt(5)
            run = cell.text_frame.paragraphs[0].add_run()
            run.text = clean(str(v))
            run.font.size, run.font.bold, run.font.name = Pt(BODY), r == 0, FONT
            run.font.color.rgb = BLACK


def body(s, lines, top=1.6, height=5.2, spacing=12):
    text(s, 0.72, top, 11.9, height, lines, spacing=spacing)


def s_title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Nghiên cứu tiếp từ các lỗ hổng",
                                    "Chín phép đo mới trên dữ liệu có sẵn"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Deck 53 để lại hai lỗ hổng chưa đóng: nhãn AUG có hai định nghĩa, và streptomycin "
        "dùng hai breakpoint mà nội bộ không có MIC.",
        "Lần này đóng cả hai, rồi đẩy tiếp bảy câu hỏi nảy ra từ kết quả. Chỉ dùng dữ liệu và dự đoán đã có trong máy.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 6 tháng 12 năm 2026"])


def s_map(prs):
    s = blank(prs, "Lỗ hổng còn mở và hướng mới cho từng cái")
    table(s, [
        ["Lỗ hổng từ deck 53", "Vì sao chưa đóng", "Hướng mới hôm nay"],
        ["Hai nhánh code, hai định nghĩa nhãn AUG", "Mỗi nhánh gộp hoặc bỏ mức I", "Dự đoán ba mức S, I, R bằng allele"],
        ["STR dùng hai breakpoint, 32 và 64", "Nội bộ không có MIC của STR", "Thống nhất breakpoint trên cohort ngoài"],
        ["Ca bỏ sót nội bộ có phải chủng hoang dã ở MIC 32", "Chưa có phép thử", "Xem MIC đo chính xác của bộ gen không gene"],
        ["Nhãn ngoài của khoá luận", "Tệp AMR.tbl.v4 không còn", "Chưa làm"],
        ["MIC STR của 1.167 bộ gen nội bộ", "Chưa có đường tải", "Chưa làm"],
    ], top=1.6, first_col=4.6, row_h=0.62)
    body(s, ["Sau đó đẩy tiếp ba câu hỏi nảy ra từ kết quả: mức I của các thuốc khác, mô hình học có vượt luật không, "
             "luật có chuyển sang cohort ngoài không, và luật so với các mô hình đã báo ra sao.",
             "Mã: ba tệp newgap trong code/gr1_reads. Kết quả: results/gr1_newgap_20261206."],
         top=5.5, height=1.4)


def s_aug_table(prs):
    s = blank(prs, "Hướng mới 1: AUG dự đoán thẳng ba mức bằng allele")
    body(s, ["Luật cố định, không học: mang blaCMY thì R, chỉ mang blaCARB thì I, còn lại S. "
             "Áp lên cả 1.167 bộ gen nội bộ, so với kết luận S, I, R của NARMS."], top=1.5, height=1.0)
    table(s, [
        ["Nhãn NARMS", "Đoán S", "Đoán I", "Đoán R", "Tổng"],
        ["S", "1.023", "5", "0", "1.028"],
        ["I", "4", "64", "0", "68"],
        ["R", "1", "4", "66", "71"],
    ], top=2.7, first_col=3.0, row_h=0.45)
    body(s, ["Đúng 1.153 trên 1.167, tức 0,988, cho bài toán ba mức.",
             "64 trên 68 ca trung gian được gọi đúng chỉ từ blaCARB. Mức I của AUG không phải nhiễu mà là một allele.",
             "13 trên 14 ca sai nằm đúng một bậc pha loãng cạnh ranh giới lớp: MIC 8 hoặc 16 hoặc 32."],
         top=4.7, height=2.0)


def s_aug_defs(prs):
    s = blank(prs, "Hướng mới 1: khác biệt giữa hai nhánh chỉ là định nghĩa")
    table(s, [
        ["Cùng một luật, ba cách đọc nhãn", "Số bộ gen", "Ca dương", "Accuracy", "Bỏ sót ca kháng", "Báo nhầm"],
        ["Gộp I vào R, nhánh graph", "1.167", "139", "0,9914", "0,0360", "0,0049"],
        ["Bỏ I, nhánh trình tự", "1.099", "71", "0,9955", "0,0704", "0,0000"],
        ["Ba mức S, I, R", "1.167", "", "0,9880", "", ""],
    ], top=1.6, first_col=4.0, row_h=0.5)
    body(s, ["Cùng một luật cho tỉ lệ bỏ sót gấp đôi chỉ vì đổi cách đọc nhãn: 0,036 khi gộp I, 0,070 khi bỏ I.",
             "Vậy con số AUG của hai nhánh không so được với nhau, và không phản ánh mô hình nào giỏi hơn.",
             "Đề xuất: từ nay báo AUG ở ba mức. Luật allele là mức sàn, mô hình nào báo AUG phải vượt 0,988 ba mức."],
         top=3.9, height=2.8)


def s_level_I(prs):
    s = blank(prs, "Hướng mới 3: mức I của các thuốc khác có do allele không")
    table(s, [
        ["Thuốc, gene dùng để gọi", "Ca I", "Ca I có gene", "Ca R có gene", "Bỏ sót khi gộp I", "Trong đó là I"],
        ["AUG, blaCMY hoặc blaCARB", "68", "64", "70 trên 71", "5", "4"],
        ["CHL, floR, cmlA, catA", "11", "0", "112 trên 115", "14", "11"],
        ["FOX, blaCMY", "8", "5", "61 trên 63", "5", "3"],
        ["TET, mọi gene tet", "4", "0", "185 trên 195", "14", "4"],
    ], top=1.6, first_col=3.6, row_h=0.5)
    body(s, ["AUG là ngoại lệ: mức I gắn với một allele. Ở CHL và TET không ca I nào có gene, ở FOX hơn một nửa có blaCMY.",
             "Khi gộp I vào R như nhánh graph, 11 trong 14 ca bỏ sót CHL chính là ca I không gene. "
             "Đó là ca mà không mô hình dựa trên bộ gen nào bắt được.",
             "Hệ quả: một phần lớn tỉ lệ bỏ sót CHL đã báo là do định nghĩa nhãn, không phải lỗi mô hình."],
         top=4.4, height=2.4)


def s_lr(prs):
    s = blank(prs, "Hướng mới 4: mô hình học ba mức so với luật")
    body(s, ["Hồi quy logistic ba lớp trên đủ 18.125 cột accessory, C bằng 1, không chọn theo validation. "
             "Huấn luyện trên train cộng validation của phép chia AUG cố định, kiểm thử trên 234 bộ gen test."],
         top=1.5, height=1.0)
    table(s, [
        ["Trên cùng 234 bộ gen test", "Accuracy ba mức", "Đúng khi bên kia sai"],
        ["Luật allele, không học", "0,9872", "6"],
        ["Hồi quy logistic ba lớp", "0,9615", "0"],
    ], top=2.8, first_col=4.6, row_h=0.5)
    body(s, ["Luật đúng ở 6 ca mà mô hình sai, mô hình không đúng ca nào mà luật sai. McNemar p bằng 0,031.",
             "Mô hình học trên toàn bộ pangenome kém hơn một dòng tra allele. Tín hiệu AUG nằm gọn trong hai gene, "
             "thêm 18.125 cột chỉ thêm nhiễu.",
             "Mức sàn 0,988 đứng vững trên cohort nội bộ."], top=4.6, height=2.2)


def s_ext(prs):
    s = blank(prs, "Hướng mới 5: luật AUG ba mức trên cohort ngoài")
    body(s, ["1.451 bộ gen ngoài có MIC AUG đo thật, xếp lớp theo CLSI: S đến 8, I bằng 16, R từ 32."], top=1.5, height=0.6)
    table(s, [
        ["Nhãn đo thật", "Đoán S", "Đoán I", "Đoán R", "Tổng"],
        ["S", "1.233", "0", "2", "1.235"],
        ["I", "81", "1", "0", "82"],
        ["R", "14", "0", "120", "134"],
    ], top=2.2, first_col=3.0, row_h=0.45)
    body(s, ["Accuracy ba mức 0,933, thấp hơn nội bộ. Phần R chuyển được: 120 trên 122 ca đoán R là đúng.",
             "Phần I không chuyển được: blaCARB gần như vắng ở cohort ngoài, chỉ 1 bộ gen. "
             "81 ca I không có allele nào của luật, 61 ca chỉ mang blaTEM1, 65 ca thuộc Saintpaul.",
             "blaTEM1 nằm ngay ranh giới S và I: ở Saintpaul 99 bộ gen MIC 8 và 57 bộ gen MIC 16. "
             "Nội bộ 41 trên 46 bộ gen mang blaTEM ở MIC 8. Mức sàn 0,988 là của riêng cohort Typhimurium."],
         top=4.2, height=2.6)


def s_str_mic(prs):
    s = blank(prs, "Hướng mới 2: MIC streptomycin theo kiểu gen")
    body(s, ["Cohort ngoài, nhãn broth dilution đo thật, 381 bộ gen. Chỉ tính MIC ghi bằng hoặc lớn hơn, "
             "bỏ các giá trị bị chặn dạng nhỏ hơn hoặc bằng."], top=1.5, height=1.0)
    table(s, [
        ["MIC mg/L", "4", "8", "16", "32", "64"],
        ["Không gene STR", "4", "18", "4", "0", "1"],
        ["Có gene STR", "0", "0", "0", "7", "107"],
    ], top=2.7, first_col=3.0, row_h=0.45)
    body(s, ["Bộ gen không gene STR, khi đo được chính xác, nằm ở MIC 4 đến 16, đỉnh ở 8. Không bộ gen nào ở 32.",
             "MIC 32 chính xác chỉ gặp ở bộ gen có gene: 7 trên 7, trong đó 6 mang riêng aadA1.",
             "Bản ghi ngoài gọi MIC 32 là nhạy, NARMS từ 2014 gọi là kháng. Chính 7 bộ gen này là chỗ hai cohort lệch nhau."],
         top=4.3, height=2.4)


def s_str_rule(prs):
    s = blank(prs, "Hướng mới 2: luật STR dưới breakpoint thống nhất")
    table(s, [
        ["Breakpoint", "Ca kháng", "Bắt đúng", "Bỏ sót", "Báo nhầm", "Tỉ lệ bỏ sót", "Tỉ lệ báo nhầm"],
        ["Bản ghi gốc, kháng khi trên 32", "116", "111", "5", "20", "0,0431", "0,0755"],
        ["NARMS, kháng khi từ 32", "123", "118", "5", "13", "0,0407", "0,0504"],
    ], top=1.6, first_col=3.6, row_h=0.55)
    body(s, ["7 trong 20 ca báo nhầm biến mất khi dùng cùng breakpoint với NARMS. Đó là lỗi của thước đo, không phải của luật.",
             "11 ca báo nhầm còn lại có MIC nhỏ hơn hoặc bằng 32, panel không đủ bậc để phân xử. 2 ca không có MIC.",
             "Nói cách khác, aadA1 cho MIC ngay ở breakpoint: kháng theo NARMS, nhạy theo bản ghi ngoài. "
             "Bất đồng STR ngoài cohort phần lớn là chuyện breakpoint."],
         top=3.5, height=3.2)


def s_str_internal(prs):
    s = blank(prs, "Hệ quả cho ca bỏ sót STR của cohort nội bộ")
    body(s, [
        "Giả thuyết ở deck 53: 29 ca nội bộ kháng STR mà không có gene là chủng hoang dã có MIC đúng bằng 32, "
        "bị NARMS gọi kháng vì breakpoint thấp.",
        "Phép thử gián tiếp từ cohort ngoài: chủng hoang dã đo chính xác có MIC từ 4 đến 16, không ca nào chạm 32. "
        "MIC 32 thuộc về bộ gen mang aadA1.",
        "Vậy giả thuyết chủng hoang dã ở breakpoint không được ủng hộ. Cùng với kết quả read thô ở deck 53, "
        "nơi 14 trên 14 ca chỉ kháng STR không có gene trong read, khả năng còn lại nặng hơn là mẫu đo kháng sinh đồ "
        "khác mẫu giải trình tự, hoặc sai số AST.",
        "Giới hạn: đây là suy luận chéo cohort, khác serovar và khác panel. 124 giá trị bị chặn ở 32 trong cohort ngoài "
        "có thể che một số chủng hoang dã ở 32. Muốn đóng hẳn vẫn cần MIC STR nội bộ.",
    ], top=1.6, spacing=16)


def s_rescore(prs):
    s = blank(prs, "Hướng mới 6: các mô hình đã báo, đo lại khi bỏ ca I")
    body(s, ["Dùng lại dự đoán test đã lưu, ngưỡng 0,5, không chạy lại gì. Trung bình năm thuốc khớp đúng con số đã báo, "
             "nên phép đo lại dùng đúng tệp."], top=1.5, height=1.0)
    table(s, [
        ["Trung bình năm thuốc, 234 test", "F1 gộp I", "Bỏ sót gộp I", "F1 bỏ I", "Bỏ sót bỏ I"],
        ["GCN gốc", "0,0942", "0,9407", "0,0692", "0,9550"],
        ["GCN sửa readout", "0,6767", "0,3381", "0,6382", "0,3590"],
        ["Kiến trúc tập gene G3", "0,8543", "0,1637", "0,8566", "0,1449"],
        ["Hồi quy logistic 18.125 cột", "0,8475", "0,2036", "0,8476", "0,1884"],
    ], top=2.6, first_col=4.4, row_h=0.45)
    body(s, ["Riêng CHL, bỏ 3 ca I ở test làm tỉ lệ bỏ sót của tập gene G3 giảm từ 0,240 xuống 0,136, "
             "của hồi quy logistic từ 0,200 xuống 0,091.",
             "Với AUG thì ngược lại: GCN sửa readout bỏ sót 0,393 lên 0,667 khi bỏ I, tức mô hình này bắt chủ yếu ca I dễ, "
             "còn ca R thật thì sót."], top=5.0, height=1.9)


def s_rule_vs_models(prs):
    s = blank(prs, "Hướng mới 7: luật allele so với mọi mô hình đã báo")
    table(s, [
        ["Thuốc, cùng 234 test", "F1 luật", "F1 tập gene G3", "Luật đúng, G3 sai", "G3 đúng, luật sai"],
        ["AMP", "0,9744", "0,8718", "8", "0"],
        ["AUG", "0,9643", "0,8727", "5", "0"],
        ["AXO", "1,0000", "0,8387", "5", "0"],
        ["CHL", "0,8889", "0,8085", "4", "0"],
        ["FOX", "0,9630", "0,8800", "2", "0"],
        ["Trung bình hoặc tổng", "0,9581", "0,8543", "24", "0"],
    ], top=1.5, first_col=3.6, row_h=0.45)
    body(s, ["Luật tra cột determinant của NARMS, không học: F1 trung bình 0,958, bỏ sót 0,071, báo nhầm 0,001. "
             "Mô hình tốt nhất đã báo đạt F1 0,854.",
             "Luật đúng ở 24 ca mà G3 sai, G3 không đúng ca nào mà luật sai. Gộp năm thuốc, McNemar p dưới 0,000001.",
             "Nghĩa là trên dữ liệu này mọi mô hình học, kể cả GCN, đều kém một bảng tra gene. "
             "Luật là mức sàn bắt buộc phải báo cạnh mọi con số mô hình."], top=4.8, height=2.1)


def s_rule_full(prs):
    s = blank(prs, "Hướng mới 8: luật trên cả 1.167 bộ gen, bảy thuốc")
    table(s, [['Thuốc', 'Bỏ sót', 'Báo nhầm', 'F1', 'Khoảng tin cậy F1', 'Tỉ lệ bỏ sót'], ['AMP', '12 trên 199', '0', '0,969', '0,950 đến 0,985', '0,060'], ['AUG', '5 trên 139', '5', '0,964', '0,939 đến 0,984', '0,036'], ['AXO', '2 trên 71', '0', '0,986', '0,963 đến 1,000', '0,028'], ['CHL', '14 trên 126', '0', '0,941', '0,906 đến 0,970', '0,111'], ['FOX', '5 trên 71', '0', '0,964', '0,928 đến 0,993', '0,070'], ['TET', '14 trên 199', '1', '0,961', '0,940 đến 0,980', '0,070'], ['FIS', '8 trên 207', '3', '0,973', '0,955 đến 0,988', '0,039']], top=1.5, first_col=1.2, row_h=0.42)
    body(s, ["Luật không học nên không phụ thuộc phép chia: đo được trên toàn cohort, bootstrap 2.000 lần.",
             "Cận dưới F1 của luật ở mọi thuốc đều trên 0,90, cao hơn F1 trung bình 0,854 của mô hình tốt nhất trên test.",
             "Gần như toàn bộ lỗi là bỏ sót, báo nhầm chỉ 9 ca trên 7 thuốc. CHL bỏ sót nhiều nhất, 11 trong 14 ca là mức I."],
         top=5.15, height=1.8, spacing=8)


def s_mic(prs):
    s = blank(prs, "Hướng mới 9: bảng tra MIC theo allele so với hồi quy GCN")
    body(s, ["Bảng tra: với mỗi tổ hợp gene liên quan, lấy MIC phổ biến nhất trên train. EA là tỉ lệ dự đoán "
             "lệch không quá một bậc pha loãng. Ca khó là ca có MIC khác giá trị phổ biến."], top=1.5, height=1.0)
    table(s, [
        ["Trung bình năm thuốc, 234 test", "EA", "EA ca khó", "Đúng bậc"],
        ["Mức sàn, đoán MIC phổ biến nhất", "0,884", "0,428", "0,726"],
        ["Hồi quy GCN gốc", "0,780", "0,711", "0,229"],
        ["Bảng tra theo allele, không học mạng", "0,980", "0,927", "0,814"],
    ], top=2.6, first_col=4.8, row_h=0.45)
    body(s, ["Hồi quy GCN gốc thấp hơn cả mức sàn ở AMP, AUG, AXO và FOX, và đúng bậc chỉ 0,229 so với 0,726 của mức sàn. Chỉ CHL vượt mức sàn.",
             "Bảng tra đạt EA 0,980 và đúng bậc 0,814, vượt ngưỡng 90 phần trăm của FDA ở cả năm thuốc, AXO đạt 1,000.",
             "Kết luận giống phân loại: MIC của các thuốc này do allele quyết định. Mạng không thêm được gì."],
         top=4.7, height=2.1)


def s_next(prs):
    s = blank(prs, "Kết luận và việc tiếp theo")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã đóng"], bold=True, spacing=0)
    body(s, ["Luật allele không học hơn mọi mô hình đã báo: F1 0,958 so với 0,854. Bảng tra MIC theo allele đạt EA 0,980, GCN 0,780.",
             "AUG: mức I là allele blaCARB, luật ba mức đạt 0,988. CHL và TET: mức I không có gene.",
             "STR ngoài cohort: 7 trên 20 ca báo nhầm là do breakpoint. Giả thuyết chủng hoang dã ở MIC 32 không được ủng hộ.",
             "Luật AUG chuyển được phần R sang cohort ngoài, phần I thì không vì blaTEM1 nằm ở ranh giới S và I."],
         top=1.9, height=2.6, spacing=8)
    text(s, 0.72, 4.3, 11.9, 0.5, ["Còn lại"], bold=True, spacing=0)
    body(s, ["Sửa báo cáo: luật allele làm mức sàn cạnh mọi mô hình, AUG báo ba mức, CHL kèm số ca I không gene.",
             "Hướng mô hình đáng làm tiếp là phần luật không giải thích được: ca kháng không gene, và mức I ở cohort ngoài.",
             "Tìm MIC STR nội bộ qua nền tảng mới của CDC, và kiểm bảng nhãn ngoài của khoá luận nếu tìm lại được tệp."],
         top=4.8, height=1.9, spacing=8)


ORDER = [s_title, s_map, s_aug_table, s_aug_defs, s_str_mic, s_str_rule, s_str_internal,
         s_level_I, s_lr, s_ext, s_rescore, s_rule_vs_models, s_rule_full, s_mic, s_next]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides)} slides")


if __name__ == "__main__":
    build()
