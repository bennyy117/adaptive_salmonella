"""Deck 73, tieng Viet: dem thu muoi bon, cac dot BQ, BR, BS (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck73_en.py.

  python code/gr1_era/build_deck73_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/73_audit_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bản kiểm toán em tưởng không chạy",
                                    "đã nằm trên đĩa một tuần"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Đêm thứ năm em ghi bốn nhóm kiểm toán là không chạy được. Một nhóm đã chạy, chỉ là không ai mở thư "
        "mục của nó ra. Mọi con số nó kiểm đều tái lập, còn năm cách đọc của em thì không.",
        "Rồi hai phép thử có chốt trước cho điều nó tìm ra, trên những cấu hình nó chưa đụng, và một phép lật "
        "ngược nó với chính mô hình em đang khuyến nghị.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười bốn"])


def bq_found(prs):
    s = blank(prs, "Mọi con số tái lập, cách đọc thì không")
    table(s, [
        ["Đợt", "Em đã viết", "Điều còn đứng"],
        ["W", "bộ gen cũ gần hơn 26 phần trăm", "0,7448, dưới 1 ở 2.000 trên 2.000 lần rút"],
        ["X2", "ca bỏ sót không cô lập trong thời kỳ của nó", "lỗi mã của em: 2,22 chứ không phải 0,79"],
        ["Y", "75 phần trăm mức phạt là chỗ cắt", "40 tới 77 phần trăm, tùy cách khớp chỗ cắt"],
        ["Z", "L1 hơn L2 cả khi L2 được chỗ cắt tốt nhất", "ở AP và báo nhầm; riêng bỏ sót thì trong nhiễu"],
        ["AA", "có tỉ lệ thật thì mức phạt biến mất", "so hai chỗ cắt khác nhau; còn 0,0295"],
        ["AA", "tỉ lệ không đọc được từ dữ liệu", "EM sau hiệu chỉnh lấy lại 76 phần trăm"],
    ], top=1.45, first_col=1.3, row_h=0.5)
    body(s, ["Kiểm toán viên chạy chín phần ngày 07/12 rồi hết hạn mức trước khi viết báo cáo. Chỗ nào nó nói "
             "khác bản gốc, em tự tính lại bằng một đường thứ ba trước khi tin bên nào.",
             "Thêm một phát hiện không đổi gì: các mô hình lbfgs từ đợt P tới AA dừng sau 20 tới 61 vòng, điểm "
             "lệch tới 0,42, vậy mà không con số gộp nào đổi quá ba ô."],
         top=5.2, height=2.0)


def bq_x2(prs):
    s = blank(prs, "Một kết luận của chính em dựa trên một lỗi mã")
    table(s, [
        ["Bỏ sót so với bắt được, khoảng cách tới bộ gen kháng cùng thời kỳ", "Thời kỳ cũ", "Thời kỳ mới"],
        ["Mã của em đã làm: bỏ mọi bộ gen bị bỏ sót", "0,791", "0,897"],
        ["Mã định làm: chỉ bỏ chính bộ gen ấy", "2,223", "2,420"],
    ], top=1.5, first_col=7.4, row_h=0.52)
    body(s, ["Mã đo mỗi ca bỏ sót chỉ tới các ca bắt được, và mỗi ca bắt được chỉ tới vài ca bỏ sót, nên tỉ số "
             "ấy so hai thứ khác nhau.",
             "Đo cho đúng thì ca bị bỏ sót cô lập cả giữa các bộ gen kháng của chính thời kỳ nó, xa ngang như "
             "với thời kỳ kia. X2 chấm lại là trượt, và cách đọc của nó rút lại."],
         top=3.75, height=2.6)


def bq_cut(prs):
    s = blank(prs, "Mức phạt chưa hết, em đã so hai chỗ cắt khác nhau")
    table(s, [
        ["Thời kỳ cũ, L2, ô kháng bị bỏ sót", "Vượt thời kỳ", "Chia ngẫu nhiên", "Mức phạt"],
        ["Cả hai ở 0,5", "109", "61", "0,1162"],
        ["Vượt thời kỳ cắt theo tỉ lệ thật, ngẫu nhiên ở 0,5", "60", "61", "không còn"],
        ["Cả hai cắt theo tỉ lệ thật", "60", "47", "0,0315"],
        ["Cả hai cắt theo tỉ lệ thật, mười hạt", "", "", "0,0295"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Đợt AA gọi kháng phần điểm cao nhất cho mô hình vượt thời kỳ nhưng để nhánh chia ngẫu nhiên ở 0,5, "
             "rồi viết rằng mức phạt đã hết. Con số nó in, 0,0073, lấy từ một lần rút ngẫu nhiên thứ hai; với "
             "lần rút của đợt Y, cùng phép so ấy dưới không 0,0024.",
             "Cho hai nhánh cùng một chỗ cắt thì còn 0,0295 ở thời kỳ cũ và 0,0256 ở thời kỳ mới, trên không ở "
             "mọi hạt. Chỗ cắt xóa chừng ba phần tư mức phạt, không xóa hết."],
         top=4.25, height=2.6)


def bq_errors(prs):
    s = blank(prs, "Đếm tổng lỗi thì bất đối xứng là một cuộc đổi")
    table(s, [
        ["L2 ở C bằng 1, mười hạt, so với chia ngẫu nhiên", "Bỏ sót thêm", "Báo nhầm thêm", "Lỗi thêm"],
        ["Huấn luyện thời kỳ mới, kiểm thời kỳ cũ", "46,6", "ít hơn 6,0", "40,6"],
        ["Huấn luyện thời kỳ cũ, kiểm thời kỳ mới", "2,7", "43,5", "46,2"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["Mức phạt em bỏ mười đêm để giải thích phần lớn là mô hình gọi kháng quá ít ở nơi tỉ lệ tăng và quá "
             "nhiều ở nơi tỉ lệ giảm. Tính tổng lỗi thì hai chiều thua gần bằng nhau.",
             "Lưới của đêm thứ tám, có sẵn trên đĩa, giới hạn điều đó: sự đối xứng chỉ có với L2 quanh C bằng 1 "
             "tới 3. Mô hình thưa thua 45 tới 51 ô ở chiều xuôi thời gian và gần như không gì ở chiều ngược, và "
             "đợt kế tiếp đi vào đúng chỗ đó."], top=3.75, height=2.8)


def bq_em(prs):
    s = blank(prs, "Tỉ lệ đọc được từ dữ liệu, sau cùng")
    table(s, [
        ["Thời kỳ cũ, L2, gọi kháng phần đầu theo tỉ lệ ước", "Bỏ sót", "Báo nhầm", "Sai số tỉ lệ"],
        ["Không ước, ngưỡng 0,5", "109", "19", ""],
        ["EM trên điểm thô", "102", "23", "0,0254"],
        ["EM sau khi hiệu chỉnh trong thời kỳ huấn luyện", "72", "40", "0,0110"],
        ["BBSE", "80", "35", "0,0147"],
        ["Tỉ lệ thật, một chặn trên", "60", "60", "0"],
    ], top=1.45, first_col=5.6, row_h=0.48)
    body(s, ["Đợt AA thử EM trên điểm thô rồi kết luận tỉ lệ phải lấy từ giám sát dịch tễ. Hiệu chỉnh trước, trên "
             "dự đoán CV bên trong thời kỳ huấn luyện, thì EM sai 0,011 và lấy lại 76 phần trăm phần mà tỉ lệ "
             "thật lấy lại. Em đã đoán dưới một nửa.",
             "Cũng công thức ấy ở chiều ngược lại, nơi tỉ lệ giảm, đưa báo nhầm từ 87 lên 171."],
         top=4.6, height=2.4)


def br_table(prs):
    s = blank(prs, "Với mô hình em khuyến nghị, mức phạt chiều xuôi là thật")
    table(s, [
        ["Cấu hình", "Kiểm trên", "Mức phạt ở 0,5", "Ở chỗ cắt bằng nhau"],
        ["Nội bộ, L1 chọn C trung thực", "thời kỳ cũ", "0,0145", "0,0000"],
        ["Nội bộ, L1 chọn C trung thực", "thời kỳ mới", "0,0472", "0,0650"],
        ["Ngoài, L2 ở C bằng 1", "thời kỳ cũ", "0,0245", "0,0090"],
        ["Ngoài, L2 ở C bằng 1", "thời kỳ mới", "0,0307", "0,0058"],
        ["Ngoài, L1 chọn C trung thực", "thời kỳ cũ", "0,0292", "0,0165"],
        ["Ngoài, L1 chọn C trung thực", "thời kỳ mới", "0,0219", "0,0012"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["Chỗ cắt bằng nhau nghĩa là cả hai nhánh gọi kháng đúng bằng số ca kháng thật. Ở ngoài cohort, mức "
             "phạt phần lớn là chỗ cắt. Ở nội bộ, mô hình thưa học trên 2015 và 2016 vẫn bỏ sót 65 trên 508 ô "
             "kháng ở chiều xuôi thời gian, trong khi nhánh chia ngẫu nhiên của chính nó bỏ sót 32."],
         top=5.0, height=1.6)


def br_forward(prs):
    s = blank(prs, "Chiều xuôi thời gian mới là chiều đáng kể")
    body(s, ["BR1 đoán hai chiều sẽ cách nhau dưới 0,03. Chúng cách nhau 0,0650, xa hơn cả ở 0,5. Với L1, cái giá "
             "của thời kỳ là xếp hạng, không phải chỗ cắt, và nó nằm đúng ở chiều duy nhất mà một lần triển khai "
             "phải đối mặt.",
             "Tính tuyệt đối thì L1 vẫn hơn L2 ở chiều xuôi, 73 bỏ sót và 51 báo nhầm so với 83 và 85, nên khuyến "
             "nghị vẫn đứng. Cái phải bỏ là trích con số chia ngẫu nhiên của L1 như con số triển khai: chúng tô "
             "đẹp nó chừng 33 ca bỏ sót trên 508.",
             "Và câu kết của đêm qua, rằng mức phạt lớn chỉ sống ở một tổ hợp, đã sai ngay trên bảng của đợt BN. "
             "Ở chiều xuôi thời gian, L1 vốn đã ở 0,0472."], top=1.5, height=5.0)


def bs_table(prs):
    s = blank(prs, "Phép ước tỉ lệ mang sang được, cái lợi thì không")
    table(s, [
        ["Tổng lỗi, gộp hai chiều", "Ngưỡng 0,5", "EM sau hiệu chỉnh", "Tỉ lệ thật"],
        ["Nội bộ, L1 chọn C trung thực", "183", "232", "206"],
        ["Ngoài, L2 ở C bằng 1", "223", "237,4", "230,8"],
        ["Ngoài, L1 chọn C trung thực", "222", "244,4", "266,3"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["EM sau hiệu chỉnh ước tỉ lệ của nơi triển khai sai 0,005 tới 0,015 ở cả sáu ô, so với 0,034 tới "
             "0,046 của tỉ lệ huấn luyện; EM trên điểm thô có lần gọi hơn 430 báo nhầm. Nhưng gọi kháng phần đầu "
             "theo tỉ lệ ấy vẫn làm tổng lỗi tăng ở mọi nơi, kể cả với tỉ lệ thật.",
             "Với mô hình thưa nội bộ, bỏ sót giảm từ 124 xuống 98 còn báo nhầm tăng từ 59 lên 134, chừng ba báo "
             "nhầm cho mỗi ca kháng bắt lại. Đó là một cuộc đổi, không phải một cách chữa."],
         top=3.85, height=2.8)


def tally(prs):
    s = blank(prs, "Mười bảy dự đoán đêm nay, ba cái sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BQ, bản kiểm toán bị bỏ quên", "10", "BQ6, BQ7", "cả mười"],
        ["BR, chỗ cắt bằng nhau trên cấu hình mới", "3", "BR1", "không"],
        ["BS, cách chữa trên cấu hình mới", "4", "không", "không"],
        ["X2, chấm lại sau lỗi mã", "", "X2", ""],
        ["Mười bốn đêm, mọi đợt", "257", "75", "41"],
        ["Chỉ tính phép thử thật", "216", "71", ""],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["BR1 là cái đáng kể: em tưởng phát hiện của kiểm toán viên sẽ mang sang mô hình thưa, và nó lật "
             "ngược. BQ6 và BQ7 trượt vì em vẫn tin đợt AA, điều mà bản kiểm toán đã lật từ một tuần trước, chỉ "
             "là chưa ai đọc.",
             "Verify bắt được một ô của chính em: một bộ hiệu chỉnh dừng sớm làm tròn một số lần gọi kháng sai "
             "chiều, và em đã chạy lại tới hội tụ. Không dự đoán nào đổi."], top=4.95, height=2.2)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Rút lại đêm nay"], bold=True, spacing=0)
    body(s, ["Cách đọc của X2, mức phạt biến mất, tỉ lệ không ước được, và câu một tổ hợp của đêm qua. Deck 60, "
             "61 và 72 nay có slide đính chính."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Với mô hình đang khuyến nghị, cái giá của thời kỳ là mất xếp hạng ở chiều xuôi thời gian, 0,0650 ở "
             "chỗ cắt bằng nhau. EM sau hiệu chỉnh đọc được tỉ lệ nơi triển khai, sai chừng 0,015."],
         top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Nói hẹp lại đêm nay"], bold=True, spacing=0)
    body(s, ["Cắt theo tỉ lệ nơi triển khai là một cuộc đổi có giá, hai tới ba báo nhầm cho mỗi ca bắt lại, chỉ "
             "đáng làm ở nơi tỉ lệ đã tăng so với lúc huấn luyện."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Một phiên bản chú giải. Dải đo bị chặn. Các câu hỏi cho phòng giữ chủng."],
         top=6.55, height=0.5, spacing=8)


ORDER = [title, bq_found, bq_x2, bq_cut, bq_errors, bq_em, br_table, br_forward, bs_table, tally, conclusion]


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
