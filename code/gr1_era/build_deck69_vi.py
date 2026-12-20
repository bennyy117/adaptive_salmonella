"""Deck 69, tieng Viet: dem thu muoi, cac dot BE, BF, BG (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck69_en.py.

  python code/gr1_era/build_deck69_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/69_asymmetry_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Con đường một chiều của đợt P",
                                    "chạy ngược lại khi dùng L1"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Một câu được chép khắp dự án nói rằng đợt cũ dạy được đợt mới chứ không ngược lại. Mười trên "
        "mười hai cấu hình nói điều ngược lại, và hai cái đồng ý đều là L2.",
        "Em cũng thất bại khi lặp lại kết quả sạch nhất của đêm qua ở cohort thứ hai, vì một lý do hóa ra "
        "là tin tốt, và em làm hỏng chính phép đo của mình về khoảng cách tới ngưỡng.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười"])


def bg_table(prs):
    s = blank(prs, "Chiều bất đối xứng đổi dấu")
    table(s, [
        ["Mức phạt thời kỳ cũ trừ mức phạt thời kỳ mới", "Ở 0,5", "Ngưỡng thần", "Cắt nền huấn luyện", "Cắt nền thật"],
        ["L2 ở C bằng 1", "+0,1108", "dưới 0,0011", "dưới 0,0205", "+0,0151"],
        ["L1 với C chọn trung thực", "dưới 0,0412", "dưới 0,0591", "dưới 0,0153", "dưới 0,0503"],
        ["L1 ở C bằng 3", "dưới 0,0538", "dưới 0,0762", "dưới 0,0173", "dưới 0,0669"],
    ], top=1.5, first_col=5.0, row_h=0.52)
    body(s, ["Đợt P báo khoảng cách chừng +0,164 và đọc nó như một câu về dữ liệu: 454 bộ gen đợt cũ dạy "
             "được về đợt mới, 713 bộ đợt mới thì không dạy được về đợt cũ. Mười trên mười hai ô ở đây là "
             "âm, và hai ô dương đều là mô hình L2 dày đặc.",
             "Giá trị lớn nhất bảng nằm đúng ở L2 với ngưỡng 0,5, tức đúng cấu hình đợt P dùng. Nên thứ đợt "
             "ấy đo được chủ yếu là một mô hình mang ngưỡng của nền thấp sang một nền cao hơn."],
         top=3.8, height=2.8)


def bg_data(prs):
    s = blank(prs, "Dữ liệu có nghiêng, nhưng bằng một phần mười")
    table(s, [
        ["Đo mà không qua mô hình nào", "Thời kỳ cũ", "Thời kỳ mới", "Chênh"],
        ["Bộ gen kháng có kiểu gene vắng mặt ở thời kỳ kia", "0,2333", "0,2031", "+0,0302"],
        ["Cùng đại lượng ấy cho bộ gen nhạy", "0,0090", "0,0154", "dưới 0,0064"],
        ["Tỉ lệ kháng gộp bảy thuốc", "0,1321", "0,1026", "+0,0295"],
        ["Tỉ lệ bỏ sót của luật tra gene", "0,0702", "0,0177", "+0,0525"],
    ], top=1.45, first_col=6.2, row_h=0.56)
    body(s, ["Cả hai đại lượng không qua mô hình đều nghiêng theo chiều đợt P nói, nên hai thời kỳ không "
             "thay thế nhau được. Nhưng chúng nghiêng chừng 0,03, trong khi khoảng cách đã báo là 0,164.",
             "Dòng tỉ lệ kháng mới là dòng quan trọng: một mô hình học ở nơi 10 phần trăm kháng rồi đo ở nơi "
             "13 phần trăm kháng sẽ gọi thiếu, và đó là toàn bộ hiệu ứng của L1 và phần lớn của L2."],
         top=4.6, height=2.4)


def be_fail(prs):
    s = blank(prs, "Kết quả đêm qua không lặp lại ở nội bộ")
    table(s, [
        ["Bộ gen nội bộ mang allele, có ô kháng ở cả hai nửa", "Có bỏ sót ở nửa B", "Không"],
        ["Đã bỏ sót ở nửa A", "0", "4"],
        ["Chưa", "0", "179"],
    ], top=1.5, first_col=6.6, row_h=0.52)
    body(s, ["Không một bộ nào trong 183 bộ bỏ sót ở nửa B, nên nửa A chẳng có gì để đoán và bảng suy biến. "
             "Ở cohort ngoài, đúng phép thử ấy cho tỉ số chênh 33.",
             "Lý do không phải là hiện tượng vắng mặt mà là luật gần như không sai ở đây: trong 45 ô bỏ sót "
             "của cả cohort nội bộ, 38 ô nằm ở bộ gen không mang allele nào, và cả 17 ô bỏ sót của nửa B đều "
             "ở nhóm ấy. Chỉ cần một trong bốn bộ gen bỏ sót ở cả hai nửa là Fisher đã cho 0,022."],
         top=3.8, height=2.8)


def bf_near(prs):
    s = blank(prs, "Một ô ngay dưới ngưỡng là một cái bẫy")
    table(s, [
        ["Ô nhạy có MIC đo được", "Số ô", "Báo nhầm", "Tỉ lệ"],
        ["Một bậc pha loãng dưới ngưỡng kháng", "11", "5", "0,4545"],
        ["Hai bậc trở xuống", "9.348", "46", "0,0049"],
    ], top=1.5, first_col=6.0, row_h=0.52)
    body(s, ["Gấp chín mươi ba lần, trên vỏn vẹn mười một ô. Luật không sai về các bộ gen ấy theo nghĩa sinh "
             "học nào cả: chúng mang gene và chúng nằm cách một bậc pha loãng là thành kháng, tức nằm trong "
             "sai số thường của một phép kháng sinh đồ.",
             "Đây là trường hợp rõ nhất trong cả dự án của một sai số thuộc về phép đo, không thuộc về "
             "luật cũng không thuộc về mẫu."], top=3.8, height=2.6)


def bf_broken(prs):
    s = blank(prs, "Em làm hỏng chính phép đo của mình")
    body(s, ["Em định nghĩa khoảng cách tới ngưỡng theo bậc pha loãng rồi hỏi ô bỏ sót có dồn ở bậc không "
             "hay không. Gần như không: 0,0351 so với 0,0190, và 29 phần trăm số ô bỏ sót chứ không phải một "
             "nửa như em đoán. Hai dự đoán trượt.",
             "Rồi bảng theo thuốc cho thấy vì sao đại lượng ấy sai. Dải pha loãng của mỗi thuốc dừng ở một "
             "chỗ khác nhau so với ngưỡng của nó. Sulfisoxazole có 187 trên 187 ô kháng ở khoảng cách không, "
             "vì dải dừng ở 512 mà 512 chính là ngưỡng. Ampicillin có 393 trên 394 ô ở khoảng cách một, vì "
             "dải của nó dừng ở 64. Gộp tám thuốc bằng khoảng cách ấy là gộp tám cái thước khác nhau.",
             "Bản sửa so, trong từng thuốc, bậc kháng thấp nhất mà chính thuốc ấy có với các bậc cao hơn: 6 ô "
             "bỏ sót trên 126 ô, tức 0,0476, so với 27 trên 1.420, tức 0,0190. Gấp hai lần rưỡi, và năm trên "
             "bảy thuốc cùng hướng. Nếu em chốt trước phép ấy thì dự đoán đã đạt. Em không chốt, nên không "
             "tính.",
             "Một hạn chế nữa: 25 trong 38 ô bỏ sót mang dấu lớn hơn, nên MIC thật chỉ biết là từ bậc sau trở "
             "lên. Mọi khoảng cách ở trên đều là chặn dưới."], top=1.45, height=5.4)


def bf_two(prs):
    s = blank(prs, "Nhóm trống gene không kháng mạnh hơn")
    table(s, [
        ["Ô bỏ sót có MIC đo được", "Số ô", "Trung vị số bậc trên ngưỡng"],
        ["Ở bộ gen không mang allele nào", "20", "1,0"],
        ["Ở bộ gen mang ít nhất một allele", "18", "1,5"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["Em đoán nhóm trống gene nằm cao hơn, nghĩa là chúng kháng thật và kháng mạnh bằng một cơ chế "
             "luật không thấy. Thực ra chúng nằm thấp hơn một chút.",
             "Nên các ô ấy là những kết quả kháng bình thường gắn vào một bộ gen chẳng mang gì cả. Đó là hình "
             "của một mẫu và một bộ gen không đi với nhau, và nó khớp với điều các đợt BA, BC và AR đã nói từ "
             "ba hướng khác."], top=3.8, height=2.8)


def tally(prs):
    s = blank(prs, "Mười đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BE, cohort thứ hai", "7", "BE1 tới BE4", "BE5 không chấm"],
        ["BF, khoảng cách tới ngưỡng", "6", "BF1, BF2, BF5, BF6", "không"],
        ["BG, con đường một chiều", "6", "không", "BG3"],
        ["Mười đêm, mọi đợt", "186", "51", "30"],
        ["Chỉ tính phép thử thật", "156", "49", ""],
    ], top=1.5, first_col=5.0, row_h=0.5)
    body(s, ["Tám sai trên mười chín, đêm tệ nhất trong mười đêm, và hai trong ba đợt trượt vì những lý do "
             "em đã có thể thấy trước: một cohort sạch quá để thử, một đại lượng gộp tám dải pha loãng khác "
             "nhau.",
             "Cả hai lần trượt đều để lại một thứ. Cohort sạch là một sự thật về luật, còn phép đo đã sửa là "
             "câu hỏi mà đêm sau nên chốt trước."], top=4.95, height=2.3)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Viết lại đêm nay"], bold=True, spacing=0)
    body(s, ["Cách đọc một chiều của đợt P là tính chất của L2 ở ngưỡng 0,5, không phải của dữ liệu. Phải nói "
             "rằng hai thời kỳ lệch nhau 0,03 về nền kháng và 0,03 về kiểu gene chưa từng thấy, còn lại là "
             "của mô hình."], top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Hẹp lại đêm nay"], bold=True, spacing=0)
    body(s, ["Cái sàng lọc bộ gen đáng ngờ mới chỉ chứng minh được ở cohort ngoài. Ở nội bộ luật sai quá ít "
             "để phép thử chạy được, và điều đó đáng nói như một sự thật về luật."], top=3.65, height=1.2,
         spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Chốt trước bản theo từng thuốc của phép đo khoảng cách tới ngưỡng. Các đợt W tới AA vẫn chưa "
             "kiểm toán. Spectinomycin vẫn không có luật, và luật tra gene vẫn hơn mọi cấu hình mô hình ở cả "
             "hai thời kỳ."], top=5.35, height=1.7, spacing=8)


ORDER = [title, bg_table, bg_data, be_fail, bf_near, bf_broken, bf_two, tally, conclusion]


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
