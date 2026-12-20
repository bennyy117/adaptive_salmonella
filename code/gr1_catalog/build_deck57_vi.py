"""Deck 57, tieng Viet: bon dong sai trong danh muc gene (08/12/2026).

  python code/gr1_catalog/build_deck57_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/57_catalog_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bốn dòng của danh mục bị sai,",
                                    "và đó là phần lớn chỗ hơn của mô hình"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.6, [
        "Đêm qua một gene xếp nhầm chỗ đã giải thích chỗ thắng duy nhất của mô hình. Nên em soát cả "
        "ba mươi họ gene với cả mười thuốc, và tìm thêm ba chỗ nữa.",
        "Mười hai dự đoán viết trước khi chạy, và hai phỏng đoán bên trong chúng thì sai.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026"])


def method(prs):
    s = blank(prs, "Em soát mọi họ gene với mọi thuốc")
    body(s, ["Với một họ và một thuốc, em lấy các bộ gen mang họ đó mà không mang gì khác bị danh mục "
             "quy trách cho thuốc đó, nên bộ gen ấy làm gì thì đó là họ ấy làm một mình."],
         top=1.5, height=0.9)
    table(s, [
        ["Mang một mình, đối chiếu nhãn đo", "Bộ gen", "Kháng", "Tỉ lệ", "Wilson 95%"],
        ["blaHERA, cho ceftriaxone", "23", "0", "0,000", "0,000 tới 0,143"],
        ["gyrA, cho ciprofloxacin", "93", "0", "0,000", "0,000 tới 0,040"],
        ["aph, cho gentamicin", "317", "16", "0,051", "0,031 tới 0,080"],
        ["ant, bị thiếu ở gentamicin", "24", "21", "0,875", "0,690 tới 0,957"],
    ], top=2.6, first_col=4.4, row_h=0.48)
    body(s, ["Bộ gen không mang gì bị danh mục quy trách thì kháng 0,1 tới 1,9 phần trăm, nên ba cái đầu "
             "không phân biệt được với việc không mang gì, còn cái thứ tư thì khác hẳn.",
             "Ngưỡng chốt bằng văn bản trước, 0,25 và 0,75, và không hề đổi."], top=5.1, height=1.6)


def aph(prs):
    s = blank(prs, "Một operon streptomycin bị đọc thành gentamicin")
    body(s, ["Danh mục gộp gene thành họ theo ba chữ đầu, nên strA và strB, hai enzyme phosphoryl hoá "
             "streptomycin, rơi vào cùng họ với các enzyme của gentamicin."], top=1.45, height=0.9)
    table(s, [
        ["Bộ gen mang gì", "Bộ gen", "Kháng", "Luật cũ gọi"],
        ["aph(3'')Ib và aph(6)Id, tức strA và strB", "229", "0", "kháng"],
        ["hai cái đó cộng aph(3')IIa và aph(6)Ic", "34", "0", "kháng"],
        ["aph(3'')Ib một mình", "11", "0", "kháng"],
        ["aadA2 và ant(2'')Ia", "24", "21", "nhạy"],
        ["aac(3)VIa và aadA1", "80", "77", "kháng"],
    ], top=2.5, first_col=5.4, row_h=0.46)
    body(s, ["Nên một operon streptomycin rất phổ biến bị gọi là kháng gentamicin ở 274 bộ gen, còn operon "
             "gentamicin thật thì bị gọi là nhạy.",
             "Trong 575 lần luật cũ gọi kháng gentamicin, 337 lần sai."], top=5.45, height=1.5)


def two_more(prs):
    s = blank(prs, "Hai chỗ kia sai vì lý do khác")
    table(s, [
        ["Mang một mình, MIC đo được", "Bộ gen", "Trung vị MIC", "Nền", "Kháng từ"],
        ["gyrA, ciprofloxacin", "17", "0,125", "0,0075", "1"],
        ["blaHERA, ceftriaxone", "23", "0,125", "0,125", "4"],
    ], top=1.5, first_col=4.4, row_h=0.5)
    body(s, ["gyrA có đẩy MIC ciprofloxacin lên, khoảng mười sáu lần và p dưới 0,000001 sau Holm, nhưng cao "
             "nhất trong mười bảy bộ gen đó đúng bằng ngưỡng, nên một đột biến QRDR làm giảm độ nhạy mà "
             "không tới mức kháng, đúng như sách viết.",
             "blaHERA thì không làm gì cả: 22 trên 23 bộ gen nằm ở 0,125, bằng đúng một bộ gen không mang "
             "beta lactamase nào, và p sau Holm là 0,054.",
             "Em đã dự đoán blaHERA vẫn còn đẩy MIC dưới ngưỡng. Không hề."], top=3.1, height=2.8)


def loso(prs):
    s = blank(prs, "Em kiểm trên serovar chưa hề dùng tới")
    body(s, ["Bản sửa suy ra từ dữ liệu, nên chấm nó trên chính dữ liệu đó thì không chứng minh được gì. Em "
             "giữ lại một serovar, suy danh mục từ bảy serovar kia, rồi chấm trên serovar giữ lại."],
         top=1.45, height=0.9)
    table(s, [
        ["Gộp 8 serovar giữ lại và 10 thuốc", "Bỏ sót", "Báo nhầm", "F1"],
        ["Danh mục gốc", "87 ô, 0,0353", "511 ô, 0,0360", "0,8883"],
        ["Danh mục sửa, ngoài mẫu", "89 ô, 0,0361", "95 ô, 0,0067", "0,9627"],
    ], top=2.5, first_col=5.6, row_h=0.5)
    body(s, ["Cả tám lần đều tự tìm ra blaHERA và gyrA và aph, bảy trên tám lần tìm ra ant, nên đây không "
             "phải do một serovar nào kéo.",
             "Thêm hai ca kháng bị bỏ sót, bớt bốn trăm mười sáu ô báo nhầm."], top=4.4, height=1.6)


def internal(prs):
    s = blank(prs, "Và trên một cohort nó chưa từng thấy")
    body(s, ["Danh mục sửa suy từ tám serovar ngoài. Cohort nội bộ là Typhimurium, không phải serovar nào "
             "trong số đó, và không một bộ gen nào của nó góp vào bản sửa."], top=1.45, height=0.9)
    table(s, [
        ["Cohort nội bộ, 1.167 bộ gen", "Bỏ sót", "Báo nhầm", "F1 gentamicin"],
        ["Danh mục gốc", "46 ô", "162 ô", "0,200"],
        ["Danh mục sửa", "46 ô", "66 ô", "0,774"],
    ], top=2.5, first_col=5.6, row_h=0.5)
    body(s, ["Chín mươi sáu ô báo nhầm biến mất, không một ca kháng nào bị bỏ sót thêm.",
             "Cần nói rõ lỗi nằm ở đâu: luật allele viết từ bảng NARMS chưa từng mang nó, nó vào cùng tầng "
             "họ gene thống nhất ngày 20/11, và mọi phép so ở cohort ngoài từ đó tới nay đều mang nó."],
         top=4.4, height=1.8)


def gap(prs):
    s = blank(prs, "Đây là 84 phần trăm chỗ hơn của mô hình")
    table(s, [
        ["Average precision, 41 ô, 9 thuốc", "Mô hình hơn", "Khoảng"],
        ["Mô hình so với danh mục gốc", "0,0597", "0,0169 tới 0,1197"],
        ["Mô hình so với danh mục sửa", "0,0097", "cắt qua 0"],
        ["Danh mục sửa so với danh mục gốc", "0,0500", "0,0120 tới 0,1016"],
    ], top=1.6, first_col=6.0, row_h=0.5)
    body(s, ["0,0500 trên 0,0597 là 84 phần trăm, và phần còn lại không phân biệt được với con số không.",
             "Mô hình thật sự có hơn danh mục gốc, khoảng tin cậy loại trừ 0. Nó hơn phần sổ sách của chúng ta.",
             "Một đính chính cho đêm qua: các con số average precision đó dùng hai mươi lần phá hoà ngẫu nhiên, "
             "sai số lấy mẫu tới 0,02 ở ô nhỏ. Mọi số ở đây dùng hai trăm lần."],
         top=3.8, height=2.8)


def allele(prs):
    s = blank(prs, "Lên mức allele thì gentamicin cũng mất")
    body(s, ["Viết luật gentamicin từ enzyme thay vì từ họ, tức aac(3) và aac(6')II và ant(2''), và cho mô "
             "hình 75 cột allele thay cho 30 họ:"], top=1.45, height=0.9)
    table(s, [
        ["Average precision", "Mô hình hơn", "Khoảng"],
        ["Gentamicin, so với họ đã sửa", "0,0645", "0,0140 tới 0,1181"],
        ["Gentamicin, so với luật allele", "0,0406", "cắt qua 0"],
        ["Cả 41 ô, so với luật tốt nhất", "luật hơn 0,0039", "cắt qua 0"],
    ], top=2.5, first_col=6.0, row_h=0.5)
    body(s, ["Bốn trên sáu ô gentamicin là dương, nhưng một serovar, Infantis, góp 0,205 trong đó.",
             "Bản thân luật allele chỉ hơn bốn dòng sửa chút ít, F1 0,9270 so với 0,9165, và trên cohort nội "
             "bộ hai luật giống nhau từng ô. Cái lợi nằm ở bốn dòng, không ở tầng từ vựng mịn hơn."],
         top=4.7, height=1.9)


def nothing_left(prs):
    s = blank(prs, "Không còn họ nào đáng thêm nữa")
    body(s, ["Sau khi sửa danh mục, em cho luật lấy thêm đúng một họ cho mỗi thuốc, chọn trên bảy serovar và "
             "chấm trên serovar thứ tám."], top=1.45, height=0.9)
    table(s, [
        ["Họ đơn lẻ tốt nhất được thêm", "Chọn trên bảy", "Lợi, ngoài mẫu"],
        ["blaFOX cho ampicillin, parC cho ceftriaxone và cefoxitin", "trông khá hơn", "0,0000"],
        ["Bất kỳ họ nào, ở cả chín thuốc đủ ô", "trông khá hơn", "0,0000"],
        ["Cùng phép quét, chọn và chấm trên toàn bộ dữ liệu", "gentamicin", "0,0156"],
    ], top=2.5, first_col=6.6, row_h=0.5)
    body(s, ["Họ nào nó chọn cũng là họ hiếm, và cái lợi nào cũng bốc hơi trên serovar nó không được chọn trên đó.",
             "Đây là ví dụ gọn nhất trong cả dự án về việc chọn đặc trưng trên tập đo, và câu trả lời là "
             "0,0156 của hư không."], top=4.6, height=1.7)


def fis(prs):
    s = blank(prs, "Chỗ hơn cuối cùng, một nửa là thang đo")
    body(s, ["Sulfisoxazole sống qua cả việc sửa danh mục lẫn tầng allele: mô hình hơn 0,0191, khoảng 0,0027 "
             "tới 0,0378, dương ở bốn trên sáu ô. Nên em đi tìm xem nó biết gì."], top=1.45, height=1.0)
    table(s, [
        ["Sulfisoxazole, 1.709 nhãn, luật là mang sul", "Số"],
        ["Kháng mà không mang sul, luật bỏ sót", "11"],
        ["Mang sul mà không kháng, báo nhầm", "12"],
        ["Trong 11 ca đó, thêm một họ bất kỳ cứu được mấy ca", "0"],
        ["AUC của mô hình trong nhóm mang sul", "0,559"],
        ["Đóng được nếu cho luật xếp hạng theo số họ mang", "51 phần trăm"],
    ], top=2.5, first_col=6.6, row_h=0.46)
    body(s, ["Mười một ca đó mang ít hơn cả một bộ gen nền, mười hai ca kia vẫn nằm trong mười lăm phần trăm "
             "điểm cao nhất, và không họ nào thêm vào sul cứu được một ca.",
             "Nên nó không tìm ra cơ chế nào, cũng không hạ điểm được ca báo nhầm nào. Cho luật xếp hạng theo "
             "số họ gene khác mà bộ gen mang, một thang không chứa tri thức gì, đóng được nửa khoảng cách. "
             "Nửa kia, 0,018, em vẫn không giải thích được."], top=5.35, height=1.9)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.4, 11.9, 0.5, ["Đã chắc"], bold=True, spacing=0)
    body(s, ["Bốn dòng của danh mục bị sai. Sửa chúng thì báo nhầm từ 511 ô xuống 95 ô ngoài mẫu, giá là hai "
             "ca kháng bị bỏ sót, và nó đứng vững trên một cohort và một serovar chưa từng dùng để khớp.",
             "Bốn dòng đó là 84 phần trăm chỗ mô hình học hơn luật tra gene, và sau khi sửa thì hai bên không "
             "phân biệt được ở đâu cả, trừ sulfisoxazole.",
             "Mười hai trên mười hai dự đoán đạt, mà em không đọc đó là dấu hiệu tốt: ba trong số đó gần như "
             "chắc trước khi em bắt đầu."], top=1.9, height=2.4, spacing=10)
    text(s, 0.72, 4.4, 11.9, 0.5, ["Tiếp theo"], bold=True, spacing=0)
    body(s, ["Giao bốn dòng cho người giữ canon.py, và tách hai họ aph và aac ở đó, vì gộp gene theo ba chữ "
             "đầu chính là chỗ sinh ra chuyện này.",
             "Tìm ra mô hình biết gì về sulfisoxazole, hoặc thôi dùng nó làm lập luận.",
             "Vẫn treo từ các đợt trước: chia theo thời kỳ thay vì chia ngẫu nhiên, và hỏi người giữ cohort "
             "về đợt 2015 và 2016."], top=4.9, height=2.1, spacing=10)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, 'Đính chính sau kiểm toán đêm thứ năm')
    body(s, ['Mọi con số trên các slide sau đều tái lập được. Những cách đọc dưới đây thì không; chi tiết ở deck 64.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Đính chính'], ['3', 'Chỉ 15 trên 51 cặp liệt kiểm được, nên ba cặp liệt sai là cận dưới; cohort ngoài có 131 chủng bị đếm hai lần'], ['5', 'Bộ gen gyrA cao nhất ở MIC 1, theo CLSI là kháng; MIC đo thật xếp gyrA đơn lẻ vào trung gian ở 15 trên 17, nên dòng này chỉ đúng khi mục tiêu là kháng'], ['5', 'Mười sáu lần dùng một trung vị bị chặn rồi chia đôi; dữ liệu chỉ đỡ được ít nhất tám lần'], ['7', 'Nội bộ cả ba bộ gen mang ant đều nhạy, nên dòng thêm vào đi ngược ở đó'], ['11', '51 phần trăm là của phần hơn của mô hình họ gene, 0,0365, còn lại 0,0177; tùy quy ước phá hòa 42 tới 64 phần trăm, và một serovar gánh 75 phần trăm']], top=1.75, first_col=1.5, row_h=0.5)


ORDER = [title, dinh_chinh, method, aph, two_more, loso, internal, gap, allele, nothing_left, fis, conclusion]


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
