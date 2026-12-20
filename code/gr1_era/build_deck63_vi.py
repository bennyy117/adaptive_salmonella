"""Deck 63, tieng Viet: dem thu tu, dot AK va AL (08/12/2026).

  python code/gr1_era/build_deck63_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/63_replication_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Hai chỗ yếu em tự ghi ra",
                                    "giờ đã có con số"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Deck 62 dựa trên một tiêu chí do em dựng lên rồi chấm trên chính cohort đã sinh ra nó, và "
        "trên một danh mục sửa được dò rồi chấm trên cùng một dữ liệu. Hai đợt, hai phép kiểm.",
        "Cả hai đều đứng, và chỗ em đoán sai nặng nhất lại chính là chỗ chỉ đích danh một lô mẫu.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 8 tháng 12 năm 2026"])


def cohort(prs):
    s = blank(prs, "Một cohort thứ hai, và chỉ nửa tin được")
    table(s, [
        ["Nhãn của cohort ngoài, theo nguồn", "Số ô", "Dùng"],
        ["MIC đo thật rồi áp ngưỡng CLSI", "khoảng 1.400 mỗi thuốc", "đợt này"],
        ["Kiểu hình nguyên của nguồn", "khoảng 500 mỗi thuốc", "loại"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["Đính chính 29/11 đã xác lập rằng 75,9 phần trăm nhóm kiểu hình là đầu ra của một mô "
             "hình XGBoost, không phải phép đo. Hôm nay em mới tìm ra cột nguồn từng ô cho phép bỏ nó.",
             "Còn lại 1.510 ô kháng, sáu thuốc, tám serovar, tất cả từ MIC đo thật. AUG không có ô đo "
             "nào nên đứng ngoài.",
             "Phép này lặp lại hai trong năm đường đọc của đợt AH. Cohort ngoài không có ma trận "
             "accessory, không có read thô, và serovar thô hơn cụm dòng rất nhiều. Đây là phép lặp "
             "một phần và em không gọi nó hơn thế."], top=3.5, height=3.0)


def replicates(prs):
    s = blank(prs, "Hiện tượng lặp lại")
    table(s, [
        ["", "Cohort nội bộ", "Ngoài, MIC đo thật"],
        ["Bộ gen có kháng mà mang 0 họ gene", "16 trên 248", "9 trên 805"],
        ["Phần ô luật bỏ sót thuộc nhóm ấy", "89,5 phần trăm", "51,5 phần trăm"],
        ["Tỉ lệ bỏ sót, tính cả", "0,0413", "0,0219"],
        ["Tỉ lệ bỏ sót, đặt sang một bên", "0,0046", "0,0107"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Các ô ấy nằm trong serovar có tỉ lệ kháng thuốc ấy trung vị 3,3 phần trăm, so với 47,5 "
             "phần trăm ở ô có gene, p bằng 0,00027. Đó là phát hiện về dòng của đợt AH, ở một đơn vị "
             "thô hơn nhiều, mà vẫn rõ.",
             "Có một chỗ không lặp lại, và đúng là không nên lặp: ngoài cohort, chín bộ gen ấy rải từ "
             "2005 tới 2015 và thuộc năm serovar, không năm nào quá 22 phần trăm. Nội bộ thì 18 trên "
             "20 rơi vào hai năm liền nhau."], top=4.3, height=2.6)


def baserate(prs):
    s = blank(prs, "Chỗ đoán sai lại là chỗ định vị được vấn đề")
    table(s, [
        ["Bộ gen có kháng mà mang 0 họ gene", "Bộ gen", "Trống", "Tỉ lệ", "Kỳ vọng"],
        ["Ngoài cohort, 8 serovar, MIC đo thật", "805", "9", "1,12", "mức nền"],
        ["Nội bộ, 2017 tới 2022", "128", "1", "0,78", "1,4"],
        ["Nội bộ, 2015 và 2016", "120", "15", "12,5", "1,3"],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Em đoán tỉ lệ ngoài cohort sẽ cao hơn mức 6,5 phần trăm của nội bộ, vì tám serovar mang "
             "theo những cơ chế nhiễm sắc thể mà ma trận 30 cột không thấy. Nó thấp hơn sáu lần.",
             "Lấy 1,12 phần trăm làm mức nền thật của chuyện bộ gen và kiểu hình không khớp. Khi ấy "
             "cohort nội bộ thừa 13,2 bộ gen, p bằng 3 phần mười mũ 8.",
             "Tách theo thời kỳ thì dứt khoát. Nửa 2017 tới 2022 khớp hệt một cohort 805 bộ gen hoàn "
             "toàn khác: quan sát một, kỳ vọng 1,4. Nửa 2015 và 2016 chạy gấp mười sáu lần. Bất "
             "thường nằm ở lô mẫu, không ở cohort."], top=3.75, height=3.0)


def loso(prs):
    s = blank(prs, "Danh mục sửa không khớp quá vào cohort của nó")
    table(s, [
        ["Ô sai, gộp tám serovar", "Mọi nhãn", "Chỉ MIC đo thật"],
        ["Danh mục gốc", "598", "348"],
        ["Dò không có serovar đang chấm", "184", "110"],
        ["Dò trên tất cả, tức cái đang dùng", "164", "90"],
    ], top=1.55, first_col=6.4, row_h=0.5)
    body(s, ["Bỏ một serovar khỏi phép dò, sửa danh mục, rồi chấm trên chính serovar ấy. Danh mục "
             "ngoài mẫu lấy lại 95,4 phần trăm phần cải thiện của danh mục trong mẫu, và không serovar "
             "nào tệ hơn danh mục gốc.",
             "Bốn dòng quay lại ở 7 hoặc 8 trên 8 lần, và không lần nào đề nghị một dòng mà phép dò "
             "toàn bộ không đề nghị. Thủ tục này không bịa ra luật khi đổi dữ liệu.",
             "Phần lớn chỗ nó mua được là báo nhầm chứ không phải bỏ sót: 511 xuống 97, so với 87 "
             "xuống 67. Đúng như phải thế khi ba trong bốn dòng là bỏ bớt."], top=3.7, height=2.9)


def antline(prs):
    s = blank(prs, "Một dòng mỏng về cỡ mẫu, không mỏng về hướng")
    table(s, [
        ["Bộ gen mang một mình ant, có nhãn GEN", "Số bộ gen", "Kháng"],
        ["Saintpaul", "19", "17"],
        ["Heidelberg", "5", "4"],
        ["Mọi serovar khác", "0", "0"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["Thêm ant vào cột GEN là dòng duy nhất biến mất, và nó biến mất đúng ở một lần: lần bỏ "
             "Saintpaul.",
             "Hai serovar có gene ấy đều đồng ý về việc nó làm gì. Bỏ Saintpaul thì năm bộ gen "
             "Heidelberg rơi xuống dưới ngưỡng mười của chính thủ tục, nên không dò lại được. Chấm "
             "Saintpaul mà thiếu dòng ấy thì số ô bỏ sót của nó nhảy từ 15 lên 37.",
             "Vậy dòng này vừa đúng vừa mỏng bằng chứng cùng lúc, và người giữ danh mục phải được nghe "
             "cả hai nửa."], top=3.75, height=2.8)


def qnr(prs):
    s = blank(prs, "Một dòng thứ năm nên giao, và một thuốc nên cảnh báo")
    table(s, [
        ["Bỏ qnr khỏi cột CIP", "Giữ lại", "Bỏ đi"],
        ["Ngoài cohort, 694 ô có nhãn, 1 kháng", "bỏ sót 0, báo nhầm 4", "bỏ sót 0, báo nhầm 0"],
        ["Nội bộ, 1.167 ô có nhãn, 6 kháng", "bỏ sót 0, báo nhầm 29", "bỏ sót 2, báo nhầm 1"],
    ], top=1.55, first_col=6.0, row_h=0.52)
    body(s, ["Phép dò độc lập trên cohort nội bộ đề nghị dòng này, còn phép dò ngoài cohort không thể: "
             "chỉ có 4 bộ gen ngoài mang một mình qnr. Đổi 33 lần báo nhầm ở hai cohort lấy 2 ô bỏ sót "
             "là đáng, khác hẳn blaCARB vào AUG mà em khuyên từ chối.",
             "Chỗ lớn hơn là bản thân thuốc ấy. Với CIP, luật không bỏ sót ô nào ở cả hai cohort mà "
             "báo nhầm 4 và 29. Kháng ciprofloxacin là do đột biến gyrA và parC, không nằm trên gene "
             "thu nhận, nên một danh mục gene thu nhận ở đó gần như chỉ sinh báo nhầm.",
             "Bảy thuốc chính đều là thuốc gene thu nhận. CIP và NAL thì không, và luật không nên giao "
             "nguyên cho hai thuốc ấy."], top=3.75, height=3.0)


def wrong(prs):
    s = blank(prs, "Hai trên mười một dự đoán trượt")
    table(s, [
        ["Dự đoán", "Kết quả"],
        ["AK6, tỉ lệ ngoài cohort cao hơn mức 6,5 nội bộ", "1,12 phần trăm, thấp hơn sáu lần"],
        ["AL3, phép dò nội bộ lấy lại 2 trong 4 dòng", "lấy lại 1"],
    ], top=1.55, first_col=6.6, row_h=0.52)
    body(s, ["AK6 là chỗ sai có ích nhất cả tuần. Sai ở đó cho mình một mức nền đo trên bộ gen của "
             "người khác, và chính nó biến 16 bộ gen bất thường thành một thừa số 13 đo được.",
             "AL3 là thiếu sức dò, không phải mâu thuẫn. Trong bốn dòng, cohort nội bộ có 92 bộ gen "
             "mang một mình aph, còn ba dòng kia chỉ có 6, 3 và 1, trong khi ngưỡng của thủ tục là "
             "mười. Dòng duy nhất nó kiểm được thì nó xác nhận, với tỉ lệ kháng 0,000.",
             "Cộng cả bốn đêm: mười tám trượt trên sáu mươi."], top=3.75, height=2.9)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Đã chốt"], bold=True, spacing=0)
    body(s, ["Chỗ sai của luật dồn vào các ô mà bộ gen và kiểu hình không khớp, và điều đó nay đúng ở "
             "cohort thứ hai với nhãn MIC đo thật. Đặt chúng sang một bên thì luật bỏ sót 4 trên 870 ô "
             "ở nội bộ và 16 trên 1.493 ở ngoài cohort.",
             "Danh mục sửa sống sót phép bỏ từng serovar, ở mức 95,4 phần trăm. Nó là chỗ cải thiện "
             "lớn nhất của cả dự án và không phải là tật của nơi nó sinh ra.",
             "Lô 2015 và 2016 chạy gấp mười sáu lần một mức nền đo trên bộ gen của người khác. Đó giờ "
             "là một con số, không còn là một mối ngờ."],
         top=1.8, height=2.8, spacing=8)
    text(s, 0.72, 4.75, 11.9, 0.5, ["Việc tiếp theo"], bold=True, spacing=0)
    body(s, ["Giao năm dòng danh mục chứ không phải bốn, kèm hai lời dặn: ant trên GEN thì mỏng, và "
             "blaCARB trên AUG thì từ chối.",
             "Hỏi phòng thí nghiệm về mười bảy bộ gen có tên, và về 128 bộ gen Anatum của năm 2016. "
             "Còn đúng một khẳng định chờ cohort thứ ba: luật canh báo của đợt AJ."],
         top=5.2, height=1.8, spacing=8)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, 'Đính chính sau kiểm toán đêm thứ năm')
    body(s, ['Mọi con số trên các slide sau đều tái lập được. Những cách đọc dưới đây thì không; chi tiết ở deck 64.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Đính chính'], ['3', 'Nhóm kiểu hình nguyên là kiểu hình phòng thí nghiệm ghi, không phải đầu ra XGBoost; 75,9 phần trăm là của bảng nhãn cũ, và AUG cũng có MIC đo'], ['4', 'Gộp cả hai nửa nhãn, 47,2 phần trăm ô bỏ sót nằm ở bộ gen trống họ gene, tức chừng một nửa chứ không phải từ một nửa'], ['5', 'Rút: thừa 13,2 bộ gen, gấp mười sáu lần mức nền, nửa sau khớp hệt. Mức nền ngoài đổi theo serovar; mười sáu là tỉ số giữa hai thời kỳ nội bộ'], ['6', 'Báo nhầm 511 xuống 97 và bỏ sót 87 xuống 67 là của danh mục trong mẫu; bỏ từng serovar thì 95 và 89'], ['7', 'Heidelberg là 3 chủng sau khi gộp bản trùng, và nội bộ 0 trên 3 bộ gen mang ant kháng, nên dòng này mỏng cả về hướng'], ['8', 'Rút dòng qnr: nhãn CIP gộp trung gian vào nhạy, và nalidixic acid đạt F1 0,90 ngoài cohort'], ['9 và 10', 'AL1, AL2, AL4, AL5 đã có sẵn từ đợt K. Giao ba dòng và một dòng có điều kiện, không phải năm']], top=1.75, first_col=1.5, row_h=0.48)


ORDER = [title, dinh_chinh, cohort, replicates, baserate, loso, antline, qnr, wrong, conclusion]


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
