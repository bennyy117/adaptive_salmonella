"""Deck 62, tieng Viet: dem thu ba, dot AH, AI, AJ (08/12/2026).

  python code/gr1_era/build_deck62_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/62_phenotype_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Trên những ô kiểm được,",
                                    "luật tra gene chưa từng sai"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Ba đợt. Hai điều treo cuối đều đóng. Điều lớn hơn đóng bằng cách tìm ra rằng 89 phần trăm "
        "chỗ sai đo được của luật nằm trong 17 bộ gen mà năm đường đọc độc lập đều nói nhạy thuốc, "
        "còn kiểu hình nói kháng hết mức.",
        "Tỉ lệ bỏ sót của luật là 0,0046, không phải 0,0413.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["Ngày 8 tháng 12 năm 2026"])


def question(prs):
    s = blank(prs, "Luật còn bỏ sót ở đâu")
    table(s, [
        ["Ô luật bỏ sót, cohort nội bộ, 7 thuốc", "Thời kỳ cũ", "Thời kỳ mới", "Tổng"],
        ["Bộ gen mà không đường nào thấy gene", "27", "7", "34"],
        ["Mọi bộ gen khác", "2", "2", "4"],
    ], top=1.55, first_col=6.4, row_h=0.52)
    body(s, ["Đợt AF thấy mô hình vớt được 0 ô trong số này, kể cả khi được tiêu gấp năm lần ngân "
             "sách của luật. Em để treo lý do và ghi câu hỏi là sinh học hay lỗi đo kiểu hình.",
             "Không phải bốn lời giải thích em nghĩ trong đầu. Ba trên mười dự đoán của đợt này trượt, "
             "và hai cái đầu trượt đúng vào chỗ quan trọng."], top=3.5, height=2.4)


def notborderline(prs):
    s = blank(prs, "Chúng không phải phép đo sát ngưỡng")
    table(s, [
        ["Bảng nồng độ nội bộ", "Ngưỡng kháng", "Cao nhất từng thử", "Ô kháng nằm ở trần"],
        ["AMP, AUG, CHL, FOX", "32", "32", "100 phần trăm"],
        ["FIS", "512", "256", "100 phần trăm"],
        ["TET", "16", "32", "98 phần trăm"],
        ["AXO", "4", "64", "4 phần trăm"],
    ], top=1.5, first_col=4.9, row_h=0.47)
    body(s, ["Em đoán các ô này nằm cao hơn ngưỡng đúng một nồng độ, tức dáng của nhiễu phép đo. "
             "33 trên 34 ô nằm ở nồng độ cao nhất mà bảng từng thử, ô còn lại cao hơn ngưỡng hai nồng độ.",
             "Bảng bị chặn đúng ở ngưỡng kháng cho năm trên bảy thuốc, chuyện chưa ai trong dự án viết "
             "ra. Nên với năm thuốc ấy câu cách ngưỡng bao xa không trả lời được. Câu trả lời được là: "
             "các ô này kháng hết mức, y như ô có mang gene."], top=3.9, height=2.8)


def fiveroutes(prs):
    s = blank(prs, "Năm đường đọc, cả năm đều nói nhạy thuốc")
    table(s, [
        ["Bằng chứng trên 20 bộ gen", "Nó nói gì"],
        ["Ma trận họ gene đã chú giải lại", "16 trên 20 mang 0 họ gene AMR"],
        ["So với các bộ gen kháng khác", "0 trên 228 mang 0 họ, p 8 nhân 10 mũ trừ 22"],
        ["Cột determinant của NARMS", "trống ở 17 trên 20"],
        ["Read thô, 600.000 mỗi bộ gen, độ sâu 30 lần", "15 trên 16 không một read nào"],
        ["4.073 cột accessory, mức Bonferroni", "không cột nào làm giàu, mà phép kiểm đủ sức"],
        ["Dòng, tỉ lệ kháng của cụm", "2,6 phần trăm, so với 81,8 ở ô có gene"],
    ], top=1.45, first_col=6.0, row_h=0.46)
    body(s, ["Mang 0 họ gene AMR là chuyện thường ở đây, 78,5 phần trăm cohort như thế. Nhưng trong "
             "các bộ gen có kháng thì không thường chút nào, và 16 bộ gen ấy là tất cả.",
             "Phép kiểm accessory là một phủ định thật. Nếu có một cột xuất hiện ở mọi ô này và vắng ở "
             "mọi bộ gen nhạy, p của nó sẽ là 6 nhân 10 mũ trừ 28, trong khi mức cần là 1,2 nhân 10 mũ trừ 5."],
         top=4.65, height=2.3)


def consequence(prs):
    s = blank(prs, "Con số đầu đề của luật bị phóng lên mười lần")
    table(s, [
        ["Ô bỏ sót, cohort nội bộ, cả hai thời kỳ", "Luật tra gene", "L1 ở ngân sách bằng luật"],
        ["Cách dự án vẫn báo", "38 trên 921, 0,0413", "99 trên 921, 0,1075"],
        ["Đặt 34 ô ấy sang một bên", "4 trên 870, 0,0046", "61 trên 870, 0,0701"],
    ], top=1.55, first_col=6.0, row_h=0.52)
    body(s, ["34 trên 38 ô mà luật bỏ sót, tức 89,5 phần trăm, thuộc về các bộ gen ấy. Thời kỳ cũ 27 "
             "trên 29, thời kỳ mới 7 trên 9.",
             "Đặt chúng sang một bên thì khoảng cách rộng ra chứ không hẹp lại, từ 38 so với 99 thành "
             "4 so với 61, vì mô hình cũng bỏ sót gần hết 34 ô ấy rồi còn bỏ sót nhiều ô khác nữa.",
             "Chỗ phải nói thẳng: tiêu chí để đặt chúng sang một bên là do chính em dựng lên, nên con "
             "số này cần một cohort thứ ba trước khi ai đó dựa vào."], top=3.75, height=2.8)


def fourcells(prs):
    s = blank(prs, "Bốn ô còn lại, và một dòng danh mục nên từ chối")
    table(s, [
        ["Bốn ô còn lại", "Giá trị"],
        ["Thuốc", "cả bốn là amoxicillin cộng clavulanate"],
        ["Nồng độ", "cả bốn ở 32, tức trần bảng"],
        ["Gene chung", "cả bốn mang blaCARB"],
        ["Bộ gen mang blaCARB có kết luận AUG trung gian", "64 trên 73"],
        ["Thêm blaCARB vào cột AUG", "được 4 ô, mất 5 lần báo nhầm"],
    ], top=1.5, first_col=6.8, row_h=0.47)
    body(s, ["blaCARB đã nằm trong cột AMP, nơi cả 73 bộ gen mang nó đều kháng. Lý do nó không nằm "
             "trong cột AUG hóa ra là gần như mọi bộ gen mang nó đều ở dải trung gian với AUG, nên rơi "
             "khỏi nhãn.",
             "Em khuyên từ chối dòng này. Câu đúng là blaCARB đẩy AUG vào dải trung gian, và một danh "
             "mục nhị phân không nói được điều đó."], top=4.1, height=2.4)


def apcurve(prs):
    s = blank(prs, "Mức phạt AP nằm ở chỗ không ai vận hành")
    table(s, [
        ["Độ chính xác cao nhất tại recall, thời kỳ cũ, L2", "Cắt cỡ", "Vượt thời kỳ", "Khoảng cách"],
        ["Recall 0,50", "0,9822", "0,9818", "0,0004"],
        ["Recall 0,80", "0,9253", "0,8836", "0,0417"],
        ["Recall 0,90", "0,7424", "0,6399", "0,1025"],
        ["Recall 0,95", "0,5251", "0,4498", "0,0753"],
    ], top=1.5, first_col=6.2, row_h=0.47)
    body(s, ["Điều treo cuối là ngưỡng thần xóa được mức phạt ở tỉ lệ bỏ sót trong khi 0,024 của AP "
             "vẫn sống. AP tóm cả đường cong, ngưỡng là một điểm trên nó.",
             "Tại recall 0,50 mô hình vượt thời kỳ chính xác y như mô hình cùng lượng dữ liệu, tới bốn "
             "chữ số. Tại recall 0,95 khoảng cách lớn gấp 188 lần. Ở ngân sách bằng luật, với L1, nhánh "
             "vượt thời kỳ bỏ sót ít hơn 1,5 ô.",
             "Em đoán sai rằng phần lớn chỗ tụt AP là hiệu ứng tỉ lệ. AUC tụt 0,0132 trên 0,0239, nên "
             "hơn một nửa là bảng xếp hạng xấu đi thật, ở đuôi."], top=3.9, height=2.9)


def warning(prs):
    s = blank(prs, "Nhìn thấy cú sụp trước, không cần nhãn nào")
    table(s, [
        ["Dấu hiệu chỉ đọc tập huấn luyện", "Spearman với tỉ lệ bỏ sót của mô hình"],
        ["Số ca kháng trong tập huấn luyện", "âm 0,7645, khoảng âm 0,9085 tới âm 0,4891"],
        ["Tỉ lệ kháng trong tập huấn luyện", "âm 0,7648"],
        ["Tỉ lệ bộ gen thuộc năm đông nhất", "dương 0,3504, khoảng chứa số không"],
    ], top=1.5, first_col=6.8, row_h=0.5)
    body(s, ["Người triển khai không có nhãn của nơi triển khai. Nhưng họ có tập huấn luyện của chính "
             "họ, và tập ấy đã cho thấy lô Anatum 2016: một ca kháng trên 130 bộ gen.",
             "Luật lùi về dùng luật khi dưới mười ca kháng cắt số ô bỏ sót từ 288 xuống 131. Luôn dùng "
             "luật thì bỏ sót 28. Vậy dấu hiệu đọc rất rõ mà vẫn không làm mô hình dùng được.",
             "Nó nổ ở 2 trên 24 ô ngoài cohort, cả hai là Anatum, và không nổ lần nào ở cohort nội bộ, "
             "nơi tập huấn luyện ít nhất cũng có 21 ca. Ở mức mười ca, đây là mô tả Anatum, không phải "
             "một luật."], top=3.75, height=2.9)


def wrong(prs):
    s = blank(prs, "Bảy trên hai mươi mốt dự đoán trượt")
    table(s, [
        ["Dự đoán", "Kết quả"],
        ["AH1, AH2, ô không gene nằm sát ngưỡng", "0 trên 9 ở TET, chúng ở trần"],
        ["AH4, bộ gen nặng nhất mang một phần ba số ô", "25,9 phần trăm"],
        ["AI1, khoảng AP của L1 chứa số không", "0,0002 tới 0,0049 theo thống kê đã chốt"],
        ["AI2, AUC tụt dưới nửa chỗ AP tụt", "55 phần trăm"],
        ["AI4, hai thuốc gánh 60 phần trăm chỗ AP tụt", "42,3 phần trăm"],
        ["AJ4, dồn một năm không thêm gì", "hệ số 0,18, khoảng không chứa số không"],
    ], top=1.45, first_col=6.6, row_h=0.46)
    body(s, ["Hai cái đầu là hai cái đáng giữ. Chúng bác đúng lời giải thích em nghiêng về nhất, tức "
             "đo sát ngưỡng, và chính chúng ép em phải đọc theo năm đường.",
             "Với AI1 em báo cả hai khoảng: phép bootstrap đã chốt trước loại số không ở phân vị 10 tới "
             "90, còn khoảng 95 phần trăm của chính nó và khoảng giữa các hạt đều chứa. Em chấm là "
             "trượt và nói ra.",
             "Cộng cả ba đêm: mười sáu trượt trên bốn mươi chín."], top=4.6, height=2.5)


def conclusion(prs):
    s = blank(prs, "Giờ đứng ở đâu")
    text(s, 0.72, 1.35, 11.9, 0.5, ["Đã chốt"], bold=True, spacing=0)
    body(s, ["Cả bảy điều treo của đêm đầu đã đóng.",
             "Trên mọi ô mà bộ gen và kiểu hình khớp nhau, luật bỏ sót 4 trên 870. Mô hình ở ngân sách "
             "bằng luật bỏ sót 61. Sản phẩm là một bảng để tra, không phải một mô hình để huấn luyện.",
             "Mức phạt thời kỳ là chỗ đặt ngưỡng cộng cỡ tập huấn luyện ở tỉ lệ bỏ sót, còn ở AP thì "
             "gói gọn trong recall từ 0,9 trở lên. Hai thay đổi hẹp vẫn đứng: L1 chỉ cho ma trận "
             "accessory, và ngưỡng lấy từ vài chục nhãn của nơi triển khai."],
         top=1.8, height=2.6, spacing=8)
    text(s, 0.72, 4.55, 11.9, 0.5, ["Cần người khác trả lời"], bold=True, spacing=0)
    body(s, ["Mười bảy bộ gen có tên, mười sáu thuộc lô 2015 và 2016: chúng được giải trình tự từ chính "
             "khuẩn lạc đã đo, hay từ một lần cấy lại? Mất plasmid và ghép nhầm mẫu giống hệt nhau "
             "trong dữ liệu của mình.",
             "128 bộ gen Anatum của năm 2016, và một cohort thứ ba cho hai khẳng định được tìm ra và "
             "chấm trên cùng một bộ ô."], top=5.0, height=2.0, spacing=8)



def dinh_chinh(prs):
    """Them dem thu nam (08/12/2026): dinh chinh sau kiem toan doc lap, xem KIEM_TOAN_VI.md."""
    s = blank(prs, 'Đính chính sau kiểm toán đêm thứ năm')
    body(s, ['Mọi con số trên các slide sau đều tái lập được. Những cách đọc dưới đây thì không; chi tiết ở deck 64.'], top=1.2, height=0.5)
    table(s, [['Slide', 'Đính chính'], ['1', '16 bộ gen không mang gene nào; bộ thứ 17 mang ba họ. Các đường đọc chung một lần giải trình tự nên không độc lập'], ['4', 'Ở năm thuốc, mọi ô kháng đều nằm ở chặn trên, nên chỉ 10 trên 34 ô cho thấy được chúng xa ngưỡng'], ['5', 'p 8 nhân 10 mũ trừ 22 là do cách chọn nhóm; tính theo cụm dòng thì p bằng 0,12; ba bộ read có vết một read'], ['6', 'Bước ấy đặt sang một bên 51 ô kháng, không phải 34. Bỏ thêm các bộ gen nghi khỏi tập huấn luyện thì mô hình bỏ sót 47, không phải 61'], ['8', 'Khoảng cách là 0,026 ở recall 0,7 và 0,042 ở 0,8, nơi luật và mô hình khớp ngân sách vận hành; chừng 37 phần trăm nằm trên 0,9'], ['9', '24 ô đến từ một bộ lọc đọc nhãn tập kiểm; bỏ lọc thì luật canh báo nổ ở 16 trên 45 ô, và tín hiệu chỉ đúng với L2'], ['10 và 11', 'Tám dự đoán không phải phép thử mới. Vài chục nhãn chưa từng được thử: đợt AC dùng chừng 220 bộ gen mỗi thuốc']], top=1.75, first_col=1.5, row_h=0.48)


ORDER = [title, dinh_chinh, question, notborderline, fiveroutes, consequence, fourcells, apcurve, warning,
         wrong, conclusion]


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
