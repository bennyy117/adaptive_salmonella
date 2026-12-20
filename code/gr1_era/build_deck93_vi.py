"""Deck 93, tieng Viet: dem thu ba muoi ba, dot FC toi FF (20/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/93_how_many_labels_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Cần bao nhiêu nhãn của chính mình", "thì soát tại chỗ mới ăn"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Đêm qua chốt rằng phải soát danh mục trên chính quần thể sẽ áp dụng. Câu kế tiếp lại không có câu trả lời độc lập với "
        "quần thể. Cỡ mẫu cần được đặt bởi độ hiếm của họ gene trong cohort của bạn, và nó xê dịch gấp sáu lần tùy cách bạn "
        "lấy mẫu.",
        "Với đúng một họ gene đáng kể ở đây, mẫu ngẫu nhiên cần chừng 1.200 bộ gen để ăn một nửa số lần. Mẫu tích từ cũ tới "
        "mới cần 800 để ăn mọi lần. Mẫu 200 bộ gen của đúng một serovar thỉnh thoảng ăn, trong khi 200 bộ gen ngẫu nhiên "
        "không bao giờ.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["20/12/2026, đêm thứ ba mươi ba"])


def fc_slide(prs):
    s = blank(prs, "Là chuyện hiếm, không gì khác")
    table(s, [
        ["Mẫu ngẫu nhiên cỡ này, 50 lần bốc", "Tỉ lệ thấy", "Kỳ vọng siêu bội"],
        ["600", "0,00", "0,03"],
        ["800", "0,16", "0,16"],
        ["1.000", "0,36", "0,43"],
        ["1.200", "0,74", "0,73"],
        ["1.500", "0,96", "0,96"],
    ], top=1.35, first_col=6.6, row_h=0.44)
    body(s, ["Phép soát chỉ dám bỏ một cặp khi có mười bộ gen mang họ gene ấy mà không mang họ nào khác của cùng thuốc. Trên "
             "cả cohort ngoài chỉ có 23 bộ gen trên 2.518 đạt điều kiện ấy, nên câu hỏi quy về việc bốc trúng mười bộ.",
             "FC1, FC3, FC4 đạt. Đường đo bám đường siêu bội trong vòng 0,072 ở mọi cỡ, nên không có cơ chế thứ hai. FC2 "
             "trượt đúng ở biên: em nói mốc 90 phần trăm trên 1.500, nó bằng đúng 1.500, tức ba phần năm cohort cho một họ "
             "gene."], top=4.25, height=2.4)


def fd_slide(prs):
    s = blank(prs, "Ngưỡng mười là một vách đá")
    table(s, [
        ["Mười phép chia đôi khác nhau làm kho soát", "Số phép"],
        ["Nửa kho gom đủ mười trong 23 bộ gen", "7 trên 10"],
        ["Nửa kho mà phép soát bỏ được họ gene ấy", "đúng bảy phép ấy"],
        ["Trung vị ô sai, danh mục chuẩn", "53"],
        ["Trung vị ô sai sau khi soát", "42,5"],
    ], top=1.45, first_col=8.0, row_h=0.50)
    body(s, ["Chấm trên một nửa cố định và soát trên nửa kia thì không một lần nào trong 140 lần, ở mọi cỡ, đổi được dù một "
             "ô. Lý do không phải soát vô dụng. Nửa ấy chứa chín trong 23 bộ gen, thiếu đúng một so với ngưỡng.",
             "Lặp lại với mười phép chia cho thấy hình dạng thật: bảy nửa vượt ngưỡng và cả bảy đều cắt được ô sai. FD1, FD2, "
             "FD4 đạt. FD3 em không chấm, vì nó nói về các lần cải thiện mà không hề có lần nào."], top=4.4, height=2.3)


def fe_slide(prs):
    s = blank(prs, "Cách lấy mẫu đổi gấp sáu lần")
    table(s, [
        ["Mẫu 800 bộ gen", "Tỉ lệ thấy"],
        ["Bốc ngẫu nhiên", "0,150"],
        ["Tích từ cũ tới mới", "1,000"],
        ["23 bộ gen ấy thật ra nằm ở đâu", "Saintpaul 12, Heidelberg 10, Newport 1"],
        ["Và vào lúc nào", "2006 tới 2012, mười bảy bộ trước 2009"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["FE2 trượt, và trượt mạnh. Em đoán mẫu tích theo thời gian cần nhiều bộ gen hơn mẫu ngẫu nhiên; nó cần ít hơn, "
             "vì họ gene ấy nằm ở các năm đầu. 800 bộ gen cũ nhất chứa 20 trong 23 bộ, so với kỳ vọng 7,3 của mẫu ngẫu nhiên.",
             "Ba trên bốn dự đoán của đợt này em không chấm, và đó là lỗi của em: em cố định phép so ở 800 bộ gen cho một "
             "serovar mà không kiểm rằng serovar lớn nhất chỉ có 349. Chạy lại ở cỡ 200 thì chỉ Saintpaul từng thấy, còn mẫu "
             "ngẫu nhiên cỡ 200 không bao giờ."], top=4.4, height=2.4)


def ff_slide(prs):
    s = blank(prs, "Phần lớn danh mục không soát được ở đây")
    table(s, [
        ["Hai mươi cặp của danh mục", "Số cặp", "Số bộ gen cần"],
        ["Soát được, từ mười bộ gen mang một mình", "11", "40 tới 1.770, trung vị 250"],
        ["Không soát được ở bất kỳ cỡ mẫu nào trong cohort này", "9", "không cỡ nào đủ"],
        ["Soát được và thật sự bị phép soát động vào", "1", "1.380"],
    ], top=1.45, first_col=6.8, row_h=0.50)
    body(s, ["FF2, FF3, FF4 đạt. FF1 trượt sát: em đoán dưới một nửa số cặp soát được, thực tế là 11 trên 20. Trung vị đếm "
             "đơn của hai mươi cặp là 20 bộ gen.",
             "Dòng thứ hai mới là dòng cho bản giao. Chín cặp không kiểm được ở đây ở bất kỳ cỡ mẫu nào, và không kiểm được "
             "khác với đúng. Một báo cáo nói danh mục đã được soát thì phải nói rõ phép soát nhìn thấy phần nào của nó."],
         top=4.2, height=2.4)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, ba sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["FC, cỡ mẫu nào thì thấy", "4", "FC2"],
        ["FD, hiệu năng có đi theo không", "4", "FD3 không phải phép thử"],
        ["FE, phòng thí nghiệm thật lấy mẫu kiểu gì", "4", "FE2, và FE1, FE3, FE4 không phải phép thử"],
        ["FF, bao nhiêu phần danh mục soát được", "4", "FF1"],
    ], top=1.45, first_col=6.0, row_h=0.50)
    body(s, ["Độ tin trung bình 60,6 phần trăm trên 12 phép thử thật, dự báo 4,7 lần trượt; em trượt 3. Cộng đêm thứ hai tới "
             "ba mươi ba: 532 phép thử thật, 168 sai, nói 61,5 phần trăm so với tỉ lệ đạt 68,4 phần trăm.",
             "Bốn dự đoán không chấm được mới là điều đáng nhớ. Em đặt cỡ mẫu 800 cho mỗi serovar mà không đếm rằng serovar "
             "lớn nhất có 349, đúng cái lỗi em đã tự ghi vào sổ sau đêm thứ hai mươi bảy. Từ nay mọi cỡ mẫu trong bản chốt "
             "phải kèm một dòng chứng minh dữ liệu có đủ."], top=4.3, height=2.4)


def conclusion(prs):
    s = blank(prs, "Nói gì với người đem quy trình đi dùng")
    body(s, ["Không có câu trả lời độc lập với quần thể cho câu cần bao nhiêu bộ gen có nhãn. Con số ấy được đặt bởi độ hiếm "
             "của họ gene trong cohort của bạn, và bởi việc cách lấy mẫu của bạn có dồn vào nhóm mang nó hay không.",
             "Với một họ gene ở cohort này: chừng 1.200 bộ gen bốc ngẫu nhiên để ăn một nửa số lần, 800 bộ tích từ cũ tới "
             "mới để ăn mọi lần, 200 bộ của đúng serovar để thỉnh thoảng ăn.",
             "Và nói thẳng ra những cặp mà phép soát không nhìn thấy. Ở đây là chín trên hai mươi, và với chúng thì từ đúng "
             "là không biết, chứ không phải đúng."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Hạ ngưỡng mười xuống thì giúp hay chỉ thêm nhiễu, một quyết định khác và chưa đo."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, fc_slide, fd_slide, fe_slide, ff_slide, tally, conclusion]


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
