"""Deck 87, tieng Viet: dem thu hai muoi bay, dot EE toi EH (14/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/87_year_by_year_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Chạy theo từng năm thì quy trình", "vẫn đứng và gần như không tốn gì"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Mọi con số của phép kiểm sinh đôi từ trước tới nay đều đo khi đã nhìn cả cohort một lượt. Chạy theo thứ tự thời gian, "
        "với kho chỉ chứa các năm trước, nó bắt 14 trên 16 ca bỏ sót, đúng bằng bản nhìn cả cohort trên cùng những ô ấy, và còn "
        "rẻ hơn vì bật ít ô hơn.",
        "Chạy cả quy trình bảy năm trên bộ gen có mang gene: 15 ô sai còn 9, với 23 lần đo lại trên 1.379 ô. Và danh mục không "
        "cần làm mới: soát lại hằng năm bằng kho cho 17 ô sai, còn danh mục cố định cho 16.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["14/12/2026, đêm thứ hai mươi bảy"])


def ee_slide(prs):
    s = blank(prs, "Phép kiểm chạy được chỉ với quá khứ")
    table(s, [
        ["Cohort nội bộ, chấm theo thứ tự thời gian", "2016", "2017", "2018", "2019", "2020 tới 2022", "Gộp"],
        ["Số ô", "1.633", "816", "1.148", "941", "2.047", "6.585"],
        ["Tỉ lệ ô bị bật", "0,428", "0,453", "0,450", "0,460", "0,835", "0,566"],
        ["Ca luật bỏ sót", "7", "1", "1", "7", "0", "16"],
        ["Bắt được", "6", "0", "1", "7", "0", "14"],
    ], top=1.45, first_col=4.6, row_h=0.47)
    body(s, ["EE1, EE2, EE4 đạt. Bản hạn chế, chỉ chạy trên bộ gen có mang gene, bật 1,67 phần trăm số ô và tốn 3,8 lần đo lại "
             "cho mỗi ô sai lấy lại được.",
             "EE3 trượt và gần như không hỏi được: em đoán tỉ lệ bắt sẽ tăng khi kho lớn dần, nhưng ba năm cuối không có ca bỏ "
             "sót nào, nên phép so là 0 trên 0 với 6 trên 7. Đáng lẽ em phải đếm số ca dương từng năm trước khi chốt câu ấy."],
         top=4.3, height=2.4)


def ef_slide(prs):
    s = blank(prs, "Nhìn lại quá khứ không hề thổi phồng")
    table(s, [
        ["Cùng tập ô, từ 2016 trở đi", "Tỉ lệ ô bị bật", "Bắt được ca bỏ sót", "Đo lại mỗi ô sai"],
        ["Toàn cohort, nhìn cả về sau", "0,797", "0,875", "262,3"],
        ["Chỉ kho các năm trước", "0,566", "0,875", "207,1"],
        ["Toàn cohort trừ chính bộ gen ấy", "0,797", "0,875", "262,3"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Ba trên bốn dự đoán của đợt EF trượt, và trượt theo chiều có lợi. Em đoán con số hồi cứu phải hơn con số chuyển "
             "tiếp ít nhất 0,10; ba cách bắt được đúng cùng số ca, và bản chuyển tiếp lại rẻ hơn vì nó bật ít ô hơn. Lý do là "
             "những nhóm sinh đôi đáng kể đã nằm trong kho ngay từ năm đầu. Vậy báo cáo không phải hạ con số của phép kiểm khi "
             "nói về dùng thật."], top=4.2, height=2.2)


def eg_slide(prs):
    s = blank(prs, "Bảy năm, từ đầu tới cuối")
    table(s, [
        ["Năm", "Số ô", "Kháng", "Ô sai trước", "Đo lại", "Ô sai còn lại"],
        ["2016", "417", "224", "6", "5", "3"],
        ["2017", "175", "98", "4", "5", "4"],
        ["2018", "246", "130", "2", "2", "0"],
        ["2019", "194", "109", "1", "3", "1"],
        ["2020", "152", "81", "1", "3", "1"],
        ["2021", "114", "52", "0", "3", "0"],
        ["2022", "81", "31", "1", "2", "0"],
        ["Gộp", "1.379", "725", "15", "23", "9"],
    ], top=1.3, first_col=4.0, row_h=0.38)
    body(s, ["EG1, EG2, EG4 đạt: ô sai giảm 40 phần trăm với 1,67 phần trăm số ô phải đo lại, và ba năm kết thúc sạch. EG3 "
             "trượt, năm còn nhiều ô sai nhất là 2017 chứ không phải 2016. Cột sau cùng giả định đo lại thì ra nhãn đúng, điều "
             "mà dữ liệu này không kiểm được, nên nó là chặn dưới."], top=4.9, height=2.0)


def eh_slide(prs):
    s = blank(prs, "Danh mục không cần làm mới")
    table(s, [
        ["Gộp sáu năm, cohort nội bộ", "Bỏ sót", "Báo nhầm", "Tổng ô sai"],
        ["Danh mục cố định", "9", "7", "16"],
        ["Soát lại mỗi năm bằng kho", "9", "8", "17"],
    ], top=1.45, first_col=7.0, row_h=0.50)
    body(s, ["Cả bốn dự đoán của đợt EH đạt. Soát lại danh mục mỗi năm bằng kho các năm trước không giúp gì mà còn thêm một ô "
             "báo nhầm, và 20 trên 24 chỗ khác nhau giữa hai danh mục là những cặp chỉ có dưới 20 bộ gen trong kho mang. Giao "
             "danh mục một lần. Kho nội bộ chỉ có một serovar, và đó là một phần lý do phép soát trên nó yếu."],
         top=4.2, height=2.0)


def tally(prs):
    s = blank(prs, "Mười sáu dự đoán, năm sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["EE, phép kiểm theo thứ tự thời gian", "4", "EE3"],
        ["EF, nhìn lại quá khứ có thổi phồng không", "4", "EF1, EF3, EF4"],
        ["EG, bảy năm từ đầu tới cuối", "4", "EG3"],
        ["EH, cập nhật danh mục hằng năm", "4", "không"],
    ], top=1.45, first_col=6.4, row_h=0.50)
    body(s, ["Độ tin trung bình 62,8 phần trăm dự báo 5,9 lần trượt; em trượt 5. Chỗ sai của đợt EF đáng giữ lại: em mặc định "
             "một phép đo hồi cứu thì phải lạc quan, mà ở đây thì không, vì thông tin phép kiểm dùng đã tích đủ từ sớm."],
         top=4.2, height=1.8)


def conclusion(prs):
    s = blank(prs, "Quy trình, viết đúng như nên viết")
    body(s, ["Gọi kháng bằng danh mục gene cố định. Đừng soát lại hằng năm; việc ấy thêm một ô báo nhầm và chỉ đổi các cặp hiếm.",
             "Sau khi đã có kết quả kháng sinh đồ, đánh dấu mọi ô mà bộ gen của nó chung serovar và chung đúng tập allele với "
             "một bộ gen cũ hơn trong kho đã được gọi khác cho thuốc ấy. Chạy trên bộ gen có mang gene kháng.",
             "Đo lại những ô bị đánh dấu. Bảy năm là 23 lần đo lại trên 1.379 ô, và ô sai từ 15 xuống 9.",
             "Trích con số chuyển tiếp; ở đây nó bằng con số hồi cứu, mà lại rẻ hơn."], top=1.45, height=3.6)
    text(s, 0.72, 5.35, 11.9, 0.4, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Chuyện ấy có đúng ở một cohort nhiều serovar không, và giá trị MIC của AUG trên 46 bộ gen blaCARB ngoài cohort."],
         top=5.7, height=0.6, spacing=6)


ORDER = [title, ee_slide, ef_slide, eg_slide, eh_slide, tally, conclusion]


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
