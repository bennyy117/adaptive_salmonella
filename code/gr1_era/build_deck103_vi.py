"""Deck 103, tieng Viet: dem thu bon muoi sau va bon muoi bay, quet co so du lieu va hai lech bo gen duoc xac nhan (03 va 04/01/2027)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/103_database_scan_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Lệch bộ gen lặp lại", "và giải thích được bốn ô sai"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.2, [
        "Em quét mọi bộ gen Salmonella trên BV BRC có kháng sinh đồ phòng thí nghiệm. Phép quét tìm lại bộ bị xoay, thấy một chuỗi mới và thêm 14 "
        "cặp trao đổi, nhiều hơn hẳn cơ hội.",
        "Kiểm bằng kháng sinh đồ, hai ứng viên của một dự án năm 2010 và 2011 hành xử như lệch bộ gen, và có thể giải thích hai ô bỏ sót và hai ô "
        "báo nhầm của cohort. Ở một dự án thứ ba, các cặp ứng viên khớp bản kia ở những chỗ gene của chúng khác nhau.",
    ])
    text(s, 0.72, 6.7, 11.9, 0.4, ["03 tới 07/01/2027, đêm thứ bốn mươi sáu tới năm mươi"])


def gg_slide(prs):
    s = blank(prs, "Phép quét cơ sở dữ liệu")
    table(s, [
        ["BV BRC, Salmonella có kháng sinh đồ phòng thí nghiệm", "Bản ghi"],
        ["Tất cả", "24002"],
        ["Có lượt chạy, serovar ghi và ST", "16976"],
        ["Phân giải được serovar", "14933"],
        ["Trái serovar ghi", "426"],
        ["Cặp trao đổi ngoài các ca đã biết", "14"],
    ], top=1.35, first_col=8.0, row_h=0.46)
    body(s, ["Cả bốn dự đoán đạt: tìm lại bộ bị xoay, 11 trên 12 liên kết; 2,85 phần trăm trái serovar; một chuỗi mới ba bản ghi; 14 cặp so với kỳ "
             "vọng 0,62, mười cặp trong một dự án. Lần chấm đầu bỏ sót các ST ghi dạng số trơn; phép tính lại độc lập bắt được lỗi, và em chấm lại."], top=4.35, height=2.2)


def gh1_slide(prs):
    s = blank(prs, "Bộ gen của láng giềng giải thích một ô bỏ sót")
    table(s, [
        ["Bản ghi", "Ghi là", "Bộ gen nằm dưới nó", "Gene", "Kháng sinh đồ"],
        ["Bản ghi Z của cohort", "Heidelberg", "arizonae", "không có", "kháng FIS, TET, GEN"],
        ["Bản ghi bên cạnh", "arizonae", "Heidelberg", "sul1, tet(B)", "nhạy hết"],
    ], top=1.45, first_col=3.2, row_h=0.50)
    body(s, ["Hai bản ghi đứng cạnh nhau. Serovar và gene cùng chỉ một hướng: bộ gen của bên này thuộc về bản ghi bên kia. Vậy một ô bỏ sót trống "
             "allele của cohort ngoài nay có một lời giải thích ứng viên, hai láng giềng đổi bộ gen cho nhau (GH1 đạt). Gentamicin nằm ngoài phép tìm gene "
             "của em."], top=3.3, height=3.0)


def gh2_slide(prs):
    s = blank(prs, "Một chuỗi giải thích một ca báo nhầm")
    body(s, ["Trong chuỗi mới, bộ gen nằm dưới một bản ghi báo nhầm của cohort, ghi Saintpaul và nhạy với mọi thuốc, là bộ gen Typhimurium mang sul2 và tet(A); "
             "phép tra gọi nó kháng, thành hai ô báo nhầm. Bản ghi kế tiếp, ghi Typhimurium, kháng sulfisoxazole và tetracycline, đúng như "
             "các gene ấy dự báo (GH2 đạt).",
             "Đây là cùng kiểu lệch với bộ bị xoay, ở một dự án và một năm khác. Bản ghi đầu chuỗi, kháng ba thuốc mà bộ gen trống gene, không được "
             "chuỗi giải thích."], top=1.45, height=5.0)


def gh3_slide(prs):
    s = blank(prs, "Một dự án thứ ba nghiêng về đổi bộ gen")
    body(s, ["Ở dự án PRJNA817369, 51 trên 154 bản ghi phân giải được trái serovar. Em đoán mười cặp trao đổi của nó là tráo nhãn như ở dự án FDA. Không phải: ở các "
             "thuốc mà hai bản ghi trong cặp khác kháng sinh đồ, gene khớp bản kia 19 lần và khớp chính bản ghi 9 lần, nên GH3 trượt. Chỉ năm ô "
             "trong bốn cặp phân định được, và cả năm khớp bản kia.",
             "Vậy lệch bộ gen lặp lại qua nhiều dự án, bên cạnh các ca tráo nhãn ở dự án FDA."], top=1.45, height=5.0)


def gi_slide(prs):
    s = blank(prs, "Láng giềng không giải quyết các ô bỏ sót còn lại")
    body(s, ["Với bảy bộ gen trống allele còn lại có số lượt chạy, lần nào cũng có một láng giềng trong vòng hai lượt mang gene phủ đủ các thuốc mà bản "
             "ghi kháng, so với kỳ vọng 3,17 theo kiểu gene của cùng dự án, nên GI1 và GI2 đạt theo chữ.",
             "Nhưng bản ghi của các láng giềng ấy khớp gene của chính chúng, nên chúng không phải bên kia của một cặp đổi bộ gen, và bộ gen kháng gọi đúng "
             "của cùng dự án cũng có láng giềng kháng tương tự ở 18 trên 26 ca. Chủng kháng chỉ đơn giản dồn cụm theo lô; phép thử này không tách được lệch "
             "bộ gen khỏi điều đó, và bảy ô bỏ sót vẫn chưa có lời giải thích."], top=1.45, height=5.0)


def gj_slide(prs):
    s = blank(prs, "Không có bên kia gần cho các ca còn lại")
    body(s, ["Dấu hiệu của một cặp đổi bộ gen là hai chiều: bản ghi trống allele kháng mà không có gene, còn bộ gen của một láng giềng mang các gene ấy "
             "trong khi bản ghi của chính láng giềng lại nhạy. Trong vòng năm lượt quanh bảy bộ gen trống allele còn lại, chỉ một ứng viên khớp, so "
             "với kỳ vọng 1,88, nên GJ1 đạt và GJ2 trượt.",
             "Ứng viên ấy yếu, vì bộ gen mang blaCMY lẽ ra cũng cho kháng ampicillin mà bản ghi trống allele không có. Ngoài hai ca đã tìm ra, đổi bộ "
             "gen gần nhau không giải thích các ô bỏ sót còn lại."], top=1.45, height=5.0)


def gk_slide(prs):
    s = blank(prs, "Ô bỏ sót nội bộ không có bên kia trong cohort")
    body(s, ["Trong cohort nội bộ, nếu hai mẫu cạnh nhau đổi bộ gen thì một bên thành ô bỏ sót trống allele và bên kia thành ô báo nhầm cùng thuốc. "
             "Không bộ gen nào trong 16 bộ gen trống allele bị bỏ sót có bên kia như vậy trong vòng hai số mẫu, so với kỳ vọng 0,041, nên GK1 và GK2 trượt.",
             "Phép thử có lực yếu, nhưng trong phạm vi ấy cách đọc rõ: bộ gen bị bỏ sót nội bộ không phải là một nửa của một cặp đổi bộ gen giữa hai mẫu "
             "cạnh nhau trong cohort, và ô báo nhầm nội bộ, phần lớn có gene dưới một bản sao, có vẻ là một hiện tượng khác."], top=1.45, height=5.0)


def tally(prs):
    s = blank(prs, "Mười ba dự đoán, bốn sai")
    table(s, [
        ["Đợt", "Dự đoán", "Đạt", "Trượt"],
        ["GG, quét cơ sở dữ liệu", "4", "4", "0"],
        ["GH, ba ứng viên", "3", "2", "1"],
        ["GI, láng giềng của các ô bỏ sót còn lại", "2", "2", "0"],
        ["GJ, bên kia trong vòng năm lượt", "2", "1", "1"],
        ["GK, cặp bù nội bộ", "2", "0", "2"],
    ], top=1.35, first_col=6.0, row_h=0.50)
    body(s, ["Cộng đêm thứ hai tới năm mươi: 623 phép thử thật, 200 sai."], top=4.35, height=0.8)


def conclusion(prs):
    s = blank(prs, "Điều này thêm gì cho bài")
    body(s, ["Phép xoay không còn là một giai thoại đơn lẻ. Lệch bộ gen lặp lại qua nhiều dự án và nhiều năm, và hai ca có thể giải thích hai ô bỏ sót "
             "và hai ô báo nhầm của cohort. Tráo nhãn cũng có, và chúng vô hại.",
             "Phép kiểm cho một chương trình giám sát vẫn như cũ: so serovar và gene của mỗi bộ gen với bản ghi của chính nó và của các bản ghi lân cận. "
             "Vẫn còn thiếu xác nhận phòng thí nghiệm."], top=1.45, height=4.0)


ORDER = [title, gg_slide, gh1_slide, gh2_slide, gh3_slide, gi_slide, gj_slide, gk_slide, tally, conclusion]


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
