"""Deck 68, tieng Viet: dem thu chin, cac dot BB, BC, BD (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck68_en.py.

  python code/gr1_era/build_deck68_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/68_predict_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Bộ gen đã lừa được luật một lần",
                                    "thì lừa tiếp ở những thuốc khác"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Đêm qua em nói sai số của luật thuộc về vài cái mẫu. Đêm nay em giữ lại một nửa số thuốc, và câu "
        "ấy đoán được nửa kia với tỉ số chênh ba mươi ba.",
        "Em cũng tìm được một cách chữa mức phạt thời kỳ mà triển khai được, và em thất bại khi lặp lại "
        "phát hiện mạnh nhất của đêm thứ sáu ở cohort thứ hai.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ chín"])


def bc_table(prs):
    s = blank(prs, "Giữ lại một nửa: chín thuốc đoán bảy thuốc")
    table(s, [
        ["Bộ gen mang ít nhất một allele", "Có bỏ sót ở bảy thuốc mới", "Không có"],
        ["Đã bỏ sót ở chín thuốc cũ", "4", "10"],
        ["Chưa", "7", "577"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["0,2857 so với 0,0120: một bộ gen mà luật đã bỏ sót ở nhóm thuốc cũ thì bỏ sót ở nhóm mới nhiều "
             "gấp chừng hai mươi lần. Tỉ số chênh 33, p Fisher 0,00006, và chiều ngược cho đúng con số ấy.",
             "Hai nửa được dán nhãn từ hai nguồn khác nhau ở hai đêm khác nhau, và các bộ gen không mang "
             "allele nào bị bỏ ra, vì với chúng liên hệ là tự động. Chỉnh theo số ô mỗi bộ gen có và số allele "
             "nó mang thì hiệu ứng vẫn còn với p 0,00003, và bỏ streptomycin khỏi nửa mới thì còn p 0,00066."],
         top=3.3, height=3.2)


def bc_fp(prs):
    s = blank(prs, "Ô báo nhầm cũng vậy")
    table(s, [
        ["Bộ gen mang ít nhất một allele", "Có báo nhầm ở thuốc mới", "Không có"],
        ["Đã báo nhầm ở thuốc cũ", "25", "37"],
        ["Chưa", "54", "1.227"],
    ], top=1.5, first_col=5.2, row_h=0.5)
    body(s, ["Tỉ số chênh 15,4, p dưới 0,00001, trên 1.343 bộ gen. Nên cả hai chiều sai đều đi theo bộ gen, "
             "không đi theo thuốc.",
             "Bốn bộ gen mang allele bỏ sót ở cả hai nửa: một Infantis bỏ sót cùng lúc ampicillin, "
             "ceftriaxone, ceftiofur và tổ hợp sulfa; hai Anatum; một Kentucky. Đây là những mẫu đáng gọi "
             "điện hỏi, và giờ có một phép thử nói thế chứ không phải một câu chuyện."], top=3.3, height=3.0)


def bb_table(prs):
    s = blank(prs, "Một cách chữa mức phạt thời kỳ dùng được")
    table(s, [
        ["Gộp bảy thuốc, kiểm trên thời kỳ cũ", "Chia ngẫu nhiên", "Vượt thời kỳ", "Mức phạt"],
        ["L2 ở C bằng 1, ngưỡng 0,5", "0,1477", "0,2663", "0,1186"],
        ["L2, ngưỡng thần", "0,1138", "0,1501", "0,0363"],
        ["L2, cắt khớp nền thời kỳ huấn luyện", "0,2688", "0,2857", "0,0169"],
        ["L2, cắt khớp nền thật", "0,1065", "0,1453", "0,0388"],
        ["L1 với C chọn trung thực, ngưỡng 0,5", "0,1090", "0,1308", "0,0218"],
        ["L1, ngưỡng thần", "0,1017", "0,1017", "0,0000"],
        ["Luật tra gene", "0,0702", "0,0702", "0"],
    ], top=1.45, first_col=5.6, row_h=0.47)
    body(s, ["Cắt sao cho tỉ lệ dự đoán dương bằng tỉ lệ kháng ở nơi triển khai thì chỉ cần biết nền, không "
             "cần nhãn, và nó đưa bỏ sót vượt thời kỳ từ 0,2663 xuống 0,1453. Đó là một cách chữa thật.",
             "Cắt theo nền của thời kỳ huấn luyện thì mức phạt nhỏ lại còn 0,0169 nhưng cả hai nhánh cùng tệ "
             "đi. Một bảng chỉ có cột mức phạt sẽ khen đúng cái cách sai."], top=5.4, height=1.8)


def bb_wrong(prs):
    s = blank(prs, "Em đã hỏi sai câu về mức phạt")
    body(s, ["Em hỏi phần ngưỡng chiếm bao nhiêu trong mức phạt của mỗi cấu hình, chờ rằng tỉ lệ ấy nhỏ hơn ở "
             "L1 và nhờ thế chứng minh đợt Y chỉ mô tả một tính chất của L2. Tỉ lệ ấy ở L1 là 100 phần trăm: "
             "mức phạt của nó, vốn đã nhỏ ở 0,0218, biến mất sạch khi đổi ngưỡng. Dự đoán trượt, và trượt vì "
             "một tỉ lệ của một lượng gần bằng không thì không nói được gì.",
             "Thứ phân biệt hai bên là phần còn lại tuyệt đối. Sau khi chữa ngưỡng, L2 còn mang 0,0363 mức "
             "phạt còn L1 không còn gì. Nên đợt Y không sai, nó chỉ chưa đủ: ngưỡng giải thích hết phần phạt "
             "của L1 và phần lớn của L2, còn phần dư của L2 đúng là phần mà đổi phạt sẽ xóa đi.",
             "Đợt Y công bố 75 phần trăm cho L2. Em tính lại được 69,4, dưới cái 70 em đã chốt, vì em lấy "
             "trung bình qua ba hạt và chọn ngưỡng thần theo F1 trong khi đợt Y không ghi tiêu chí của mình. "
             "Nên đọc là khoảng bảy phần mười, đúng bài học của AY7."], top=1.45, height=5.4)


def bd_fail(prs):
    s = blank(prs, "Phát hiện mẫu cho không lặp lại được")
    table(s, [
        ["Hai mươi tám bộ gen trống gene mà kháng, cohort ngoài", "Trùng khớp", "Rỗng, trung bình", "Phân vị 97,5", "p"],
        ["Đứng cạnh trong 2 số hiệu BioSample", "3", "1,13", "3", "0,0925"],
        ["Đứng cạnh trong 2 khóa BV BRC", "2", "0,54", "2", "0,0971"],
        ["Đêm thứ sáu, cohort nội bộ, trong 2 số hiệu mẫu", "4 trên 16", "0,26", "1", "0,0002"],
    ], top=1.5, first_col=5.8, row_h=0.5)
    body(s, ["Phép thử đã chốt trước trượt. Ba bộ gen đúng là có một mẫu đứng cạnh mang kiểu gene bằng đúng "
             "kiểu hình của chúng, nhưng ngẫu nhiên thôi cũng cho chừng một, và ba thì chưa qua được vạch.",
             "Lý do là độ đặc hiệu. Mười lăm trên hai mươi tám bộ chỉ kháng một thuốc, và kiểu gene tương ứng "
             "rất phổ biến: 44 bộ gen trong cohort mang đúng kiểu streptomycin, 248 bộ mang đúng kiểu "
             "tetracycline. Đêm thứ sáu khớp kiểu hình trên bảy thuốc, nơi trùng hợp là chuyện hiếm."],
         top=3.6, height=2.9)


def bd_post(prs):
    s = blank(prs, "Hậu nghiệm thì cái hình vẫn còn đó")
    table(s, [
        ["Hạn vào kiểu hình từ ba thuốc trở lên", "Giá trị"],
        ["Số bộ gen", "6"],
        ["Có mẫu đứng cạnh trùng khớp trong cửa sổ 2", "2"],
        ["Chờ đợi ngẫu nhiên", "0,24"],
        ["p", "0,0120"],
    ], top=1.5, first_col=6.4, row_h=0.5)
    body(s, ["Cặp rõ nhất: 590.12900, một Saintpaul kháng ampicillin, gentamicin, streptomycin và "
             "tetracycline mà không mang gene kháng nào, nằm cách 590.12899 đúng một số hiệu BioSample, và "
             "bộ ấy là Enteritidis mang đúng bốn gene đó. Khác serovar, khác kiểu trình tự, nên không phải "
             "một chủng mất plasmid.",
             "Phép hạn này em chọn sau khi đã thấy kết quả, nên nó không phải phép thử và em không tính. Nó "
             "chỉ gợi rằng phép thử đã chốt trượt vì thiếu độ đặc hiệu chứ không vì hiện tượng vắng mặt, và "
             "muốn biết chắc thì phải chốt trước nó ở một cohort thứ ba."], top=4.4, height=2.5)


def tally(prs):
    s = blank(prs, "Chín đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BB, ngưỡng hay kiểu phạt", "7", "BB1, BB4", "BB4"],
        ["BC, một nửa số thuốc đoán nửa kia", "6", "không", "BC5"],
        ["BD, mẫu cho ở cohort thứ hai", "6", "BD2, BD6", "không"],
        ["Chín đêm, mọi đợt", "167", "43", "28"],
        ["Chỉ tính phép thử thật", "139", "41", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["BB4 vừa sai vừa không phải phép thử: nó là một phép tái lập con số của chính đợt Y, và nó về "
             "69,4 trong khi đợt Y ghi 75.",
             "Kết quả sạch nhất của đêm là cái em ít chắc nhất lúc chốt, còn thất bại của đêm là phép lặp lại "
             "mà em mong thành công nhất.",
             "Cũng sửa đêm nay: slide cuối của deck 67 viết bốn phần năm số ô bỏ sót nằm ngoài nhóm bộ gen "
             "trống gene. Thật ra là 52 trên 102, tức một nửa."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đổi đêm nay"], bold=True, spacing=0)
    body(s, ["Cắt ngưỡng theo nền kháng của nơi triển khai, đưa bỏ sót vượt thời kỳ từ 0,2663 xuống 0,1453. "
             "Viết rằng mức phạt thời kỳ là chuyện ngưỡng ở cả hai kiểu phạt, chỉ L2 còn phần dư. Nói khoảng "
             "bảy phần mười chứ không nói 75 phần trăm."], top=1.75, height=1.4, spacing=8)
    text(s, 0.72, 3.3, 11.9, 0.5, ["Mạnh thêm đêm nay"], bold=True, spacing=0)
    body(s, ["Danh sách bộ gen đáng ngờ là một cái sàng, không phải một lời mô tả: sai ở nửa này đoán được "
             "sai ở nửa kia với tỉ số chênh 33."], top=3.75, height=1.1, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Hẹp lại đêm nay"], bold=True, spacing=0)
    body(s, ["Phát hiện mẫu cho đứng cạnh chỉ đứng ở cohort nội bộ. Các đợt W tới AA vẫn chưa kiểm toán, "
             "spectinomycin vẫn không có luật, và chưa mô hình nào ở cấu hình nào vượt được luật tra gene ở "
             "bất kỳ thời kỳ nào."], top=5.35, height=1.7, spacing=8)


ORDER = [title, bc_table, bc_fp, bb_table, bb_wrong, bd_fail, bd_post, tally, conclusion]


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
