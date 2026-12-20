"""Deck 67, tieng Viet: dem thu tam, cac dot AY, AZ, BA (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck67_en.py.

  python code/gr1_era/build_deck67_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/67_floor_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Chỗ luật còn sai là vài chục mẫu,",
                                    "không phải là danh mục thiếu dòng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Trên mười sáu thuốc, ô bỏ sót và ô báo nhầm đều dồn vào cùng một nhúm bộ gen, vượt xa điều mà "
        "kiểu gene của chúng giải thích được.",
        "Em cũng đo sàn nhiễu của nhãn bằng 131 mẫu được ghi hai lần, và kiểm toán đúng cái dòng mà dự án "
        "sắp giao đi như một thay đổi trong mã.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ tám"])


def ba_test(prs):
    s = blank(prs, "Ô sai dồn vào một ít bộ gen")
    table(s, [
        ["Mười sáu thuốc, 23.540 ô có nhãn", "Thật", "Rỗng, điều kiện theo kiểu gene", "p"],
        ["Bộ gen có từ 3 ô bỏ sót", "9", "trung bình 0,03", "0,0001"],
        ["Cặp ô bỏ sót trong cùng một bộ gen", "176", "4,4", "0,0001"],
        ["Bộ gen có từ 3 ô báo nhầm", "12", "trung bình 1,86", "0,0001"],
        ["Cặp ô báo nhầm trong cùng một bộ gen", "238", "43,2", "0,0001"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["Tất cả là 102 ô bỏ sót và 179 ô báo nhầm. Phân bố rỗng giữ nguyên số ô của từng thuốc rồi rải "
             "lại trong các bộ gen mà loại sai ấy còn có thể xảy ra, nên một bộ gen trống gene không được "
             "tính cho một thành công bất khả thi.",
             "Em đoán ô báo nhầm sẽ không dồn, rằng sai ở đó là của luật chứ không của mẫu. Dự đoán ấy sai, "
             "và sai theo chiều làm kết luận mạnh thêm."], top=4.3, height=2.6)


def ba_two(prs):
    s = blank(prs, "Hai dân số, không phải một tỉ lệ sai")
    table(s, [
        ["Bộ gen", "Số", "Ô kháng", "Bỏ sót", "Tỉ lệ"],
        ["Không mang allele kháng nào", "984", "50", "50", "1,0000"],
        ["Mang ít nhất một allele", "1.534", "3.284", "52", "0,0158"],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["Dòng trên đúng một cách tự động, vì bộ gen không mang gene thì luật gọi nhạy khắp nơi, nhưng "
             "độ lớn của nó thì không tự động: một nửa số ô bỏ sót của luật trên mười sáu thuốc nằm ở các bộ "
             "gen chẳng mang gì cả.",
             "Nên tỉ lệ bỏ sót còn lại mà dự án hay dẫn không phải một mức nền rải đều trên các ô. Nó là hai "
             "dân số chồng lên nhau, và chỉ dân số thứ hai mới là chuyện của danh mục."], top=3.3, height=3.0)


def ba_list(prs):
    s = blank(prs, "Các bộ gen cần hỏi phòng thí nghiệm")
    table(s, [
        ["Bộ gen", "Serovar", "Có nhãn", "Bỏ sót", "Allele mang"],
        ["58712.82", "Anatum", "13", "8", "dfrA51"],
        ["590.14838", "Enteritidis", "10", "6", "không có"],
        ["58712.80", "Anatum", "13", "5", "không có"],
        ["590.12643", "Heidelberg", "11", "4", "không có"],
        ["590.12893", "Heidelberg", "12", "0, và 6 báo nhầm", "blaCMY 2, sul2, tet(A)"],
        ["58712.78", "Anatum", "13", "0, và 6 báo nhầm", "mười allele"],
    ], top=1.45, first_col=2.4, row_h=0.5)
    body(s, ["Hai mươi mốt bộ gen tất cả, chín bộ kháng nhiều thuốc mà không mang gì, mười hai bộ mang đủ cả "
             "một bộ gene mà nhãn lại nhạy. Hai hình ấy là ảnh gương của nhau: một mẫu và một bộ gen không đi "
             "với nhau.",
             "Tệp hoi lab ngoai cohort.csv ghi danh sách kèm thuốc, allele và câu hỏi cho từng loại. Không bộ "
             "nào trong chín bộ ấy nằm trong các mẫu trùng của slide sau."], top=5.25, height=1.85)


def az_floor(prs):
    s = blank(prs, "Sàn nhiễu của nhãn là 0,0033")
    table(s, [
        ["131 mẫu được ghi dưới hai khóa bộ gen", "Giá trị"],
        ["Ô mà cả hai khóa có nhãn, mười chín thuốc", "1.505"],
        ["Ô mà hai nhãn ngược nhau", "5"],
        ["Tỉ lệ lệch", "0,0033"],
        ["Ô sai của luật máy trên chính các khóa ấy", "31 trên 3.438, tức 0,0090"],
    ], top=1.5, first_col=6.8, row_h=0.5)
    body(s, ["Bốn trong năm ô là streptomycin, và ở mỗi ô một khóa mang chữ do phòng ghi còn khóa kia mang "
             "MIC đo được, hai nguồn cho hai kết luận ngược nhau trên cùng một mẫu.",
             "Em cho mình một phần ba cơ hội rằng sàn nhiễu sẽ nuốt mất sai số của luật. Không: luật sai "
             "chừng gấp ba lần số lần dữ liệu tự mâu thuẫn, nên phần còn phải giải thích là có thật."],
         top=4.4, height=2.4)


def az_broken(prs):
    s = blank(prs, "Ba trên sáu phép thử của em rỗng ruột")
    body(s, ["Em định dùng 131 cặp ấy làm bản lặp kỹ thuật, hai lần lắp ráp độc lập của một mẫu, và đã chốt "
             "trước ba dự đoán về việc các lời gọi gene khớp nhau tới đâu. Chạy xong mới thấy cả 131 cặp dùng "
             "chung một mã lắp ráp: hai khóa là cùng một bản lắp ráp nộp hai lần dưới hai mã taxon. Lời gọi "
             "gene giống hệt nhau là điều đã được bảo đảm trước khi em bắt đầu.",
             "Cột nói điều ấy nằm ngay trong bảng em đọc khi viết bản chốt trước, và em đã không nhìn nó. Đây "
             "là bài học của đêm thứ năm trong một bộ áo mới: phải kiểm xem câu trả lời đã nằm sẵn trên đĩa "
             "chưa, kể cả khi câu trả lời là phép thử này không cho ta biết gì.",
             "Phần sống sót là phép so nhãn ở slide trước, vì hai khóa thật sự mang hai bộ bản ghi phòng thí "
             "nghiệm khác nhau. Và một phát hiện dùng được: 428 ô nhãn chỉ có ở một khóa của cặp, cả 131 cặp "
             "với amoxicillin cộng clavulanate và 130 với ciprofloxacin, nên bỏ bản trùng bằng cách giữ khóa "
             "đầu sẽ vứt đi 258 nhãn. Phải gộp hai bản ghi lại."], top=1.45, height=5.4)


def ay_honest(prs):
    s = blank(prs, "Đúng cái dòng dự án sắp giao đi")
    table(s, [
        ["Gộp bảy thuốc, kiểm trên thời kỳ cũ", "Bỏ sót vượt thời kỳ", "Cột khác 0"],
        ["L2 ở C bằng 1, mã hiện nay", "0,2663", "4.066"],
        ["L2 với C chọn trung thực", "0,3099", "4.066"],
        ["L1 với C chọn trung thực", "0,1308", "78"],
        ["L1 với C chọn trên chính tập đo", "0,1090", ""],
        ["L1 ở C bằng 1, con số đợt U công bố", "0,1259", "60"],
        ["Luật tra gene, không huấn luyện gì", "0,0702", ""],
    ], top=1.45, first_col=5.6, row_h=0.48)
    body(s, ["Đợt U chọn C bằng cách đo năm điểm lưới trên chính thời kỳ mà nó dùng để báo cải thiện, và chỉ "
             "cho L2 đúng giá trị mặc định. Ở đây C được chọn bằng kiểm chéo chỉ trong thời kỳ huấn luyện, "
             "trên bảy giá trị, cho cả hai phạt.",
             "Khuyến nghị sống thoải mái. Con số công bố thì không: con số trung thực là 0,1308, và phép chọn "
             "đáng giá 0,0218 phần cải thiện bề ngoài."], top=4.9, height=2.2)


def ay_grid(prs):
    s = blank(prs, "Lưới của đợt U cụt một nấc")
    table(s, [
        ["L1, kiểm trên thời kỳ cũ", "C 0,1", "C 0,3", "C 1", "C 3", "C 10"],
        ["Bỏ sót vượt thời kỳ", "0,3099", "0,1550", "0,1259", "0,1162", "0,1162"],
        ["Khoảng cách so với chia ngẫu nhiên", "0,0988", "0,0339", "0,0170", "0,0058", "0,0092"],
        ["Cột khác 0", "14", "24", "60", "88", "142"],
    ], top=1.5, first_col=4.6, row_h=0.5)
    body(s, ["Đợt U quét C từ 0,01 tới 1 rồi lấy điểm cuối, tức đúng điểm biên của lưới mình. Vùng tốt nằm "
             "bên kia cái biên ấy, và ở C bằng 3 thì mức phạt thời kỳ là 0,0058, tức gần như không còn, chứ "
             "không phải chỉ giảm đi.",
             "Đợt U có tự cảnh báo rằng mức tối ưu thật có thể nằm giữa 1 và 0,1. Nó nằm giữa 1 và 10. Và L2 "
             "với C chọn trung thực còn tệ hơn L2 mặc định, nên cái hơn của L1 là thật chứ không phải chuyện "
             "một giá trị mặc định đặt sai."], top=3.8, height=2.8)


def ay_seed(prs):
    s = blank(prs, "Một ô, năm hạt, biên độ 0,034")
    table(s, [
        ["L2 ở C bằng 1, chia ngẫu nhiên, thời kỳ cũ", "Hạt 20261208", "1", "2", "3", "4"],
        ["Ô bỏ sót trên 413", "53", "59", "67", "63", "63"],
        ["Tỉ lệ bỏ sót", "0,1283", "0,1429", "0,1622", "0,1525", "0,1525"],
    ], top=1.5, first_col=4.8, row_h=0.5)
    body(s, ["Đợt P công bố 0,1356 cho ô này và đợt U công bố 0,1477. Cả hai nằm gọn trong khoảng trên: chúng "
             "chưa bao giờ mâu thuẫn, chúng là hai hạt.",
             "Mọi khoảng cách thời kỳ dự án báo đều là một số vượt thời kỳ tất định trừ một số chia ngẫu nhiên "
             "lung lay chừng 0,017, nên chữ số thập phân thứ tư không có dữ liệu đỡ. Thứ hạng thì nguyên vẹn: "
             "L2 quanh 0,12, L1 quanh 0,01, và luật thì không có khoảng cách nào.",
             "Chính các con số vượt thời kỳ cũng đổi một ô khi em đổi bộ giải, vẫn là bài học ấy ở dạng "
             "khẽ hơn."], top=3.7, height=3.0)


def tally(prs):
    s = blank(prs, "Tám đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["AY, chọn siêu tham số trung thực", "7", "AY4, AY6, AY7", "không"],
        ["AZ, các mẫu bị ghi hai lần", "6", "AZ5", "AZ1, AZ3, AZ4, AZ6"],
        ["BA, ô sai nằm ở đâu", "6", "BA3, BA4", "không"],
        ["Tám đêm, mọi đợt", "148", "39", "26"],
        ["Chỉ tính phép thử thật", "122", "38", ""],
    ], top=1.5, first_col=5.4, row_h=0.5)
    body(s, ["Sáu sai trên mười chín đêm nay, và hai cái dạy em nhiều nhất là AY7, nơi một con số em tưởng ổn "
             "định đổi 0,034 giữa các hạt, và BA3, nơi em chờ ô báo nhầm hành xử khác ô bỏ sót mà chúng thì "
             "không.",
             "AZ còn tệ hơn một dự đoán sai: bốn trên sáu dự đoán của nó hóa ra rỗng ruột, vì hai khóa của mỗi "
             "cặp là một bản lắp ráp. Em loại chúng ra chứ không tính là đúng."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đổi trong đêm nay"], bold=True, spacing=0)
    body(s, ["Đổi sang L1 và chọn C bằng kiểm chéo trong thời kỳ huấn luyện, trên lưới tới 10. Công bố 0,1308 "
             "chứ không phải 0,1259. Báo con số chia ngẫu nhiên kèm biên độ hạt hoặc làm tròn hai chữ số. Gộp "
             "mẫu trùng thay vì bỏ một khóa."], top=1.75, height=1.4, spacing=8)
    text(s, 0.72, 3.3, 11.9, 0.5, ["Mới, và cụ thể"], bold=True, spacing=0)
    body(s, ["Hai mươi mốt bộ gen cohort ngoài cần hỏi phòng thí nghiệm, chín bộ kháng mà không gene và mười "
             "hai bộ đủ gene mà nhãn nhạy, trong hoi lab ngoai cohort.csv."], top=3.75, height=1.1, spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Các đợt W tới AA vẫn chưa được kiểm toán. Spectinomycin vẫn không có luật gene. 52 ô bỏ sót nằm "
             "ngoài nhóm bộ gen trống gene, tức một nửa, thì chưa có lời giải thích, và ba ca ciprofloxacin "
             "cũng vậy."], top=5.35, height=1.7, spacing=8)


ORDER = [title, ba_test, ba_two, ba_list, az_floor, az_broken, ay_honest, ay_grid, ay_seed, tally, conclusion]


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
