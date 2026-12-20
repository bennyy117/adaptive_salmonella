"""Deck 70, tieng Viet: dem thu muoi mot, cac dot BH, BI, BJ (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck70_en.py.

  python code/gr1_era/build_deck70_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/70_panel_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Danh mục đã xong, còn ba thứ khác",
                                    "thì chưa"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Em mở 52 ô bỏ sót nằm ở các bộ gen có mang gene, chỗ duy nhất một dòng danh mục còn thiếu có "
        "thể trốn. Đúng một ô trong số đó đáng đổi luật.",
        "Lắp ráp kém giờ đã bị loại, phiên bản chú giải thì chưa, và bảng NARMS công khai hóa ra bị chặn "
        "trên theo cách cấm hẳn câu hỏi em đặt đêm qua.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười một"])


def bi_table(prs):
    s = blank(prs, "52 ô bỏ sót còn lại thật ra là gì")
    table(s, [
        ["Ô bỏ sót ở bộ gen mang ít nhất một allele", "Số ô"],
        ["Bộ gen chỉ mang allele của nhóm thuốc khác", "44"],
        ["Bộ gen mang allele đúng nhóm mà luật không tính", "8"],
        ["Bộ gen mang một trong chín allele NCBI không gán được", "0"],
    ], top=1.5, first_col=7.6, row_h=0.52)
    body(s, ["52 ô này là chỗ duy nhất trong cả dự án mà một dòng danh mục còn thiếu có thể còn trốn, vì 50 "
             "ô bỏ sót còn lại nằm ở các bộ gen chẳng mang gì cả.",
             "Chúng rải trên mười hai thuốc, đông nhất là streptomycin với 29 phần trăm, nằm ở 37 bộ gen, và "
             "16 ô thuộc các bộ gen đã có tên trong danh sách gửi phòng thí nghiệm."], top=3.7, height=2.6)


def bi_eight(prs):
    s = blank(prs, "Bảy trên tám ô là luật đang đúng")
    table(s, [
        ["Bộ gen", "Thuốc", "Allele cùng nhóm", "Luật có sai không"],
        ["590.14845 và hai bộ nữa", "ceftriaxone", "blaTEM 1", "không, phổ hẹp"],
        ["192955.369", "ceftriaxone, cefoxitin", "blaTEM 1", "không, cùng lý do"],
        ["590.14940", "gentamicin", "aph(3') Ia", "không, enzyme kanamycin"],
        ["192955.369", "kanamycin", "aac(3) Id, aadA7", "không, cả hai không tác động"],
        ["590.16884", "kanamycin", "aac(6') Ib4", "có thể có"],
    ], top=1.45, first_col=3.6, row_h=0.52)
    body(s, ["Ứng viên duy nhất là allele mà chính hồ sơ của nó tự mâu thuẫn: trong ba tệp AMRFinderPlus có "
             "trên máy, hai tệp xếp aac(6') Ib vào GENTAMICIN và một tệp vào AMIKACIN KANAMYCIN TOBRAMYCIN, "
             "và đợt AV lấy giá trị nhiều hơn.",
             "Nên trên 23.540 ô có nhãn, số ô mà một dòng danh mục mới còn chữa được là một, và nó phụ thuộc "
             "vào một chỗ không nhất quán trong chính bảng của NCBI. Phần việc danh mục đã xong."],
         top=5.2, height=1.95)


def bj_assembly(prs):
    s = blank(prs, "Lắp ráp kém không phải lời giải thích")
    table(s, [
        ["Trong 984 bộ gen không mang allele nào", "Có nhãn kháng", "Không có"],
        ["mdsA hoặc mdsB bị gọi PARTIAL", "0 trên 28", "10 trên 956"],
        ["Thiếu hẳn mdsA hoặc mdsB", "1 trên 28", "2 trên 956"],
    ], top=1.5, first_col=6.2, row_h=0.52)
    body(s, ["Mọi Salmonella đều mang hai bơm đẩy mdsA và mdsB, nên cách chúng được gọi đo chất lượng lắp "
             "ráp mà không cần nhắc tới chuyện kháng. Các bộ gen trống gene mà kháng không phải là bản lắp "
             "ráp tệ hơn: không bộ nào trong 28 bộ có lời gọi partial cho hai bơm ấy, p là 1,00 và 0,083.",
             "Trong các bộ gen có mang allele, có lời gọi partial cũng không làm tăng bỏ sót: 0,0192 so với "
             "0,0254, tỉ số chênh 0,75, p 0,68. Em đoán ngược lại và em sai theo chiều làm lập luận sạch hơn."],
         top=3.8, height=2.8)


def bj_version(prs):
    s = blank(prs, "Hai phiên bản chú giải trong một bảng")
    table(s, [
        ["Phiên bản AMRFinderPlus", "Bộ gen", "Có ô sai", "Tỉ lệ"],
        ["4.2.5", "2.246", "144", "0,0641"],
        ["4.2.7", "272", "29", "0,1066"],
    ], top=1.5, first_col=5.6, row_h=0.52)
    body(s, ["Fisher p là 0,015, và cơ sở dữ liệu tham chiếu mới gọi nhiều hơn 0,892 allele mỗi bộ gen, "
             "2,968 so với 2,076, với p dưới 0,00001. Tìm thấy nhiều gene hơn nghĩa là báo nhầm nhiều hơn, "
             "đúng như bảng cho thấy.",
             "Phiên bản đi theo lô nộp dữ liệu, nên đây có thể là khác biệt theo lô chứ không theo phần mềm. "
             "Dù là gì thì dự án đang báo số từ một bảng trộn hai lần chú giải, và nên làm cho đồng nhất "
             "trước khi công bố."], top=3.8, height=2.8)


def bh_censored(prs):
    s = blank(prs, "MIC công khai của NARMS bị chặn trên")
    table(s, [
        ["Thuốc", "Các giá trị MIC từng ghi", "Giá trị ở ô kháng", "Ngưỡng"],
        ["ampicillin", "1, 2, 4, 32", "chỉ 32", "32"],
        ["amoxicillin với clavulanate", "1 tới 32", "chỉ 32", "32"],
        ["chloramphenicol", "2 tới 32", "chỉ 32", "32"],
        ["sulfisoxazole", "16 tới 256", "chỉ 256", "512"],
        ["cefoxitin", "1 tới 32", "chỉ 32", "32"],
        ["ceftriaxone", "0,25 tới 64", "4, 8, 16, 32, 64", "4"],
        ["tetracycline", "4 tới 32", "16, 32", "16"],
    ], top=1.45, first_col=4.6, row_h=0.47)
    body(s, ["Deck 69 hứa chốt trước bản theo từng thuốc của phép đo đêm qua. Em đã chốt, và năm trong bảy "
             "thuốc nội bộ hóa ra chỉ có đúng một bậc kháng, vì bảng công khai ghi đỉnh dải đo mà không giữ "
             "dấu lớn hơn. Câu hỏi không hỏi được ở đó.",
             "Sulfisoxazole đáng một dòng riêng: ô kháng ghi 256 trong khi ngưỡng là 512, nên cột ấy không so "
             "với ngưỡng được."], top=5.5, height=1.8)


def bh_result(prs):
    s = blank(prs, "Nơi hỏi được thì câu trả lời rất lớn")
    table(s, [
        ["Ô kháng có MIC đo được", "Ở bậc kháng thấp nhất của thuốc", "Bậc cao hơn", "Tỉ số"],
        ["Streptomycin, thuốc mới duy nhất phân giải hai bậc", "15 trên 33, tức 0,4545", "10 trên 414, tức 0,0242", "18,8"],
        ["Gộp nội bộ và thuốc mới", "", "", "1,84"],
        ["Cohort ngoài, ba thuốc phân giải được (đối chiếu)", "2 trên 19, tức 0,1053", "19 trên 863, tức 0,0220", "4,78"],
    ], top=1.5, first_col=5.6, row_h=0.56)
    body(s, ["Gần một nửa số chủng kháng streptomycin ở bậc thấp nhất bị luật bỏ sót, so với hai phần trăm ở "
             "các bậc cao hơn. Dự đoán chốt trước đạt ở đó và đạt ở con số gộp, và trượt ở nội bộ vì lý do "
             "slide trước.",
             "Con số đối chiếu khác với 2,50 mà đợt BF báo hậu nghiệm, vì hai định nghĩa xử lý dấu lớn hơn "
             "khác nhau. Con số đêm nay là con số đã chốt trước."], top=4.4, height=2.5)


def tally(prs):
    s = blank(prs, "Mười một đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BH, khoảng cách tới ngưỡng, đã chốt trước", "6", "BH1, BH4, BH5, BH6", "không"],
        ["BI, 52 ô bỏ sót là gì", "6", "BI6", "không"],
        ["BJ, lắp ráp và phiên bản chú giải", "6", "BJ1, BJ4", "không"],
        ["Mười một đêm, mọi đợt", "204", "58", "30"],
        ["Chỉ tính phép thử thật", "174", "56", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Bảy sai trên mười tám. Bốn trong số đó là BH, và cả bốn trượt vì một lý do: một bảng công khai "
             "ghi đỉnh dải thay cho giá trị. Điều ấy đáng giá hơn chính dự đoán.",
             "BJ1 và BJ4 là hai lần trượt có ích: lắp ráp vụn không gây gì, còn phiên bản chú giải thì gây "
             "một thứ mà em đã đinh ninh là không."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đóng lại đêm nay"], bold=True, spacing=0)
    body(s, ["Danh mục. Còn đúng một dòng tùy chọn, aac(6') Ib cho kanamycin, và nó dựa trên một chỗ không "
             "nhất quán trong chính bảng của NCBI. Lắp ráp kém đã bị loại cho nhóm bộ gen trống gene."],
         top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Chú giải lại toàn bộ bằng một phiên bản AMRFinderPlus trước khi công bố: bảng hiện trộn 4.2.5 "
             "với 4.2.7, và cơ sở dữ liệu mới gọi thêm gần một allele mỗi bộ gen."], top=3.65, height=1.2,
         spacing=8)
    text(s, 0.72, 4.9, 11.9, 0.5, ["Phải nói kèm mọi tỉ lệ bỏ sót"], bold=True, spacing=0)
    body(s, ["Cột MIC công khai của NARMS bị chặn ở đỉnh dải đo với năm trong bảy thuốc, nên không tính được "
             "khoảng cách tới ngưỡng ở đó, và ô kháng của sulfisoxazole ghi thấp hơn chính ngưỡng của nó."],
         top=5.35, height=1.7, spacing=8)


def dinh_chinh_16(prs):
    """Them dem thu muoi sau (08/12/2026): chenh allele giua hai phien ban la thanh phan serovar, xem deck 75."""
    s = blank(prs, "Đính chính, thêm vào đêm thứ mười sáu")
    body(s, ["Slide 6 và 10 đọc hai phiên bản chú giải thành cơ sở dữ liệu mới tìm thấy nhiều gene hơn, thêm 0,892 allele "
             "mỗi bộ gen. Trong cùng serovar chênh chỉ còn 0,198. 272 bộ gen chú giải bằng 4.2.7 phần lớn là Kentucky và "
             "Heidelberg, hai serovar mang nhiều allele, và chỉ ba allele có riêng ở bản mới, mỗi allele một bộ gen.",
             "Chỗ chênh về ô sai thì vẫn còn sau phân tầng, tỉ số chênh 1,715, và đó là báo nhầm, 36 trên 42 ô sai. Nên "
             "nhãn phiên bản đánh dấu một lô mà kiểu hình trái với gene, phần lớn là streptomycin với aadA1. Chú giải lại "
             "vẫn nên làm cho sạch, nhưng gần như chắc không xóa được chỗ chênh. Các slide khác vẫn đứng; chi tiết ở "
             "deck 75."], top=1.5, height=5.0)


ORDER = [title, dinh_chinh_16, bi_table, bi_eight, bj_assembly, bj_version, bh_censored, bh_result, tally, conclusion]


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
