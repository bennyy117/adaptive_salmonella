"""Deck 71, tieng Viet: dem thu muoi hai, cac dot BK, BL, BM (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck71_en.py.

  python code/gr1_era/build_deck71_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/71_blind_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Mọi mô hình của dự án đều mù",
                                    "với beta lactamase"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Ma trận đặc trưng có đúng một cột beta lactamase trong mười tám nghìn cột, chỉ một bộ gen mang "
        "nó, và phép lọc tần suất loại nó đi. Với bốn trên bảy thuốc, mô hình không có gì để nhìn.",
        "Mức phạt thời kỳ tách gọn theo đúng ranh giới ấy, và sau bốn giả thuyết chết thì đây là lời "
        "giải thích cơ chế đầu tiên dự án có.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười hai"])


def bk_select(prs):
    s = blank(prs, "Mô hình thưa thật ra chọn gì")
    table(s, [
        ["Thuốc", "Cột khác 0", "Cột cơ chế được chọn", "Hệ số lớn nhất"],
        ["ampicillin", "139", "không cột nào", "CKP39 24515"],
        ["amoxicillin với clavulanate", "85", "không cột nào", "FKE51 24750"],
        ["ceftriaxone", "73", "không cột nào", "merT"],
        ["cefoxitin", "60", "không cột nào", "FKE51 24750"],
        ["chloramphenicol", "77", "floR", "merT"],
        ["sulfisoxazole", "120", "sul2, sul1", "CFE76 24815"],
        ["tetracycline", "168", "tet(A), tet(G), tet(B)", "tet(B)"],
    ], top=1.45, first_col=4.4, row_h=0.47)
    body(s, ["Em đoán rằng mô hình thưa, dùng chừng 78 cột thay vì hai nghìn, sẽ tìm lại chính danh mục. "
             "Nó tìm lại ở ba thuốc và không tìm được gì ở bốn thuốc còn lại, nên dự đoán trượt.",
             "merT và merA là gene kháng thủy ngân. Chúng không phải cơ chế của bất kỳ kháng sinh nào ở "
             "đây; chúng là dấu của plasmid."], top=5.45, height=1.8)


def bk_blind(prs):
    s = blank(prs, "Một cột beta lactamase trong 18.125")
    table(s, [
        ["Ma trận accessory", "Giá trị"],
        ["Tổng số cột", "18.125"],
        ["Cột có chữ bla trong tên", "1, là blaTEM"],
        ["Số bộ gen mang cột ấy", "1 trên 1.167"],
        ["Có nằm trong 4.073 cột đã lọc không", "không, phép lọc tần suất loại nó"],
    ], top=1.5, first_col=6.6, row_h=0.52)
    body(s, ["Không có blaCMY, không blaCARB, không blaHERA, không blaFOX. Mọi mô hình dự án từng huấn "
             "luyện, từ đợt P tới nay, đều phải đoán kháng beta lactam mà không được cho xem một beta "
             "lactamase nào.",
             "Đó không phải một lựa chọn đặc trưng tinh tế. Đó là khác biệt giữa đọc cơ chế và đoán theo "
             "những thứ đi cùng gene."], top=4.4, height=2.5)


def bk_penalty(prs):
    s = blank(prs, "Mức phạt thời kỳ tách theo đúng ranh giới ấy")
    table(s, [
        ["Thuốc", "Cột cơ chế có trong ma trận", "Mức phạt thời kỳ, L2 ở 0,5"],
        ["sulfisoxazole", "2", "0,0700"],
        ["chloramphenicol", "1", "0,0816"],
        ["tetracycline", "3", "0,1183"],
        ["ampicillin", "0", "0,1340"],
        ["cefoxitin", "0", "0,2857"],
        ["amoxicillin với clavulanate", "0", "0,2963"],
        ["ceftriaxone", "0", "0,3077"],
    ], top=1.45, first_col=5.0, row_h=0.47)
    body(s, ["Thuốc có cột cơ chế phạt trung bình 0,0900. Thuốc không có phạt trung bình 0,2559. Hai nhóm "
             "không chồng lên nhau.",
             "Xương sống plasmid đổi giữa hai thời kỳ còn cơ chế thì không, nên một mô hình buộc phải mượn "
             "plasmid làm đại diện sẽ gãy khi xương sống đổi. Đây là quan sát hậu nghiệm, trên bảy thuốc, "
             "không kèm p nào. Nó cũng kiểm được trong một tối: thêm các cột beta lactamase vào rồi chạy "
             "lại, có chốt trước."], top=5.45, height=1.85)


def bl_table(prs):
    s = blank(prs, "Ở cohort ngoài, giữ lại một serovar")
    table(s, [
        ["Gộp tám vòng giữ serovar và chín thuốc", "Bỏ sót", "Báo nhầm", "Ô sai"],
        ["Danh mục máy", "0,0260", "0,0069", "157"],
        ["Danh mục sửa cộng blaFOX", "0,0264", "0,0069", "158"],
        ["Mô hình L2, C chọn trung thực", "0,0702", "0,0062", "257"],
        ["Mô hình L1, C chọn trung thực", "0,0743", "0,0063", "268"],
        ["Danh mục gốc", "0,0353", "0,0307", "501"],
    ], top=1.5, first_col=5.8, row_h=0.5)
    body(s, ["Mô hình được cho đúng thứ mà luật được cho, ba mươi cột họ gene, và C chọn bằng kiểm chéo "
             "trong bảy serovar huấn luyện. Nó thua 64 phần trăm.",
             "Em chờ nó đổi bỏ sót lấy báo nhầm. Không: nó bỏ sót gần gấp ba và báo nhầm xấp xỉ bằng. Học "
             "thì hơn một danh mục sai, chứ không hơn một danh mục đúng."], top=4.4, height=2.5)


def bl_serovar(prs):
    s = blank(prs, "Nó gãy đúng chỗ phải gãy")
    table(s, [
        ["Serovar giữ lại", "Danh mục máy", "Mô hình L1", "Mô hình L2"],
        ["Heidelberg", "16", "87", "73"],
        ["Infantis", "28", "60", "59"],
        ["Enteritidis", "32", "34", "36"],
        ["Saintpaul", "24", "26", "26"],
        ["Anatum", "30", "27", "28"],
        ["Kentucky", "5", "5", "7"],
    ], top=1.45, first_col=5.0, row_h=0.5)
    body(s, ["Anatum là serovar duy nhất mô hình thắng, hơn ba ô, và em lại đoán nó sẽ là chỗ mô hình tệ "
             "nhất. Heidelberg và Infantis là chỗ nó sụp: bảy serovar huấn luyện không dạy nó cơ chế của "
             "hai serovar ấy.",
             "Danh mục thì không quan tâm serovar nào đứng ngoài. Nó đọc gene."], top=4.9, height=2.2)


def bm_table(prs):
    s = blank(prs, "Mô hình không thêm gì lên trên luật")
    table(s, [
        ["Ô sai, gộp bảy thuốc", "Thời kỳ cũ", "Thời kỳ mới"],
        ["Luật một mình", "34", "15"],
        ["Luật cộng mô hình, cộng điểm", "34", "25"],
        ["Luật cộng mô hình, chỉ được lật ô luật nói nhạy", "38", "23"],
        ["Luật cộng mô hình, chia ngẫu nhiên", "36", "19"],
    ], top=1.5, first_col=6.4, row_h=0.52)
    body(s, ["Đợt AF đã hỏi câu này một lần với L2 và được cùng câu trả lời. Đêm nay hỏi lại với mô hình "
             "thưa ở C chọn trung thực, và với ba cách gộp. Cách cộng điểm cho đúng số ô sai của luật ở "
             "thời kỳ cũ, và tệ hơn ở thời kỳ mới.",
             "Khi đưa chính dự đoán của luật vào làm một cột, cột ấy nhận hệ số dương lớn nhất ở bảy trên "
             "bảy thuốc, độ lớn 7,7 tới 9,5 trong khi cột accessory lớn nhất chỉ tới 1,4. Mô hình, khi được "
             "cho luật, dùng luật."], top=4.5, height=2.4)


def tally(prs):
    s = blank(prs, "Mười hai đêm dự đoán")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BK, mô hình thưa chọn gì", "6", "BK1, BK2, BK4, BK6", "không"],
        ["BL, cohort ngoài, giữ lại serovar", "6", "BL2, BL5", "không"],
        ["BM, mô hình có thêm được gì không", "6", "BM5", "không"],
        ["Mười hai đêm, mọi đợt", "222", "65", "30"],
        ["Chỉ tính phép thử thật", "192", "63", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Bảy sai trên mười tám. BK là bài học của đêm: em đoán mô hình thưa sẽ tìm lại danh mục, nó "
             "không, và việc đi tìm lý do đã cho ra phát hiện tốt nhất của mười hai đêm.",
             "Một dự đoán sai mà đẩy mình đi nhìn lại ma trận đặc trưng đáng giá hơn một dự đoán đúng mà "
             "không đẩy mình đi đâu cả."], top=4.6, height=2.6)


def conclusion(prs):
    s = blank(prs, "Bản bàn giao đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Phát hiện cần hành động"], bold=True, spacing=0)
    body(s, ["Ma trận accessory không có cột beta lactamase. Thêm chúng vào rồi chạy lại phép so thời kỳ, "
             "có chốt trước. Chừng nào chưa làm thì mọi câu về lý do mô hình gãy qua thời kỳ đều là tạm."],
         top=1.75, height=1.3, spacing=8)
    text(s, 0.72, 3.2, 11.9, 0.5, ["Mạnh thêm đêm nay"], bold=True, spacing=0)
    body(s, ["Luật hơn mô hình học ở cả hai cohort, và ở cohort ngoài thì hơn với một serovar giữ lại và "
             "với mô hình được cho đúng cùng đầu vào."], top=3.65, height=1.1, spacing=8)
    text(s, 0.72, 4.8, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Chú giải lại bằng một phiên bản AMRFinderPlus. Nói kèm chuyện dải đo bị chặn với mọi tỉ lệ bỏ "
             "sót. Spectinomycin vẫn không có luật. 21 bộ gen vẫn cần một cuộc gọi cho phòng thí nghiệm."],
         top=5.25, height=1.7, spacing=8)


def dinh_chinh(prs):
    s = blank(prs, "Đính chính, thêm vào đêm sau")
    body(s, ["Câu ở các slide sau, rằng việc thiếu cột beta lactamase giải thích mức phạt thời kỳ, đã "
             "được kiểm vào đêm sau bằng một thiết kế chéo và nó không đứng. Thêm tám cột beta lactamase "
             "vào ma trận accessory đổi mức phạt đúng 0,0000, cả ở bốn thuốc beta lactam lẫn ở bảy thuốc "
             "gộp lại.",
             "Chỗ em nhầm: bốn thuốc beta lactam cũng chính là bốn thuốc ít ca kháng nhất ở thời kỳ cũ, "
             "21, 26, 27 và 97 so với 49, 93 và 100. Tương quan hạng với mức phạt mạnh hơn ở số ca kháng, "
             "trừ 0,679, so với ở số cột cơ chế, trừ 0,571. Em đã đọc sai biến nào là nguyên nhân.",
             "Thứ còn đúng: ma trận accessory thật sự không có cột beta lactamase; ở không gian ít chiều, "
             "bỏ chúng đi làm mức phạt bốn thuốc ấy tăng từ 0,0000 lên 0,0409; và mô hình thưa vẫn chọn "
             "chúng với hệ số lớn. Bản thân mức phạt vẫn là tính chất của L2 trên không gian nhiều chiều, "
             "đúng như các đợt AY, BB và BG đã thấy.",
             "Các slide sau giữ nguyên chữ như đã gửi."], top=1.4, height=5.5)


ORDER = [title, dinh_chinh, bk_select, bk_blind, bk_penalty, bl_table, bl_serovar, bm_table, tally, conclusion]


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
