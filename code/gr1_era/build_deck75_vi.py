"""Deck 75, tieng Viet: dem thu muoi sau, cac dot BW, BX, BY (08/12/2026).

Cung so lieu va cung thu tu slide voi build_deck75_en.py.

  python code/gr1_era/build_deck75_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT / "code/gr1_era"))
import dinh_chinh_20_vi as _DC20  # noqa: E402
OUT = ROOT / "slides/75_lineage_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["GCN của bài báo học ít hơn",
                                    "một bảng tra dòng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Đồ thị của nó không chứa gene kháng thu nhận nào, nút của nó không có định danh, và năm con số tóm tắt mỗi "
        "đồ thị đã gần bằng nó. Chỉ cần biết bộ gen thuộc dòng nào là đã hơn nó ở mọi thuốc.",
        "Cũng đêm nay: chỗ lệch giữa hai phiên bản chú giải hóa ra là một lô, và một mô hình được đặt cạnh luật tự "
        "báo động khi nó mục đi.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["08/12/2026, đêm thứ mười sáu"])


def bw_fact(prs):
    s = blank(prs, "Đồ thị GCN không có gene kháng thu nhận nào")
    table(s, [
        ["Cột accessory đứng sau các đồ thị", "Số lượng"],
        ["Mọi cột", "18.125"],
        ["Ánh xạ được sang protein tham chiếu, nên thành nút", "812, tức 810 protein"],
        ["Mang tên gene kháng", "35"],
        ["Trong số ấy là nút: aphA, aadA, aac(6'), mỗi cột có ở từ 1.154 trên 1.167 bộ gen", "3"],
        ["Gene thu nhận trong các nút: tet(A), sul1, sul2, floR, aadA1, blaTEM và các gene khác", "không"],
    ], top=1.5, first_col=9.4, row_h=0.5)
    body(s, ["Đồ thị chỉ giữ protein có trong bộ protein tham chiếu Typhimurium, nên gene kháng trên plasmid không bao "
             "giờ vào được, các cột đánh dấu của đêm qua cũng vậy. Và mỗi nút mang ba con số, bậc, điểm STRING trung "
             "bình và độ dài protein, không có gì cho biết đó là protein nào.",
             "Đây là phép tra trên các tệp vốn đã nằm trên đĩa, không phải một dự đoán."], top=4.7, height=2.2)


def bw_table(prs):
    s = blank(prs, "Năm con số mỗi đồ thị gần bằng nó, dòng thì hơn nó")
    table(s, [
        ["Diện tích ROC, 234 bộ gen tập kiểm", "GCN", "Năm con số đồ thị", "Chỉ dòng", "Cùng nút, có tên",
         "Accessory"],
        ["Ampicillin", "0,789", "0,763", "0,909", "0,923", "0,981"],
        ["Amoxicillin clavulanate", "0,835", "0,792", "0,910", "0,880", "0,979"],
        ["Ceftriaxone", "0,669", "0,749", "0,891", "0,926", "1,000"],
        ["Chloramphenicol", "0,848", "0,837", "0,891", "0,881", "0,905"],
        ["Cefoxitin", "0,649", "0,566", "0,758", "0,819", "0,965"],
        ["Trung bình", "0,758", "0,741", "0,872", "0,886", "0,966"],
    ], top=1.45, first_col=3.6, row_h=0.48)
    body(s, ["Cùng phép chia và cùng nhãn với mô hình đã công bố. Thứ tự nó xếp ngang mức năm con số tóm tắt đồ thị cho, "
             "và kém mức chỉ biết cụm dòng của bộ gen ở mọi thuốc. Được biết nút nào là protein nào, một mô hình thưa "
             "đơn giản trên đúng các nút ấy đạt 0,886."], top=5.0, height=1.6)


def bw_meaning(prs):
    s = blank(prs, "Hai lựa chọn thiết kế đã vứt tín hiệu đi")
    body(s, ["Đầu vào bỏ mọi gene không có trong bộ protein tham chiếu, mà ở những bộ gen này đó chính là nơi tính kháng "
             "nằm. Đặc trưng nút bỏ định danh, nên mạng không phân biệt được protein này với protein khác ngoài bậc và "
             "độ dài. Thứ còn lại để học là bộ gen giống dòng nào.",
             "Đợt Q đúng khi nói F1 bằng không là chuyện ngưỡng, và đợt BV đúng khi nói cắt khéo hơn cũng không cứu được. "
             "Đêm nay nói vì sao: trước mặt nó chưa bao giờ có một cơ chế kháng nào.",
             "Với báo cáo cuối kỳ, điều này quan trọng hơn mọi chuyện ngưỡng. GCN nên được mô tả là một bộ nhận dòng trên "
             "những đồ thị không có gene kháng, không phải một mô hình học cơ chế kháng."], top=1.5, height=5.0)


def bx_table(prs):
    s = blank(prs, "Chỗ lệch phiên bản là một lô, không phải gene thêm")
    table(s, [
        ["Cohort ngoài", "AMRFinderPlus 4.2.5", "4.2.7"],
        ["Bộ gen", "2.246", "272"],
        ["Tỉ phần có ô sai", "0,0641", "0,1066"],
        ["Tỉ số chênh, thô và trong cùng serovar", "", "1,742 và 1,715"],
        ["Báo nhầm trong các ô sai", "0,598", "0,857"],
        ["Allele thêm mỗi bộ gen, thô và trong cùng serovar", "", "0,887 và 0,198"],
    ], top=1.5, first_col=6.0, row_h=0.5)
    body(s, ["Trong cùng serovar, bản mới chỉ gọi thêm 0,2 allele mỗi bộ gen, và chỉ ba allele có riêng ở bản ấy, mỗi "
             "allele một bộ gen. Vậy mà chỗ chênh vẫn còn sau phân tầng và đó là báo nhầm: 36 ô trên 24 bộ gen, 13 ô "
             "là streptomycin, phần lớn do aadA1.",
             "Nên nhãn phiên bản đánh dấu một lô mà kiểu hình trái với gene. Cách đọc của đợt BJ, rằng cơ sở dữ liệu mới "
             "tìm thấy nhiều gene hơn, được đính chính, và deck 70 có slide đính chính."], top=4.7, height=2.3)


def by_table(prs):
    s = blank(prs, "Bất đồng với luật là một chuông báo không cần nhãn")
    table(s, [
        ["L1, bất đồng giữa mô hình và luật", "Thời kỳ huấn luyện, CV", "Thời kỳ triển khai", "Tỉ số"],
        ["Accessory, chiều xuôi thời gian", "0,0144", "0,0234", "1,63"],
        ["Accessory, chiều ngược thời gian", "0,0145", "0,0096", "0,66"],
        ["Cộng 30 họ gene, chiều xuôi", "0,0035", "0,0036", "1,03"],
    ], top=1.5, first_col=5.0, row_h=0.55)
    body(s, ["Một nơi triển khai không bao giờ có kiểu hình của năm nay, nhưng luôn chạy được bảng tra trên cùng bộ gen. "
             "Tỉ lệ bất đồng tăng 63 phần trăm đúng ở chỗ mô hình mục, và đứng yên hoặc giảm ở chỗ nó không mục.",
             "Qua các thuốc, mức tăng của nó theo sát mức phạt chiều xuôi của từng thuốc, Spearman 0,81 trên bảy điểm. "
             "Nếu có ngày một mô hình học được chạy cạnh luật, đây là con số cần theo dõi."], top=4.0, height=2.6)


def tally(prs):
    s = blank(prs, "Mười hai dự đoán, hai cái sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai", "Không phải phép thử"],
        ["BW, thứ tự của GCN đến từ đâu", "4", "không", "không"],
        ["BX, chỗ lệch phiên bản chú giải", "4", "BX3, BX4", "không"],
        ["BY, chuông báo không cần nhãn", "4", "không", "không"],
        ["Mười sáu đêm, mọi đợt", "282", "77", "43"],
        ["Chỉ tính phép thử thật", "239", "73", ""],
    ], top=1.5, first_col=5.6, row_h=0.5)
    body(s, ["Hai cái sai là sai thật: em nửa tin chỗ lệch là gene thêm, và nó là một lô. Lời cảnh báo về độ tin vẫn đứng: "
             "mọi dự đoán em cho từ 55 tới 85 phần trăm đều đạt, bảy trên bảy. Hai đêm gộp lại, 25 dự đoán và 2 sai, "
             "trong khi kỳ vọng chừng 9."], top=4.85, height=2.2)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Đính chính đêm nay"], bold=True, spacing=0)
    body(s, ["Cách đọc của đợt BJ rằng bản chú giải mới tìm thấy nhiều gene hơn: trong cùng serovar chỉ thêm 0,2, và chỗ "
             "chênh là một lô. Deck 70 nay có slide đính chính."], top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["GCN của bài báo không thấy gene kháng thu nhận nào và xếp hạng kém một bảng tra dòng. Một mô hình được đặt "
             "cạnh luật tự báo động khi nó mục."], top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["Mô tả GCN là một bộ nhận dòng trên những đồ thị không có gene kháng, không phải một mô hình học cơ chế "
             "kháng."], top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["24 bộ gen của lô 4.2.7 có báo nhầm, hỏi cùng lúc với các câu cho phòng giữ chủng."],
         top=6.55, height=0.5, spacing=8)


def dinh_chinh_17(prs):
    """Them dem thu muoi bay (08/12/2026): GCN la cua GR1, khong phai cua bai bao."""
    s = blank(prs, "Đính chính, thêm vào đêm thứ mười bảy")
    body(s, ["Slide 1 và 9 gọi mô hình là GCN của bài báo. Đó là GCN của GR1, kiến trúc của đồ án GR1 chuyển sang dữ liệu "
             "Salmonella của bài báo, và điều đó đổi cách đọc slide 3 và 5.",
             "Đồ thị không có gene kháng thu nhận nào vì với dữ liệu này, bước lọc protein kháng thuốc và độc lực mà GR1 "
             "làm cho Klebsiella không lặp lại được, và bộ protein tham chiếu đứng sau đồ thị không chứa gene plasmid. Đó "
             "là hệ quả của việc chuyển dữ liệu, không phải của thiết kế GR1. Nút không có định danh mới là thiết kế "
             "của GR1.",
             "Mọi con số vẫn đứng. Bản Klebsiella chưa được kiểm ở đây, nên báo cáo phải nói rõ phát hiện nào thuộc về "
             "phần nào."], top=1.5, height=5.2)


def dinh_chinh_20(prs):
    """Them dem thu hai muoi (08/12/2026): GCN da cong bo co dau ra sup."""
    _DC20.slide(prs, blank, body, "75")


ORDER = [title, dinh_chinh_17, bw_fact, bw_table, bw_meaning, bx_table, by_table, tally, conclusion, dinh_chinh_20]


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
