"""Deck 113, tieng Viet: y tuong ma hoa SNP bang ESM 2 cua thay, dot GZ va HA (13 va 14/12/2026)."""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/113_esm_per_snp_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.2, 11.9, 1.5, ["Ý tưởng mã hoá SNP bằng ESM 2 chạy được,",
                                   "nhưng dữ liệu này không kiểm được nó"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.3, [
        "Em cài đủ cả năm cách đọc thầy mô tả, gồm cả nhánh lân cận ba chiều lấy từ AlphaFold, rồi chấm bằng phép kiểm chéo lồng nhau. "
        "Trên bài toán này nó không hơn một luật đếm chỉ có một biến, và chỗ chặn không phải mô hình mà là dữ liệu.",
        "Hai lý do đo được: kháng quinolone ở đây chỉ có sáu thay thế riêng biệt và chúng dính chặt vào dòng, còn beta lactamase thì cả "
        "hai cohort chỉ có mười chín allele. Dọc đường có hai phát hiện về dữ liệu đứng độc lập với phần mô hình.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["13 và 14/12/2026, đợt GZ và HA"])


def built(prs):
    s = blank(prs, "Em cài đúng năm cách đọc thầy mô tả")
    table(s, [
        ["Cách đọc", "Nội dung"],
        ["V1", "Alpha nhân trung bình residue không đột biến, cộng phần còn lại nhân trung bình residue đột biến"],
        ["V2", "Mỗi SNP: alpha nhân tổng có trọng số attention, cộng phần còn lại nhân vector tại residue đột biến"],
        ["V3", "Trung bình trên cửa sổ N residue quanh SNP, N chạy 4, 6, 8, 12, 16"],
        ["V4", "N residue có điểm attention cao nhất với vị trí đột biến"],
        ["V5", "N residue gần nhất trong không gian ba chiều, lấy từ AlphaFold"],
    ], top=1.4, first_col=1.5, row_h=0.52)
    body(s, ["Chủng gốc là LT2, tương đương tệp 272620 của nhánh Klebsiella. Protein đột biến dựng bằng cách thay từng SNP vào protein gốc nên "
             "dài đúng bằng protein gốc, rồi đưa qua ESM 2 bản esm2_t6_8M_UR50D, đúng 320 chiều như thầy nêu. Cấu trúc AlphaFold của GyrA và "
             "ParC có pLDDT 87,2 và 93,2.",
             "Mốc so sánh: luật đếm số đột biến, mã one hot của hồ sơ thay thế, điểm BLOSUM62 của chính phép thay thế, và hiệu các tính chất "
             "lý hoá. Thêm sàn hằng số, tức chỉ đoán trung bình tập huấn luyện."], top=4.75, height=2.1)


def why(prs):
    s = blank(prs, "Chỗ chặn là số thay thế, không phải mô hình")
    table(s, [
        ["Hồ sơ thay thế", "Số bộ gen", "Serovar chính", "Phần serovar chính"],
        ["D87Y", "101", "Infantis", "0,79"],
        ["S83F cộng D87N cộng S80I", "34", "Kentucky", "1,00"],
        ["S83Y", "27", "Infantis", "1,00"],
        ["D87N", "22", "Enteritidis", "0,95"],
        ["S83F cộng D87Y cộng S80I", "22", "Kentucky", "1,00"],
        ["S83F cộng D87G cộng S80I", "22", "Kentucky", "1,00"],
    ], top=1.35, first_col=4.4, row_h=0.45)
    body(s, ["Cả cohort chỉ có sáu thay thế riêng biệt ở vị trí QRDR, và liên hệ giữa hồ sơ thay thế với serovar đạt Cramér V 0,637. Ba hồ sơ ba "
             "đột biến đều là Kentucky trăm phần trăm, S83Y đều là Infantis trăm phần trăm.",
             "Và dưới cách dựng của thầy, protein đột biến là hàm tất định của hồ sơ thay thế, nên hai bộ gen cùng hồ sơ có vector giống hệt "
             "nhau. Nghĩa là trong phân phối đã thấy, ESM 2 không thể mang nhiều thông tin hơn mã one hot, dù mô hình lớn đến đâu."], top=4.6, height=2.3)


def clone(prs):
    s = blank(prs, "Tương phản em định dùng hoá ra là hai dòng vô tính")
    table(s, [
        ["Trong serovar Infantis", "Giá trị"],
        ["Bộ gen mang D87Y, có hồ sơ k mer", "70"],
        ["Bộ gen mang S83Y, có hồ sơ k mer", "23"],
        ["Khoảng cách k mer trung vị trong cùng nhóm", "0,00145"],
        ["Khoảng cách k mer trung vị giữa hai nhóm", "0,00314"],
        ["Tỉ số giữa trên trong", "2,18"],
        ["Hoán vị nhãn hai nghìn lần", "p bằng 0,0005"],
    ], top=1.4, first_col=7.4, row_h=0.47)
    body(s, ["Em định dùng Infantis làm tương phản giữ nguyên dòng, vì nó có hai thay thế khác nhau ở cùng một serovar. Hồ sơ k mer nhiễm sắc thể "
             "cho thấy hai nhóm ấy là hai dòng vô tính riêng, nên chênh lệch MIC giữa chúng không được quy cho thay thế.",
             "Đây đúng điều sổ phương pháp của dự án đã ghi sau đêm sáu mươi tư: trước khi nói một nhóm đặc biệt, phải hỏi nó có phải chỉ là một "
             "dòng hay không."], top=4.9, height=2.0)


def mic(prs):
    s = blank(prs, "MIC đo thật hỏng ở hai đầu ngược nhau")
    table(s, [
        ["Thuốc", "Bộ gen có MIC đo thật", "Trong đó mang đột biến QRDR", "Vấn đề của thang đo"],
        ["Ciprofloxacin", "1.718", "16", "Cao nhất chỉ 1,0 mg trên lít, 1.340 bộ bị chặn dưới"],
        ["Nalidixic acid", "1.724", "22", "16 trên 22 bộ đột biến bị chặn trên, ghi lớn hơn 32"],
    ], top=1.4, first_col=2.7, row_h=0.5)
    body(s, ["Ciprofloxacin có phân giải nhưng gần như không đo trên bộ gen đột biến. Nalidixic có đo trên bộ gen đột biến nhưng chúng đụng trần "
             "panel, D87Y chín trên mười bị chặn và S83F bảy trên bảy bị chặn.",
             "Panel CMV của NARMS được thiết kế để gọi lớp theo ngưỡng lâm sàng, không phải để đo một đột biến nâng MIC lên bao nhiêu lần. Nên "
             "câu hỏi thầy đặt ra không trả lời được trên cohort này, và đó là chuyện thiết kế phép đo chứ không phải chuyện mô hình."], top=4.1, height=2.5)


def trap(prs):
    s = blank(prs, "Phát hiện một: bảng MIC trộn số đo thật với dự đoán của một mô hình")
    table(s, [
        ["Loại dòng trong bảng genome_amr của BV BRC", "Số dòng ciprofloxacin", "Kiểu viết giá trị"],
        ["Laboratory Method, tức đo thật", "2.738", "Có dấu kiểm duyệt, ví dụ nhỏ hơn hoặc bằng 0,015"],
        ["Computational Method, tức MIC XGBoost Model", "5.330", "Phân số nhị phân chính xác, ví dụ 0,015625"],
    ], top=1.4, first_col=6.4, row_h=0.5)
    body(s, ["Tệp cache của dự án không có cột evidence, nên lần chạy đầu của em lấy trung vị cả hai loại làm đích và phải rút năm dự đoán đã "
             "chốt trước. Xác nhận trên giao diện sống, tám mươi dòng không có phương pháp đều là dự đoán và năm mươi mốt dòng có đều là đo "
             "thật, tách hoàn hảo.",
             "Mô hình ấy khớp phòng thí nghiệm 62,3 phần trăm, lệch đúng một bậc ở 638 bộ gen và lệch tám bậc ở một bộ. Đường ống nhãn của "
             "chính dự án thì lọc đúng, nên các đợt trước không bị ảnh hưởng."], top=4.1, height=2.5)


def anchor(prs):
    s = blank(prs, "Phát hiện hai: bộ trích QRDR cũ mất vị trí thứ hai, sạch tuyệt đối")
    table(s, [
        ["Phép đếm trên bảng cũ", "Kết quả"],
        ["Bộ gen đột biến gyrA 83 mà mất gyrA 87", "119 trên 119"],
        ["Bộ gen đột biến parC 80 mà mất parC 84", "73 trên 73"],
        ["Bộ gen mang hai đột biến gyrA, gọi lại cả chiều dài protein", "80"],
        ["Bảng n_qd của đợt AS in cho nhóm từ hai đột biến", "0"],
    ], top=1.45, first_col=7.6, row_h=0.5)
    body(s, ["Bộ trích cũ đọc residue bằng cách tìm chuỗi tám residue ngay trước vị trí cần đọc, mà cửa sổ neo của vị trí 87 lại chứa vị trí 83. "
             "Nên hễ 83 đột biến là mất luôn 87, không một ngoại lệ.",
             "Hệ quả: mọi phân tích dùng số đột biến QRDR đều đếm thiếu ở đúng nhóm kháng mạnh nhất, tức Kentucky mang S83F cùng S80I. Em đã "
             "thêm khối đính chính vào đầu mục đợt AS, giữ nguyên số cũ bên dưới."], top=4.7, height=2.2)


def curse(prs):
    s = blank(prs, "Một chỗ em suýt báo sai, và phép kiểm chéo lồng nhau cứu")
    table(s, [
        ["Cách chấm", "ESM 2 tốt nhất", "Đọc ra sao"],
        ["Ridge để nguyên alpha bằng một", "Thua cả ba mốc", "Phạt ESM 2 vì 320 chiều trên ít bộ gen"],
        ["Quét alpha rồi lấy bản tốt nhất", "1,626, thắng mọi mốc", "Chọn siêu tham số trên chính tập đánh giá"],
        ["Kiểm chéo lồng nhau", "1,942, thua luật đếm 1,856", "Phần thắng kia là ảo"],
    ], top=1.4, first_col=5.2, row_h=0.5)
    body(s, ["Em đã định báo thầy con số 1,626. Nhưng chọn siêu tham số trên chính tập đánh giá là cái bẫy đã làm dự án mất một kết luận ở thí "
             "nghiệm lọc đồ thị đêm mười lăm, nên em chạy lại với siêu tham số chọn bên trong từng fold huấn luyện.",
             "Và chỗ ESM 2 thắng ở phép bỏ một serovar thì truy về dấu vân tay của dòng: gyrA A873V có ở 231 bộ Kentucky và gần như không ở đâu "
             "khác, mà chính tiêu chí ba chiều của thầy nói nó cách túi gắn thuốc 109 angstrom."], top=4.1, height=2.5)


def next_(prs):
    s = blank(prs, "Phần đứng được, và điều kiện để kiểm ý tưởng")
    body(s, [
        "Ba kết quả đứng độc lập với phần đã rút, vì không dính tới MIC. Lỗi neo của bộ trích QRDR cũ, thu hồi 80 bộ gen mang hai đột biến. "
        "Chuyện 99,9 phần trăm trong 9.625 thay thế ngoài QRDR nằm cách túi gắn thuốc từ 15 angstrom, trung vị 59, nên chúng là chứng kiến. Và "
        "hai dòng vô tính Infantis.",
        "Beta lactamase cũng đã đếm và cũng không chạy được: cả hai cohort chỉ có 19 allele beta lactamase riêng biệt, blaTEM 1 chiếm 384 trên "
        "403, trong khi cơ sở dữ liệu tham chiếu có 234 allele blaTEM.",
        "Muốn kiểm ý tưởng thì phải đổi bộ dữ liệu chứ không phải đổi mô hình: cần một bộ có MIC đo thật chưa bị kiểm duyệt, trên hàng chục "
        "thay thế riêng biệt của cùng một protein. Và nên biết trước rằng nhánh attention không mới, vì ESM 2 đã có sẵn hàm predict_contacts "
        "dựng trên chính attention, theo Rao và cộng sự năm 2021.",
    ], top=1.45, height=5.1)


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    for f in (title, built, why, clone, mic, trap, anchor, curse, next_):
        f(prs)
    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("da ghi", OUT, "|", len(prs.slides.__iter__.__self__._sldIdLst), "slide")


if __name__ == "__main__":
    build()
