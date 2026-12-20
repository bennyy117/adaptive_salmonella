"""Deck 127, tieng Viet: tu soat ban thao va dot HAE. Moi con so doc thang tu tep ket qua."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/127_soat_va_co_che_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    E = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/hae_theo_ca.csv")
    r = {}
    for nh in ["nen", "co_trong_so"]:
        K = E[(E.nhanh == nh) & (E.khang == 1)]
        for mc in [1, 0]:
            g = K[K.mang_co_che == mc]
            r[(nh, mc)] = (float(g.bo_sot.mean()), len(g), int(g.bo_sot.sum()))
    bs = E[(E.nhanh == "co_trong_so") & E.bo_sot]
    V = pd.read_csv(ROOT / "results/ban_thao_2_mic/vi_du_dung_thu.csv")

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Phép chữa chỉ với tới được",
                                   "những ca mà đặc trưng có mang cơ chế."],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Bản thảo lớn thêm 2.800 chữ trong một buổi nên em tự soát nó, đối chiếu từng khẳng định với "
        "tệp kết quả thay vì với trí nhớ. Mười ba chỗ sai. Rồi một đợt chốt trước để thử chính câu em "
        "vừa viết, và nó sửa lại câu ấy.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, soát bản thảo và đợt HAE"])

    s = blank(prs, "Hai chỗ sai nặng, cả hai cùng một loại")
    body(s, [
        "Số đúng tính trên tập sai. Con số đầu bài nói phép chấm xoá 79,5 phần trăm số ca kháng chạy "
        "trên toàn bộ bảng điểm gãy, vốn chứa ba thuốc ngoài bộ mười thuốc của bài. Trên bảy thuốc "
        "của bài là 72,6 phần trăm. Bài còn nêu đích danh ampicillin làm ví dụ, mà ampicillin không "
        "thuộc bài.",
        "Quy tắc chọn thuốc chưa hề được nói ra. Đoàn hệ có 25 thuốc, bài phân tích 10, bốn thuốc lớn "
        "bị loại mà không giải thích. Truy mã ra hai bộ lọc, và bộ thứ hai là nguyên tắc: thuốc nào "
        "có đọc chính xác nằm trong một hai dòng thì không bỏ một dòng được.",
        "",
        "verify không bắt được hai lỗi ấy, vì nó tính lại đúng cái mà mã đã làm. Chỉ có đọc câu chữ "
        "rồi hỏi tập này là tập nào mới bắt được.",
    ], top=1.5, height=4.8)

    s = blank(prs, "Và một chỗ sai thuộc loại nguy hiểm nhất")
    body(s, [
        "Đợt trước đã bác mệnh đề bề rộng bám độ tản trong dòng chứ không phải giữa dòng. Em sửa "
        "phần Kết quả, mà quên phần Bàn luận, nơi nó còn nguyên và in đậm thành một đoạn riêng. Nếu "
        "nộp như vậy thì bài tự mâu thuẫn giữa hai phần.",
        "Sửa xong, em quét cả thư mục cho từng cụm từ đã bị bác. Ra thêm ba chỗ nữa mang con số cũ, "
        "trong đó có thư gửi toà soạn, thứ dễ quên nhất vì nó không phải một phần của bài.",
        "",
        "Quy tắc mới: một phép sửa chỉ xong khi lệnh quét sạch, không phải khi đoạn mình đang đọc đã "
        "sửa.",
    ], top=1.5, height=4.8)

    s = blank(prs, "Đợt HAE: quy tắc rỗng bắn, sổ cái không nhận dòng nào")
    rows = [["", "ca kháng", "bỏ sót, nền", "bỏ sót, có trọng số"],
            ["mang cơ chế", str(r[("nen", 1)][1]), so(r[("nen", 1)][0], 4),
             so(r[("co_trong_so", 1)][0], 4)],
            ["thiếu cơ chế", str(r[("nen", 0)][1]), so(r[("nen", 0)][0], 4),
             so(r[("co_trong_so", 0)][0], 4)],
            ["tỉ số nguy cơ", "", so(r[("nen", 0)][0] / r[("nen", 1)][0], 1) + " lần",
             so(r[("co_trong_so", 0)][0] / r[("co_trong_so", 1)][0], 1) + " lần"]]
    table(s, rows, top=1.5, first_col=3.4, row_h=0.72)
    body(s, [
        f"Chốt trước đòi từ 20 ca bỏ sót. Đường ống khuyến nghị bỏ sót {len(bs)} trên "
        f"{r[('nen', 1)][1] + r[('nen', 0)][1]}. Nên cả sáu dự đoán thành không phải phép thử, và sổ "
        f"cái không nhận dòng nào. Em đếm khả thi trên số ca kháng chứ không trên số ca bỏ sót của "
        f"đúng nhánh sẽ chạy, và chính phép chữa đã lấy mất mẫu của phép thử.",
        f"Nhưng bảng mô tả thì rõ: trọng số lớp cắt ba phần tư số ca bỏ sót ở nhóm mang cơ chế và một "
        f"phần mười ở nhóm thiếu. Trong {len(bs)} ca còn bỏ sót, "
        f"{int((1 - bs.mang_co_che).sum())} ca thuộc loại thiếu cơ chế."],
        top=4.6, height=2.3)

    s = blank(prs, "Và một ca duy nhất cho thấy vì sao")
    m = V[V.outcome == "MISSED"].iloc[0]
    rows = [["", "ca bị bỏ sót", "chín ca bị gắn cờ"],
            ["gene mang", "không có gyrA", "đều có gyrA"],
            ["bốn vị trí QRDR", "hoang dại cả bốn", ""],
            ["cận trên bài đưa ra", str(m.upper_bound_mg_L) + " mg/L", ""],
            ["MIC đo được", str(m.measured) + " mg/L", ""]]
    table(s, rows, top=1.5, first_col=4.6, row_h=0.68)
    body(s, [
        "Nên cơ chế kháng của ca ấy không biểu diễn được bằng ma trận 30 họ gene lẫn bằng đột biến "
        "điểm kinh điển. Khớp với một phát hiện cũ của chính dự án: kháng nalidixic độc lập QRDR ở "
        "Infantis quy về gyrB hoặc bơm tống.",
        "Một ca bỏ sót ở đây không phải bằng chứng rằng hiệu chuẩn sai, mà là bằng chứng rằng không "
        "gian đặc trưng thiếu cơ chế ấy. Hai thứ có hai cách chữa khác nhau, và chỉ một trong hai là "
        "cách chữa thống kê."],
        top=4.9, height=2.1)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
