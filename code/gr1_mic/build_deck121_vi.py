"""Deck 121, tieng Viet: cac dot HS, HT, HU (14/12/2026).

Moi con so doc thang tu tep ket qua.
"""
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
OUT = ROOT / "slides/121_doi_muc_tieu_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    HS = pd.read_csv(ROOT / "results/mic_doi_muc_tieu_20270207/hs_theo_thuoc.csv", index_col=0)
    S = HS[HS.bo_sot_A.notna()]
    HT = pd.read_csv(ROOT / "results/mic_trong_so_20270209/ht_theo_thuoc.csv", index_col=0)
    F9 = pd.read_csv(ROOT / "results/mic_trong_so_20270209/ht_theo_o.csv")
    HU = pd.read_csv(ROOT / "results/mic_theo_nhan_20270208/hu_theo_thuoc.csv", index_col=0)
    U = HU[HU.bo_sot_A.notna()]

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Lớp hiệu chuẩn phân phối lại mức dè dặt.",
                                   "Nó không tạo ra khả năng phân biệt."],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Ba đợt trong một buổi, và chúng cắt đôi bài toán. Chỗ hỏng theo dòng vi khuẩn là chuyện của "
        "hiệu chuẩn, nên hiệu chuẩn chữa được, và cách tốt nhất là cộng hai cách lại. Chỗ hỏng theo "
        "lớp thì không: hai cách hiệu chuẩn khác nhau đều xê dịch ranh giới quyết định mà không chạm "
        "vào một ca kháng nào.",
        "Bốn trong sáu dự đoán của đợt HS trượt, và trượt theo hướng tốt hơn em nghĩ.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, các đợt HS, HT, HU, Salmonella"])

    s = blank(prs, "Hỏng theo dòng: cộng hai cách thì trội nhất")
    m = HT[["phu_A_sach", "phu_B", "phu_C", "phu_D"]].notna().all(axis=1)
    V = HT[m]
    nen = float(V.rong_A_sach.mean())
    rows = [["cách", "độ phủ", "số mức", "giá độ rộng", "thuốc đạt 0,90"]]
    for n, ten in [("A_sach", "chia đôi thường"), ("C", "gộp chéo dòng, đợt HK"),
                   ("B", "conformal có trọng số"), ("D", "gộp chéo dòng CỘNG trọng số")]:
        rows.append([ten, so(float(V[f"phu_{n}"].mean()), 4),
                     so(float(V[f"rong_{n}"].mean()), 4),
                     ("nền" if n == "A_sach" else so(float(V[f"rong_{n}"].mean()) - nen, 4)),
                     f"{int((V[f'phu_{n}'] >= 0.90).sum())} trên {len(V)}"])
    table(s, rows, top=1.35, first_col=3.4, row_h=0.62)
    body(s, [f"Conformal có trọng số là phép chữa chuẩn của ngành mà dự án chưa từng thử. Nó hơn cách "
             f"của đợt HK, ngược hẳn dự đoán của em, nhưng đắt gấp hơn hai lần. Cộng cả hai thì được "
             f"độ phủ cao nhất với giá gần y hệt một mình gộp chéo dòng."], top=4.9, height=1.3)

    s = blank(prs, "Vì sao trọng số đắt, và một con số đóng lại")
    e = F9.groupby("thuoc").ess_B.median()
    body(s, [
        f"Cỡ mẫu hiệu dụng Kish của vector trọng số dưới năm mươi phần trăm ở "
        f"{int((e < 0.50).sum())} trên {len(e)} thuốc, trung vị {so(float(e.median()))}. Tập hiệu "
        f"chuẩn hai trăm bốn mươi điểm hoạt động như chỉ còn chừng năm mươi mốt điểm. Phân vị tính "
        f"trên ít điểm thì tản hơn, nên ngưỡng lùi xa hơn, nên tập rộng ra. Đó là cơ chế của cái giá.",
        f"Và đợt này chạy cả hai công thức ngưỡng trên cùng một nhánh. Công thức của dự án cho độ phủ "
        f"{so(float(F9.phu_A.mean()), 4)}, công thức chuẩn cho {so(float(F9.phu_A_sach.mean()), 4)}, "
        f"chênh {so(float(F9.phu_A.mean() - F9.phu_A_sach.mean()), 4)} và khác nhau ở "
        f"{int((F9.phu_A != F9.phu_A_sach).sum())} trên {len(F9)} ô. Chuyện lệch một bậc thống kê thứ "
        f"tự phát hiện sáng nay giờ có con số, và nó không đổi kết luận nào của chín đợt trước.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Hỏng theo lớp: cái gì chạm được vào ca kháng")
    rows = [["cách chữa", "nằm ở đâu", "bỏ sót", "dám quyết"],
            ["không chữa", "nền", so(float(S.bo_sot_A.mean()), 4), so(float(S.chac_A.mean()), 4)],
            ["phạt lệch bất đối xứng", "lớp hiệu chuẩn",
             so(float(S.bo_sot_C.mean()), 4), so(float(S.chac_C.mean()), 4)],
            ["Mondrian theo nhãn thật", "lớp hiệu chuẩn",
             so(float(U.bo_sot_C.mean()), 4), so(float(U.chac_C.mean()), 4)],
            ["chốt chặn, đợt HQ", "tầng quyết định",
             so(float(S.bo_sot_D.mean()), 4), so(float(S.chac_D.mean()), 4)],
            ["trọng số cân bằng lớp", "hàm mục tiêu",
             so(float(S.bo_sot_B.mean()), 4), so(float(S.chac_B.mean()), 4)]]
    table(s, rows, top=1.35, first_col=3.6, row_h=0.62)
    body(s, ["Hai cách nằm ở lớp hiệu chuẩn cho tỉ lệ bỏ sót y hệt nền tới từng chữ số, dù chúng đổi "
             "ranh giới quyết định ở rất nhiều bộ gen. Chỉ hai cách nằm ngoài lớp ấy chạm được, và "
             "cách rẻ nhất là sửa thẳng hàm mục tiêu."], top=5.1, height=1.3)

    s = blank(prs, "Vì sao trọng số sống sót mà phạt lệch thì không")
    body(s, [
        "Conformal hiệu chuẩn lại từ chính điểm lệch của mô hình, nên nó bất biến với mọi phép hiệu "
        "chuẩn lại đơn điệu. Phạt lệch đẩy đều cả phân bố lên, nên nó bị nuốt gọn. Chỉ thứ nào đổi "
        "thứ hạng mới sống sót.",
        "Khớp lại trên chloramphenicol, giữ Kentucky: ngưỡng dịch không phẩy không không một sáu, tức "
        "gần như đứng yên, trong khi hệ số của floR tăng từ bốn phẩy tám chín bảy lên sáu phẩy hai "
        "không sáu, và chuẩn vector hệ số từ năm phẩy bốn bảy lên sáu phẩy tám năm.",
        "Trọng số không làm lệch hệ số chặn, nó nới rộng hệ số dốc. Đó là lý do lớp hiệu chuẩn không "
        "nuốt được nó, và nó trả lời đúng mối lo kinh điển rằng hợp lý có trọng số chỉ dịch hệ số chặn.",
        "Chỗ bỏ sót là chỗ mô hình tự tin mà sai: với một bộ gen kháng, khối xác suất nằm dưới mức "
        "thật xấp xỉ một, nên không phân vị nào kéo cận trên lên được. Hiệu chuẩn không chữa được sự "
        "tự tin sai.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Còn mở")
    body(s, [
        f"Nalidixic acid dưới trọng số cân bằng vẫn bỏ sót "
        f"{so(float(S.loc['nalidixic acid', 'bo_sot_B']), 4)}, so với "
        f"{so(float(S.loc['nalidixic acid', 'bo_sot_D']), 4)} của chốt chặn. Thuốc hiếm nhất ở đây "
        f"mới có hai mươi ba ca kháng, nên chưa biết trọng số còn tốt khi hiếm hơn nữa không.",
        "Streptomycin gần như vô dụng ở mọi nhánh, tập rộng bốn phẩy sáu tới năm phẩy ba mức, và chưa "
        "biết vì sao.",
        "Và tám serovar là tất cả những gì đoàn hệ này có, nên chưa biết cách tốt nhất có giữ được khi "
        "dòng giữ lại xa hơn mọi dòng đã thấy không. Đoàn hệ nội bộ đã kiểm và không thay được: thang "
        "MIC của nó thưa và đứt quãng, tetracycline chỉ có ba mức.",
    ], top=1.35, height=5.4)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
