"""Deck 118, tieng Viet: ba dot HI, HJ, HK thanh mot vong cung (14/12/2026).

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
OUT = ROOT / "slides/118_cheo_dong_vi.pptx"
VN = {"amoxicillin/clavulanic acid": "amox clav", "nalidixic acid": "nalidixic"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    T = pd.read_csv(ROOT / "results/mic_cheo_dong_20270130/hk_theo_thuoc.csv", index_col=0)
    T = T.sort_values("B_tru_A", ascending=False)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 2.1, 11.9, 1.6, ["Hiệu chuẩn trên các dòng bị giữ lại,", "chứ không trên một lát cắt"],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Ba đợt liền nhau. Đợt một dựng một lớp hiệu chuẩn cho mô hình MIC, trả về một tập mức pha loãng "
        "với độ phủ đặt trước, và đo được rằng chia dữ liệu theo dòng vi khuẩn làm độ phủ tụt. Đợt hai "
        "thử chữa bằng cách hiệu chuẩn trên một dòng giữ lại, và làm mọi thứ tệ hơn. Đợt ba gộp nhiều "
        "dòng lại, và chữa được.",
        "Toàn bộ trên Salmonella, mười thuốc, chia theo serovar, mức danh nghĩa không phẩy chín.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, các đợt HI, HJ, HK"])

    s = blank(prs, "Ba cách hiệu chuẩn, cùng một mô hình")
    rows = [["Đợt", "Cách hiệu chuẩn", "Thuốc đúng danh nghĩa", "nalidixic acid", "Kentucky, nalidixic"],
            ["HK nền", "lát cắt ngẫu nhiên, chuẩn", "6 trên 10", "0,801", "0,482"],
            ["HJ", "một dòng giữ lại", "4 trên 10", "0,845", "0,668"],
            ["HK", "gộp bảy dòng giữ lại", "8 trên 10", "0,915", "0,918"]]
    table(s, rows, top=1.5, first_col=1.0, row_h=0.62)
    body(s, ["Đợt giữa là đợt hỏng, và nó hỏng vì một lý do đo được: hiệu chuẩn trên một dòng cho ngưỡng "
             "tản hơn một phẩy bảy ba lần, ở cả mười trên mười thuốc. Một dòng không cho ta biến thiên "
             "giữa các dòng, nó cho ta đặc thù của đúng dòng ấy."], top=4.5, height=1.5)

    s = blank(prs, "Gộp nhiều dòng, theo từng thuốc")
    rows = [["Thuốc", "Chuẩn", "Chéo theo dòng", "Hơn", "Bề rộng chuẩn", "Bề rộng chéo"]]
    for ab, r in T.iterrows():
        rows.append([ten(ab), so(r.phu_A), so(r.phu_B), so(r.B_tru_A),
                     so(r.rong_A, 2), so(r.rong_B, 2)])
    table(s, rows, top=1.25, first_col=2.7, row_h=0.37)

    s = blank(prs, "Cái giá, và chỗ không chữa được")
    body(s, [
        "Độ phủ lên thì ngưỡng lên và bề rộng lên, cả ba đều ở tám trên mười thuốc. Tập rộng thêm trung "
        f"bình {so(float((T.rong_B - T.rong_A).mean()))} mức, ciprofloxacin rộng thêm hơn một mức rưỡi. "
        "Không có bữa trưa miễn phí ở đây.",
        "Lần chạy đầu tiên tưởng là có: độ phủ lên ở mười trên mười mà bề rộng lại giảm. Quy tắc đọc tôi "
        "chốt trước có đúng một câu cho tình huống ấy, rằng phải nghi ngờ cài đặt. Đi kiểm thì ra lỗi của "
        "chính tôi: nhánh nền đang hiệu chuẩn trên chín trăm trong một nghìn hai trăm quan sát, nên chỉ "
        "còn ba trăm để huấn luyện. Sửa về tỉ lệ chuẩn rồi chạy lại mới ra bảng trên.",
        "Hai thuốc không được cải thiện là ciprofloxacin và ceftiofur, và ceftiofur vẫn dưới danh nghĩa. "
        "Và đợt này chữa mà không giải thích: vẫn chưa biết vì sao độ phủ vỡ ở Kentucky.",
    ], top=1.5, height=4.6)

    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    main()
