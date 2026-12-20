"""Deck 116, tieng Viet: hoc chung nhieu thuoc bang he so hang thap (dot HG, 14/12/2026).

Moi con so doc thang tu tep ket qua.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
O = ROOT / "results/mic_da_thuoc_20270126"
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/116_hoc_chung_vi.pptx"
VN = {"trimethoprim/sulfamethoxazole": "trimethoprim sulfa", "amoxicillin/clavulanic acid": "amox clav",
      "nalidixic acid": "nalidixic"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    if x is None or (isinstance(x, float) and (np.isnan(x))):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def title(prs, T, C):
    s = blank(prs)
    text(s, 0.72, 2.2, 11.9, 1.5, ["Bắt mười bốn thuốc chia nhau một không gian cơ chế",
                                   "giúp được đến đâu"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.3, [
        "Mọi mô hình MIC trong dự án và trong y văn đều khớp riêng từng thuốc. Đợt này buộc ma trận hệ số "
        "ba mươi họ gene nhân mười bốn thuốc thành hạng thấp, tức bắt các thuốc dùng chung một ít chiều, "
        "còn ngưỡng thì vẫn riêng. Đó là thay đổi duy nhất.",
        f"Hạng được chọn qua tám fold: {', '.join(str(int(x)) for x in C.d)}. Chỗ nhắm là họ gene hiếm, "
        "vì dự án đã ghi rằng mô hình hỏng đúng ở đó.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HG"])


def bang(prs, T):
    s = blank(prs, "Học chung hại ở đâu, số âm là hại")
    t = T.sort_values("d_ll", ascending=False)
    rows = [["Thuốc", "Khối beta lactam", "Hơn về log hợp lý", "Hơn về EA chặt", "Biên độ tám fold"]]
    for ab, r in t.iterrows():
        rows.append([ten(ab), "có" if r.trong_khoi else "không",
                     so(r.d_ll), so(r.d_EA), so(r.bien_do_A)])
    table(s, rows, top=1.25, first_col=3.0, row_h=0.37)



def khoi(prs, T):
    s = blank(prs, "Khối beta lactam so với phần còn lại")
    tr = T[T.trong_khoi]; ng = T[~T.trong_khoi]
    rows = [["Nhóm", "Số thuốc", "Hơn về log hợp lý, trung bình", "Hơn về EA chặt, trung bình"]]
    rows.append(["Khối beta lactam", str(len(tr)), so(tr.d_ll.mean()), so(tr.d_EA.mean())])
    rows.append(["Ngoài khối", str(len(ng)), so(ng.d_ll.mean()), so(ng.d_EA.mean())])
    table(s, rows, top=1.5, first_col=4.4, row_h=0.52)
    body(s, ["Khối beta lactam gồm năm thuốc, chốt trước khi chạy, vì tương quan MIC giữa chúng rất chặt: "
             "amox clav với ampicillin không phẩy chín tư, ceftiofur với ceftriaxone không phẩy tám tám. "
             "Chín thuốc còn lại thì tương quan trung vị chỉ không phẩy mười lăm.",
             "Nếu học chung giúp nhờ tương quan thì mức hơn phải lớn hơn hẳn ở khối. Đó là dự đoán HG2, và "
             "nó quyết định cách đọc cả đợt.",
             "Trong bảng trước, cột log hợp lý là thước đo đúng của mô hình này, còn cột cuối là biên độ của "
             "chính nhánh khớp riêng qua tám fold, để biết một hiệu có đáng tin không."], top=3.6, height=2.7)


def ket(prs, txt):
    s = blank(prs, "Rút lại")
    body(s, txt, top=1.45, height=5.1)


def build(ket_txt):
    T = pd.read_csv(O / "hg_theo_thuoc.csv", index_col=0)
    C = pd.read_csv(O / "hg_chon_d.csv")
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    title(prs, T, C); bang(prs, T); khoi(prs, T); ket(prs, ket_txt)
    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    build([
        "Học chung thua khớp riêng ở mười hai trên mười bốn thuốc trên log hợp lý, tức thước đo đúng của "
        "mô hình này. Và nó thua nặng nhất đúng ở khối beta lactam, ngược hẳn cơ chế em đề xuất.",
        "Cách đọc có lý nhất, và đây là hậu nghiệm: khối beta lactam là nơi có nhiều cấu trúc riêng để học "
        "nhất, nên ép chúng qua một nút cổ chai ba chiều dùng chung với chín thuốc không liên quan thì phá "
        "đúng cái đáng giá. Các thuốc ngoài khối mất ít hơn vì vốn có ít thứ để mất. Tương quan giữa các "
        "đích không bảo đảm một biểu diễn dùng chung sẽ giúp.",
        "Và câu có nội dung nhất thì không hỏi được. Dự đoán về họ gene hiếm cần từ hai mươi bộ gen mang họ "
        "hiếm trong tập giữ lại, mà fold nhiều nhất chỉ có mười lăm, nên không trên một trăm mười hai fold "
        "nào đủ. Mô tả hậu nghiệm gộp bốn trăm bốn mươi bảy bộ gen thì học chung vẫn tệ hơn, nhưng đó là mô "
        "tả chứ không phải phép thử.",
    ])
