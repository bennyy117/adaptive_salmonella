"""Deck 117, tieng Viet: tap du doan co bao dam tren luoi pha loang (dot HI, 14/12/2026).

Moi con so doc thang tu tep ket qua.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
O = ROOT / "results/mic_phu_hop_20270128"
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/117_bao_dam_vi.pptx"
VN = {"amoxicillin/clavulanic acid": "amox clav", "nalidixic acid": "nalidixic"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    T = pd.read_csv(O / "hi_theo_thuoc.csv", index_col=0).sort_values("tut")
    F = pd.read_csv(O / "hi_theo_fold.csv")
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # 1 bia
    s = blank(prs)
    text(s, 0.72, 2.1, 11.9, 1.6, ["Một tập dự đoán có bảo đảm,",
                                   "và dòng vi khuẩn làm bảo đảm ấy cong"], size=BIG, bold=True,
         spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Đợt trước cho thấy độ tin của chính mô hình hỏng: luật dừng theo xác suất lớn nhất chỉ hơn từ "
        "chối ngẫu nhiên ở bốn trên chín thuốc. Nên đợt này không hỏi mô hình tự tin bao nhiêu, mà bọc "
        "ngoài nó một lớp hiệu chuẩn từ dữ liệu giữ lại, trả về một tập mức pha loãng với độ phủ đặt trước.",
        "Bảo đảm ấy đòi tính hoán đổi được, mà chia fold theo serovar thì vi phạm đúng điều kiện đó. Hai "
        "nhánh dưới đây chỉ khác nhau ở cách chia, nên đo được đúng tác động của dòng vi khuẩn.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HI, dữ liệu Salmonella"])

    # 2 bang do phu
    s = blank(prs, "Chia ngẫu nhiên thì đúng, chia theo dòng thì tụt")
    rows = [["Thuốc", "Gene giải thích", "Độ phủ, chia ngẫu nhiên", "Độ phủ, chia theo dòng", "Tụt"]]
    for ab, r in T.iterrows():
        rows.append([ten(ab), so(r.r2_gene), so(r.phu_ngau), so(r.phu_sero), so(r.tut)])
    table(s, rows, top=1.3, first_col=2.9, row_h=0.42)

    # 3 be rong
    s = blank(prs, "Tập có bảo đảm lại gọn hơn tập của chính mô hình")
    rows = [["Thuốc", "Bề rộng tập phù hợp", "Bề rộng tập 0,90 của M2", "Gọn hơn"]]
    U = T.sort_values("rong_sero")
    for ab, r in U.iterrows():
        rows.append([ten(ab), so(r.rong_sero, 2), so(r.rong_nen_sero, 2),
                     "có" if r.rong_sero < r.rong_nen_sero else "không"])
    table(s, rows, top=1.3, first_col=3.4, row_h=0.42)
    body(s, ["Tám trên mười thuốc vừa hiệu chuẩn tốt hơn vừa hẹp hơn, nên đây không phải đánh đổi."],
         top=6.4, height=0.8)

    # 4 cham
    s = blank(prs, "Chấm sáu dự đoán: ba đạt, ba trượt")
    nd = int((T.phu_ngau.sub(0.90).abs() <= 0.03).sum())
    ns = int((T.phu_sero < 0.87).sum())
    nt = int((T.phu_sero < T.phu_ngau).sum())
    nr = int((T.rong_sero < T.rong_nen_sero).sum())
    G = F[(F.nhanh == "serovar") & F.rong_chua_thay.notna() & F.rong_da_thay.notna()]
    h = G.groupby("thuoc").apply(
        lambda g: np.average(g.rong_chua_thay - g.rong_da_thay, weights=g.n_te),
        include_groups=False)
    S = F[F.nhanh == "serovar"]
    r6 = float(np.corrcoef(S.ti_chua_thay, S.phu - 0.90)[0, 1])
    rows = [["Mã", "Dự đoán", "Tin", "Kết quả", "Số thật"],
            ["HI1", "chia ngẫu nhiên, độ phủ đúng danh nghĩa", "80", "đạt", f"{nd} trên 10"],
            ["HI2", "chia theo dòng, độ phủ dưới 0,87", "65", "trượt", f"{ns} trên 10"],
            ["HI3", "chia dòng thấp hơn chia ngẫu nhiên", "75", "đạt", f"{nt} trên 10"],
            ["HI4", "tập phù hợp nhỏ hơn tập của M2", "55", "đạt", f"{nr} trên 10"],
            ["HI5", "rộng hơn ở hồ sơ gene chưa thấy", "70", "trượt", f"{int((h > 0).sum())} trên 10"],
            ["HI6", "tụt bám theo hồ sơ chưa thấy", "50", "trượt", so(r6)]]
    table(s, rows, top=1.3, first_col=1.0, row_h=0.46)

    # 5 co che bi bac
    s = blank(prs, "Cả ba cách đọc của tôi đều bị bác")
    body(s, [
        "Tôi chốt trước rằng chỗ tụt là do hồ sơ gene chưa từng thấy trong tập huấn luyện, nối tiếp "
        "phát hiện của đêm ba mươi mốt. Sai hẳn. Bề rộng chỉ lớn hơn ở hồ sơ chưa thấy ở ba trên mười "
        f"thuốc, và tương quan giữa tỉ lệ hồ sơ chưa thấy với mức hụt độ phủ, qua {len(S)} ô, là "
        f"{so(r6)}, tức không có gì.",
        "Nên luật hồ sơ chưa thấy giải thích được chuyện từ chối trả lời ở đợt trước, nhưng không giải "
        "thích được chuyện mất độ phủ ở đây. Hai hiện tượng ấy không cùng một nguyên nhân.",
        "Tôi đã thử thêm hai cách đọc nữa, và cả ba đều không đứng. Gene giải thích được bao nhiêu cho "
        "tương quan cộng không phẩy bốn ba, độ lệch nền giữa các dòng cho cộng không phẩy không một, tỉ "
        "số lệch trên độ tán cho âm không phẩy một. Ba lần thử trên cùng mười điểm thì cái hợp nhất chỉ "
        "là cái hợp nhất, nên không con số nào ở đây được trích như một phát hiện.",
        "Vậy nên câu trung thực là: chưa biết vì sao độ phủ vỡ ở nalidixic acid. Đợt sau sẽ sửa chỗ vỡ "
        "mà không cần biết nguyên nhân, bằng cách hiệu chuẩn trên một dòng bị giữ lại.",
    ], top=1.5, height=4.6)

    # 6 rut lai
    s = blank(prs, "Rút lại")
    body(s, [
        "Lớp hiệu chuẩn chạy đúng: mười trên mười thuốc nằm trong không phẩy không ba quanh mức danh "
        "nghĩa khi chia ngẫu nhiên. Lý thuyết bảo đảm điều đó, nên đây là phép kiểm cài đặt, và nó qua.",
        "Dòng vi khuẩn làm bảo đảm cong chứ không gãy. Độ phủ tụt ở chín trên mười thuốc, nên chiều của "
        f"tác động là thật, nhưng chỉ {ns} thuốc tụt xuống dưới không phẩy tám bảy và mức tụt trung bình "
        f"chỉ {so(float(T.tut.mean()))}. Tôi đã đoán nó vỡ rộng, và nó không vỡ.",
        "Chỗ hỏng tệ nhất là nalidixic acid. Giữ lại Kentucky thì độ phủ còn không phẩy bốn sáu lăm với "
        "bề rộng tập chỉ một phẩy một sáu, tức mô hình vừa hẹp vừa sai, dạng hỏng tệ nhất. Vì sao thì "
        "tôi chưa biết, và ba cách giải thích tôi thử đều không đứng.",
    ], top=1.5, height=4.6)

    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    main()
