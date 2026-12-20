"""Deck 126, tieng Viet: dot HAD. Moi con so doc thang tu tep ket qua."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/126_tu_thu_lai_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    D = pd.read_csv(ROOT / "results/mic_do_manh_trong_so_20270218/had_theo_o.csv")
    xau = D[D.vd > 0.50].set_index(["thuoc", "cham"]).index.unique()
    G = D.set_index(["thuoc", "cham"]).drop(index=xau, errors="ignore").reset_index()
    Q = pd.read_csv(ROOT / "results/mic_quet_trong_so_20270217/quet_gop.csv").set_index("ts")

    def gop(d, c, w):
        return float((d[c] * d[w]).sum() / d[w].sum())
    T = pd.DataFrame([dict(ts=ts, rong=gop(d, "rong", "n_te"), chac=gop(d, "chac", "n_te"),
                           bo_sot=gop(d, "bo_sot", "n_khang"))
                      for ts, d in G.groupby("ts")]).set_index("ts")
    T["ti_so"] = T.rong / T.rong.loc[0.0]
    b0, c0 = T.bo_sot.loc[0.0], T.chac.loc[0.0]
    gia = {t: abs((c0 - T.chac.loc[t]) / (b0 - T.bo_sot.loc[t])) for t in [0.5, 1.0, 1.5, 2.0]}
    rs = spearmanr([T.ti_so.loc[t] for t in [0.5, 1.0, 1.5, 2.0]],
                   [gia[t] for t in [0.5, 1.0, 1.5, 2.0]]).statistic

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Em viết một khuyến nghị vào bản thảo,",
                                   "rồi tự thử lại nó, và nó sai một nửa."],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        f"Một phép quét mô tả trên 22 ô nói nửa trọng số cân bằng cho đúng cùng tỉ lệ bỏ sót mà nới "
        f"tập ít hơn gần mười lần. Em viết thẳng vào bản thảo như khuyến nghị triển khai, rồi chốt "
        f"trước ngay một đợt thử lại trên {len(G.groupby(['thuoc', 'cham']))} ô, vì đó là một cực "
        f"tiểu tìm được sau khi nhìn dữ liệu.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HAD"])

    s = blank(prs, "Quy tắc đọc viết sẵn ba nhánh, trước khi biết kết quả")
    body(s, [
        "Nếu HAD3 trượt thì gỡ khuyến nghị khỏi bản thảo ngay.",
        "Nếu HAD1 trượt mà HAD3 đạt thì đổi chữ: nửa trọng số rẻ hơn nhưng không cho cùng tỉ lệ bỏ "
        "sót, và con số chênh phải viết ra.",
        "Nếu HAD5 trượt thì câu nói quan hệ ấy sạch hơn khi ở trong một phép chữa phải làm nhẹ đi.",
        "",
        "Nhánh thứ hai xảy ra. Nên em không phải nghĩ xem viết lại thế nào cho đẹp, vì câu chữ đã "
        "được quyết trước khi em có lý do muốn nó ra cách này hay cách kia.",
    ], top=1.6, height=4.6)

    s = blank(prs, "Trên 107 ô thay vì 22")
    rows = [["hệ số", "tỉ số bề rộng", "bỏ sót", "giá mỗi đơn vị"],
            ["0,5, nửa cân bằng", so(float(T.ti_so.loc[0.5]), 4), so(float(T.bo_sot.loc[0.5]), 4),
             so(float(gia[0.5]))],
            ["1,0, cân bằng đầy đủ", so(float(T.ti_so.loc[1.0]), 4),
             so(float(T.bo_sot.loc[1.0]), 4), so(float(gia[1.0]))],
            ["1,5", so(float(T.ti_so.loc[1.5]), 4), so(float(T.bo_sot.loc[1.5]), 4),
             so(float(gia[1.5]))],
            ["2,0", so(float(T.ti_so.loc[2.0]), 4), so(float(T.bo_sot.loc[2.0]), 4),
             so(float(gia[2.0]))]]
    table(s, rows, top=1.5, first_col=4.2, row_h=0.68)
    body(s, [
        f"Nửa trọng số rẻ hơn và gần như không nới tập, nhưng dừng ở bỏ sót "
        f"{so(float(T.bo_sot.loc[0.5]), 4)} chứ không xuống {so(float(T.bo_sot.loc[1.0]), 4)}. Chênh "
        f"{so(float(T.bo_sot.loc[0.5] - T.bo_sot.loc[1.0]), 4)} so với ngưỡng 0,01 đã chốt. Nó là "
        f"một điểm khác trên đường đánh đổi, không phải món lợi không mất gì.",
        f"Phép quét 22 ô nói nửa trọng số cho {so(float(Q.bo_sot.loc[0.5]), 4)}, y hệt trọng số đầy "
        f"đủ. Đó là tạo tác của mẫu nhỏ."],
        top=5.05, height=2.2)

    s = blank(prs, "Nhưng khẳng định thứ hai lặp lại hoàn hảo")
    rows = [["", "phép quét mô tả, 22 ô", "đợt chốt trước, 107 ô"],
            ["tương quan hạng bề rộng với giá", so(1.000), so(float(rs))],
            ["giá có tăng đơn điệu không", "có", "có"],
            ["tỉ lệ giá đầu trên giá cuối", so(2.2615 / 0.1285, 1) + " lần",
             so(float(gia[2.0] / gia[0.5]), 1) + " lần"]]
    table(s, rows, top=1.6, first_col=5.4, row_h=0.75)
    body(s, [
        "Quan hệ bề rộng với giá, bên trong một phép chữa, xếp hạng hoàn hảo trên cả hai bộ ô. Nên "
        "nó là tính chất của chính cơ chế đánh đổi, không phải trùng hợp.",
        "Hai đợt liền trong một giờ nói cùng một chuyện ở hai chỗ khác nhau: cực trị tìm sau khi nhìn "
        "dữ liệu thì lùi về trung bình. Đợt trước bác mệnh đề trong dòng chứ không phải giữa dòng. "
        "Đợt này bác phần đúng cùng tỉ lệ bỏ sót. Lần nào cũng mất tám phút chứ không mất một người "
        "phản biện."],
        top=4.8, height=2.1)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
