"""Deck 122, tieng Viet: cac dot HV, HY, HZ (14/12/2026).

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
OUT = ROOT / "slides/122_tach_roi_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    V = pd.read_csv(ROOT / "results/mic_bao_nhieu_dong_20270210/hv_theo_o.csv")
    Y = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_thuoc.csv", index_col=0)
    Z = pd.read_csv(ROOT / "results/mic_dac_trung_giau_20270213/hz_theo_o.csv")
    D = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                    index_col=0)

    def vk(c):
        g = V[V[c].notna()]
        return (g[c] * g.n_te).groupby(g.k).sum() / g.groupby("k").n_te.sum()
    phu, vd, rong = vk("phu_D"), vk("vd_D"), vk("rong_D")
    mb = Y[[f"bo_sot_{n}" for n in ["00", "01", "10", "11"]]].notna().all(axis=1) & (Y.n_khang >= 20)
    mp = Y[[f"phu_{n}" for n in ["00", "01", "10", "11"]]].notna().all(axis=1)
    B, P = Y[mb], Y[mp]
    eaA = (Z.EA_A * Z.n_te).groupby(Z.thuoc).sum() / Z.groupby("thuoc").n_te.sum()
    eaB = (Z.EA_B * Z.n_te).groupby(Z.thuoc).sum() / Z.groupby("thuoc").n_te.sum()
    n95 = D.n.reindex(eaA.index)

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Ba đợt để biết thứ mình tưởng đã biết",
                                   "chỉ đúng một nửa"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Em đi hỏi ba câu: cần bao nhiêu dòng thì bảo đảm mới giữ, hai kiểu hỏng có thật sự tách rời "
        "không, và chỗ hỏng có phải vì mô hình nền yếu không. Câu đầu em hỏi sai chỗ, câu thứ hai "
        "trả lời được một nửa, câu thứ ba thì đợt thử tự khai là nó không trả lời được.",
        "Mười tám phép thử thật, tám sai. Và cả ba đợt đều bị quy tắc nhất quán trong gọi lại ít "
        "nhất một lần.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, các đợt HV, HY, HZ, Salmonella"])

    s = blank(prs, "Thêm dòng không mua độ phủ, nó mua sự hữu dụng")
    rows = [["số dòng", "độ phủ", "số mức", "tỉ lệ tập phủ trọn lưới"]]
    for k in [2, 3, 4, 5, 7]:
        rows.append([str(k), so(float(phu[k]), 4), so(float(rong[k]), 3), so(float(vd[k]), 4)])
    table(s, rows, top=1.35, first_col=2.2, row_h=0.6)
    body(s, ["Em đi tìm một đường cong độ phủ và không có đường cong nào, vì bảo đảm conformal giữ "
             "theo cấu trúc ở mọi cỡ hiệu chuẩn. Cái giảm đơn điệu là tỉ lệ tập vô dụng. Streptomycin "
             "là ví dụ cực đoan: với hai dòng nó đạt độ phủ không phẩy chín chín hai bằng cách để tám "
             "tám phẩy bảy phần trăm số tập phủ trọn lưới."], top=4.9, height=1.5)

    s = blank(prs, "Sự tách rời là bất đối xứng")
    rows = [["nhánh", "độ phủ", "bỏ sót", "dám quyết"],
            ["nền", so(float(P.phu_00.mean()), 4), so(float(B.bo_sot_00.mean()), 4),
             so(float(B.chac_00.mean()), 4)],
            ["đổi hàm mục tiêu", so(float(P.phu_01.mean()), 4), so(float(B.bo_sot_01.mean()), 4),
             so(float(B.chac_01.mean()), 4)],
            ["đổi hiệu chuẩn", so(float(P.phu_10.mean()), 4), so(float(B.bo_sot_10.mean()), 4),
             so(float(B.chac_10.mean()), 4)],
            ["cả hai", so(float(P.phu_11.mean()), 4), so(float(B.bo_sot_11.mean()), 4),
             so(float(B.chac_11.mean()), 4)]]
    table(s, rows, top=1.35, first_col=3.4, row_h=0.62)
    dd = float((B.bo_sot_10 - B.bo_sot_00).mean()); dc = float((B.chac_10 - B.chac_00).mean())
    ld = float((B.bo_sot_01 - B.bo_sot_00).mean()); lc = float((B.chac_01 - B.chac_00).mean())
    body(s, [f"Đổi hàm mục tiêu không động tới độ phủ, tác động chéo chỉ không phẩy không không không "
             f"năm. Nhưng đổi hiệu chuẩn thì CÓ giảm bỏ sót, nên câu cũ của em là quá mạnh. Chỗ cứu "
             f"nó là cách: hiệu chuẩn mất {so(abs(dc), 4)} tỉ lệ dám quyết cho {so(abs(dd), 4)} bỏ "
             f"sót, còn hàm mục tiêu chỉ mất {so(abs(lc), 4)} cho {so(abs(ld), 4)}, tức rẻ hơn "
             f"{so(abs(dc / dd) / abs(lc / ld), 1)} lần. Một bên mua bằng dè dặt, bên kia mua bằng "
             f"phân biệt."], top=4.7, height=1.8)

    s = blank(prs, "Và một đợt tự khai là nó không trả lời được")
    body(s, [
        f"Đợt thứ ba làm giàu đặc trưng để hỏi chỗ hỏng có phải vì mô hình yếu không. Ánh xạ giàu hơn "
        f"KHÔNG cho mô hình mạnh hơn: độ đồng thuận thiết yếu gộp theo ca giảm từ "
        f"{so(float((eaA * n95).sum() / n95.sum()), 4)} xuống "
        f"{so(float((eaB * n95).sum() / n95.sum()), 4)}, chỉ {int((eaB > eaA).sum())} trên "
        f"{len(eaA)} thuốc khá lên.",
        "Quy tắc đọc đã chốt trước buộc em nói đúng vậy: đợt này không trả lời được câu hỏi của phản "
        "biện, và việc bậc thang cùng chỗ vỡ theo dòng còn nguyên chỉ là bằng chứng yếu, vì nhánh so "
        "sánh không mạnh hơn nhánh nền.",
        "Nhưng nó cho một thứ khác. Ánh xạ giàu hơn làm dự đoán điểm tệ đi mà độ phủ tốt lên, ở bảy "
        "trên mười thuốc, bằng cách nới tập ra. Đó đúng là mẫu hình của đợt trước, nên phát biểu mở "
        "rộng được: bất cứ thứ gì làm phân bố dự đoán phẳng hơn đều nâng độ phủ mà không chạm vào khả "
        "năng phân biệt. Lớp hiệu chuẩn làm thế, và một mô hình khớp quá cũng làm thế.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Ba lần quy tắc nhất quán trong gọi lại")
    rows = [["đợt", "nó báo gì", "hoá ra là"],
            ["HV", "không báo, nhưng quy tắc đọc buộc kiểm", "ngưỡng không vô dụng; chỗ vỡ nằm ở "
             "chặn nghiệm loại 40 trên 106 ô"],
            ["HY", "lệch 0,0133 rồi 0,0139", "lần đầu là LỖI THẬT (sai dân số test); lần sau là tiêu "
             "chí nhận ô, khớp 0,0 trên 23 ô chung"],
            ["HZ", "lệch 0,0605", "lỗi trong bộ chấm: đối chiếu bản đã lọc với bản không lọc; "
             "sửa xong khớp 0,0"]]
    table(s, rows, top=1.35, first_col=0.9, row_h=0.95)
    body(s, ["Một lỗi thật, hai báo động giả. Nhưng cả ba lần em đều phải dừng lại mới biết là cái "
             "nào, và đó chính là việc của quy tắc ấy. Lần trộn bảng lọc với bảng không lọc là lần "
             "thứ ba trong buổi, nên đã ghi vào bộ nhớ."], top=5.3, height=1.4)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
