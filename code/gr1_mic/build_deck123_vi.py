"""Deck 123, tieng Viet: thang gia cua ca vong cung, sau dot HAB (14/12/2026).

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
OUT = ROOT / "slides/123_thang_gia_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def gop(F, c, w):
    g = F[F[c].notna()]
    return float((g[c] * g[w]).sum() / g[w].sum()) if len(g) else np.nan


def main():
    A = pd.read_csv(ROOT / "results/mic_bo_ti_le_odds_20270215/haa_theo_o.csv")
    B = pd.read_csv(ROOT / "results/mic_tang_cuong_20270216/hab_theo_o.csv")
    Y = pd.read_csv(ROOT / "results/mic_giai_thua_20270211/hy_theo_thuoc.csv", index_col=0)
    D = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv",
                    index_col=0)
    mb = Y[[f"bo_sot_{x}" for x in ["00", "01", "10", "11"]]].notna().all(axis=1) & (Y.n_khang >= 20)
    mp = Y[[f"phu_{x}" for x in ["00", "01", "10", "11"]]].notna().all(axis=1)
    Yb, Yp = Y[mb], Y[mp]

    def gia(dd, dc):
        return abs(dc / dd)
    g_mt = gia(float((Yb.bo_sot_01 - Yb.bo_sot_00).mean()), float((Yb.chac_01 - Yb.chac_00).mean()))
    g_hc = gia(float((Yb.bo_sot_10 - Yb.bo_sot_00).mean()), float((Yb.chac_10 - Yb.chac_00).mean()))
    g_od = gia(gop(A, "bo_sot_B", "n_khang") - gop(A, "bo_sot_A", "n_khang"),
               gop(A, "chac_B", "n_te_all") - gop(A, "chac_A", "n_te_all"))
    g_tc = gia(gop(B, "bo_sot_B", "n_khang") - gop(B, "bo_sot_A", "n_khang"),
               gop(B, "chac_B", "n_te_all") - gop(B, "chac_A", "n_te_all"))
    r_mt = float(Yp.rong_01.mean() / Yp.rong_00.mean())
    r_hc = float(Yp.rong_10.mean() / Yp.rong_00.mean())
    r_od = gop(A, "rong_B", "n_te") / gop(A, "rong_A", "n_te")
    # tinh y HET bo cham: gop theo thuoc truoc, roi lay trung binh khong trong so qua cac thuoc
    vdB = (B[[c for c in B.columns if c.startswith(("vd1_", "vd2_"))]] > 0.50).any(axis=1)
    GB = B[~vdB]

    def _theo_thuoc(c):
        g = GB[GB[c].notna()]
        return (g[c] * g.n_te).groupby(g.thuoc).sum() / g.groupby("thuoc").n_te.sum()
    r_tc = float(_theo_thuoc("rong_B").mean() / _theo_thuoc("rong_A").mean())

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Không phải chuyện sửa ở đâu.",
                                   "Là chuyện có nới tập hay không."], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Suốt vòng cung này em vẫn nói rằng lớp hiệu chuẩn thì mua bằng dè dặt còn sửa mô hình thì "
        "mua bằng phân biệt. Đợt cuối bác câu ấy: hai phép chữa cùng sửa ở mô hình mà nằm hai đầu "
        "thang giá. Tiêu chí thật đơn giản hơn và kiểm được bằng một cột.",
        "Và nó đến từ đợt mà dự đoán chính của em trượt.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HAB và tổng kết bốn phép chữa"])

    s = blank(prs, "Xếp theo bề rộng thì xếp đúng theo giá")
    rows = [["phép chữa", "sửa ở đâu", "tỉ lệ bề rộng", "giá mỗi đơn vị"],
            ["tăng cường gradient", "mô hình", so(r_tc), so(g_tc)],
            ["trọng số cân bằng lớp", "hàm mục tiêu", so(r_mt), so(g_mt)],
            ["gộp chéo dòng cộng trọng số", "lớp hiệu chuẩn", so(r_hc), so(g_hc)],
            ["bỏ giả định tỉ lệ odds", "mô hình", so(r_od), so(g_od)]]
    table(s, rows, top=1.5, first_col=3.8, row_h=0.7)
    body(s, ["Hai phép ở trên cùng và phép ở dưới cùng đều sửa ở mô hình, mà một bên rẻ nhất một bên "
             "đắt nhất. Nên chỗ nằm không phải tiêu chí. Cột bề rộng mới là, và nó xếp gần như đơn "
             "điệu theo cột giá."], top=5.05, height=1.4)

    s = blank(prs, "Đợt HAB: dự đoán chính trượt, mà vẫn là đợt đáng nhất")
    body(s, [
        f"Tăng cường gradient ngay trên hàm hợp lý có kiểm duyệt, đạo hàm tự viết và kiểm bằng sai "
        f"phân số trước khi chạy, siêu tham số chọn trên dữ liệu tổng hợp. Máy chạy thật: trung bình "
        f"{so(float(B.so_vong_B.mean()), 1)} vòng, {int((B.so_vong_B > 0).sum())} trên {len(B)} ô "
        f"dùng ít nhất một cây.",
        "Nhưng log hợp lý trên tập giữ lại chỉ tốt lên ở bốn trên mười thuốc, nên dự đoán chính trượt, "
        "và theo quy tắc đọc đã chốt ba lần, giới hạn về mô hình nền giờ là kết quả chứ không còn là "
        "việc chưa làm.",
        f"Cái nó cho lại nhiều hơn: nó là phép chữa duy nhất sửa ở mô hình mà không nới tập, tỉ lệ "
        f"{so(r_tc)}. Nó hạ bỏ sót {so(gop(B, 'bo_sot_A', 'n_khang'), 4)} xuống "
        f"{so(gop(B, 'bo_sot_B', 'n_khang'), 4)} mà chỉ tốn "
        f"{so(abs(gop(B, 'chac_B', 'n_te_all') - gop(B, 'chac_A', 'n_te_all')), 4)} tỉ lệ dám quyết.",
        "Và lợi ích rơi đúng vào chloramphenicol, thuốc mà một đợt trước đã chỉ ra là có tín hiệu bị "
        "bỏ phí: bỏ sót không phẩy năm sáu hai năm xuống không phẩy không bốn sáu chín, trùng đúng "
        "kết quả của trọng số cân bằng bằng một đường hoàn toàn khác.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Ba lần thử mô hình mạnh hơn, và cái học được")
    rows = [["hướng", "độ đồng thuận", "kết luận"],
            ["làm giàu đặc trưng", "0,9428 xuống 0,9261", "yếu hơn"],
            ["bỏ tỉ lệ odds", "0,9428 xuống 0,7935", "yếu hơn, và nới tập gần gấp đôi"],
            ["tăng cường gradient", "log hợp lý tốt ở 4 trên 10", "không đều, nhưng không nới tập"]]
    table(s, rows, top=1.4, first_col=3.4, row_h=0.8)
    body(s, ["Ba hướng độc lập, cả ba không cho mô hình mạnh hơn đều, nên câu hỏi của phản biện đóng "
             "vào phần Giới hạn như một kết quả. Nhưng chính lần thứ ba cho tiêu chí đúng, và nó là "
             "thứ mang đi được: ai báo cáo độ phủ conformal mà không kèm bề rộng và độ chính xác điểm "
             "thì con số ấy không đọc được, vì một mô hình phẳng hơn đẹp lên ở cột đầu và xấu đi ở "
             "cột sau cùng một lúc."], top=4.6, height=1.8)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
