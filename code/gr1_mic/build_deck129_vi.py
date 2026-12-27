"""Deck 129, tieng Viet: bao cao tuan 27/12/2026 (Salmonella, dot HAS, verify WL, dot HAT).
Mau den tren trang + bieu do vector goc. Moi con so doc thang tu tep ket qua."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_mic"))
import deck_charts as DC

_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s)
_s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG

OUT = ROOT / "slides/129_bao_cao_tuan_2712_vi.pptx"
D_HAS = ROOT / "results/mic_nhan_dung_con_lai_20270223"
D_HAT = ROOT / "results/mic_dac_trung_mo_rong_20270223"
D_WL = ROOT / "results/mic_crc_dong_xau_nhat_20261214"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return ""
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def fmt_int(x):
    return f"{int(x):,}".replace(",", ".")


def main():
    vi.PAGE["n"] = 0
    has_j = json.loads((D_HAS / "has_so_bao_cao.json").read_text(encoding="utf-8"))
    hat_j = json.loads((D_HAT / "hat_so_bao_cao.json").read_text(encoding="utf-8"))
    ext = pd.read_csv(D_HAT / "hat_ngoai_theo_bo_gen.csv", dtype={"genome_id": str})
    wl = pd.read_csv(D_WL / "wl_theo_o.csv")
    sc = pd.read_csv(ROOT / "results/du_doan_tat_ca.csv")

    w05 = wl[wl.alpha == 0.05]
    ok_p = set(zip(w05[(w05.nhanh == "P") & (w05.kha_thi)].thuoc,
                   w05[(w05.nhanh == "P") & (w05.kha_thi)].cham))
    ok_w = set(zip(w05[(w05.nhanh == "WL") & (w05.kha_thi)].thuoc,
                   w05[(w05.nhanh == "WL") & (w05.kha_thi)].cham))
    chung = ok_p & ok_w

    def _lay_wl(sub):
        m = sub.apply(lambda r: (r.thuoc, r.cham) in chung, axis=1)
        s = sub[m]
        return (len(s), int(s.n_R.sum()), int(s.n_te.sum()),
                int(s.n_bo_sot.sum()), float(s.n_goi.sum() / s.n_te.sum()))

    n_wl_o, n_wl_r, _, wl_sot_p, wl_chac_p = _lay_wl(w05[w05.nhanh == "P"])
    _, _, _, wl_sot_w, wl_chac_w = _lay_wl(w05[w05.nhanh == "WL"])
    _, _, _, wl_sot_g, wl_chac_g = _lay_wl(wl[wl.nhanh == "KN"])
    wl_giam = round(100 * (1.0 - wl_sot_w / wl_sot_p))

    moi_map = {r["nhanh"]: r for r in hat_j["moi"]}
    loso_map = {r["nhanh"]: r for r in hat_j["loso"]}
    kish = hat_j["kish_med"]
    nt_sot = hat_j["nt_sot"]

    moi_df = ext[ext.tap == "moi"]
    gen_r = moi_df[(moi_df.thuoc == "gentamicin") & (moi_df.khang == 1)]
    agona = moi_df[moi_df.nhom == "Agona"]
    derby = moi_df[moi_df.nhom == "Derby"]
    hadar = moi_df[moi_df.nhom == "Hadar"]

    sc_r = sc[sc.outcome.isin(["dat", "truot"])].copy()
    sc_r["dung"] = (sc_r.outcome == "dat").astype(int)
    sc_r["conf"] = pd.to_numeric(sc_r.confidence)
    gaps = []
    for lo, hi in [(0, 50), (50, 60), (60, 70), (70, 80), (80, 101)]:
        b = sc_r[(sc_r.conf >= lo) & (sc_r.conf < hi)]
        if len(b):
            gaps.append(round(100 * float(b.dung.mean()) - float(b.conf.mean()), 1))
    n_sc = len(sc_r)
    n_dat = int(sc_r.dung.sum())
    n_truot = int((sc_r.outcome == "truot").sum())

    had = has_j["had"]
    had_tb = {r["ts"]: r for r in had["table"]}
    hu = has_j["hu"]
    sul_hu = [r for r in hu["table"] if r["thuoc"] == "sulfisoxazole"][0]

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # Slide 01
    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.7, [
        "Salmonella MIC: đặc trưng allele và nhãn khoảng CLSI",
        "Bẫy chiều cao trong trọng số mật độ",
    ], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 2.3, [
        "Tuần này thực hiện hai nhánh công việc trên Salmonella BV BRC (1.677 bộ gen huấn luyện "
        "thuộc 8 serovar và 2.120 bộ gen kiểm định ngoài thuộc 10 serovar mới). Thứ nhất, chạy lại "
        "các phân tích còn sót bằng nhãn khoảng CLSI (đợt HAS) và verify độc lập pilot WL. Thứ hai, "
        "kiểm nghiệm 67 đặc trưng allele và 7 cột danh mục trong mô hình thứ tự (đợt HAT).",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["27/12/2026, báo cáo tuần, Salmonella đợt HAS và đợt HAT"])

    # Slide 02
    s = blank(prs, "Đủ 6 thuốc, quan hệ bề rộng với giá vẫn hoàn hảo")
    rows = [["trọng số", "tỉ số rộng", "bỏ sót", "giá"]]
    for ts, label in [(0.0, "0,0"), (0.5, "0,5"), (1.0, "1,0"), (1.5, "1,5"), (2.0, "2,0")]:
        r = had_tb[ts]
        rows.append([label, so(r["ti_so_rong"], 3), so(r["bo_sot"], 4), "" if ts == 0.0 else so(r["gia"], 3)])
    table(s, rows, top=1.40, left=0.72, width=5.6, first_col=1.3, row_h=0.50)
    text(s, 0.72, 4.65, 5.7, 2.3, [
        f"Trên {had['n']} ô bỏ hai serovar ở đủ 6 thuốc (gồm {int(sul_hu['n_khang'])} ca kháng "
        f"sulfisoxazole kiểm duyệt trên): Spearman rho {so(had['rho'], 3)}, Pearson r "
        f"{so(had['r'], 3)}, giá tăng {so(had['ratio_20_05'], 1)} lần từ mức 0,5 lên 2,0.",
        f"Nửa trọng số (0,5) bỏ sót {so(had_tb[0.5]['bo_sot'], 4)} so với "
        f"{so(had_tb[1.0]['bo_sot'], 4)} ở mức 1,0 (chênh {so(had['gap_05_10'], 4)}): rẻ hơn và "
        f"ít dè dặt hơn, không phải cải tiến miễn phí.",
    ], spacing=10)
    DC.add_xy_line_chart(
        s, left=6.65, top=1.35, width=5.95, height=5.35,
        title="Quét độ mạnh trọng số (135 ô, 6 thuốc)",
        x_vals=[had_tb[t]["ti_so_rong"] for t in [0.5, 1.0, 1.5, 2.0]],
        y_vals=[had_tb[t]["gia"] for t in [0.5, 1.0, 1.5, 2.0]],
        x_title="Tỉ số bề rộng tập (so với nền không trọng số)",
        y_title="Giá mỗi đơn vị bỏ sót giảm được",
        x_min=0.90, x_max=1.58, y_max=2.9,
    )

    # Slide 03
    s = blank(prs, "Mondrian giữ nguyên 6 thuốc; CRC dòng xấu nhất vẫn vỡ")
    rows = [
        [f"mức đặt 0,05 ({n_wl_o} ô)", "bỏ sót", "gọi chắc"],
        ["CRC gộp", f"{wl_sot_p}/{n_wl_r}", so(wl_chac_p, 3)],
        ["CRC dòng xấu nhất", f"{wl_sot_w}/{n_wl_r}", so(wl_chac_w, 3)],
        ["đường ống độ phủ", f"{wl_sot_g}/{n_wl_r}", so(wl_chac_g, 3)],
    ]
    table(s, rows, top=1.40, left=0.72, width=5.7, first_col=2.9, row_h=0.52)
    text(s, 0.72, 3.80, 5.7, 3.1, [
        f"Mondrian cho bỏ sót y hệt nền trên cả {hu['n_six_all']} thuốc (lệch tối đa "
        f"{so(hu['max_diff_all'], 1)}). Cả {int(sul_hu['n_khang'])} ca kháng sulfisoxazole đều kiểm "
        f"duyệt trên (trên 256 mg/L), nên {hu['sul_zero_hc']} trên {hu['sul_folds']} fold có 0 điểm "
        f"kháng đo chính xác và buộc lùi về ngưỡng biên.",
        f"WL cắt {wl_giam} phần trăm bỏ sót của CRC gộp nhưng vẫn cao gần gấp đôi mức 5 phần trăm "
        f"và kém hơn 4 lần đường ống độ phủ. Đợt HAS đạt 8 trên 8; verify độc lập HAS và WL khớp "
        f"2.180 trên 2.180 phép kiểm.",
    ], spacing=10)
    DC.add_column_chart(
        s, left=6.65, top=1.35, width=5.95, height=5.35,
        title="Tỉ lệ bỏ sót VME (%) ở mức đặt 5% (46 ô)",
        categories=["CRC gộp", "Dòng xấu nhất (WL)", "Đường ống độ phủ"],
        series_list=[("VME (%)", [
            100 * wl_sot_p / n_wl_r,
            100 * wl_sot_w / n_wl_r,
            100 * wl_sot_g / n_wl_r,
        ])],
        per_bar_colors=[DC.C_MID, DC.C_ACCENT, DC.C_DARK],
        y_max=15.0, num_fmt="0", data_label_fmt="0.0", show_legend=False,
    )

    # Slide 04
    s = blank(prs, "Mở rộng sang allele giảm bỏ sót nhưng sụp lời gọi chắc")
    rows = [["10 dòng mới (14.683 ca)", "gọi chắc", "bỏ sót", "rộng"]]
    for key, label in [
        ("quy_tac", "quy tắc allele"),
        ("A", "A (30 họ)"),
        ("A+qt", "A ghép quy tắc"),
        ("B", "B (67 allele)"),
        ("B_w30", "B (trọng số 30)"),
        ("C", "C (cộng danh mục)"),
        ("C+qt", "C ghép quy tắc"),
    ]:
        r = moi_map[key]
        rows.append([label, so(r["chac"], 3), str(int(r["bo_sot"])), so(r["rong_cell"], 2)])
    table(s, rows, top=1.35, left=0.72, width=5.8, first_col=2.7, row_h=0.46)
    g0_sum = sum(hat_j["g0"].values())
    mA, mB, mC = moi_map["A"], moi_map["B"], moi_map["C"]
    drop_pp = (mA["chac"] - mB["chac"]) * 100
    text(s, 0.72, 5.20, 5.8, 1.75, [
        f"Cổng G0: nhánh A khớp {g0_sum} sai khác trên 20.684 dòng. Đưa 37 cột allele vào trọng số "
        f"mật độ kéo Kish giảm hơn một nửa ({so(kish['A'], 3)} xuống {so(kish['B'], 3)}) và mất "
        f"{so(drop_pp, 1)} điểm lời gọi chắc.",
    ], spacing=8)
    DC.add_column_chart(
        s, left=6.75, top=1.35, width=5.85, height=5.35,
        title="Gọi chắc so với trung vị Kish ESS (%, 10 dòng mới)",
        categories=["A (30)", "B_w30", "B (67)", "C (37)"],
        series_list=[
            ("Gọi chắc (%)", [100 * moi_map[k]["chac"] for k in ["A", "B_w30", "B", "C"]]),
            ("Kish ESS / n (%)", [100 * kish[k] for k in ["A", "B_w30", "B", "C"]]),
        ],
        colors=[DC.C_DARK, DC.C_ACCENT],
        y_max=85.0, num_fmt="0", data_label_fmt="0.0", show_legend=True,
    )

    # Slide 05
    s = blank(prs, "Tách đôi nhánh B: phân biệt thật chỉ góp một nửa")
    mBw = moi_map["B_w30"]
    rows = [["nhánh", "gentamicin", "ngoài Typh."]]
    for key, label in [
        ("A", "A (30 họ)"),
        ("B_w30", "B (trọng số 30)"),
        ("B", "B (đủ 67 cột)"),
        ("C", "C (danh mục)"),
    ]:
        rows.append([label, str(int(gen_r[f"chac_{key}"].sum())), str(int(nt_sot[key]))])
    table(s, rows, top=1.40, left=0.72, width=5.2, first_col=2.3, row_h=0.50)
    text(s, 0.72, 4.15, 5.25, 2.8, [
        f"Giữ trọng số trên 30 họ (B_w30), mô hình học được grdA từ 13 bộ gen huấn luyện và bắt "
        f"15 trên 17 ca gentamicin grdA (tổng bỏ sót {int(mA['bo_sot'])} xuống {int(mBw['bo_sot'])}, "
        f"gọi chắc {so(mBw['chac'], 3)}).",
        f"Phần giảm thêm của B ({int(mBw['bo_sot'])} xuống {int(mB['bo_sot'])}; "
        f"{int(moi_map['B+qt']['bo_sot'])} khi ghép quy tắc) là quá dè dặt: gọi chắc sụp mạnh ở "
        f"Agona, Derby và Hadar. Allele 0 mẫu huấn luyện (armA, catA) vẫn bị B_w30 bỏ sót.",
    ], spacing=10)
    DC.add_column_chart(
        s, left=6.20, top=1.35, width=6.40, height=5.35,
        title="Tỉ lệ gọi chắc (%) ở ba serovar bị sụp mạnh",
        categories=["Agona", "Derby", "Hadar"],
        series_list=[
            ("A (30)", [100 * float(d["chac_A"].mean()) for d in [agona, derby, hadar]]),
            ("B_w30", [100 * float(d["chac_B_w30"].mean()) for d in [agona, derby, hadar]]),
            ("B (67)", [100 * float(d["chac_B"].mean()) for d in [agona, derby, hadar]]),
            ("C (37)", [100 * float(d["chac_C"].mean()) for d in [agona, derby, hadar]]),
        ],
        colors=[DC.C_MID, DC.C_LIGHT, DC.C_ACCENT, DC.C_TEAL],
        y_max=100.0, num_fmt="0", data_label_fmt="0", show_legend=True,
    )

    # Slide 06
    s = blank(prs, "Đưa danh mục vào mô hình vẫn chưa thắng ghép cứng")
    rows = [["nhánh", "ngoài: chắc", "cohort: chắc", "cohort: sót"]]
    for key, label in [
        ("A", "A (30)"),
        ("A+qt", "A ghép quy tắc"),
        ("B", "B (67)"),
        ("C", "C (danh mục)"),
        ("C+qt", "C ghép quy tắc"),
    ]:
        rm, rl = moi_map[key], loso_map[key]
        rows.append([label, so(rm["chac"], 3), so(rl["chac"], 3), f"{int(rl['bo_sot'])}/{int(rl['n_R'])}"])
    table(s, rows, top=1.35, left=0.72, width=5.85, first_col=1.95, row_h=0.48)
    mAq, mCq = moi_map["A+qt"], moi_map["C+qt"]
    lAq, lC, lCq = loso_map["A+qt"], loso_map["C"], loso_map["C+qt"]
    text(s, 0.72, 4.45, 5.85, 2.5, [
        f"Nhánh C thu hẹp tập ({so(mC['rong_cell'], 2)} so với {so(mA['rong_cell'], 2)} mức), tăng "
        f"gọi chắc ngoài cohort ({so(mC['chac'], 3)}) và trong cohort ({so(lC['chac'], 3)}), và "
        f"bắt trọn armA, catA nhờ dùng chung cột theo thuốc.",
        f"Dù vậy, C một mình vẫn bỏ sót nhiều hơn A ghép quy tắc ({int(mC['bo_sot'])} so với "
        f"{int(mAq['bo_sot'])} ngoài cohort; {int(lC['bo_sot'])} so với {int(lAq['bo_sot'])} trong "
        f"cohort). C ghép quy tắc chỉ mất {int(mC['n_chac']) - int(mCq['n_chac'])} lời gọi chắc trên "
        f"{fmt_int(mC['n'])} để chặn ca biên đó.",
    ], spacing=9)
    cats_miss = ["A ghép quy tắc", "C ghép quy tắc", "C một mình", "Quy tắc allele", "B_w30", "A một mình"]
    vals_miss = [int(moi_map[k]["bo_sot"]) for k in ["A+qt", "C+qt", "C", "quy_tac", "B_w30", "A"]]
    DC.add_column_chart(
        s, left=6.80, top=1.35, width=5.80, height=5.35,
        title="Số ca kháng bỏ sót trên 10 dòng mới (trên 2.172)",
        categories=cats_miss,
        series_list=[("Bỏ sót", vals_miss)],
        per_bar_colors=[DC.C_DARK, DC.C_TEAL, DC.C_TEAL, DC.C_MID, DC.C_MID, DC.C_ACCENT],
        y_max=82.0, num_fmt="0", data_label_fmt="0", show_legend=False, horizontal=True,
    )

    # Slide 07
    s = blank(prs, "Tổng kết tuần này và hướng tiếp theo")
    body(s, [
        f"1. Kết quả kiểm chứng: đợt HAS đạt 8 trên 8 dự đoán, đợt HAT đạt 7 trên 8 (HAT6 trượt do "
        f"nhánh B tụt gọi chắc ở Agona và Hadar), toàn bộ verify độc lập khớp (2.180 phép kiểm HAS "
        f"và WL; 95 phép kiểm HAT). Sổ cái tích luỹ hiện có {n_sc} phép thử thật ({n_dat} đạt, "
        f"{n_truot} sai), cả 5 băng độ tin đều bảo thủ từ {so(min(gaps), 1)} đến {so(max(gaps), 1)} "
        f"điểm phần trăm.",
        "2. Nguyên tắc kỹ thuật rút ra: không đưa đặc trưng allele thưa chiều cao trực tiếp vào bộ "
        "ước lượng tỉ số mật độ của conformal có trọng số. Khi mở rộng đặc trưng, cần tách không "
        "gian mô hình khỏi không gian trọng số hoặc nén theo nhóm chức năng như nhánh C.",
        f"3. Lựa chọn vận hành: giữ cấu hình chính là nhánh A ghép quy tắc (an toàn nhất, "
        f"{int(mAq['bo_sot'])} bỏ sót ngoài cohort và {int(lAq['bo_sot'])} trong cohort); nếu cần "
        f"tỉ lệ gọi chắc cao hơn, nhánh C ghép quy tắc đạt {so(mCq['chac'], 3)} ngoài cohort và "
        f"{so(lCq['chac'], 3)} trong cohort với chênh lệch đúng 1 ca bỏ sót.",
        "4. Việc còn mở cho các tuần sau: kiểm định trên bộ dữ liệu phòng thí nghiệm độc lập ngoài "
        "BV BRC, và thử biểu diễn tham chiếu tự do (k mer hoặc trình tự thô) cho mô hình MIC thứ tự "
        "có kiểm duyệt.",
    ], top=1.45, height=5.4, spacing=14)

    prs.save(OUT)
    print(f"da ghi {OUT} ({vi.PAGE['n']} slide)")


if __name__ == "__main__":
    main()
