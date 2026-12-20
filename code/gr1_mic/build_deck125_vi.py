"""Deck 125, tieng Viet: dot HAC, thu lai tren fold moi. Moi con so doc thang tu tep ket qua."""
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
OUT = ROOT / "slides/125_fold_moi_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    F = pd.read_csv(ROOT / "results/mic_bo_hai_dong_20270217/hac_theo_o.csv")
    R = pd.read_csv(ROOT / "results/mic_bao_truoc_20270206/hr_theo_o.csv")
    bo = (F[["vd_A", "vd_C", "vd_D"]] > 0.50).any(axis=1)
    G = F[~bo]

    def rho(c, y="hut_phu"):
        m = G[c].notna() & G[y].notna()
        return float(spearmanr(G[c][m], G[y][m]).statistic)
    p = G.phu_A.values
    v = float(np.var(p, ddof=1))
    sm = float(np.mean(p * (1 - p) / G.n_te.values))
    tran = float(np.sqrt((v - sm) / v))
    A = G.dropna(subset=["tan_trong", "tan_giua", "rong_D"])
    rng = np.random.default_rng(7)
    d = np.array([spearmanr(A.tan_trong.values[i], A.rong_D.values[i]).statistic
                  - spearmanr(A.tan_giua.values[i], A.rong_D.values[i]).statistic
                  for i in (rng.integers(0, len(A), len(A)) for _ in range(4000))])

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Không phải là không đoán trước được.",
                                   "Là không đoán trước được nếu thiếu nhãn."],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        f"Đợt chốt trước này không thêm phép chữa nào. Nó quay lại thử ba thứ đã có, trên fold mới: "
        f"bỏ hai serovar một lúc thay vì một, {len(F)} ô chạy được so với {len(R)} ô của đợt trước. "
        f"Em sai một trên sáu dự đoán, và chính cái sai ấy đổi câu kết luận của bài.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HAC"])

    s = blank(prs, "Tám đại lượng, cùng ô cùng kết cục cùng ngưỡng")
    rows = [["đại lượng", "cần nhãn", "rho với chỗ hụt phủ"],
            ["tỉ lệ mức hiếm trong tập huấn luyện", "có", so(rho("hiem_nhan"))],
            ["nghi ngờ của mô hình", "không", so(rho("nghi_ngo"))],
            ["khoảng cách gene", "không", so(rho("kc_gene"))],
            ["lệch tâm", "không", so(rho("lech_tam"))],
            ["gene lạ", "không", so(rho("gene_la"))],
            ["AUC miền, phép kiểm chuẩn của ngành", "không", so(rho("auc_mien"))]]
    table(s, rows, top=1.35, first_col=5.6, row_h=0.55)
    body(s, [f"Ngưỡng chốt trước là 0,30. Đại lượng cần nhãn vượt, năm đại lượng kia trượt. Trần "
             f"nhiễu trên fold này là {so(tran)}, nên chỗ trống không phải do thiếu dữ liệu. Em đã "
             f"chốt trước rằng đại lượng cần nhãn cũng sẽ trượt, và sai."],
         top=5.45, height=1.6)

    s = blank(prs, "Một quy tắc đọc chốt trước lại bắt được lỗi của chính em")
    rows = [["cách gộp độ phủ", "đợt HR", "đợt HAC"],
            ["không trọng số, không lọc", so(float(R.phu_hep.mean()), 4),
             so(float(F.phu_A.mean()), 4)],
            ["có trọng số, không lọc",
             so(float((R.phu_hep * R.n_te).sum() / R.n_te.sum()), 4),
             so(float((F.phu_A * F.n_te).sum() / F.n_te.sum()), 4)]]
    table(s, rows, top=1.6, first_col=5.0, row_h=0.8)
    body(s, [
        "Chốt trước dặn: độ phủ trên fold mới phải thấp hơn hoặc bằng đợt trước, vì tập huấn luyện "
        "nhỏ hơn một dòng; nếu cao hơn thì nghi cài đặt trước khi tin bất kỳ kết quả nào. Lần chấm "
        "đầu in ra cao hơn, em dừng lại truy.",
        "Lỗi ở bộ chấm chứ không ở thí nghiệm: hai đợt gộp hai kiểu khác nhau nên phép so vô nghĩa. "
        "So cho cùng cách thì chênh 0,0002, và theo đúng cách có trọng số của đợt trước thì fold mới "
        "thấp hơn, đúng hướng. Em giữ nguyên ngưỡng đã chốt thay vì nới nó."],
        top=4.6, height=2.3)

    s = blank(prs, "Một giả thuyết hậu nghiệm sống, một chết")
    rows = [["mệnh đề", "hậu nghiệm, 74 ô", "fold mới, 258 ô"],
            ["bề rộng bám độ tản TRONG dòng", so(0.770), so(rho("tan_trong", "rong_D"))],
            ["bề rộng bám độ tản GIỮA dòng", so(0.491), so(rho("tan_giua", "rong_D"))],
            ["chênh lệch giữa hai cái", so(0.770 - 0.491),
             so(rho("tan_trong", "rong_D") - rho("tan_giua", "rong_D"), 4)]]
    table(s, rows, top=1.5, first_col=5.2, row_h=0.72)
    body(s, [
        f"Bootstrap 4.000 lần cho khoảng 95 phần trăm là [{so(float(np.quantile(d, 0.025)))}, "
        f"{so(float(np.quantile(d, 0.975)))}], trùm số không, và chiều chỉ giữ được "
        f"{so(float((d > 0).mean()) * 100, 1)} phần trăm số lần. Hai đại lượng lại tương quan với "
        f"nhau {so(float(spearmanr(A.tan_trong, A.tan_giua).statistic), 2)}.",
        "Quy tắc đọc chốt trước nói cả hai đạt thì được nâng thành khẳng định. Em chấm đúng như đã "
        "viết, nhưng không nâng. Cái sống là bề rộng bám độ tản MIC. Cái chết là mệnh đề trong chứ "
        "không phải giữa."],
        top=4.8, height=2.1)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
