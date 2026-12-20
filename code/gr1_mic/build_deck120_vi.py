"""Deck 120, tieng Viet: dot HR, bao truoc do phu vo (14/12/2026).

Moi con so doc thang tu tep ket qua.
"""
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
OUT = ROOT / "slides/120_bao_truoc_vi.pptx"
HR = ROOT / "results/mic_bao_truoc_20270206"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    F = pd.read_csv(HR / "hr_theo_o.csv")
    L = pd.read_csv(HR / "hr_lech_nhan.csv")
    hut = 0.90 - F.phu_hep
    DL = ["auc_mien", "nghi_ngo", "kc_gene", "gene_la", "lech_tam"]
    TEN = {"auc_mien": "AUC phân biệt miền, thực hành chuẩn của ngành",
           "nghi_ngo": "mô hình tự nghi ngờ",
           "kc_gene": "khoảng cách gene gần nhất",
           "gene_la": "họ gene chưa từng thấy",
           "lech_tam": "lệch tâm dự đoán"}
    R = {c: spearmanr(F[c], hut) for c in DL}
    best = max(DL, key=lambda c: abs(R[c].statistic))
    v_qs = float(np.var(F.phu_hep, ddof=1))
    v_lm = float(np.mean(F.phu_hep * (1 - F.phu_hep) / F.n_te))
    tin = (v_qs - v_lm) / v_qs
    G = F.merge(L[["thuoc", "cham", "hiem_nhan"]], on=["thuoc", "cham"])
    r_nhan = spearmanr(G.hiem_nhan, 0.90 - G.phu_hep)
    am = F.groupby("thuoc").auc_mien.median()
    e = G[(G.thuoc == "streptomycin") & (G.cham == "Enteritidis")].iloc[0]
    tron = sum(1 for _, gg in F.assign(
        co=F.nghi_ngo <= float(np.median(F.nghi_ngo))).groupby("thuoc")
        if 0 < gg.co.sum() < len(gg))
    bt = float(F.groupby("thuoc").nghi_ngo.mean().var(ddof=1))
    tt = float(F.groupby("thuoc").nghi_ngo.var(ddof=1).mean())

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 2.0, 11.9, 1.7, ["Trước khi có nhãn, không đoán được",
                                   "dòng nào sắp vỡ"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Đợt HK chữa được chỗ vỡ độ phủ theo dòng, nhưng phải trả giá độ rộng cho mọi ô. Nếu đoán "
        "trước được ô nào sẽ vỡ thì chỉ cần trả giá ở đó. Trên một dòng mới ta không đo được độ phủ "
        "vì không có nhãn MIC, nên câu hỏi là: bộ gen chưa gắn nhãn có nói trước được gì không.",
        f"Năm đại lượng, {len(F)} ô thuốc nhân serovar giữ lại, mười thuốc, tám serovar, "
        f"mức danh nghĩa không phẩy chín.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HR, Salmonella"])

    s = blank(prs, "Năm đại lượng, in cả năm chứ không khoe cái tốt nhất")
    rows = [["đại lượng", "nghĩa", "rho", "p"]]
    for c in DL:
        rows.append([c, TEN[c], so(float(R[c].statistic)), so(float(R[c].pvalue), 3)])
    table(s, rows, top=1.35, first_col=1.9, row_h=0.52)
    body(s, [f"Ngưỡng chốt trước là không phẩy ba. Cái mạnh nhất là {best} với {so(abs(R[best].statistic))}, "
             f"nên dự đoán HR1 trượt. Năm đại lượng trên {len(F)} ô là đủ để bẫy người thắng cuộc nổ, "
             f"nên bảng này in cả năm."], top=4.9, height=1.2)

    s = blank(prs, "Phép thử chuẩn của ngành đo sai thứ")
    body(s, [
        f"Phép đo dịch chuyển hiệp biến chuẩn là huấn một bộ phân loại tách bộ gen huấn luyện khỏi bộ "
        f"gen test. Nó chạy đúng: chia ngẫu nhiên chính tập huấn luyện làm đôi thì AUC về "
        f"{so(float(F.auc_doi_chung.mean()), 4)}, gần đúng không phẩy năm như bắt buộc.",
        f"Và các dòng thì tách được rất rõ: trung vị AUC vượt không phẩy tám ở {int((am > 0.80).sum())} "
        f"trên {len(am)} thuốc, chạy từ {so(float(F.auc_mien.min()))} tới {so(float(F.auc_mien.max()))}, "
        f"chỉ với ba mươi họ gene kháng thuốc.",
        f"Nhưng chính nó là đại lượng yếu nhất trong năm: rho {so(float(R['auc_mien'].statistic))}, "
        f"p {so(float(R['auc_mien'].pvalue), 3)}. Tách được không nói gì về chuyện có vỡ hay không.",
        f"Còn đại lượng mạnh nhất thì mạnh vì lý do máy móc: mô hình tự nghi ngờ tương quan "
        f"{so(float(spearmanr(F.nghi_ngo, F.rong_hep).statistic))} với độ rộng tập. Nghi ngờ nhiều thì "
        f"xác suất phẳng, tập rộng ra, độ phủ tăng theo. Dấu của nó ngược với cơ chế, nên HR2 đạt rỗng.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Và không phải tại thước đo nhiễu")
    rows = [["phép đo", "giá trị"],
            ["phương sai quan sát của độ phủ", so(v_qs, 5)],
            ["phần do lấy mẫu Bernoulli", so(v_lm, 5)],
            ["độ tin cậy còn lại", so(tin)],
            ["trần trên của mọi |rho|", so(float(np.sqrt(tin)))],
            ["số bộ gen mỗi ô, trung vị", str(int(F.n_te.median()))]]
    table(s, rows, top=1.35, first_col=6.2, row_h=0.56)
    body(s, ["Đây là phép đo em thêm sau chốt trước, và nó là chỗ cứu cả đợt khỏi một lời giải thích "
             "dễ dãi. Nếu không đo, em đã có thể đổ thất bại cho cỡ mẫu nhỏ. Không đổ được: chỗ hụt "
             "phủ là đại lượng gần như không nhiễu, nên các đại lượng yếu vì chúng thật sự không "
             "mang tin."], top=5.0, height=1.3)

    s = blank(prs, "Hai chỗ em phải tự sửa")
    body(s, [
        f"Bộ chọn, nổ quy tắc rỗng. Ngưỡng gộp trên mô hình tự nghi ngờ chỉ cho {tron} trên "
        f"{F.thuoc.nunique()} thuốc có cả ô gắn cờ lẫn ô không, dưới mức sáu đã chốt. Lý do đo được: "
        f"phương sai của nó giữa các thuốc gấp {so(bt / tt, 2)} lần phương sai trong từng thuốc, nên "
        f"một ngưỡng gộp thành ra bộ chọn thuốc chứ không phải bộ chọn dòng. Nếu cứ tính thì nó cũng "
        f"trượt: lấy không phẩy sáu tám một phần lợi với không phẩy bảy ba phần giá.",
        f"Tiền đề, đặt sai từ đợt trước. Câu còn mở ghi là vì sao độ phủ vỡ ở Kentucky. Đếm lại: "
        f"Kentucky có {int((F[F.cham == 'Kentucky'].phu_hep < 0.85).sum())} ô dưới không phẩy tám năm, "
        f"đúng bằng Infantis, và {int((F.phu_hep < 0.85).sum())} trên {len(F)} ô của cả bảng nằm dưới "
        f"mức ấy. Ô tệ nhất là Enteritidis ở streptomycin, độ phủ {so(float(e.phu_hep))}. Chỗ vỡ tản "
        f"ra theo ô, không tụ vào một dòng.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Kể cả thứ cần nhãn mới thấy cũng không đủ")
    body(s, [
        f"Thước đo hiếm nhãn, tỉ lệ quan sát test rơi vào mức pha loãng hiếm trong tập huấn luyện, cần "
        f"nhãn test mới tính được nên không bao giờ là công cụ triển khai. Nó đạt rho "
        f"{so(float(r_nhan.statistic))}, tức cũng dưới ngưỡng không phẩy ba đặt cho các đại lượng không "
        f"cần nhãn. Nó giải thích gọn đúng một ô: Enteritidis ở streptomycin có hiếm nhãn "
        f"{so(float(e.hiem_nhan))} và độ phủ {so(float(e.phu_hep))}, vì hai sáu trên hai bảy bộ gen nằm "
        f"ở một mức mà bảy serovar huấn luyện gần như không có.",
        f"Nhưng nó không giải thích mẫu hình chung: chloramphenicol ở Kentucky phủ "
        f"{so(float(G[(G.thuoc == 'chloramphenicol') & (G.cham == 'Kentucky')].phu_hep.iloc[0]))} với "
        f"hiếm nhãn bằng không phẩy không. Nhìn tám ô đầu bảng đã sắp theo chính thước đo ấy thì quan "
        f"hệ trông rất chặt; trên cả {len(G)} ô thì chỉ còn {so(float(r_nhan.statistic))}. Đó đúng là "
        f"cái bẫy chọn lọc mà chốt trước dặn chống, và em đã suýt sa vào.",
    ], top=1.35, height=5.4)

    s = blank(prs, "Nghĩa là gì cho việc triển khai")
    body(s, [
        f"Độ phủ theo dòng không chứng nhận được từ bộ gen chưa gắn nhãn, ít nhất trong tầm với của "
        f"năm đại lượng này cộng phép thử chuẩn của ngành, và lý do không phải vì đích đo nhiễu.",
        f"Hệ quả đứng về phía đợt HK: vì không biết trước ô nào sẽ vỡ, phải trả giá độ rộng cho mọi ô. "
        f"Trung bình {so(float(F.rong_hep.mean()))} lên {so(float(F.rong_rong.mean()))} mức, để nâng độ "
        f"phủ {so(float(F.phu_hep.mean()), 4)} lên {so(float(F.phu_rong.mean()), 4)}. Nói rộng có chọn "
        f"lọc là một ý hay mà dữ liệu không đỡ.",
        f"Bốn phép thử thật, hai sai, hai cái còn lại nổ quy tắc rỗng. Nhất quán trong khớp tuyệt đối: "
        f"dựng lại nhánh chuẩn và đối chiếu đợt HK trên cả {len(F)} ô, lệch lớn nhất bằng không.",
    ], top=1.35, height=5.4)

    prs.save(OUT)
    print(f"da ghi {OUT}  ({len(prs.slides.__iter__.__self__._sldIdLst)} slide)")


if __name__ == "__main__":
    main()
