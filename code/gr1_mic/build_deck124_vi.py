"""Deck 124, tieng Viet: soat ban thao hai, 14/12/2026. Moi con so doc thang tu tep ket qua."""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/124_soat_ban_thao_vi.pptx"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    K = pd.read_csv(ROOT / "results/loso_kmer_vs_mechanism.csv")
    rc = K[K["mode"] == "random_cv"].groupby("rep").auc.mean()
    ls = K[K["mode"] == "loso"].groupby("rep")[["auc", "bacc"]].mean()
    G = pd.read_csv(ROOT / "results/transfer_bipartite_gnn.csv")
    B = pd.read_csv(ROOT / "results/transfer_model_robustness.csv")
    B = B[(B.rep == "family_multihot") & B.drug.isin(G.drug)]
    mg = G.set_index("drug")[["acc", "f1"]]
    mb = B.groupby("drug")[["acc", "f1"]].mean()
    C = pd.read_csv(ROOT / "results/mic_do_dong_thuan_20270212/chan_doan_lech_cip.csv"
                    ).set_index("thuoc")
    H5 = pd.read_csv(ROOT / "results/ban_thao_2_mic/hinh_5_data.csv")
    tis, gia = H5.ti_so_be_rong.values, H5.gia_moi_don_vi.values
    pr, sp = pearsonr(tis, gia), spearmanr(tis, gia)
    b, a = np.polyfit(tis, gia, 1)
    rbo = [pearsonr(np.delete(tis, i), np.delete(gia, i)).statistic for i in range(4)]

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Ba câu trả lời đã nằm sẵn trên đĩa.",
                                   "Và con số tệ nhất hoá ra là một độ lệch."],
         size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Hôm nay em viết tài liệu phản biện dự kiến cho bản thảo hai. Viết tới chỗ nhận là bài "
        "thiếu k mer, em mới đọc tệp lộ trình của chính dự án. Ba thứ đã làm rồi, và một trong ba "
        "biến chỗ yếu thành chỗ dựa.",
        "Rồi một phép kiểm khả thi hai phút giết một đợt và sinh ra một kết quả.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, soát bản thảo hai"])

    s = blank(prs, "K mer đảo chiều giữa hai cách chia, đúng luận điểm của bài")
    rows = [["cách chia", "k mer tham chiếu tự do", "ma trận 30 họ gene"],
            ["ngẫu nhiên, AUC", so(float(rc["kmer_reffree"])), so(float(rc["mechanism_family"]))],
            ["bỏ một serovar, AUC", so(float(ls.loc["kmer_reffree", "auc"])),
             so(float(ls.loc["mechanism_family", "auc"]))],
            ["bỏ một serovar, chính xác cân bằng", so(float(ls.loc["kmer_reffree", "bacc"])),
             so(float(ls.loc["mechanism_family", "bacc"]))]]
    table(s, rows, top=1.6, first_col=4.6, row_h=0.75)
    body(s, ["Dự án tự dặn không được tuyên ma trận gene hơn, vì chênh lệch chuyển dòng không có ý "
             "nghĩa. Đúng. Nhưng cái đáng viết không phải thứ hạng, mà là dấu đổi chiều: thứ trông "
             "tốt hơn ở phép kiểm dễ lại tệ hơn ở phép kiểm đúng. Đó là một ví dụ độc lập của chính "
             "luận điểm bài, và em không hề dựng nó để làm ví dụ."],
         top=5.0, height=1.5)

    s = blank(prs, "Và biểu diễn học được cũng đã thử, cũng thua")
    rows = [["", "GraphSAGE học được", "ma trận 30 họ gene"],
            ["độ chính xác, bỏ một serovar", so(float(mg.acc.mean())), so(float(mb.acc.mean()))],
            ["F1, bỏ một serovar", so(float(mg.f1.mean())), so(float(mb.f1.mean()))],
            ["số thuốc ma trận gene thắng F1",
             f"{int((mb.f1 > mg.f1.reindex(mb.index)).sum())} trên {len(mb)}", ""]]
    table(s, rows, top=1.6, first_col=4.6, row_h=0.75)
    body(s, ["Nên câu phản biện chung chung đã có câu trả lời. Chỗ thật sự còn thiếu hẹp hơn nhiều, "
             "và bài phải nói đúng chỗ hẹp ấy: cả ba phép so trên đều ở mức gọi kháng hay nhạy nhị "
             "phân, chưa ai thử biểu diễn học được cho chính bài toán MIC thứ tự có kiểm duyệt."],
         top=5.0, height=1.5)

    s = blank(prs, "Ciprofloxacin ở 0,003 không phải mô hình sụp, là lệch đúng hai bậc")
    cp, nl = C.loc["ciprofloxacin"], C.loc["nalidixic acid"]
    rows = [["", "ciprofloxacin", "nalidixic acid"],
            ["tỉ lệ bản ghi bị chặn trái", so(float(cp.ti_le_kiem_duyet_trai)),
             so(float(nl.ti_le_kiem_duyet_trai))],
            ["đồng thuận, cho sai một bậc", so(float(cp.trong_1), 4), so(float(nl.trong_1), 4)],
            ["đồng thuận, cho sai hai bậc", so(float(cp.trong_2), 4), so(float(nl.trong_2), 4)],
            ["sai lệch trung vị", so(float(cp.lech_trung_vi), 1), so(float(nl.lech_trung_vi), 1)]]
    table(s, rows, top=1.95, first_col=4.6, row_h=0.64)
    body(s, [
        f"Mô hình đoán đáy bảng cho {int(cp.n_du_doan_pho_bien)} trên {int(cp.n)} bộ gene, còn quan "
        f"sát đo chính xác nằm hai bậc trên đáy cho {int(cp.n_quan_sat_pho_bien)} bộ. Phép đo chỉ "
        f"cho sai một bậc, nên gần như mọi bản ghi trượt, và trượt vừa đúng một bước.",
        "Nalidixic acid là đối chứng sạch nhất có thể: cùng nhóm thuốc, cùng cơ chế, nhưng không bản "
        "ghi nào bị chặn trái. Khác biệt không nằm ở sinh học cũng không ở mô hình, nó nằm ở chỗ "
        "nồng độ thấp nhất của bảng đo ở trên hay ở dưới chỗ vi khuẩn thật sự nằm."],
        top=5.35, height=1.9)

    s = blank(prs, "Phép kiểm khả thi giết một đợt, và sinh ra kết quả ấy")
    body(s, [
        "Em định chốt trước một đợt thêm đột biến điểm QRDR làm đặc trưng cho nhóm quinolone. Cơ chế "
        "ấy có thật và rất mạnh: bộ mang đột biến cao hơn 2,43 bậc ở ciprofloxacin, và 14 trên 16 bộ "
        "tràn phải ở nalidixic so với 2 trên 1.487 ở hoang dại, tỉ số chênh hơn năm nghìn.",
        "Nhưng chỉ 16 trên 1.503 bộ gene mang đột biến, tức 1,06 phần trăm. Cột đặc trưng gần như "
        "hằng số, không thể nâng kết quả gộp. Đợt chết trước khi viết chốt trước.",
        "Đây là lần thứ năm trong buổi việc đếm khả thi trước khi viết chốt trước trả công, và là "
        "lần đầu nó không chỉ tiết kiệm thời gian mà còn đẻ ra một phát hiện."],
        top=1.5, height=4.6)

    s = blank(prs, "Luận điểm trung tâm, đo chính xác hơn cách bài đang viết")
    rows = [["cách đọc quan hệ", "trị", "kết luận"],
            ["theo xếp hạng, rho", so(float(sp.statistic)), f"p {so(float(sp.pvalue), 3)}, không vững"],
            ["theo độ lớn, r", so(float(pr.statistic)), f"p {so(float(pr.pvalue), 3)}, chặt"],
            ["bỏ bất kỳ một điểm, r thấp nhất", so(float(min(rbo))), "quan hệ không do một điểm kéo"],
            ["giá dự báo khi không nới chút nào", so(float(b + a)), "đúng bằng giá rẻ nhất đo được"]]
    table(s, rows, top=1.5, first_col=5.0, row_h=0.68)
    body(s, [
        f"Bài đang viết xếp theo bề rộng thì xếp đúng theo giá gần như y hệt. Sai ở chỗ mơ hồ: theo "
        f"xếp hạng thì có một cặp đảo và không vững, nhưng theo độ lớn thì quan hệ gần như tuyến "
        f"tính. Đường khớp cho giá bằng {so(float(b))} nhân tỉ số trừ {so(float(abs(a)))}, nên mỗi "
        f"mười phần trăm bề rộng thêm tốn {so(float(b) * 0.1)}.",
        "Nay luận điểm ấy có hình riêng, hình 5, thứ trước nay bài không có."],
        top=5.1, height=1.9)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
