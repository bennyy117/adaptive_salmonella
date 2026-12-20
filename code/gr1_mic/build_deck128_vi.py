"""Deck 128, tieng Viet: danh muc gene dung, va phep ghep quy tac voi duong ong.
Moi con so doc thang tu tep ket qua."""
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
OUT = ROOT / "slides/128_ghep_quy_tac_vi.pptx"
D = ROOT / "results/mic_sua_danh_muc_20270221"


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    E = pd.read_csv(D / "hae_theo_ca_allele.csv", dtype={"genome": str})
    W = E[E.nhanh == "co_trong_so"].copy()
    N = E[E.nhanh == "nen"]
    W["ghep"] = W.goi_chac_nhay & (W.moi == 0)
    K, KN = W[W.khang == 1], N[N.khang == 1]
    Q = pd.read_csv(D / "quy_tac_gene_allele_theo_thuoc.csv")
    Q0 = pd.read_csv(ROOT / "results/mic_co_che_bo_sot_20270219/quy_tac_gene_theo_thuoc.csv")
    n, nk = int(Q.n.sum()), int(Q.n_khang.sum())

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 1.9, 11.9, 1.8, ["Một mình, đường ống không đáng giá.",
                                   "Ghép với quy tắc gene thì có."], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Chiều nay em so đường ống với quy tắc gene mà ngành đang dùng, nhưng dùng nhầm một bản đồ "
        "thuốc mà dự án đã đính chính từ 08/12. Làm lại bằng danh mục allele đúng thì quy tắc mạnh hơn "
        "hẳn, và đường ống một mình thua về giá. Nhưng hai thứ bỏ sót những ca khác nhau.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026 tối, đợt HAJ và HAK"])

    s = blank(prs, "Bản đồ cũ sai ở đâu")
    body(s, [
        "Bản đồ FAM_DRUG gộp gene theo tiền tố ba chữ. Nó gán aph, tức strA và strB của streptomycin, "
        "cho gentamicin, và bỏ ant(2'')Ia, cơ chế gentamicin thật. Dự án đã ghi đính chính ấy ở dòng "
        "đầu một tệp tóm tắt từ 08/12, và em đã không đọc trước khi dùng.",
        "Hậu quả: 22 ca kháng gentamicin bị xếp vào nhóm thiếu cơ chế trong khi mang allele gentamicin, "
        "17 ca trong số ấy là Saintpaul. Nhóm thiếu cơ chế đúng ra chỉ 24 ca chứ không phải 46.",
        "Nó đẻ ra một kết luận giả: Saintpaul là tầng yếu nhất. Với danh mục đúng, tỉ số trong Saintpaul "
        "là 128 chứ không phải 5,7.",
    ], top=1.5, height=4.8)

    s = blank(prs, "Quy tắc gene đúng mạnh hơn hẳn điều bài đang nói")
    rows = [["", "lời gọi chắc", "bỏ sót"],
            ["quy tắc, bản đồ sai", so(int(Q0.n_chac.sum()) / n, 4), so(int(Q0.n_bo_sot.sum()) / nk, 4)],
            ["quy tắc, danh mục allele", so(int(Q.n_chac.sum()) / n, 4), so(int(Q.n_bo_sot.sum()) / nk, 4)],
            ["đường ống, có trọng số", so(float(W.goi_chac_nhay.mean()), 4), so(float(K.bo_sot.mean()), 4)]]
    table(s, rows, top=1.6, first_col=5.0, row_h=0.75)
    dc = int(Q.n_chac.sum()) - int(W.goi_chac_nhay.sum())
    db = int(Q.n_bo_sot.sum()) - int(K.bo_sot.sum())
    body(s, [f"Đường ống bỏ {dc} lời gọi chắc để bắt thêm {db} ca kháng, tức {round(dc / db)} xét nghiệm "
             f"cho mỗi ca. Con số chiều nay em đưa là 48, vì quy tắc bị làm yếu đi bởi bản đồ sai. Một mình, "
             f"đường ống không đáng giá so với quy tắc đúng."], top=5.0, height=1.6)

    s = blank(prs, "Nhưng hai thứ bỏ sót những ca khác nhau")
    g = W.ghep & (W.khang == 1)
    rows = [["", "lời gọi chắc", "bỏ sót", "số ca bỏ sót"],
            ["đường ống một mình", so(float(W.goi_chac_nhay.mean()), 4), so(float(K.bo_sot.mean()), 4),
             str(int(K.bo_sot.sum()))],
            ["ghép quy tắc với đường ống", so(float(W.ghep.mean()), 4), so(float(g.sum()) / nk, 4),
             str(int(g.sum()))]]
    table(s, rows, top=1.6, first_col=4.6, row_h=0.8)
    body(s, [
        "Chỉ gọi nhạy khi cả hai cùng nói nhạy. Quy tắc bỏ sót ca không mang allele nào; đường ống bỏ sót "
        "một phần những ca ấy, cộng thêm sáu ca mang cơ chế mà vẫn bị gọi chắc. Giao của hai tập bỏ sót "
        "chỉ còn tám.",
        f"Mất {int(W.goi_chac_nhay.sum()) - int(W.ghep.sum())} lời gọi chắc trên {n} để bắt thêm "
        f"{int(K.bo_sot.sum()) - int(g.sum())} ca kháng, tức ba xét nghiệm mỗi ca. Trội đường ống một "
        f"mình ở cả sáu thuốc và cả tám dòng giữ lại. Không tham số, không học gì."],
        top=4.2, height=2.7)

    s = blank(prs, "Phép chữa thống kê chỉ với tới ca mà đặc trưng có mang cơ chế")
    rm = lambda d, mc: float(d[d.moi == mc].bo_sot.mean())
    rows = [["", "ca kháng", "bỏ sót, nền", "bỏ sót, có trọng số"],
            ["mang cơ chế", str(int((K.moi == 1).sum())), so(rm(KN, 1), 4), so(rm(K, 1), 4)],
            ["thiếu cơ chế", str(int((K.moi == 0).sum())), so(rm(KN, 0), 4), so(rm(K, 0), 4)]]
    table(s, rows, top=1.6, first_col=3.4, row_h=0.8)
    body(s, [
        f"Trọng số lớp cắt {round(100 * (1 - rm(K, 1) / rm(KN, 1)))} phần trăm bỏ sót ở nhóm mang cơ "
        f"chế, {round(100 * (1 - rm(K, 0) / rm(KN, 0)))} phần trăm ở nhóm thiếu. Khẳng định chính của "
        f"chiều nay sống qua chỗ sửa, và mạnh hơn: tỉ số nguy cơ {so(rm(K, 0) / rm(K, 1), 1)} lần.",
        "Phần còn lại không phải việc của thống kê. Nó cần đặc trưng mới, và đó là chỗ phép ghép với "
        "danh mục làm được việc mà lớp hiệu chuẩn không làm được."],
        top=4.2, height=2.7)

    prs.save(OUT)
    print(f"da ghi {OUT}")


if __name__ == "__main__":
    main()
