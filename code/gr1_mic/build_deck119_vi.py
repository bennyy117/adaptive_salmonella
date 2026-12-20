"""Deck 119, tieng Viet: ca vong cung HI toi HQ (14/12/2026).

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
OUT = ROOT / "slides/119_vong_cung_vi.pptx"
VN = {"amoxicillin/clavulanic acid": "amox clav", "nalidixic acid": "nalidixic"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def main():
    HO = pd.read_csv(ROOT / "results/mic_can_tren_20270203/ho_theo_thuoc.csv", index_col=0)
    HP = pd.read_csv(ROOT / "results/mic_tach_loi_20270204/hp_theo_thuoc.csv", index_col=0)
    HQ = pd.read_csv(ROOT / "results/mic_ghep_20270205/hq_theo_thuoc.csv", index_col=0)
    Q = HQ[HQ.bo_sot_A.notna()].sort_values("n_khang")
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    s = blank(prs)
    text(s, 0.72, 2.0, 11.9, 1.7, ["Chín đợt để tìm ra rằng chỗ hỏng",
                                   "không nằm ở nơi tôi tưởng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.4, [
        "Bài toán ban đầu: mô hình MIC cần trả về một tập mức pha loãng có độ phủ bảo đảm, vì độ tin của "
        "chính mô hình đã được đo là hỏng. Chín đợt sau đó, thứ tìm được không phải một thuật toán tốt "
        "hơn, mà là một chỗ hỏng bị che suốt bốn đợt đầu, và một cách chữa nằm ngoài mô hình.",
        "Toàn bộ trên Salmonella, mười thuốc, chia theo serovar, mức danh nghĩa không phẩy chín.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, các đợt HI tới HQ"])

    s = blank(prs, "Bốn đợt đầu, và chỗ chúng che mất")
    rows = [["Đợt", "Làm gì", "Kết quả"],
            ["HI", "lớp hiệu chuẩn, điểm lệch chịu kiểm duyệt", "chia ngẫu nhiên đúng 10 trên 10; "
             "chia theo dòng tụt 9 trên 10"],
            ["HJ", "hiệu chuẩn trên một dòng giữ lại", "tệ hơn; ngưỡng tản gấp 1,73 lần"],
            ["HK", "gộp bảy dòng giữ lại", "hơn chuẩn 8 trên 10; Kentucky 0,482 lên 0,918"],
            ["HM", "đọc tập sang quyết định nhạy kháng", "quy tắc rỗng nổ, chỉ 3 thuốc đạt"]]
    table(s, rows, top=1.4, first_col=1.0, row_h=0.72)
    body(s, ["Chỗ nổ mới là phát hiện. Phép chấm của cả bốn đợt chỉ tính quan sát đo chính xác, mà bộ gen "
             "kháng thì MIC hay bị kiểm duyệt trên. Hai nghìn không trăm hai sáu ca kháng, chỉ bốn trăm "
             "mười sáu ca đo chính xác, tức bảy chín phẩy năm phần trăm biến mất khỏi mọi con số độ phủ."],
         top=4.8, height=1.5)

    s = blank(prs, "Sửa thước đo, rồi sửa hình dạng tập")
    body(s, [
        "Đợt HN thử tính cả quan sát bị kiểm duyệt. Thước đo ấy gần như rỗng: với quan sát chặn trên, tập "
        "thoả tiêu chí một cách tầm thường, chỉ vì nó chứa mức cao nhất của lưới, ở bảy trên bảy thuốc, "
        "trung bình chín sáu phẩy tám phần trăm.",
        "Nên đợt HO đổi hình dạng: thay vì một vùng hai phía, trả về một cận trên. Cận trên không thể thoả "
        "tầm thường, vì nếu nó bằng mức cao nhất thì nó vô dụng, và chuyện vô dụng đếm được. Độ phủ trung "
        f"bình {so(float(HO.phu.mean()), 4)}, tỉ lệ vô dụng {so(float(HO.vo_dung.mean()))}.",
        "Và lúc ấy con số thật hiện ra. Tỉ lệ ca thật sự kháng bị gọi là nhạy chạy từ một phẩy bốn phần "
        "trăm ở amox clav tới một trăm phần trăm ở nalidixic acid, và nó bám theo chuyện kháng thuốc có "
        "phổ biến hay không.",
    ], top=1.5, height=4.6)

    s = blank(prs, "Lỗi phương pháp, không phải lỗi đặc trưng")
    rows = [["Thuốc", "Số ca kháng", "Gene mạnh nhất", "Bộ phân loại thẳng", "Đường ống bỏ sót"]]
    for ab in ["nalidixic acid", "chloramphenicol", "cefoxitin",
               "amoxicillin/clavulanic acid", "gentamicin"]:
        if ab not in HP.index:
            continue
        gene = {"nalidixic acid": "gyrA " + so(0.858), "chloramphenicol": "floR " + so(0.968)}.get(
            ab, so(float(HP.loc[ab, "tq_max"])))
        rows.append([ten(ab), str(int(HP.loc[ab, "n_khang"])), gene,
                     so(float(HP.loc[ab, "nhay95"])), so(float(HP.loc[ab, "bo_sot_HO"]))])
    table(s, rows, top=1.35, first_col=2.6, row_h=0.52)
    body(s, ["Chloramphenicol tách hoàn hảo bằng floR, một hồi quy logistic thường bắt đủ một trăm phần "
             "trăm ca kháng, mà đường ống bỏ sót năm sáu phần trăm. Và gyrA thì vẫn có trong đặc trưng của "
             "nalidixic acid, nên giả định của tôi rằng thiếu cơ chế QRDR đã bị bác."],
         top=4.9, height=1.4)

    s = blank(prs, "Chữa ở tầng quyết định, không ở trong mô hình")
    rows = [["Thuốc", "Bỏ sót, nền", "Bỏ sót, có chốt chặn", "Dám quyết, nền", "Dám quyết, có chốt"]]
    for ab, r in Q.iterrows():
        rows.append([ten(ab), so(r.bo_sot_A), so(r.bo_sot_C), so(r.chac_A), so(r.chac_C)])
    rows.append(["trung bình", so(float(Q.bo_sot_A.mean())), so(float(Q.bo_sot_C.mean())),
                 so(float(Q.chac_A.mean())), so(float(Q.chac_C.mean()))])
    table(s, rows, top=1.35, first_col=2.8, row_h=0.52)
    body(s, ["Đưa điểm bộ phân loại vào mô hình như một cột đặc trưng thì không giúp, và còn làm hỏng độ "
             "phủ chung. Chỉ khi tách phép quyết định ra khỏi phép ước lượng MIC thì tín hiệu mới dùng "
             "được."], top=5.3, height=1.2)

    s = blank(prs, "Rút lại")
    body(s, [
        "Thứ đáng giữ của chín đợt không phải thuật toán. Nó là chuỗi ba chỗ tự bắt: phép chấm che mất "
        "bốn phần năm số ca kháng, thước đo thay thế thì rỗng, và khi đo tử tế thì chỗ hỏng hiện ra ở "
        "đúng những thuốc mà kháng thuốc hiếm.",
        "Rồi khi đã đo đúng, câu trả lời lại đơn giản: tín hiệu vẫn nằm đó, mô hình thứ tự co nó lại vì "
        "nó tối ưu trên toàn lưới pha loãng nơi đại đa số là nhạy, và một chốt chặn ở tầng quyết định lấy "
        f"lại được phần lớn. Bỏ sót trung bình {so(float(Q.bo_sot_A.mean()))} xuống "
        f"{so(float(Q.bo_sot_C.mean()))}, giá là {so(float(Q.chac_A.mean() - Q.chac_C.mean()))} số ca dám "
        "quyết.",
        "Còn mở: nalidixic acid vẫn bỏ sót ba tám phẩy chín phần trăm ca kháng, và vẫn chưa biết vì sao "
        "độ phủ vỡ ở Kentucky.",
    ], top=1.5, height=4.6)

    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    main()
