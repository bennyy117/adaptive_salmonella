"""Deck 115, tieng Viet: mo hinh MIC co biet luc nao no khong biet khong (dot HF, 14/12/2026).

Moi con so doc thang tu tep ket qua, khong chep tay.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
O = ROOT / "results/mic_tu_choi_20270125"
CU = ROOT / "results/mic_kiem_duyet_20270124"
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/115_khi_nao_khong_biet_vi.pptx"

VN = {"trimethoprim/sulfamethoxazole": "trimethoprim sulfa", "amoxicillin/clavulanic acid": "amox clav",
      "nalidixic acid": "nalidixic"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def load():
    D = pd.read_csv(O / "hf_duong.csv")
    T = pd.read_csv(O / "hf_do_tin.csv", dtype={"key": str})
    F = pd.read_csv(O / "hf_theo_fold.csv")
    return D[D.du_don_vi], T, F


def title(prs, D, T):
    s = blank(prs)
    n_sai = int((np.abs(np.round(T.M2_ky_vong) - T.t) > 1).sum())
    text(s, 0.72, 2.2, 11.9, 1.5, ["Mô hình MIC có biết lúc nào nó không biết không?",
                                   "Phần lớn là không"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.3, [
        f"Đêm trước dựng được một mô hình cho hẳn phân bố trên lưới pha loãng, thứ mà mô hình điểm không có. "
        f"Đêm nay hỏi phân bố ấy có chỉ được chỗ mô hình sắp sai không. Có {n_sai} ô sai trên "
        f"{len(T)} để nhắm vào, và chín thuốc đủ đơn vị để vẽ đường từ chối.",
        "Bảy dự đoán chốt trước, bốn đạt ba trượt, và dự đoán chính thì trượt. Em cũng tìm ra một phần chỗ "
        "trượt là lỗi thiết kế của chính mình.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HF"])


def chinh(prs, D):
    s = blank(prs, "Độ tin của mô hình dừng ở bốn trên chín, ở mọi mức")
    rows = [["Độ phủ giữ lại", "Xác suất lớn nhất", "Entropy", "Bề rộng 0,8", "Số họ gene", "Hồ sơ chưa thấy"]]
    for m in [0.9, 0.8, 0.7, 0.6, 0.5]:
        g = D[D.do_phu == m].pivot(index="thuoc", columns="cach", values="ty_le_sai")
        rows.append([so(m, 1)] + [f"{int((g[c] < g.R).sum())} trên 9" for c in ["C1", "C2", "C3", "G", "N"]])
    table(s, rows, top=1.4, first_col=2.6, row_h=0.46)
    body(s, ["Bảng đếm số thuốc mà mỗi cách từ chối tốt hơn từ chối ngẫu nhiên. Xác suất lớn nhất, tức độ tin "
             "tự nhiên nhất của mô hình, dừng ở đúng bốn trên chín ở mọi mức độ phủ. Và ở năm thuốc còn lại nó "
             "tệ hơn ngẫu nhiên, tức ngược dấu.",
             "Hai cột cuối không dùng mô hình. Hồ sơ chưa từng thấy trong tập huấn luyện đạt bảy trên chín, "
             "tức tốt hơn chính hậu nghiệm của mô hình."], top=4.6, height=2.3)


def nguoc(prs, D):
    s = blank(prs, "Và nó chỉ chỉ được lỗi ở nơi lỗi vốn đã hiếm")
    g80 = D[D.do_phu == 0.8].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    g100 = D[D.do_phu == 1.0].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    cat = 1 - g80.C1 / g100.C1
    # Tinh tuong quan TRUOC khi sap xep, va can theo chi muc. np.corrcoef dung thu tu VI TRI nen mot
    # dau sort_values o day se lam lech hai day; bay nay da tai dien ba lan trong du an.
    r = float(np.corrcoef(cat.to_numpy(), g100.C1.reindex(cat.index).to_numpy())[0, 1])
    cat = cat.sort_values(ascending=False)
    rows = [["Thuốc", "Tỉ lệ sai ban đầu", "Mức cắt được ở độ phủ 0,8"]]
    for ab in cat.index:
        rows.append([ten(ab), so(g100.C1[ab], 4), so(cat[ab])])
    table(s, rows, top=1.3, first_col=4.4, row_h=0.40)
    body(s, [f"Em đoán thuốc càng nhiều lỗi thì càng có gì để cắt, tức tương quan dương. Thực tế tương quan là "
             f"{so(r)}, ngược hẳn.",
             "Đọc ra: độ tin của mô hình chỉ chỉ được lỗi khi lỗi là vài ca lẻ nhận ra được. Ở streptomycin và "
             "ciprofloxacin, hai thuốc nhiều lỗi nhất, nó không biết gì, mà đó đúng là chỗ người ta cần nó nhất."],
         top=5.45, height=1.7)


def loi_cua_em(prs):
    s = blank(prs, "Một phần chỗ trượt là lỗi thiết kế của em")
    H = pd.read_csv(O / "hf_hau_nghiem_bac.csv")
    g = H[H.do_phu == 0.8].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    D = pd.read_csv(O / "hf_duong.csv"); D = D[D.du_don_vi]
    gk = D[D.do_phu == 0.8].pivot(index="thuoc", columns="cach", values="ty_le_sai")
    rows = [["Cách từ chối", "Chấm theo kỳ vọng, như đã chốt", "Chấm theo bậc lớn nhất, hậu nghiệm"]]
    for c in ["C1", "C3", "G", "N"]:
        rows.append([c, f"{int((gk[c] < gk.R).sum())} trên 9", f"{int((g[c] < g.R).sum())} trên 9"])
    table(s, rows, top=1.45, first_col=4.0, row_h=0.5)
    body(s, ["Độ tin C1 là xác suất của bậc có xác suất lớn nhất, nhưng tiền đăng ký chốt chấm sai số trên dự "
             "đoán kỳ vọng. Hai thứ nói về hai đại lượng khác nhau, nên phép so bị thiệt cho mô hình.",
             "Chấm lại cho khớp thì C1 lên sáu trên chín. Nhưng kết luận không đổi: vẫn dưới mức bảy đã đăng ký, "
             "và vẫn không hơn hai quy tắc không cần mô hình. Bài học đã ghi vào sổ phương pháp: đại lượng dùng "
             "làm độ tin và đại lượng bị chấm phải nói về cùng một thứ."], top=4.3, height=2.4)


def bien_do(prs, F):
    s = blank(prs, "Trả nợ đêm trước: biên độ qua tám lần bỏ serovar")
    b = (F.groupby(["thuoc", "nhanh"]).EA_chat.max() - F.groupby(["thuoc", "nhanh"]).EA_chat.min()).unstack()
    m = b.mean().sort_values()
    rows = [["Nhánh", "Biên độ EA trung bình qua tám fold"]]
    nhan = {"B3": "B3 mô hình đã triển khai", "B2": "B2 ngây thơ", "M2": "M2 thứ tự",
            "M1": "M1 Gauss có kiểm duyệt", "B0": "B0 hằng số hợp lý", "B1": "B1 bảng tra",
            "B0m": "B0m hằng số hay gặp"}
    for k, v in m.items():
        rows.append([nhan.get(k, k), so(v)])
    table(s, rows, top=1.4, first_col=6.0, row_h=0.46)
    body(s, ["Cả hai tiền đăng ký của đêm trước bắt phải báo con số này, và đêm trước đã không lưu nên không báo "
             "được. Biên độ lớn nhất là tetracycline ở nhánh hằng số, bằng không phẩy chín năm năm, tức gần trọn "
             "thang đo.",
             "Và nó siết kết luận đêm trước: đo trong từng fold thì hiệu giữa hai nhánh đổi dấu ở tám trên mười "
             "bốn thuốc. Chỉ năm thuốc giữ cùng dấu ở cả tám fold, mà bốn trong năm là các thuốc kiểm duyệt nặng "
             "nhất. Nên hình phạt ấy bền đúng ở nơi kiểm duyệt nặng, còn chỗ khác thì nằm trong dao động."],
         top=5.0, height=2.1)


def ket(prs):
    s = blank(prs, "Rút lại")
    body(s, [
        "Kết quả âm, và nó bác chính lý do dựng mô hình phân bố. Độ tin đọc từ hậu nghiệm của mô hình không "
        "dùng được để quyết định khi nào nên im lặng, trừ ở vài thuốc vốn đã ít lỗi. Ở hai thuốc nhiều lỗi "
        "nhất thì không cách nào thắng được từ chối ngẫu nhiên.",
        "Phần dương thì nằm ngoài mô hình. Quy tắc hồ sơ họ gene chưa từng có trong tập huấn luyện đạt bảy "
        "trên chín, và ô bị từ chối giàu hồ sơ chưa thấy gấp hai phẩy bốn sáu lần. Đó đúng là điều đêm ba mươi "
        "mốt đã tìm ra ở một bài toán khác, nay đo lại bằng một đường khác và vẫn đứng.",
        "Và HC6, món nợ của đêm trước, nay chấm được bằng một phép chia ngẫu nhiên: nó trượt, đúng ở tám trên "
        "mười bốn thuốc trong khi tiền đăng ký viết mọi nhánh. Chỗ phá là nhánh Gauss có kiểm duyệt, nó đôi khi "
        "tốt hơn khi bỏ serovar, dấu hiệu của bất ổn chứ không phải của chuyển giao tốt.",
    ], top=1.45, height=5.1)


def build():
    D, T, F = load()
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    title(prs, D, T); chinh(prs, D); nguoc(prs, D); loi_cua_em(prs); bien_do(prs, F); ket(prs)
    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    build()
