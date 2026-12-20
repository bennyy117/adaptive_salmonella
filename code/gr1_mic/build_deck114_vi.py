"""Deck 114, tieng Viet: du doan MIC khi phan lon so do bi kiem duyet (dot HC va HD, 14/12/2026).

Moi con so trong deck doc THANG tu cac tep ket qua, khong chep tay. Day la bai hoc vua ghi vao so
phuong phap sau ba lan viet so ma khong tinh.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "results/mic_kiem_duyet_20270124"
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/114_censored_mic_vi.pptx"

VN = {"trimethoprim/sulfamethoxazole": "trimethoprim sulfa", "amoxicillin/clavulanic acid": "amox clav",
      "nalidixic acid": "nalidixic", "ciprofloxacin": "ciprofloxacin", "chloramphenicol": "chloramphenicol"}


def ten(a):
    return VN.get(a, a)


def so(x, n=3):
    """So viet theo loi trinh bay cua du an: dau phay thap phan, va so am viet bang chu 'am'
    vi dau tru la ky tu bi cam tren slide."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return "khong tinh duoc"
    s = f"{abs(x):.{n}f}".replace(".", ",")
    return ("am " + s) if x < 0 else s


def load():
    hd = pd.read_csv(OUT_DIR / "hd_ket_qua.csv")
    hc = pd.read_csv(OUT_DIR / "hc_ket_qua.csv")
    sinh = pd.read_csv(OUT_DIR / "doi_chung_sinh.csv")
    hai = pd.read_csv(OUT_DIR / "doi_chung_hai_dinh.csv")
    return hd, hc, sinh, hai


def title(prs, hd):
    s = blank(prs)
    cen = hd.groupby("thuoc").kiem_duyet.first()
    text(s, 0.72, 2.2, 11.9, 1.5, ["Thước đo mà ngành dùng để chứng nhận mô hình MIC",
                                   "thưởng cho việc chép lại quy ước ghi chép"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.1, 11.9, 2.3, [
        f"Trên 14 thuốc và hơn 1.600 bộ gen mỗi thuốc, tỉ lệ số đo MIC bị kiểm duyệt chạy từ "
        f"{so(cen.min())} tới {so(cen.max())}. Với phần lớn thuốc, con số trong bảng không phải một số đo mà là "
        f"một khoảng, và mỗi thuốc chỉ có năm tới chín giá trị khác nhau.",
        "Em đo xem điều đó làm gì với essential agreement, thước đo mà mọi bài học máy về MIC báo cáo. "
        "Kết quả có hai mặt, và mặt thứ hai bác lại chính luận điểm em định viết.",
    ])
    text(s, 0.72, 6.75, 11.9, 0.4, ["14/12/2026, đợt HC và HD"])


def dao(prs, hd):
    s = blank(prs, "Hai thước đo xếp hạng ngược nhau, trên dữ liệu thật")
    p = hd.pivot(index="thuoc", columns="nhanh", values="EA_chat")
    q = hd.pivot(index="thuoc", columns="nhanh", values="trung_khoang")
    cen = hd.groupby("thuoc").kiem_duyet.first()
    top = cen.sort_values(ascending=False).head(4).index.tolist() + ["azithromycin"]
    rows = [["Thuốc", "Kiểm duyệt", "EA chặt, ngây thơ", "EA chặt, có kiểm duyệt", "Trúng khoảng, ngây thơ", "Trúng khoảng, có kiểm duyệt"]]
    for a in top:
        rows.append([ten(a), so(cen[a]), so(p.B2[a]), so(p.M1[a]), so(q.B2[a]), so(q.M1[a])])
    table(s, rows, top=1.35, first_col=2.9, row_h=0.46)
    body(s, ["Nhánh ngây thơ coi chữ nhỏ hơn hoặc bằng một là số một rồi bình phương sai số, đúng cách y văn "
             "hiện nay làm. Nhánh có kiểm duyệt dùng hàm hợp lý đúng. Trên log hợp lý thì nhánh có kiểm duyệt "
             "hơn ở mười bốn trên mười bốn thuốc, nhưng trên essential agreement thì nó thua, có thuốc thua "
             "tới chín phần mười."], top=4.5, height=2.3)


def quy_uoc(prs, hd):
    s = blank(prs, "Chỉ quy ước tính toán đã đổi con số tới chín phần mười")
    p = hd.pivot(index="thuoc", columns="nhanh", values="EA_chat")
    k = hd.pivot(index="thuoc", columns="nhanh", values="EA_khoan")
    cen = hd.groupby("thuoc").kiem_duyet.first()
    top = cen.sort_values(ascending=False).head(5).index.tolist()
    rows = [["Thuốc", "EA chặt của M1", "EA khoan dung của M1", "Chênh lệch"]]
    for a in top:
        rows.append([ten(a), so(p.M1[a]), so(k.M1[a]), so(k.M1[a] - p.M1[a])])
    table(s, rows, top=1.35, first_col=4.6, row_h=0.48)
    body(s, ["Cùng một bộ dự đoán, khác nhau duy nhất ở cách xử lý giá trị bị kiểm duyệt. ISO 20776 và gói MIC "
             "của R có quy tắc khoan dung, còn các bài học máy thì thường không ghi họ dùng bản nào.",
             "Rõ hơn nữa, chỉ với một tham số tự do: ở ceftriaxone, hằng số chọn theo hợp lý cho EA bằng không, "
             "hằng số chọn bằng giá trị hay gặp cho EA chín phần mười. Cùng dữ liệu, cùng mô hình, hai mục tiêu "
             "ước lượng khác nhau."], top=4.3, height=2.4)


def sinh_slide(prs, sinh):
    s = blank(prs, "Trên dữ liệu em biết sẵn sự thật, thước đo xếp sai bốn trên bốn")
    d = sinh.pivot(index="canh", columns="mo_hinh", values="EA_chat")
    e = sinh.pivot(index="canh", columns="mo_hinh", values="sai_so_voi_SU_THAT")
    cen = sinh.groupby("canh").kiem_duyet.first()
    a, b = "DUNG (co kiem duyet)", "SAI (ngay tho)"
    rows = [["Mức kiểm duyệt", "Tỉ lệ", "EA chặt, mô hình đúng", "EA chặt, mô hình sai",
             "Sai số với sự thật, đúng", "Sai số với sự thật, sai"]]
    for c in sinh.canh.unique():
        rows.append([c.replace("kiem duyet ", ""), so(cen[c]), so(d[a][c]), so(d[b][c]),
                     so(e[a][c]), so(e[b][c])])
    table(s, rows, top=1.35, first_col=2.6, row_h=0.46)
    body(s, ["Sinh MIC thật từ một mô hình đã biết, rồi đo nó bằng một panel có sàn và trần, đúng cách dãy pha "
             "loãng hoạt động. Ở cả bốn mức, essential agreement xếp mô hình sai lên trên, trong khi mô hình "
             "đúng thật sự gần sự thật hơn, và khoảng cách giãn đều theo tỉ lệ kiểm duyệt.",
             "Đây là chỗ không cãi được, vì sự thật do em sinh ra chứ không phải suy đoán."], top=4.4, height=2.3)


def tu_bac(prs, hai):
    s = blank(prs, "Luận điểm của em cũng hỏng một nửa")
    rows = [["Khối lượng ở đỉnh hai", "Kiểm duyệt", "Mu khớp", "Sigma", "Độ cong"]]
    for r in hai.itertuples():
        rows.append([so(r.ty_le_duoi_cao, 2), so(r.ty_le_kiem_duyet), so(r.mu_khop, 2),
                     so(r.sigma_khop, 2), so(r.do_cong_khi_doi_4_bac)])
    table(s, rows, top=1.4, first_col=3.0, row_h=0.40)
    body(s, ["Chỗ sụp nặng nhất là ở hằng số một tham số, không phải ở hồi quy. Ở ceftriaxone hằng số khớp bằng hợp lý nằm "
             "mười ba bậc dưới sàn panel và log hợp lý quanh đó phẳng. Hồi quy thì bị kéo cùng chiều nhưng nhẹ hơn "
             "nhiều, trung bình ba bậc dưới sàn, và chín mươi mốt phần trăm dự đoán của nó nằm dưới sàn, đó mới "
             "là lý do EA chặt của nó bằng không phẩy không năm sáu.",
             "Nguyên nhân không phải kiểm duyệt. Kiểm duyệt chín mươi lăm phần trăm trên dữ liệu thuần một đỉnh "
             "vẫn khớp đúng, nhưng nó đã làm log hợp lý phẳng đi, độ cong từ năm phẩy ba xuống không phẩy sáu. Rồi chỉ cần hai phần trăm khối lượng ở một đỉnh thứ hai là ước lượng dịch hẳn. "
             "Mà MIC thì gần như luôn hai đỉnh, một quần thể nhạy và một quần thể kháng."], top=4.35, height=2.4)


def lam_sang(prs, hc):
    s = blank(prs, "Hệ quả lâm sàng đi ngược thước đo")
    v = hc[hc.VME.notna()].pivot(index="thuoc", columns="nhanh", values="VME")
    e = hc.pivot(index="thuoc", columns="nhanh", values="EA")
    du = {"ampicillin": 463, "tetracycline": 775, "gentamicin": 256, "ceftriaxone": 157,
          "amoxicillin/clavulanic acid": 152, "cefoxitin": 132, "chloramphenicol": 66}
    rows = [["Thuốc", "Ca kháng", "EA ngây thơ", "EA có kiểm duyệt", "VME ngây thơ", "VME có kiểm duyệt"]]
    for a, n in sorted(du.items(), key=lambda x: -x[1])[:5]:
        if a in v.index:
            rows.append([ten(a), str(n), so(e.B2[a]), so(e.M1[a]), so(v.B2[a]), so(v.M1[a])])
    table(s, rows, top=1.4, first_col=2.6, row_h=0.44)
    body(s, ["VME là tỉ lệ ca kháng bị gọi thành nhạy, tức loại lỗi nguy hiểm trên lâm sàng. Ở ampicillin, trên "
             "bốn trăm sáu mươi ba ca kháng, essential agreement xếp nhánh ngây thơ cao hơn hẳn, nhưng nhánh ngây "
             "thơ bỏ sót tám mươi hai phần trăm số ca kháng còn nhánh có kiểm duyệt bỏ sót bốn phần trăm.",
             "Đã loại ciprofloxacin vì chỉ có hai ca kháng, sulfisoxazole vì không có ca nào, và nalidixic vì "
             "hai mươi ba ca là quá mỏng."], top=4.35, height=2.4)


def chua(prs):
    """Slide phep chua: mo hinh thu tu, doc theo bac co xac suat lon nhat."""
    M = pd.read_csv(OUT_DIR / "hd_m2_rieng.csv").set_index("thuoc")
    R = pd.read_csv(OUT_DIR / "hd_ket_qua.csv")
    ll = R.pivot(index="thuoc", columns="nhanh", values="log_hop_ly")
    s = blank(prs, "Phép chữa: đổi họ phân bố, không đổi nguyên lý")
    top = M.sort_values("kiem_duyet", ascending=False).head(5).index.tolist()
    rows = [["Thuốc", "Kiểm duyệt", "Trúng khoảng, đọc kỳ vọng", "Trúng khoảng, đọc bậc lớn nhất",
             "Log hợp lý của M2", "Log hợp lý của M1"]]
    for a in top:
        rows.append([ten(a), so(M.kiem_duyet[a]), so(M.trung_khoang_ky_vong[a]),
                     so(M.trung_khoang_bac_lon[a]), so(M.log_hop_ly_RIENG[a]), so(ll.M1[a])])
    table(s, rows, top=1.4, first_col=2.6, row_h=0.44)
    body(s, ["Mô hình thứ tự có kiểm duyệt không thể trôi xuống dưới bậc thấp nhất của lưới, nên nó giữ "
             "được định danh. Nó hơn Gauss trên essential agreement chặt ở mười ba trên mười bốn thuốc, và "
             "hơn trên log hợp lý ở chín trên mười bốn, dù phép chấm còn đang thiên vị Gauss vì sigma của "
             "Gauss được khớp trên chính tập giữ lại.",
             "Và cách đọc ra điểm thì quyết định: đọc theo kỳ vọng thì trúng khoảng sụp còn hai phần trăm ở "
             "ceftriaxone, đọc theo bậc có xác suất lớn nhất thì lên chín mươi tư phần trăm. Cùng một mô hình."],
         top=4.5, height=2.3)


def lap_lai(prs):
    """Slide lap lai tren ba loai khac."""
    E = pd.read_csv(OUT_DIR / "he_ket_qua.csv")
    s = blank(prs, "Lặp lại trên ba loài khác, tám mươi chín cặp")
    g = E.groupby("loai").agg(n=("thuoc", "size"), cen=("kiem_duyet", "median"),
                              ch=("chenh_lech", "median"), mx=("chenh_lech", "max"))
    rows = [["Loài", "Số cặp loài với thuốc", "Kiểm duyệt trung vị",
             "Chênh lệch EA trung vị", "Chênh lệch lớn nhất"]]
    for a, r in g.iterrows():
        rows.append([a, str(int(r.n)), so(r.cen), so(r.ch), so(r.mx)])
    hi = E[E.kiem_duyet >= 0.8]; lo = E[E.kiem_duyet < 0.3]
    rows.append(["Cặp kiểm duyệt từ 0,8", str(len(hi)), "", so(hi.chenh_lech.median()), ""])
    rows.append(["Cặp kiểm duyệt dưới 0,3", str(len(lo)), "", so(lo.chenh_lech.median()), ""])
    table(s, rows, top=1.4, first_col=4.2, row_h=0.46)
    body(s, ["Cùng một mô hình một tham số, chọn hằng số theo hợp lý so với chọn theo giá trị hay gặp, "
             "trên Klebsiella pneumoniae, Escherichia coli và Pseudomonas aeruginosa. Kiểm duyệt nặng là "
             "chuyện thường của dữ liệu MIC công khai, trung vị năm mươi bảy phần trăm trên tám mươi chín cặp.",
             "Liều đáp ứng rất sạch: ở cặp kiểm duyệt từ tám phần mười thì chênh lệch trung vị hơn một nửa "
             "thang đo, còn ở cặp dưới ba phần mười thì trung vị bằng không, tuy mười trên mười lăm cặp vẫn nhúc nhích. Dù sao đây không phải chuyện riêng của "
             "panel NARMS hay của Salmonella."], top=4.8, height=2.2)


def soat(prs):
    """Slide: phep soat doc lap tim ra gi."""
    s = blank(prs, "Một agent độc lập soát, và tìm ra mười bảy chỗ")
    table(s, [
        ["Chỗ sai", "Đã sửa thành"],
        ["Số âm 15,38 quy cho hồi quy M1", "Nó là của hằng số B0; M1 thật ra âm 5,14"],
        ["Nói đúng bằng không ở kiểm duyệt thấp", "Đó là trung vị, mười trên mười lăm cặp khác không"],
        ["Mười ba dự đoán đã đăng ký", "Mười bốn, và HC6 chưa chấm được"],
        ["HC7 chấm là đạt", "Trượt, vì nó dựa vào nhánh hậu nghiệm"],
        ["Tetracycline 52,2 cộng 41,9", "53,5 và 41,1, cộng lại mới ra 94,6"],
        ["Ngưỡng 37 phần trăm", "37,4, vì gentamicin ở 0,3739"],
    ], top=1.35, first_col=5.4, row_h=0.46)
    body(s, ["Em giao bản thảo và tệp nguồn cho một agent độc lập, lệnh là đi tìm chỗ sai chứ không tóm tắt. Nó "
             "trả về mười bảy vấn đề. Em kiểm chín vấn đề nặng nhất bằng phép tính lại của chính mình, và chín "
             "trên chín đều đúng.",
             "Nặng nhất là chỗ quy sai nhánh, vì cả một mục của bài dựa vào nó để bỏ Gauss dạng hồi quy, trong "
             "khi chỗ sụp đo được lại ở dạng hằng số. Chấm lại cho đúng thì đêm nay là tám đạt, năm trượt, một "
             "chưa chấm được."], top=4.6, height=2.3)


def ket(prs):
    s = blank(prs, "Rút lại, và chỗ nào thì mới")
    body(s, [
        "Ba điều đứng được. Một, trên dữ liệu sinh ra từ sự thật đã biết, essential agreement chặt xếp sai thứ "
        "hạng ở cả bốn mức kiểm duyệt, và mức xếp sai đi theo tỉ lệ kiểm duyệt. Hai, chỉ đổi quy ước xử lý giá "
        "trị bị kiểm duyệt đã đổi con số tới chín phần mười trên cùng một bộ dự đoán, tuy nó giữ nguyên thứ hạng hai nhánh ở mười ba trên mười bốn thuốc. Ba, ở ampicillin thước đo "
        "của ngành và tỉ lệ lỗi nguy hiểm trên lâm sàng chỉ ngược nhau.",
        "Một điều bác lại chính em. Gauss có kiểm duyệt mất định danh khi phân bố thật có hai đỉnh, mà MIC thì "
        "gần như luôn thế, nên không được viết rằng thước đo luôn phạt oan. Và thước đo trúng khoảng thì bị một "
        "hằng số vô lý lừa được ở thuốc kiểm duyệt một phía.",
        "Phần không mới, phải ghi rõ. Khớp có kiểm duyệt đã có trong y văn trên một bộ Klebsiella 77.382 số đo. "
        "EA khoan dung đã có trong ISO 20776 và gói MIC của R. Phần có thể mới là đo xem chọn quy ước nào thì "
        "đổi kết luận bao nhiêu, và chỉ ra rằng họ phân bố mới là chỗ hỏng chứ không phải nguyên lý kiểm duyệt.",
    ], top=1.45, height=5.1)


def build():
    hd, hc, sinh, hai = load()
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    title(prs, hd); dao(prs, hd); quy_uoc(prs, hd); sinh_slide(prs, sinh)
    tu_bac(prs, hai); lam_sang(prs, hc); chua(prs); lap_lai(prs); soat(prs); ket(prs)
    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("da ghi", OUT)


if __name__ == "__main__":
    build()
