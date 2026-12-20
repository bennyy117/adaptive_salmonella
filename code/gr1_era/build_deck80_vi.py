"""Deck 80, tieng Viet: dem thu hai muoi mot, cac dot CM, CT, CP, CV (08 toi 09/12/2026).

Moi con so chep tu part_cm_console.txt, part_ct_console.txt, part_cp_console.txt, part_cv_console.txt.

  python code/gr1_era/build_deck80_vi.py
"""
import importlib.util
from pathlib import Path
from pptx import Presentation
from pptx.util import Inches

ROOT = Path(__file__).resolve().parents[2]
_s = importlib.util.spec_from_file_location("vi", ROOT / "code/gr1_reads/build_newgap_deck.py")
vi = importlib.util.module_from_spec(_s); _s.loader.exec_module(vi)
blank, text, table, body, BIG = vi.blank, vi.text, vi.table, vi.body, vi.BIG
OUT = ROOT / "slides/80_longer_vi.pptx"


def title(prs):
    s = blank(prs)
    text(s, 0.72, 2.25, 11.9, 1.4, ["Thêm epoch không chữa được nó,", "và gene nó dùng là gene đúng"], size=BIG, bold=True, spacing=6)
    text(s, 0.72, 4.05, 11.9, 1.8, [
        "Huấn luyện tới khi hội tụ, GCN của GR1 đã công bố đạt 0,799, các đơn vị đầu ra đã chết vẫn chết, và nó vẫn xếp ngược bên trong một dòng. "
        "Được cho các họ gene, nó dựa vào đúng beta lactamase giải thích từng thuốc.",
        "Một hạt thứ hai làm hai mô hình đổi chưa tới 0,01, nên các con số đầu đề của đêm vẫn đứng.",
    ])
    text(s, 0.72, 6.55, 11.9, 0.4, ["09/12/2026, đêm thứ hai mươi mốt"])


def cm_table(prs):
    s = blank(prs, "Huấn luyện lâu hơn giúp một chút, không chữa được gì")
    table(s, [
        ["Tập kiểm, GCN của GR1 đã công bố", "Đã công bố", "Huấn luyện tới hội tụ", "Epoch tốt nhất"],
        ["AMP", "0,789", "0,814", "994"],
        ["AUG", "0,835", "0,870", "587"],
        ["AXO", "0,669", "0,669", "23"],
        ["CHL", "0,848", "0,876", "943"],
        ["FOX", "0,649", "0,766", "608"],
        ["Trung bình", "0,758", "0,799", ""],
    ], top=1.45, first_col=4.4, row_h=0.42)
    body(s, ["Lần chạy lại lặp đúng mọi kết quả đã công bố, trong vòng 0,001, ở epoch 200, rồi tiếp tục tốt lên ở bốn thuốc, nên CM1 và CM2 đạt. "
             "Nhưng nó vẫn kém xa bản chuẩn hóa readout và vẫn xếp ngược trong dòng, 0,424, nên CM3 và CM4 cũng đạt."], top=4.6, height=1.9)


def cm_units(prs):
    s = blank(prs, "Đơn vị đầu ra đã chết không sống lại")
    table(s, [
        ["Đơn vị ẩn chết trên mọi bộ gen, trên 64", "Epoch 200", "Huấn luyện lâu hơn"],
        ["AMP", "41", "41"],
        ["AUG", "36", "36"],
        ["AXO", "39", "39"],
        ["CHL", "38", "38"],
        ["FOX", "39", "34"],
    ], top=1.45, first_col=6.4, row_h=0.44)
    body(s, ["CM5 đạt. Thí nghiệm tháng 11 lập luận rằng một đơn vị ReLU đã chết nhận gradient đúng bằng 0, nên Adam không cứu được, và một nghìn "
             "epoch xác nhận điều đó ở bốn trên năm thuốc. Cách chữa hiệu quả là co giãn lại thứ đầu phân loại nhìn thấy, việc bản chuẩn hóa readout "
             "làm; thêm epoch chỉ mài thêm các đơn vị vốn đã sống."], top=4.3, height=2.2)


def ct_table(prs):
    s = blank(prs, "Nhánh hồi quy được rất ít từ việc thêm epoch")
    table(s, [
        ["Tập kiểm, mg/L", "R bình phương, đã công bố", "R bình phương, hội tụ", "RMSE, hội tụ", "RMSE, bảng tra"],
        ["AMP", "0,341", "0,448", "8,64", "2,87"],
        ["AUG", "0,399", "0,434", "6,12", "4,09"],
        ["AXO", "0,231", "0,233", "3,95", "2,26"],
        ["CHL", "0,385", "0,528", "5,34", "3,23"],
        ["FOX", "0,281", "0,284", "5,67", "1,82"],
        ["Trung bình", "0,327", "0,385", "", ""],
    ], top=1.45, first_col=2.6, row_h=0.42)
    body(s, ["CT1 và CT3 đạt, CT2 trượt: hội tụ mua được 0,058, không phải 0,10 như em đoán, và bộ đoán hai con số từ bảng tra vẫn đoán MIC tốt hơn ở "
             "cả năm thuốc. Một điều em phải báo: khác với nhánh phân loại, lần chạy lại này không lặp lại được con số đã công bố, lệch 0,016 ở AMP và "
             "0,020 ở AUG so với mốc 0,01 của em, nên hãy đọc bảng này là so giữa hai lần chạy của em."], top=4.6, height=2.2)


def cp_table(prs):
    s = blank(prs, "Hạt thứ hai gần như không đổi gì")
    table(s, [
        ["Diện tích ROC, tập kiểm", "Định danh, hạt 42", "Định danh, hạt 7", "Họ gene, hạt 42", "Họ gene, hạt 7"],
        ["AMP", "0,886", "0,901", "0,987", "0,972"],
        ["AUG", "0,851", "0,862", "0,968", "0,968"],
        ["AXO", "0,919", "0,968", "1,000", "1,000"],
        ["CHL", "0,889", "0,891", "0,947", "0,929"],
        ["FOX", "0,786", "", "0,944", "0,943"],
        ["Trung bình", "0,866", "", "0,969", "0,963"],
    ], top=1.45, first_col=3.0, row_h=0.42)
    body(s, ["CP1 đạt: trung bình năm thuốc của mô hình họ gene đổi 0,007 giữa hai hạt. Mô hình định danh còn thuốc cuối đang huấn luyện khi em viết, "
             "nên CP2 chưa chấm; bốn thuốc đầu của nó đều nhích lên, và mô hình AXO đi từ chỗ không gọi kháng bộ gen nào lên F1 0,67, đúng kiểu nhạy "
             "hạt mà dự án đã ghi lại ở lần chạy đã công bố."], top=4.6, height=2.2)


def cv_table(prs):
    s = blank(prs, "Mô hình dựa vào gene giải thích đúng thuốc ấy")
    table(s, [
        ["Diện tích ROC mất đi khi bỏ một nút họ gene", "Họ đứng đầu", "Họ thứ hai", "Bỏ hết 30 nút"],
        ["AMP", "blaCMY 0,036", "blaTEM 0,007", "0,122"],
        ["AUG", "blaCMY 0,090", "blaCARB 0,007", "0,369"],
        ["AXO", "blaCMY 0,371", "ant 0,032", "0,365"],
        ["CHL", "blaCMY 0,002", "blaTEM 0,000", "0,077"],
        ["FOX", "blaCMY 0,381", "aadA 0,001", "0,431"],
    ], top=1.45, first_col=4.8, row_h=0.44)
    body(s, ["CV1, CV3, CV4 và CV5 đạt: blaCMY gánh các thuốc beta lactam, blaCARB đứng thứ hai ở AUG đúng chỗ các ca trung gian nằm, và bỏ hết ba mươi "
             "nút tốn trung bình 0,273. CV2 trượt ở chloramphenicol, nơi bỏ floR không đổi gì vì cả 107 bộ gen mang floR đều mang tet và 106 mang sul, "
             "nên phép bỏ một nút không đo được nó."], top=4.4, height=2.4)


def tally(prs):
    s = blank(prs, "Mười lăm dự đoán, hai sai")
    table(s, [
        ["Đợt", "Dự đoán", "Sai"],
        ["CM, huấn luyện lâu hơn", "5", "không"],
        ["CP, một hạt thứ hai", "2", "không"],
        ["CV, nút gene nào quan trọng", "5", "CV2"],
        ["CT, nhánh hồi quy", "3", "CT2"],
        ["Đêm thứ hai tới hai mươi mốt, phép thử thật", "301", "92"],
    ], top=1.45, first_col=6.4, row_h=0.5)
    body(s, ["Trên 301 phép thử thật ấy, em nói trung bình 61,5 phần trăm và thực tế đạt 69,4 phần trăm. Từ đêm thứ mười bảy trở đi nay là 0,637 nói so "
             "với 0,712 đạt, hiệu chỉnh khá hơn các đêm trước một chút nhưng vẫn thấp."], top=4.55, height=1.8)


def conclusion(prs):
    s = blank(prs, "Hồ sơ đổi gì")
    text(s, 0.72, 1.3, 11.9, 0.5, ["Chốt được đêm nay"], bold=True, spacing=0)
    body(s, ["Lần chạy đã công bố vừa chưa hội tụ vừa sụp đầu ra; huấn luyện cho đủ không chữa được đơn vị đã chết lẫn chuyện xếp ngược trong dòng."],
         top=1.75, height=1.1, spacing=8)
    text(s, 0.72, 2.9, 11.9, 0.5, ["Mới đêm nay"], bold=True, spacing=0)
    body(s, ["Có họ gene làm nút thì mô hình dùng blaCMY và blaCARB, đúng các gene giải thích những thuốc ấy, và một hạt thứ hai gần như không đổi gì."],
         top=3.35, height=1.1, spacing=8)
    text(s, 0.72, 4.5, 11.9, 0.5, ["Cho báo cáo"], bold=True, spacing=0)
    body(s, ["Báo ngân sách epoch cùng với chỗ sụp, và nói rằng phép bỏ một nút không tách được các gene luôn đi cùng nhau."],
         top=4.95, height=1.1, spacing=8)
    text(s, 0.72, 6.1, 11.9, 0.5, ["Còn treo"], bold=True, spacing=0)
    body(s, ["Không còn gì: mọi đợt đã chốt trước của hai đêm này đều đã chấm."], top=6.55, height=0.5, spacing=8)


ORDER = [title, cm_table, cm_units, cp_table, cv_table, ct_table, tally, conclusion]


def build():
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    vi.PAGE["n"] = 0
    for f in ORDER:
        f(prs)
    prs.save(OUT)
    print(f"wrote {OUT} with {len(prs.slides)} slides")


if __name__ == "__main__":
    build()
