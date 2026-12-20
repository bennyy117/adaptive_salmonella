"""Bản giải thích cho người chưa biết gì: cùng ràng buộc kiểu chữ đen nền
trắng, không ký hiệu đầu dòng, không ký tự gạch ngang. Số vẫn đọc từ tệp kết quả.

  .venv-string/bin/python code/gr1_geneset/build_slides_easy.py
"""
from pathlib import Path
import json
import sys
import numpy as np
from pptx import Presentation
from pptx.util import Inches

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_slides import (load, slide, text, head, table, geneset_rows, floors,
                          accuracy, num, thousand, DRUGS, READOUT, ROOT)

OUT = ROOT / "slides/48_kien_truc_tap_gene_de_hieu.pptx"
DOI = "https://doi.org/10.1016/j.eng.2025.01.013"


def percent(value, digits=0):
    return f"{100 * float(value):.{digits}f}".replace(".", ",") + "%"


def per_hundred(value):
    return f"{round(100 * float(value))} trên 100"


def build():
    d = load()
    gene = geneset_rows(d)
    gcn = d["gcn_test"][d["gcn_test"].rung == "M1_norm"].set_index("drug")
    native = d["gcn_test"][d["gcn_test"].rung == "M0_native"].set_index("drug")
    floor = float(np.mean(list(floors(d).values())))
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)

    # 1
    s = slide(prs)
    text(s, 0.9, 1.95, 11.5, 1.5, ["Đọc bộ gen để biết vi khuẩn có kháng thuốc hay không"],
         size=36, bold=True)
    text(s, 0.9, 3.58, 11.5, 1.6,
         ["Bản giải thích cho người chưa từng tiếp xúc với đề tài",
          "Không cần biết sinh học, không cần biết máy học"], size=20)
    text(s, 0.9, 5.4, 11.5, 0.5, ["Ngày 15 tháng 11 năm 2026"], size=16)

    # 2
    s = slide(prs)
    head(s, "Vấn đề đời thực là gì")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Salmonella là vi khuẩn gây ngộ độc thực phẩm và tiêu chảy. Bác sĩ chữa bằng kháng sinh.",
        "Nhưng có những con vi khuẩn không chết khi gặp kháng sinh. Người ta gọi chúng là kháng thuốc. "
        "Nếu bác sĩ kê đúng loại thuốc mà vi khuẩn đã kháng, bệnh nhân uống vào gần như vô ích và mất thêm thời gian.",
        "Cách biết hiện nay là nuôi vi khuẩn trong phòng thí nghiệm rồi thử từng loại thuốc. Cách này chính xác "
        "nhưng mất khoảng một tới hai ngày.",
        "Câu hỏi của đề tài: có thể nhìn vào bộ gen của con vi khuẩn mà đoán trước nó kháng thuốc nào hay không. "
        "Nếu được thì biết kết quả trong vài phút thay vì vài ngày.",
    ], size=18, spacing=18)

    # 3
    s = slide(prs)
    head(s, "Bộ gen là gì, nói thật đơn giản")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Bộ gen là toàn bộ bản hướng dẫn chế tạo của một sinh vật. Với vi khuẩn, bản hướng dẫn đó gồm vài nghìn "
        "mục, mỗi mục gọi là một gene.",
        "Có thể hình dung mỗi con vi khuẩn như một người đi siêu thị, và bộ gen của nó là danh sách món đã mua. "
        "Con này có gene A và gene B nhưng không có gene C, con kia thì ngược lại.",
        "Một số gene là công cụ phá thuốc. Con nào mang công cụ đó thì sống sót qua kháng sinh.",
        "Vậy bài toán thành ra: nhìn vào danh sách gene của một con vi khuẩn, đoán xem nó có kháng thuốc hay không.",
    ], size=18, spacing=18)

    # 4
    s = slide(prs)
    head(s, "Dữ liệu chúng tôi có")
    rows = [["Thứ có trong tay", "Số lượng"],
            ["Con vi khuẩn đã giải mã bộ gen", "1.167"],
            ["Loại kháng sinh được thử trên từng con", "5"],
            ["Số gene khác nhau xuất hiện trong cả bộ dữ liệu", "18.125"],
            ["Số gene trung bình mà một con mang", thousand(d["set_all"])]]
    table(s, rows, top=1.6, first_col=7.6, size=16)
    text(s, 0.6, 4.3, 12.1, 2.4, [
        "Dữ liệu do nhóm tác giả một bài báo năm 2025 công bố, lấy từ hệ thống giám sát kháng kháng sinh của "
        "cơ quan y tế Hoa Kỳ. Mỗi con vi khuẩn đều đã được thử thuốc thật trong phòng thí nghiệm, nên ta biết "
        "đáp án đúng để chấm điểm máy.",
        f"Bài báo gốc: {DOI}",
    ], size=17, spacing=14, links={1: DOI})

    # 5
    s = slide(prs)
    head(s, "Cái bẫy lớn nhất của bài toán này")
    rows = [["Kháng sinh", "Trong 234 con đem chấm điểm, số con thật sự kháng",
             "Đoán bừa tất cả là không kháng thì đúng bao nhiêu"]]
    for drug in DRUGS:
        y = d["y"][:, d["drug_order"].index(drug)]
        test = np.asarray(d["splits"][drug]["test"], dtype=int)
        rows.append([drug, str(int(y[test].sum())), percent(1 - y[test].mean(), 1)])
    rows.append(["Trung bình", "", percent(floor, 1)])
    table(s, rows, top=1.6, first_col=2.4, size=14)
    text(s, 0.6, 4.6, 12.1, 2.1, [
        "Số con kháng thuốc rất ít. Nên một cái máy lười biếng, lúc nào cũng trả lời là không kháng, đã đúng "
        f"khoảng {percent(floor, 1)} số lần.",
        "Vì vậy câu quảng cáo đúng 95% nghe thì to nhưng gần như không chứng minh được gì. Thước đo thật sự là: "
        "trong những con đúng là kháng thuốc, máy bắt được bao nhiêu con.",
    ], size=17, spacing=14)

    # 6
    s = slide(prs)
    head(s, "Máy cũ của chúng tôi hỏng ở chỗ nào")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Máy cũ gom tất cả gene của một con vi khuẩn lại rồi lấy trung bình, xong mới đưa con số trung bình đó "
        "đi phán đoán.",
        "Hãy hình dung hai cuốn sách dày một nghìn trang, giống nhau chín trăm bảy mươi trang và chỉ khác nhau "
        "ba mươi trang. Nếu ta chỉ đem cân hai cuốn rồi so trọng lượng trung bình thì ba mươi trang khác nhau "
        "bị hòa tan mất. Máy cũ đúng là đang làm như vậy.",
        f"Hậu quả: với ba trong năm loại kháng sinh, máy cũ trả lời là không kháng cho mọi con, kể cả những con "
        f"thật sự kháng. Tính chung, trong một trăm con kháng thuốc nó chỉ bắt được "
        f"{per_hundred(native.recall_050.mean())}.",
        "Đợt trước chúng tôi đã chứng minh được đây là lỗi của phép lấy trung bình, và đã vá tạm bằng một phép "
        "chuẩn hóa. Nhưng vá xong vẫn chưa đủ tốt.",
    ], size=18, spacing=16)

    # 7
    s = slide(prs)
    head(s, "Ý tưởng mới, nói bằng lời thường")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Thứ nhất, nhìn vào đúng chỗ có khác biệt. Trước đây máy chỉ được xem 810 gene, mà ở nhóm 810 gene đó "
        "các con vi khuẩn giống nhau tới mức chỉ khác chừng bốn phần trăm. Bây giờ cho máy xem "
        f"{thousand(d['n_band'])} gene, nơi hai con khác nhau tới khoảng sáu mươi tư phần trăm.",
        "Thứ hai, bỏ bớt rác. Có 7.504 gene chỉ xuất hiện ở đúng một con duy nhất trong cả 1.167 con. Những gene "
        "đó gần như chắc chắn là lỗi kỹ thuật khi ráp bộ gen, giữ lại chỉ khiến máy học thuộc lòng. Đã loại.",
        "Thứ ba, cho máy tự quyết định gene nào đáng chú ý. Thay vì coi mọi gene quan trọng như nhau, máy học ra "
        "một trọng số cho từng gene, giống như người đọc biết lướt nhanh phần chung và dừng lại ở phần khác biệt.",
        "Thứ tư, giữ một lối tính đơn giản chạy song song, để máy phức tạp chỉ phải lo phần mà lối đơn giản chưa làm được.",
    ], size=17, spacing=15)

    # 8
    s = slide(prs)
    head(s, "Kết quả: máy bắt được bao nhiêu con kháng thuốc")
    rows = [["Cách làm", "Trong 100 con kháng thuốc, bắt được", "Bỏ sót"],
            ["Máy cũ, bản gốc", per_hundred(native.recall_050.mean()), per_hundred(native.vme_050.mean())],
            ["Máy cũ, sau khi vá", per_hundred(gcn.recall_050.mean()), per_hundred(gcn.vme_050.mean())],
            ["Máy mới", per_hundred(gene.recall_050.mean()), per_hundred(gene.vme_050.mean())]]
    table(s, rows, top=1.7, first_col=5.0, size=16)
    text(s, 0.6, 3.6, 12.1, 3.1, [
        "Đây là con số quan trọng nhất của cả báo cáo. Bỏ sót một con kháng thuốc nghĩa là bệnh nhân có thể bị "
        "kê loại thuốc không còn tác dụng.",
        f"Nói theo cách chấm điểm tổng hợp mà giới chuyên môn hay dùng, điểm đi từ {num(gcn.f1_050.mean(), 3)} "
        f"lên {num(gene.f1_050.mean(), 3)} trên thang từ 0 tới 1.",
        "Quan trọng không kém: số con kháng mà máy bắt đúng tăng ở cả năm loại kháng sinh, không loại nào bị "
        "kém đi. Đây là điều kiện chúng tôi tự đặt ra từ trước để không tự khen nhầm.",
    ], size=17, spacing=14)

    # 9
    s = slide(prs)
    head(s, "So với bài báo gốc thì sao")
    rows = [["Cách làm", "Tỉ lệ trả lời đúng nói chung"],
            ["Máy lười, lúc nào cũng nói không kháng", percent(floor, 2)],
            ["Bài báo gốc năm 2025", "khoảng 95%"],
            ["Máy mới của chúng tôi", percent(accuracy(gene), 2)]]
    table(s, rows, top=1.7, first_col=7.4, size=17)
    text(s, 0.6, 3.5, 12.1, 3.2, [
        "Trên chính thước đo mà bài báo dùng, máy mới nhỉnh hơn. Nhưng phải nói ngay rằng thước đo này dễ dãi, "
        f"vì cái máy lười không học gì đã đạt {percent(floor, 2)}.",
        "Điều đáng nói hơn là bài báo gốc không công bố con số bắt được bao nhiêu ca kháng, nên ở phần quan "
        "trọng nhất thì không có gì để so.",
        f"Bài báo gốc: {DOI}",
    ], size=17, spacing=14, links={2: DOI})

    # 10
    s = slide(prs)
    head(s, "Phần phải thành thật: cái gì chúng tôi chưa làm được")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Một. Có một cách làm cũ và đơn giản hơn nhiều, về bản chất là cộng điểm từng gene rồi so với một mức, "
        "và nó tốt ngang máy mới. Chênh lệch nhỏ tới mức kiểm định thống kê nói đó có thể chỉ là may rủi. Vậy "
        "chưa thể nói máy phức tạp là đáng công.",
        "Hai. Chúng tôi có một ý tưởng riêng, là dạy cho máy biết những gene nào hay đi cùng nhau. Để kiểm tra, "
        "chúng tôi cố tình xáo trộn phần đó cho sai hẳn. Nếu ý tưởng có ích thì kết quả phải tệ đi. Nó không tệ đi. "
        "Nghĩa là ý tưởng đó không đóng góp gì, và chúng tôi ghi nhận thất bại này thay vì giấu.",
        "Ba, và đây là giới hạn nặng nhất. 1.167 con vi khuẩn này gần như cùng một dòng họ. Máy có thể đang nhận "
        "ra họ hàng chứ không phải nhận ra cơ chế kháng thuốc. Muốn biết chắc thì phải thử trên dòng họ khác hẳn, "
        "và việc đó chưa làm.",
    ], size=17, spacing=16)

    # 11
    s = slide(prs)
    head(s, "Vì sao có thể tin những con số trên")
    text(s, 0.6, 1.4, 12.1, 5.3, [
        "Viết kế hoạch ra giấy trước khi chạy. Chọn trước sẽ thử những cấu hình nào, lấy gì làm tiêu chuẩn thắng "
        "thua, và không sửa kế hoạch sau khi đã nhìn thấy kết quả.",
        "Chia dữ liệu làm ba phần. Phần lớn để máy học, một phần để chọn cấu hình, và phần cuối cùng giữ kín. "
        "Phần giữ kín chỉ được mở ra đúng một lần, sau khi mọi quyết định đã chốt xong.",
        f"Tính lại toàn bộ bằng một chương trình thứ hai viết độc lập. Cả {len(d['verify'])} lượt đều ra kết quả "
        f"giống hệt, sai khác bằng không.",
        "Mười một phép kiểm tra tự động, trong đó có phép kiểm tra chống gian lận vô tình: thử đảo lộn toàn bộ "
        "dữ liệu phần giữ kín, nếu máy có lỡ nhìn trộm thì kết quả phải đổi. Nó không đổi.",
    ], size=17, spacing=16)

    # 12
    s = slide(prs)
    head(s, "Tóm lại trong năm câu")
    text(s, 0.6, 1.5, 12.1, 5.2, [
        "Một. Bài toán là nhìn danh sách gene của vi khuẩn để đoán nó kháng thuốc nào, thay cho việc nuôi cấy "
        "mất một tới hai ngày.",
        "Hai. Máy cũ hỏng vì lấy trung bình làm mất phần khác biệt giữa các con vi khuẩn.",
        f"Ba. Máy mới nhìn vào đúng nhóm gene có khác biệt và tự học xem gene nào đáng chú ý, nhờ đó bắt được "
        f"{per_hundred(gene.recall_050.mean())} con kháng thuốc thay vì {per_hundred(gcn.recall_050.mean())}.",
        "Bốn. Trên thước đo của bài báo gốc thì nhỉnh hơn, nhưng thước đo đó dễ dãi nên không nên dựa vào.",
        "Năm. Vẫn chưa hơn được cách làm đơn giản cũ, và vẫn chưa chứng minh được máy học cơ chế chứ không phải "
        "học dòng họ. Đó là việc của bước tiếp theo.",
    ], size=18, spacing=17)

    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("wrote", OUT, "slides:", len(prs.slides._sldIdLst))


if __name__ == "__main__":
    build()
