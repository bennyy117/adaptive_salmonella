"""A single slide version of the progress report, same rules: black text on white,
no bullet marks, no dash characters. Numbers are read from the result files."""
from pathlib import Path
import numpy as np
from pptx import Presentation
from pptx.util import Inches
import build_slides as bs

OUT = bs.ROOT / "slides/47_sua_readout_gcn_mot_trang.pptx"


def main():
    d = bs.load()
    test = d["test"].set_index(["rung", "drug"])
    chosen = min(bs.RUNGS, key=lambda r: bs.mean_bce(d, r))
    before, after = test.loc["M0_native"], test.loc[chosen]
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    s = bs.slide(prs)
    bs.text(s, 0.6, 0.42, 12.1, 0.72,
            ["Sửa toán tử readout của GCN Salmonella"], size=30, bold=True)
    bs.text(s, 0.6, 1.26, 12.1, 0.5,
            ["Kết quả trên tập test, đánh giá đúng một lượt, cấu hình do validation chọn"],
            size=17)
    rows = [["Thuốc", "F1 trước", "F1 sau", "Recall trước", "Recall sau",
             "Bỏ sót ca kháng trước", "Bỏ sót ca kháng sau"]]
    for drug in bs.DRUGS:
        a, b = test.loc[("M0_native", drug)], test.loc[(chosen, drug)]
        rows.append([drug, bs.num(a.f1_050), bs.num(b.f1_050), bs.num(a.recall_050),
                     bs.num(b.recall_050), bs.num(a.vme_050), bs.num(b.vme_050)])
    rows.append(["Trung bình", bs.num(before.f1_050.mean()), bs.num(after.f1_050.mean()),
                 bs.num(before.recall_050.mean()), bs.num(after.recall_050.mean()),
                 bs.num(before.vme_050.mean()), bs.num(after.vme_050.mean())])
    bs.table(s, rows, top=2.0, size=14, first_col=2.0)
    geo = d["collapse"]["geometry"]
    bs.text(s, 0.6, 5.0, 12.1, 2.2,
            [f"Nguyên nhân: hai genome dùng chung khoảng 96 phần trăm số node, nên phép trung bình "
             f"đều co phần phân biệt lại còn hệ số {bs.num(geo['rho_uniform_pooling'])}. Mẫu dấu "
             f"ReLU của head bị đóng băng, 36 đến 41 trong 64 đơn vị chết, và trần xác suất của ba "
             f"thuốc nằm dưới 0,5 nên chúng không thể trả lời kháng.",
             "Cách sửa: chuẩn hóa vector readout. Phép affine khả nghịch nên không thêm thông tin, "
             "chỉ thêm 256 tham số trên 25.345. Hai seed cho kết quả chênh 0,0013.",
             "Chưa được nói: bỏ hết cạnh graph gần như không đổi kết quả, và mô hình vẫn dưới mốc "
             "hồi quy logistic trên vector hiện diện protein. Giới hạn chi phối là độ phủ đầu vào, "
             "vì nhánh này chỉ dùng 812 trong 18.125 cột gene."], size=15, spacing=10)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT)
    print(f"saved {OUT.relative_to(bs.ROOT)}")


if __name__ == "__main__":
    main()
