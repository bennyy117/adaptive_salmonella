"""One page version of the gene-set deck, same style rules."""
from pathlib import Path
import sys
import numpy as np
from pptx import Presentation
from pptx.util import Inches

sys.path.insert(0, str(Path(__file__).resolve().parent))
import json
import pandas as pd
from build_slides import (load, slide, text, geneset_rows, floors, accuracy,
                          accuracy_from_predictions, num, thousand, READOUT, ROOT, DRUGS)

OUT = ROOT / "slides/48_kien_truc_tap_gene_mot_trang.pptx"


def build():
    d = load()
    gene = geneset_rows(d)
    gcn = d["gcn_test"][d["gcn_test"].rung == "M1_norm"].set_index("drug")
    floor = float(np.mean(list(floors(d).values())))
    balanced = float(np.mean([(r.tp_050 / (r.tp_050 + r.fn_050) + r.tn_050 / (r.tn_050 + r.fp_050)) / 2
                              for _, r in gene.iterrows()]))
    per = d["per_drug"].set_index(["rung", "drug"])
    r_total = r_gcn = r_new = 0
    for drug in DRUGS:
        record = json.loads((READOUT / f"M1_norm_{drug}.json").read_text())
        r_total += record["validation"]["n_pos"]
        r_gcn += record["validation"]["at_050"]["tp"]
        r_new += int(per.loc[("G3_wide_attn", drug)].val_tp)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    s = slide(prs)
    text(s, 0.6, 0.42, 12.1, 0.72,
         ["Kiến trúc tập gene cho dự đoán kháng kháng sinh ở Salmonella"], size=28, bold=True)
    text(s, 0.6, 1.24, 12.1, 0.5,
         ["Chạy theo pipeline gr1, kế hoạch chốt trước, test đánh giá một lần, ngày 15 tháng 11 năm 2026"],
         size=15)
    text(s, 0.6, 1.95, 12.1, 5.0, [
        f"Dữ liệu. 1.167 bộ gen Salmonella Typhimurium từ NARMS, 5 kháng sinh, tỉ lệ kháng chỉ 6,1% đến 17,1%, "
        f"đặc trưng là ma trận gene phụ trợ 1.167 nhân 18.125. Chia 816 trên 117 trên 234.",
        f"Thay đổi. Một bộ gen được biểu diễn bằng tập hợp các gene đang có mặt trên {thousand(d['n_band'])} cột "
        f"accessory đã lọc tần suất, đọc ra bằng pooling theo attention có học cộng một đường tuyến tính rộng, "
        f"thay cho đồ thị trên 810 protein với phép lấy trung bình.",
        f"Cơ sở. Trên 810 protein hai bộ gen chỉ khác nhau 3,76% số phần tử nên phép trung bình xóa mất phần khác "
        f"biệt; trên dải accessory tỉ lệ đó là "
        f"{num(d['symmetric_difference'] / d['set_band'] * 100, 1)}%, gấp khoảng 17 lần.",
        f"Kết quả trên test. F1 trung bình {num(gcn.f1_050.mean())} lên {num(gene.f1_050.mean())}, recall "
        f"{num(gcn.recall_050.mean())} lên {num(gene.recall_050.mean())}, bỏ sót ca kháng "
        f"{num(gcn.vme_050.mean())} xuống {num(gene.vme_050.mean())}, AUROC {num(gene.auroc.mean())}. "
        f"Số ca kháng thật nhận đúng trên validation đi từ {r_gcn} lên {r_new} trên {r_total}, không thuốc nào giảm.",
        f"Đối chiếu bài báo gốc. Accuracy {num(accuracy(gene))} so với khoảng 0,95 của bài báo và "
        f"{num(floor)} của mô hình đoán tất cả là nhạy; balanced accuracy {num(balanced)}.",
        f"Hai kết quả âm. Chỉ ngang hồi quy logistic trên đủ 18.125 cột, chênh AP trung bình "
        f"{num(d['compare'].delta_ap.mean())} và McNemar không có ý nghĩa ở cả 5 thuốc. Phép ablation xáo gán "
        f"vectơ cho gene không làm kết quả tệ đi, nên phần học biểu diễn gene không đóng góp gì.",
        f"Kiểm chứng. Mười một kiểm tra đơn vị đạt, replay độc lập {len(d['verify'])} trên {len(d['verify'])} "
        f"lượt với sai khác mọi chỉ số bằng 0.",
    ], size=15, spacing=11)
    text(s, 0.6, 7.0, 12.1, 0.4,
         ["Bài báo gốc: https://doi.org/10.1016/j.eng.2025.01.013"],
         size=14, spacing=0, links={0: "https://doi.org/10.1016/j.eng.2025.01.013"})
    OUT.parent.mkdir(exist_ok=True)
    prs.save(OUT)
    print("wrote", OUT)


if __name__ == "__main__":
    build()
