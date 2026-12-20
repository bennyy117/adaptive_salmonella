"""Write only the GR1-architecture results; do not mix earlier research directions."""
from pathlib import Path
import json
import hashlib
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_gcn"


def table(headers, rows):
    return "\n".join(["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"]*len(headers)) + " |"]
                      + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


def run():
    manifest = json.loads((OUT / "manifest.json").read_text())
    rows, regression = [], []
    for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
        file = OUT / ("classification_"+drug+"_metrics.json")
        if file.exists():
            r = json.loads(file.read_text())
            rows.append([drug, r["n_R"], r["n"], *[f"{r[k]:.4f}" for k in ["accuracy", "precision", "recall", "f1", "auroc"]], r["best_epoch"]])
        else:
            rows.append([drug, "—", "—", "chưa xong", "—", "—", "—", "—", "—"])
        file = OUT / ("regression_"+drug+"_metrics.json")
        if file.exists():
            r = json.loads(file.read_text())
            regression.append([drug, r["n"], *[f"{r[k]:.4f}" for k in ["mae", "rmse", "r2"]], r["best_epoch"]])
    graph = pd.read_csv(OUT / "graph_audit.csv")
    splits = pd.read_csv(OUT / "splits.csv")
    unique_rows = []
    for drug in splits.drug.unique():
        s = splits[splits.drug == drug].set_index("genome_id").join(graph.set_index("genome_id").graph_sha256)
        tr = set(s.loc[s.split == "train", "graph_sha256"])
        test = s[s.split == "test"]
        unique_rows.append(dict(drug=drug, n_test=len(test), test_graph_seen_in_train=int(test.graph_sha256.isin(tr).sum())))
    pd.DataFrame(unique_rows).to_csv(OUT / "graph_duplicate_split_audit.csv", index=False)
    text = f"""# Kết quả áp dụng kiến trúc GR1 vào dữ liệu bài báo Salmonella

## Phạm vi

Chỉ dùng **1.167 mẫu** và **5 file nhãn nhị phân gốc** (AMP, AUG, AXO, CHL, FOX), commit `{manifest['source_commit']}`. Giữ cách mã hóa nhãn của tác giả. Không dùng dữ liệu huấn luyện/test từ BV-BRC hoặc đầu ra các mô hình trước.

Mỗi mẫu là một graph độc lập. Input node có đúng ba giá trị **degree, average STRING combined score, protein length**. Kiến trúc:

```text
GCN 3→128 → ReLU → GCN 128→128 → ReLU
→ Global Mean Pooling
→ Linear 128→64 → ReLU → Dropout 0.3 → Linear 64→1
```

Adam 0.001, batch 32, 200 epoch, stratified train/validation/test xấp xỉ 70/10/20 (816/117/234), seed 42. Checkpoint chọn theo validation loss thấp nhất, không chọn bằng điểm test. Nhánh phân loại dùng BCEWithLogitsLoss, sigmoid lúc dự đoán và ngưỡng 0.5. Không thêm feature fusion, calibration hoặc ngưỡng tối ưu từ các hướng cũ.

## Điều chỉnh đầu vào

Báo cáo GR1 có protein đã lọc AMR/VFDB cho Klebsiella. Bộ Salmonella được cung cấp dưới dạng ma trận accessory và accession, nên graph ở đây là subgraph STRING suy ra từ **gene hiện diện của từng mẫu**. Có **{manifest['n_mapped_features']} gene → {manifest['n_proteins']} protein** ánh xạ được, khoảng **{manifest['n_mapped_features']/manifest['n_original_genes']:.1%}** số cột accessory. Mỗi graph trung bình {graph.n_nodes.mean():.1f} node và {graph.n_edges.mean():.1f} cạnh.

**Kiến trúc GCN đã chuyển đúng; bước lọc AMR + virulence trong pipeline GR1 chưa được tái lập đầy đủ.** Không coi các protein được map là AMR/VFDB đã xác nhận. Chiều dài protein dùng reference STRING. Degree và average combined score tính lại cho mỗi graph. Chỉ chuẩn hóa theo node thuộc tập train.

## Phân loại trên test

Nhãn 1 là positive class theo đúng file của bài báo; bảng không tái định nghĩa S/I/R.

{table(['Thuốc', 'Positive test', 'n test', 'Accuracy', 'Precision', 'Recall', 'F1', 'AUROC', 'Epoch tốt nhất'], rows)}

## Nhánh hồi quy MIC

Cùng backbone, đổi hàm mất mát thành MSE và giữ đầu ra Linear. MIC lấy từ bảng gốc đi kèm bài báo, chuẩn hóa theo train rồi đổi về mg/L khi đánh giá. Không dùng ordinal hoặc phương pháp dự đoán MIC khác.

{table(['Thuốc', 'n test', 'MAE (mg/L)', 'RMSE (mg/L)', 'R²', 'Epoch tốt nhất'], regression) if regression else 'Nhánh hồi quy đã được triển khai; chưa có kết quả huấn luyện hoàn tất.'}

## Giới hạn khi đọc kết quả

- Đây là chuyển kiến trúc sang dataset khác, chưa phải tái lập kết quả Klebsiella/Meropenem của báo cáo.
- Đồ thị chỉ phủ một phần các gene gốc; chưa có protein/annotation AMR + virulence cho toàn bộ isolate như đầu vào GR1.
- Graph sau mapping có thể trùng nhau giữa các accession. Có {manifest['n_unique_graphs']} graph signature khác nhau trên 1.167 mẫu. Split ngẫu nhiên theo báo cáo không chứng minh tổng quát hóa sang dòng mới; kiểm tra trùng graph được lưu riêng.
- Một split, một seed, không tối ưu kiến trúc theo test. Độ chính xác cao vẫn có thể đi kèm recall thấp vì positive class ít.

## Code và đầu ra

- [Hướng dẫn và đối chiếu kiến trúc](../../code/gr1_gcn/README.md).
- `models/`: checkpoint có validation loss tốt nhất, kèm scaler.
- `*_history.csv`, `*_test_predictions.csv`, `*_metrics.json`: quá trình train và kết quả từng thuốc/nhánh.
- `manifest.json`, `splits.csv`, `graph_audit.csv`: nguồn dữ liệu và kiểm tra đầu vào.
- File kiến trúc nguồn: `báo cáo cuối kì gr1.pdf`, trang 42–46.
"""
    (OUT / "SUMMARY_VI.md").write_text(text)
    manifest["code_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in (ROOT / "code/gr1_gcn").glob("*.py")}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(OUT / "SUMMARY_VI.md")


if __name__ == "__main__":
    run()
