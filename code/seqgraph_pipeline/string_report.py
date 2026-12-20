"""Write the Vietnamese, evidence-linked pilot report from frozen outputs."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from string_prepare import OUT, ROOT, DATA


def table(headers, rows):
    return "\n".join(["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
                      + ["| " + " | ".join(map(str, row)) + " |" for row in rows])


def main():
    manifest = json.loads((OUT / "manifest.json").read_text())
    config = manifest["evaluation"]
    metrics = pd.read_csv(OUT / "metrics_by_repeat.csv")
    stats = pd.read_csv(OUT / "paired_statistics.csv")
    folds = pd.read_csv(OUT / "fold_audit.csv")
    graph = pd.read_csv(OUT / "graph_audit.csv").set_index("graph")
    rejected = pd.read_csv(OUT / "query_join_rejections.csv")
    groups = pd.read_csv(ROOT / "results/seqgraph_data/lineage_clusters.csv")[config["group_column"]]
    effective = 1 / ((groups.value_counts() / len(groups)) ** 2).sum()
    scores = metrics.groupby(["regime", "drug", "model"])[["f1", "auprc", "vme", "me"]].mean()
    rows, means = [], []
    for regime in ["random", "lineage"]:
        r = scores.loc[regime]
        for model in ["baseline", "matched_nodes", "string", "string_nontext"]:
            s = r.xs(model, level="model").mean()
            means.append([regime, model, *[f"{s[c]:.4f}" for c in ["f1", "auprc", "vme", "me"]]])
        null = metrics[(metrics.regime == regime) & metrics.model.str.startswith("rewired_")]
        s = null[["f1", "auprc", "vme", "me"]].mean()
        means.append([regime, "rewired (mean 5 graphs)", *[f"{s[c]:.4f}" for c in ["f1", "auprc", "vme", "me"]]])
    for drug in config["drugs"]:
        b = scores.loc[("lineage", drug, "baseline"), "f1"]
        s = scores.loc[("lineage", drug, "string"), "f1"]
        st = stats[(stats.regime == "lineage") & (stats.drug == drug) & (stats.comparator == "baseline")].iloc[0]
        rows.append([drug, f"{b:.4f}", f"{s:.4f}", f"{s-b:+.4f}",
                     f"[{st.ci_lo:+.4f}, {st.ci_hi:+.4f}]", f"{st.holm_p:.4f}"])
    lineage = metrics[metrics.regime == "lineage"].groupby("model").f1.mean()
    diff = lineage["string"] - lineage["baseline"]
    primary = stats[(stats.regime == "lineage") & (stats.comparator == "baseline")]
    wins = int(((primary.delta_f1 > 0) & (primary.holm_p < .05)).sum())
    if wins == 0:
        verdict = (f"**Chưa có bằng chứng STRING cải thiện dự đoán trong bản thử này:** {wins}/5 thuốc tăng F1 có ý nghĩa "
                   f"sau Holm dưới split lineage. F1 trung bình thay đổi {diff:+.4f}. "
                   "Giữ pipeline mapping để sử dụng tiếp; chưa có cơ sở đầu tư GCN dựa riêng trên các kết quả này.")
    else:
        verdict = f"Có {wins}/5 thuốc cải thiện sau Holm dưới split lineage; cần xác nhận trên bộ dữ liệu ngoài trước khi kết luận tổng quát."
    text = f"""# Thử ý tưởng GR1: ánh xạ protein theo trình tự và đặc trưng mạng STRING

Ngày chạy: 17/10/2026. {verdict}

## Đã thực hiện

- Khôi phục ma trận **{manifest['n_genomes']:,} genome × {manifest['n_accessory']:,} gene** từ repo bài gốc, commit `{manifest['source_commit']}`.
- Chọn **6 genome** bằng thuật toán phủ gene, hoàn toàn không dùng nhãn kháng sinh. Lấy protein và GFF thật từ NCBI Datasets.
- Ghép đúng gene symbol/locus tag, loại symbol không duy nhất trong một isolate và yêu cầu gene **có mặt trong ma trận Roary của isolate nguồn**. Có {int((rejected.reason == 'absent_in_source_matrix').sum())} phép ghép tên bị loại vì không thỏa điều kiện này.
- Thu được trình tự đại diện của **{manifest['n_query_features']:,} gene**. Chạy **{manifest['diamond_version']}**, không thay thế bằng so khớp ID.
- Giữ **{manifest['n_accepted']} gene**, tương ứng **{manifest['n_string_nodes']} protein STRING**: identity ≥90%, coverage cả query và subject ≥80%, E-value ≤1e-10. Loại 7 gene có hit paralog gần ngang điểm.
- Mạng chính: STRING **v12.0**, Salmonella Typhimurium LT2, combined score ≥700, **{int(graph.loc['string', 'n_edges']):,} cạnh**, 20 community, 40 đặc trưng. Mỗi community có tỉ lệ node hiện diện và tỉ lệ trọng số cạnh có cả hai đầu hiện diện.

**Phạm vi mapping:** {manifest['n_accepted']/manifest['n_accessory']:.1%} toàn bộ gene, {manifest['n_accepted']/manifest['n_query_features']:.1%} các gene lấy được trình tự. Đây là bản thử một phần pangenome, chưa phải mapping đầy đủ. Không so trực tiếp tỉ lệ này với 1/72 của notebook cũ vì tập gene truy vấn khác nhau.

## Thiết kế so sánh

Tất cả cấu hình dùng Logistic Regression C=1, class_weight=balanced và cùng dữ liệu/split:

| Cấu hình | Đầu vào |
| --- | --- |
| baseline | Marker allele đã có + accessory top-200 chọn bằng chi² trên train |
| matched_nodes | Baseline + hiện diện các protein đã map, không dùng cạnh |
| string | Baseline + 40 đặc trưng từ community STRING |
| rewired_0…4 | Baseline + đặc trưng từ 5 mạng xáo cạnh bảo toàn degree |
| string_nontext | Baseline + mạng bỏ cạnh chỉ được hỗ trợ bởi text mining |

{config['repeats']} lần lặp × 5 fold cho từng thuốc, theo cả stratified random và StratifiedGroupKFold trên `{config['group_column']}` từ core-SNP. Chọn gene và chuẩn hóa đều fit trên train; ngưỡng F1 chọn trên một inner-validation fold rồi refit trên outer train. Khi không có inner split đủ hai lớp, dùng ngưỡng 0.5 và ghi trong fold audit. Không chọn mô hình hay ngưỡng theo outer test.

Đối chứng xáo cạnh đổi khoảng {graph.filter(like='rewired', axis=0).edge_change_fraction.min():.1%}–{graph.filter(like='rewired', axis=0).edge_change_fraction.max():.1%} cạnh, giữ nguyên degree từng node. Cấu hình nontext vẫn giữ các cạnh có ít nhất một bằng chứng khác text mining; không đồng nghĩa chỉ giữ bằng chứng thực nghiệm.

## Kết quả

F1 theo thuốc dưới split lineage, lấy trung bình qua các lần lặp:

{table(['Thuốc', 'Baseline', '+ STRING', 'Δ F1', '95% cluster-bootstrap CI của Δ', 'p Holm (5 thuốc)'], rows)}

Trung bình đều theo thuốc và lần lặp; VME = FN / số ca R, ME = FP / số ca S:

{table(['Split', 'Cấu hình', 'F1', 'AUPRC', 'VME', 'ME'], means)}

CI dùng 2.000 lần bootstrap nguyên cụm core-SNP. p dùng 2.000 lần hoán đổi dự đoán cặp mô hình theo nguyên cụm; các lần lặp CV không bị coi là quan sát độc lập. `holm_p` hiệu chỉnh 5 thuốc trong từng cặp so sánh/split; `holm_p_all` hiệu chỉnh toàn bộ {len(stats)} phép so sánh khám phá. Mạng và cấu hình chính được cố định trước khi xem điểm; không chọn seed xáo cạnh có lợi.

## Giới hạn và cách đọc

1. **100 cụm có kích thước rất lệch:** cụm lớn nhất {config['largest_group']}/1167 genome, số cụm hiệu dụng theo kích thước ≈{effective:.2f}. Có {config['single_class_test_folds']} test fold chỉ chứa một lớp. Điểm chính được tính từ toàn bộ out-of-fold mỗi lần lặp; CI theo cụm có thể rộng/không ổn định. Đây là thí nghiệm nội bộ, chưa phải kiểm định cross-serovar mới.
2. Mô hình dùng protein đại diện của một gene cluster, **chưa gọi allele/đột biến protein cho từng genome**. Join tên + đối chiếu hiện diện + homology giảm sai ghép, nhưng chưa chứng minh orthology đầy đủ giữa mọi cluster.
3. LT2 có thể thiếu gene kháng thu nhận/plasmid. Gene không map vẫn được giữ trong baseline. Tránh suy rộng kết quả âm tính sang tất cả mạng sinh học hoặc tất cả GNN.
4. Thư viện trình tự đại diện được tạo không dùng nhãn, nhưng có dùng genotype của toàn cohort. Việc áp dụng cho cohort mới cần đóng băng thư viện và kiểm định độc lập.
5. C=1, ngưỡng cạnh 700, Louvain và cách pooling là một cấu hình pilot, không phải tìm kiếm kiến trúc tối ưu. Đặc trưng bổ sung cũng có thể ảnh hưởng regularization và ngưỡng; không thể quy mọi giảm điểm cho cơ chế sinh học.
6. STRING biểu diễn **liên hệ chức năng**; score là độ tin cậy, không phải lực liên kết protein. Kết quả không chứng minh quan hệ nhân quả.

## Tệp và chạy lại

- `mapping_audit.csv`: trạng thái cho toàn bộ 18.125 gene, kể cả không có trình tự/không map/hit mơ hồ.
- `query_provenance.csv`, `query_join_rejections.csv`, `sequence_hits.tsv`: protein nguồn và kiểm tra mapping.
- `string_edges.csv`, `modules.csv`, `network_features.csv`, `graph_audit.csv`: mạng và đặc trưng.
- `oof_predictions.csv.gz`, `fold_audit.csv`, `metrics_by_repeat.csv`, `metrics_summary.csv`, `paired_statistics.csv`: dự đoán và kiểm định.
- `manifest.json`, `environment.json`: phiên bản, SHA256 và cấu hình thực chạy. Input/cache trong `data/string_pilot/`, được giữ tại máy và bỏ qua bởi Git.
- Hướng dẫn: [STRING_PILOT.md](../../code/seqgraph_pipeline/STRING_PILOT.md).

Nguồn chính: [repo dữ liệu gốc](https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella/tree/{manifest['source_commit']}), [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/), [STRING API](https://string-db.org/help/api/), [STRING score](https://string-db.org/help/scores/), [DIAMOND](https://github.com/bbuchfink/diamond).
"""
    (OUT / "SUMMARY_VI.md").write_text(text)
    sources = [ROOT / "code/seqgraph_pipeline" / name for name in
               ["string_prepare.py", "string_evaluate.py", "string_report.py", "test_string_pilot.py"]]
    inputs = [ROOT / "results/seqgraph_data" / name for name in
              ["labels.csv", "determ_allele.csv", "lineage_clusters.csv"]]
    manifest["code_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    manifest["evaluation_input_sha256"] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    manifest["query_join_rejections"] = rejected.reason.value_counts().to_dict()
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(OUT / "SUMMARY_VI.md")


if __name__ == "__main__":
    main()
