# Graph & Attention summary (Direction AE)

Tổng hợp thí nghiệm MỚI trả lời câu hỏi: **liệu một mô hình đồ thị — đặc biệt là graph attention (GNN) — có nâng được kết quả vượt baseline marker không?** Tất cả chạy THẬT trên bộ 5 thuốc gốc (repo `347251369`, accessory 1167×18125), repeated `5×5` stratified CV + ordinary paired t-test, và leave-lineage-out `GroupKFold(5)` (30 cụm agglomerative trên Jaccard). Feature selection + threshold chỉ fit trên train (không rò rỉ). Script: `graph_ssl.py`, `pilot_gat2.py`, `highpass.py`, `gene_graph.py`.

**Kết luận ngắn: KHÔNG. Đã thử cả 3 họ bộ lọc đồ thị (thông thấp / attention / thông cao) + đồ thị gen — không họ nào vượt baseline một cách có ý nghĩa. Đây là negative result CÓ chứng minh bằng lý thuyết phổ đồ thị (xem Chapter 4, mục Graph-Signal View).**

## 1. Ba họ bộ lọc đồ thị so với baseline

| Họ bộ lọc | Phương pháp | Random F1 | Lineage F1 | Δ random (paired) | Có ý nghĩa? |
|---|---|---:|---:|---:|:--:|
| — (tham chiếu) | Expert markers + accessory | ~0.93 | 0.79–0.82 | — | — |
| Thông thấp | Label spreading (GMRF) + stacking | 0.927 | 0.785 | −0.005 | Không (p≥0.19) |
| Attention | GATv2 (đơn) | 0.835 | 0.462 | −0.091 | Kém rõ (over-smoothing) |
| Attention | GATv2 refine base-logit + stacking | 0.913 | 0.785 | −0.013 | Không |
| Thông cao | Laplacian residual (lệch HGT) | 0.892 | 0.780 | −0.009 | Không (AMP −0.019, p=0.001) |
| Đồ thị gen | GATv2 graph-autoencoder embedding | 0.906 | 0.752 | −0.013 | Không |

Label spreading (thông thấp) chi tiết theo thuốc (Δ F1 fused−base, 95% CI, p):
AMP −0.004 [−0.011,+0.002] p=0.19; AUG −0.003 [−0.010,+0.003] p=0.34; AXO −0.001 [−0.005,+0.003] p=0.63; CHL −0.003 [−0.010,+0.004] p=0.41; FOX −0.012 [−0.031,+0.007] p=0.23. → parity trên cả 5 thuốc.

Negative control (shuffled labels) balanced accuracy ≈ 0.50 cho mọi mô hình đồ thị → không rò rỉ.

## 2. Vì sao — giải thích bằng toán (graph signal processing)

- **Cấu trúc quần thể near-clonal:** đo lại trên accessory matrix, **mean pairwise Jaccard = 0.76**, 2.6% cặp genome > 0.9, chỉ 6 genome có "twin" gần trùng (mỗi genome 1941–2781 gene). → đồ thị similarity gần như một khối dày; theo Perron–Frobenius, eigenvector chính $u_1$ (tần số $\lambda_1=1$) ≈ chỉ báo của dòng clonal chiếm ~97–99%.
- **Mọi GNN = một bộ lọc phổ $g(S)$** với $S=D^{-1/2}WD^{-1/2}$.
  - *Thông thấp* (label spreading $g(\lambda)=\frac{1-\alpha}{1-\alpha\lambda}$; GAT với attention = phân phối Boltzmann, aggregation row-stochastic): $g(S)Y \approx$ tỉ lệ kháng trung bình theo dòng. Với kháng hiếm (6–17%) → dự đoán trơn ≈ "nhạy", recall sập → chính là over-smoothing quan sát được ở GAT.
  - *Thông cao* $g(\lambda)=1-\lambda$: bắt phần lệch khỏi dòng (gene kháng thu nhận ngang); nhưng thực nghiệm bị nhiễu gene biến thiên lấn át → thêm chiều nhiễu, hại nhẹ.
- **Lý do gốc:** feature đồ thị $g(S)x$ nằm trong span của cấu trúc lineage $L$; mà marker đã bắt tín hiệu cơ chế $C$ gần kịch trần (F1 0.89–0.96), còn $L$ là **confounder** không phải nhân quả. Do đó $I(Y; C, g(S)x)=I(Y;C)$ khi $Y \perp g(S)x \mid C$ → đồ thị không thêm được thông tin dự đoán vuông góc. Đây là giới hạn **cấu trúc**, không phải thiếu tuning.

## 3. Cách viết vào khoá luận

- ✅ Direction AE = "tested negative result": ba (bốn) họ mô hình đồ thị + attention đều chỉ đạt parity/kém baseline, kèm chứng minh phổ đồ thị vì sao (Chapter 4 §Graph-Signal View, Chapter 5 §RQ7). Đây là thứ bài 2025 không có, trung thực, khó phản biện.
- ✅ Bổ sung con số cấu trúc quần thể mới: mean Jaccard 0.76 (⚠️ khác "max 0.069" trong `ROBUSTNESS_SUMMARY.md` — con số cũ nên được rà lại/sửa).
- ❌ KHÔNG viết "graph attention cải thiện F1" — sai với kiểm định và mâu thuẫn với chương robustness.
- Nguồn số: `AE_random_cv.csv`, `AE_lineage_aware.csv`, `AE_negative_control.csv`, và các script trong repo scratchpad.
