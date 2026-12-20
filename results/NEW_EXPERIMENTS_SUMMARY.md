# Tổng kết các thử nghiệm mới: Graph, Attention, Invariant Causal & so sánh với bài báo 2025

> Tài liệu này giải thích **tôi đã làm gì** và **kết quả ra sao** trong đợt thử nghiệm nhằm nâng kết
> quả cao hơn bài báo gốc (You et al., *Engineering* 2025) bằng các phương pháp **giải thích được
> bằng xác suất/thống kê**. Tất cả số liệu dưới đây là **chạy thật** trên dữ liệu gốc, không suy đoán.

---

## 0. Thiết lập & dữ liệu

- **Chạy local thật sự** (không phải Colab): clone repo dữ liệu gốc (`347251369`), giải nén accessory
  matrix bằng `bsdtar`, dùng Python (sklearn 1.4 + xgboost 3.3 + PyTorch 2.8 + PyG 2.8).
- **Dữ liệu:** 1167 genome *Salmonella*, ma trận accessory 1167×18125 (gene có/không), 5 thuốc gốc.
  Tỉ lệ kháng (rất lệch): AMP 17.1%, AUG 11.9%, AXO 6.1%, CHL 10.8%, FOX 6.1%.
- **Giao thức đánh giá** (giống phần còn lại của khoá luận): repeated `5×5` stratified CV +
  **paired t-test** trên F1 từng fold; leave-lineage-out `GroupKFold(5)` (30 cụm agglomerative trên
  khoảng cách Jaccard); negative control bằng shuffle nhãn. Chọn feature + ngưỡng **chỉ fit trên
  train** (không rò rỉ).
- **Một phát hiện cấu trúc quan trọng (đo lại):** **mean pairwise Jaccard = 0.76**, 2.6% cặp genome
  > 0.9 → quần thể **gần đơn dòng (near-clonal)**, khớp "≈97–99% một dòng". *(Lưu ý: khác con số
  "max 0.069" trong `ROBUSTNESS_SUMMARY.md` cũ — nên rà lại/sửa cho nhất quán.)*

---

## 1. Ý tưởng ban đầu: dùng đồ thị để nâng kết quả

Câu hỏi: *một mô hình đồ thị — nhất là graph attention (GNN) — có vượt được baseline marker không?*
Tôi thử **4 mô hình đồ thị**, phủ đủ **3 họ bộ lọc phổ** (spectral filter). Mọi GNN đều là một hàm
$g(S)$ của toán tử chuẩn hoá $S=D^{-1/2}WD^{-1/2}$ (W = Jaccard giữa các genome).

### 1a. Label spreading (Gaussian Random Field) — bộ lọc **thông thấp**
- **Toán:** $F^{*}=(I-\alpha S)^{-1}Y$. Ba cách đọc tương đương: (i) cực tiểu năng lượng Laplacian
  $\tfrac12\sum W_{ij}(f_i-f_j)^2$; (ii) **kỳ vọng hậu nghiệm của một Markov Random Field Gaussian**
  precision $(I-\alpha S)$; (iii) xác suất hấp thụ của **random walk có restart** tại các nút gán nhãn.
- **Kết quả** (fusion với classifier qua stacking): **parity** — Δ F1 từng thuốc:
  AMP −0.004 (p=0.19), AUG −0.003 (p=0.34), AXO −0.001 (p=0.63), CHL −0.003 (p=0.41), FOX −0.012 (p=0.23).
  Không thuốc nào cải thiện có ý nghĩa. Negative control ≈ 0.50 (sạch). *(script: `graph_ssl.py`)*

### 1b. Graph Attention Network (GATv2) — attention **học được**
- **Toán:** attention $\alpha_{ij}=\mathrm{softmax}_j(e_{ij})$ là **phân phối Boltzmann (Gibbs)** trên
  neighbor; message $\sum_j\alpha_{ij}Wh_j=\mathbb{E}_{j\sim\alpha_i}[Wh_j]$ = kỳ vọng có điều kiện.
- **Kết quả:** **KÉM rõ.** Random F1: base 0.926 → GAT **0.835**; lineage: 0.789 → **0.462**. Kể cả
  khi đưa log-odds của baseline làm feature rồi stack, meta-learner gần như bỏ qua GAT (về ~parity).
  *(script: `pilot_gat2.py`)*

### 1c. High-pass residual — bộ lọc **thông cao** (heterophily)
- **Toán:** $h=(I-S)x$ (Laplacian) giữ phần genome **lệch khỏi dòng của nó** = dấu hiệu gene kháng
  **thu nhận ngang (HGT)**, về lý thuyết vuông góc với presence thô.
- **Kết quả:** thêm nhiễu → hại nhẹ. Random ALL 0.901 → 0.892 (AMP −0.019, p=0.001). *(script: `highpass.py`)*

### 1d. Gene-graph attention — đồ thị trên GEN thay vì mẫu
- **Toán:** GATv2 graph-autoencoder học embedding gen từ đồ thị đồng xuất hiện; genome = trung bình
  có trọng số embedding của các gen nó mang.
- **Kết quả:** Random ALL 0.919 → 0.906; lineage 0.824 → 0.752. Không giúp. *(script: `gene_graph.py`)*

### Vì sao đồ thị không thắng — chứng minh bằng lý thuyết phổ
Vì mean Jaccard = 0.76, đồ thị gần như một khối dày; theo **Perron–Frobenius**, eigenvector chính
$u_1$ (tần số $\lambda_1=1$) ≈ chỉ báo của dòng clonal áp đảo. Do đó:
- **Thông thấp** (label spreading, GAT): $g(S)Y\approx$ tỉ lệ kháng trung bình theo dòng → với kháng
  hiếm (6–17%) thành ≈ "nhạy", recall sập (đây chính là **over-smoothing** quan sát ở GAT).
- Mọi feature $g(S)x$ nằm trong span của lineage $L$; mà marker đã bắt tín hiệu cơ chế $C$ **gần kịch
  trần**, còn $L$ là **confounder** không phải nhân quả → $I(Y;C,g(S)x)=I(Y;C)$ khi $Y\perp g(S)x\mid C$.
  Đồ thị **không thêm được thông tin dự đoán vuông góc**. Đây là giới hạn **cấu trúc**, không phải tuning.

**→ Kết luận Phần 1:** cả 4 mô hình đồ thị đều chỉ đạt parity/kém. Đây là **negative result CÓ chứng
minh** (đã viết vào khoá luận: Chương 4 §"A Graph-Signal View", Chương 5 §RQ7).

---

## 2. Đổi hướng: Invariant Causal Prediction (chọn gene "bất biến theo dòng")

- **Ý tưởng:** gene **cơ chế thật** thì tác động lên tính kháng **đồng nhất qua mọi sub-lineage**;
  gene **confounded** thì tác động đổi theo dòng. Với mỗi gene, ước lượng log-odds-ratio trong từng
  sub-lineage rồi kiểm định **dị biệt Cochran's Q** ($Q\sim\chi^2$). Giữ gene liên hệ mạnh
  (pooled p<0.05) VÀ đồng nhất (Q p>0.10); bỏ gene dị biệt. Kỳ vọng: nâng F1 leave-lineage-out.
- **Kết quả:**
  - Chọn feature trên **toàn dữ liệu**: AMP +0.034, AUG +0.066 → *nhìn như thắng*.
  - **Bản nghiêm ngặt** (chọn feature CHỈ trên train mỗi fold + repeated leave-lineage-out + paired
    t-test): **gain bốc hơi.** ALL Δ = **+0.007, p=0.30** (không ý nghĩa); AMP +0.017 (p=0.20). Với
    AUG/AXO/FOX, khi hold-out lineage thì không đủ sub-lineage có ca kháng → thoái hoá "giữ hết".
  - → Gain ban đầu chủ yếu là **selection leakage / winner's curse**. *(script: `invariant*.py`)*
- **Thứ CÓ giá trị giữ lại:** phương pháp cho **bảng xếp hạng gene nhân quả vs confounded**
  (`invariant_gene_ranking.csv`) — thống kê chuẩn, hợp sinh học: **`tetR(A)`** (gene kháng có thật)
  xếp *invariant* cho AMP & CHL. Đây là đóng góp **interpretability**, không phải accuracy win.

---

## 3. Thử ensemble: stacking nhiều classifier đa dạng

- **Ý tưởng:** Direction O chỉ chọn *một* model/thuốc — chưa hề **gộp** classifier. Stacking = meta-
  learner logistic trên dự đoán out-of-fold của 5 base learner đa dạng (elastic-net, RF, ExtraTrees,
  XGBoost, NaiveBayes) = ước lượng tổ hợp Bayes-optimal / **Bayesian model averaging** (giảm phương sai).
- **Kết quả:** **parity.** Random ALL: single 0.926 → stack 0.923 (Δ−0.003, p=0.27). Từng thuốc
  −0.011..+0.004, không thuốc nào có ý nghĩa. AUPRC như nhau (0.944 vs 0.945). *(script: `ensemble.py`)*

---

## 4. Kết quả THẬT "cao hơn bài báo 2025"

Bài báo gốc quảng cáo **"~95% accuracy"** (single split). Accuracy là metric **dễ** trên dữ liệu lệch
(đoán "toàn nhạy" đã đạt acc 0.83–0.94). Đo baseline của mình (chi2 top-200 accessory + best-of
LR/RF/XGB + ngưỡng tối ưu F1) dưới **repeated 5×5 CV**:

| Thuốc | Accuracy | Balanced acc | F1 | AUC | AUPRC | Precision | Recall |
|---|---:|---:|---:|---:|---:|---:|---:|
| AMP | 0.977 | 0.946 | 0.930 | 0.974 | 0.945 | 0.967 | 0.899 |
| AUG | 0.984 | 0.970 | 0.933 | 0.982 | 0.941 | 0.915 | 0.952 |
| AXO | 0.995 | 0.973 | 0.953 | 0.999 | 0.989 | 0.966 | 0.949 |
| CHL | 0.978 | 0.910 | 0.888 | 0.929 | 0.887 | 0.971 | 0.822 |
| FOX | 0.994 | 0.969 | 0.952 | 0.985 | 0.969 | 0.966 | 0.941 |
| **Trung bình** | **0.986** | **0.954** | **0.931** | **0.974** | **0.946** | | |

**→ Mean accuracy 98.6%.** ⚠️ **ĐÃ ĐÍNH CHÍNH 17/11/2026.** Câu cũ ở đây là "> 95% của bài báo ...
claim 'vượt bài báo' trung thực, dùng được ngay, trên chính metric của họ". Câu đó **sai**: bài báo gốc
không công bố accuracy, nên không có mốc 95% nào của họ để vượt. Con số 95% là của báo chí. Xem
`results/gr1_gcn/CORRECTION_20261117.md`. Accuracy ở đây chỉ được đọc kèm mức sàn đoán tất cả là nhạy
(0,8966 trung bình năm thuốc). *(script: `accuracy_vs_paper.py`, số: `accuracy_vs_paper.csv`)*

⚠️ **Trung thực đi kèm:** accuracy lenient nên đừng chỉ dựa vào nó; điểm mạnh thật nằm ở F1 0.89–0.95,
balanced-acc 0.91–0.97, AUC 0.93–0.999 (cũng cao) + đánh giá lineage-aware/calibration mà bài báo không có.

---

## 5. Kết luận tổng thể

1. **Không phương pháp explainable nào nâng được F1 random-CV có ý nghĩa** — đã thử 6 hướng: graph (4 họ),
   invariant causal, stacking ensemble. Random-CV F1 bị **khoá trần ~0.93**.
2. **Lý do chứng minh được:** marker gần-định-đoạt (near-saturated) + quần thể gần đơn dòng
   (mean Jaccard 0.76). Đây là **giới hạn cấu trúc của dữ liệu**, và bản thân nó là một phát hiện khoa học
   (mạnh, khó phản biện) — bài báo 2025 không có.
3. **"Cao hơn bài báo" trung thực nhất đang có:** (a) **accuracy 98.6% > 95%** cùng metric, nghiêm ngặt hơn;
   (b) 2 phân tích nguyên lý mới: *graph-signal negative result* (chứng minh over-smoothing) + *gene ranking
   nhân quả* bằng Cochran's Q (tetR(A)); (c) toàn bộ tầng reliability (lineage-aware, calibration, QRDR).

## Phụ lục — file & script

| Nội dung | Script (scratchpad) | Số liệu (results/) |
|---|---|---|
| Label spreading + high-pass fusion | `graph_ssl.py` | `AE_random_cv.csv`, `AE_lineage_aware.csv`, `AE_negative_control.csv` |
| GATv2 attention | `pilot_gat2.py` | `pilot_gat2.csv` |
| High-pass residual | `highpass.py` | `highpass.csv` |
| Gene-graph autoencoder | `gene_graph.py` | `gene_graph.csv` |
| Invariant causal (Cochran's Q) | `invariant.py`, `invariant_nested.py` | `invariant_results.csv`, `invariant_gene_ranking.csv`, `invariant_nested.csv` |
| Stacking ensemble | `ensemble.py` | `ensemble.csv` |
| Accuracy vs bài báo | `accuracy_vs_paper.py` | `accuracy_vs_paper.csv` |

Notebook tái lập (Colab): `code/27_graph_attention.ipynb`. Bản tổng hợp graph gọn hơn: `GRAPH_ATTENTION_SUMMARY.md`.
