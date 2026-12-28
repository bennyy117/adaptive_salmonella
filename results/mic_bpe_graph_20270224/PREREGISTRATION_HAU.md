# Chốt trước đợt HAU: BPE + Cross-Attention thuốc–protein và Đồ thị N gene với nhúng hai thành phần cho MIC thứ tự có kiểm duyệt

Viết ngày 27/12/2026 (TRƯỚC mọi lần khớp mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Mục tiêu khoa học

Kiểm nghiệm nghiêm túc, có đối chứng âm hai ý tưởng nghiên cứu mới trực tiếp trên bài toán *Salmonella* MIC thứ tự có kiểm duyệt (cohort 8 serovar `1.677` bộ gen LOSO + kiểm định ngoài `10` serovar mới `2.120` bộ gen, 7 thuốc có điểm gãy CLSI, nhãn kháng khoảng `nhan_khang(..., "kiem_duyet")`):

1. **Ý tưởng 1 — Tách từ BPE cho trình tự protein và SMILES thuốc + Cross-Attention thuốc–protein:**
   - Huấn luyện bộ tách từ **BPE** (Sennrich và cs.) thực sự cho **protein** (`V_prot = 128` token, học hoàn toàn trên `99` trình tự protein xuất hiện ở tập huấn luyện, không nhìn `48` protein mới) và cho **SMILES thuốc** (`V_drug = 64` token trên `22` SMILES kháng sinh chuẩn từ PubChem).
   - Xây dựng mô hình **đa thuốc thống nhất** (`BPE-CrossAttn`) dùng đúng hàm hợp lý logit tích luỹ có kiểm duyệt trên cả 7 thuốc đồng thời: mỗi token BPE của thuốc `d` thực hiện Scaled Dot-Product Cross-Attention lên toàn bộ token BPE của protein `p` để tạo điểm tương tác thuốc–protein $s(d, p)$ và bản đồ chú ý $\alpha_{d,p}(a, b)$, cộng qua các protein chủng mang $\eta_{i,d} = \sum_{p \in \mathcal{P}_i} s(d, p)$.
   - **Đối chứng bắt buộc:**
     - `Kmer3-CrossAttn`: thay protein BPE bằng tách 3-mer cố định (kiểm xem BPE có hơn k-mer không).
     - `ShufSeq-CrossAttn`: xáo trộn ngẫu nhiên thứ tự axit amin của từng protein (giữ nguyên độ dài và thành phần AA — kiểm xem Cross-Attention có học motif trình tự thật hay chỉ nhớ danh tính protein).
     - `Lin-A`: mô hình tuyến tính 30 họ theo từng thuốc của bài.
   - **Phép thử định lượng và cơ chế:**
     - **Chuyển giao zero-shot lên 48 protein chưa từng thấy trong huấn luyện** (`n_train == 0, n_unseen10 > 0`, gồm `17` protein kháng thuộc 7 thuốc tạo `24` cặp dương trên `336` cặp `(thuốc, protein mới)`): đo AUROC xếp hạng cặp thuốc–protein nhân quả so với không nhân quả mà **không dùng bất kỳ ánh xạ danh mục thuốc nào lúc huấn luyện**.
     - **Định vị protein nhân quả (179 protein × 7 thuốc):** AUROC trung bình theo thuốc của $s(d, p)$ tách protein cơ chế khỏi protein đi kèm.
     - **Trích bản đồ Cross-Attention mức token:** in top cặp `(token BPE thuốc → token BPE protein + vị trí axit amin)` cho các cặp chuẩn (`cefoxitin`/`amoxicillin` × `blaCMY-2`, `chloramphenicol` × `floR`, `sulfisoxazole` × `sul2`, `gentamicin` × `aac(3)`/`ant(2'')`/`grdA`) và đối chiếu tỉ lệ chú ý rơi vào vùng motif hoạt động kinh điển (ví dụ `SXXK`/`SXN`/`KTG` ở beta-lactamase lớp C) so với nền ngẫu nhiên.
     - **Hiệu năng dự đoán MIC:** log-likelihood giữ lại trên LOSO 8 serovar và bỏ sót/gọi chắc ngoài cohort (`10` serovar mới) dưới `BoDuDoanMIC`.

2. **Ý tưởng 2 — Đồ thị đủ N gene cho mọi chủng với vector nút hai thành phần `[e_state(0/1) || z_prot(v)]`:**
   - Giữ đủ **`N = 66` nút** (toàn bộ `66` protein NDARO có `>= 3` bộ gen trong tập huấn luyện 1.677) trên mọi chủng.
   - Khởi tạo mỗi nút $v$ của chủng $i$ bằng ghép hai thành phần:
     1. **Thành phần 1 (`K = 8` chiều, dùng chung cho mọi nút):** $e_1$ nếu chủng mang gene $v$, $e_0$ nếu không mang.
     2. **Thành phần 2 ($z_{\text{prot}}(v) \in \mathbb{R}^{D}$, đặc trưng sinh lý–trình tự thật từ trình tự protein RefSeq):**
        - Đặc trưng hoá lý kiểu **iFeature** (20 AAC + 21 CTDC theo 7 nhóm hoá lý chuẩn + độ dài, khối lượng phân tử, GRAVY, độ thơm, điện tích ròng ở pH 7),
        - Phổ token **Protein BPE** từ Ý tưởng 1 (SVD 16 chiều khớp trong tập huấn luyện),
        - Phổ **3-mer** (SVD 16 chiều khớp trong tập huấn luyện).
        *(Ghi rõ giới hạn CPU pilot: PSSM/PSI-BLAST, ESM-2/ProtT5 và cấu trúc 3D AlphaFold2/DSSP/EGNN chưa chạy trên máy CPU không GPU này; mã cung cấp giao diện chuẩn `[N, D]` để nạp trực tiếp bất kỳ embedding ngoài nào sau này.)*
   - **6 nhánh cắt lớp (đều cùng hàm hợp lý logit tích luỹ có kiểm duyệt trên 7 thuốc, kiểm đạo hàm giải tích sai số `< 1e-6` so với sai phân hữu hạn):**
     - `Lin-66`: mô hình tuyến tính trên chính `66` cột nhị phân đó.
     - `DualEmb-NoGraph`: bộ mã hoá phi tuyến theo nút $\phi([e_{\text{state}}(x_{i,v}) \,\|\, z_{\text{prot}}(v)])$ cộng gộp trên `66` nút, **không cạnh đồ thị** (tách riêng hiệu quả của biểu diễn hai thành phần).
     - `DualEmb-GCN`: lan truyền GCN chuẩn trên đồ thị đồng xuất hiện $\tilde{A}$ (NPMI `> 0,30`, đồng xuất hiện `>= 5`, tính lại trong từng fold huấn luyện).
     - `DualEmb-ResGCN`: GCN có cổng thặng dư học được $\gamma \in (0, 1)$ tách rõ tín hiệu tự thân nút khỏi tổng hàng xóm (kiểm xem cổng thặng dư có chữa được lỗi pha loãng `floR`/`sul` của đợt HAI không).
     - `DualEmb-ShufGraph`: đối chứng đồ thị xáo cạnh giữ nguyên bậc nút (cùng kiến trúc `ResGCN`).
     - `DualEmb-ShufProt`: đối chứng xáo trộn ngẫu nhiên vector $z_{\text{prot}}$ giữa các nút (cùng kiến trúc `NoGraph` / `ResGCN` — kiểm xem đặc trưng protein thật có mang thông tin chuyển giao hay chỉ đóng vai trò ID nút).

## Cổng kiểm kỹ thuật (G0)

- **G0a (đạo hàm giải tích):** Cả hai mô hình (`BPE-CrossAttn` và `DualEmb-ResGCN`) phải khớp đạo hàm sai phân hữu hạn trung tâm với sai số tương đối cực đại `< 1e-5` trước khi huấn luyện.
- **G0b (không rò rỉ):** Mọi bảng gộp BPE protein, SVD, chuẩn hoá đặc trưng và cạnh đồ thị $\tilde{A}$ được tính **thuần trên tập huấn luyện** (không chạm `48` protein mới hay serovar giữ lại).

## Tám dự đoán chốt trước (mỗi cái một độ tin %)

- **HAU1** (tin 75) **Zero-shot trên 48 protein mới (`336` cặp thuốc–protein, `24` cặp nhân quả):** `BPE-CrossAttn` đạt AUROC **>= 0,70** VÀ vượt đối chứng xáo trộn trình tự `ShufSeq-CrossAttn` ít nhất **+0,10 AUROC**.
- **HAU2** (tin 55) **BPE so với 3-mer cố định:** Trên phép thử zero-shot 48 protein mới, `BPE-CrossAttn` đạt AUROC **cao hơn** `Kmer3-CrossAttn` (`AUROC_BPE > AUROC_Kmer3`).
- **HAU3** (tin 70) **Định vị protein nhân quả (`179` protein × `7` thuốc):** Trung bình theo thuốc (các thuốc có `>= 2` protein nhân quả), điểm $s(d, p)$ của `BPE-CrossAttn` đạt AUROC **>= 0,75** trong việc xếp protein nhân quả lên trên protein đi kèm VÀ cao hơn `ShufSeq-CrossAttn`.
- **HAU4** (tin 65) **Hiệu năng dự đoán MIC của mô hình đa thuốc BPE:** `BPE-CrossAttn` một mình vẫn bỏ sót **nhiều hơn** cấu hình tuyến tính 30 họ ghép quy tắc trên 10 serovar mới (`sot_BPE > 41`), VÀ có trung bình log-likelihood LOSO **thấp hơn** mô hình tuyến tính theo từng thuốc (`Lin-66`).
- **HAU5** (tin 70) **Lặp lại hiệu ứng pha loãng đồ thị ở Ý tưởng 2:** Trên cohort LOSO (7 thuốc), `DualEmb-GCN` không cổng thặng dư có trung bình log-likelihood **thấp hơn** `DualEmb-NoGraph` (`ll_GCN < ll_NoGraph`).
- **HAU6** (tin 65) **Cổng thặng dư cứu GCN:** Trên cohort LOSO (7 thuốc), `DualEmb-ResGCN` có trung bình log-likelihood **cao hơn** `DualEmb-GCN` (`ll_ResGCN > ll_GCN`).
- **HAU7** (tin 60) **Đối chứng cấu trúc đồ thị thật:** Trên cohort LOSO (7 thuốc), `DualEmb-ResGCN` trên đồ thị đồng xuất hiện thật **không** vượt `DualEmb-ShufGraph` quá `+0,01` log-likelihood (`ll_ResGCN - ll_ShufGraph <= 0,01`).
- **HAU8** (tin 60) **Đối chứng đặc trưng protein thật (`iFeature + BPE`):** Trên 10 serovar mới (kiểm định ngoài, 7 thuốc), mô hình dùng đặc trưng protein thật (`DualEmb-NoGraph`) đạt log-likelihood **cao hơn** đối chứng xáo trộn đặc trưng protein (`DualEmb-ShufProt`).

Dự báo số lần trượt: `0,25 + 0,45 + 0,30 + 0,35 + 0,30 + 0,35 + 0,40 + 0,40 = 2,80` trên 8 phép thử thật (độ tin trung bình `65,0%`).

## Quy tắc rỗng và quy tắc đọc

- Nếu một nhánh không hội tụ hoặc sinh NaN trên bất kỳ thuốc nào, đánh dấu dự đoán liên quan là `khong_phai_phep_thu` và dừng đánh giá nhánh đó.
- **Đọc Ý tưởng 1:** Nếu HAU1 đạt, BPE + Cross-Attention chứng minh được khả năng **chuyển giao trình tự sang biến thể protein mới chưa thấy trong huấn luyện** (không cần ánh xạ thuốc) — hướng rất đáng đầu tư cho mục tiêu phát hiện allele mới và giải thích vùng tác động. Nếu HAU4 cùng đạt, ghi thẳng rằng mô hình này bổ sung khả năng tổng quát hoá/diễn giải chứ chưa thay thế mô hình tuyến tính + quy tắc trên cơ chế đã biết.
- **Đọc Ý tưởng 2:** So sánh song song `NoGraph` vs `GCN` vs `ResGCN` vs `ShufGraph` vs `ShufProt` cho câu trả lời rõ ràng từng thành phần: (i) trạng thái 0/1 dùng chung + đặc trưng protein có ích không, (ii) lan truyền đồ thị đồng xuất hiện có giúp hay hại, và (iii) cổng thặng dư có sửa được chỗ hại đó không.
- Ghi rõ mọi kết quả âm lẫn kết quả dương, không chọn lọc thuốc hay ví dụ.
