# Chốt trước đợt HAV: Mô hình nền tảng protein–thuốc (ESM-2 35M + ChemBERTa-77M), Cổng thặng dư theo nút, và Đồ thị tương đồng trình tự ESM-2 toàn bộ 179 protein không cần danh mục cho MIC thứ tự có kiểm duyệt

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Bối cảnh và mục tiêu khoa học

Đợt HAU (27–28/12/2026) để lại ba nút thắt khoa học rõ ràng mà các phương pháp tiền huấn luyện và thiết kế đồ thị đúng bản chất sinh học có thể giải quyết trực tiếp trên chính bài toán *Salmonella* MIC thứ tự có kiểm duyệt (`1.677` bộ gen 8 serovar LOSO + `2.120` bộ gen 10 serovar mới, `14.683` quan sát, `2.172` ca kháng, `7` thuốc có điểm gãy CLSI, nhãn kháng khoảng `kiem_duyet`):

1. **Phần 1 — Nâng cấp Ý tưởng 1 bằng mô hình nền tảng tiền huấn luyện (`ESM-2 35M` + `ChemBERTa-77M-MTR`):**
   - Trong HAU, BPE huấn luyện từ đầu trên 99 protein (`0,6732` zero-shot 48 protein mới) thua cả 3-mer cố định (`0,8464`) lẫn đối chứng xáo trộn axit amin `ShufSeq` (`0,8030`), và độ tập trung chú ý vào 3 motif xúc tác của `blaCMY-2` (`SVSK`/`YAN`/`KTG` ± 5aa) chỉ ở mức ngẫu nhiên (`1,05×`–`1,15×`).
   - Đợt HAV thay BPE tự học bằng nhúng thực tế từ **`facebook/esm2_t12_35M_UR50D`** (`480` chiều, trích cả mean-pool và từng vị trí axit amin) kết hợp **`DeepChem/ChemBERTa-77M-MTR`** (`384` chiều, trích cả mean-pool và từng token SMILES), không dùng bất kỳ danh mục thuốc–allele nào khi huấn luyện:
     - `ESM2_Mean_ChemBERTa`: tương tác song tuyến tính bậc thấp `s(d, p) = (u_d W_D)^T (v_p W_P) / sqrt(h)` (`h = 12`), với PCA-32 cho protein ESM-2 (fit thuần trên 99 protein huấn luyện) và PCA-12 cho thuốc ChemBERTa (fit trên 22 thuốc PubChem).
     - `ESM2_ShufSeq_ChemBERTa` (**đối chứng âm cốt tử #1**): kiến trúc và PCA y hệt nhưng chạy **chính ESM-2 35M trên 179 chuỗi protein đã xáo trộn thứ tự axit amin** (cùng seed MD5 với HAU — giữ nguyên độ dài và thành phần AA, phá huỷ cấu trúc tiến hoá).
     - `ESM2_ResCrossAttn`: Cross-Attention theo **từng vị trí axit amin** (dùng nhúng ngữ cảnh từng residue của ESM-2 chiếu xuống 32 chiều bằng PCA fit thuần trên 99 protein huấn luyện) với truy vấn từ các token ChemBERTa (chiếu xuống 12 chiều), kiểm trực tiếp cả chuyển giao zero-shot 48 protein mới lẫn **khả năng định vị 3 motif xúc tác `SVSK`/`YAN`/`KTG` ± 5aa trên `blaCMY-2`**.
     - `ESM2_ResCrossAttn_ShufSeq` (**đối chứng âm cốt tử #2**): kiến trúc `ESM2_ResCrossAttn` chạy trên nhúng từng vị trí của chuỗi protein xáo trộn AA.

2. **Phần 2 — Sửa trực tiếp lỗi pha loãng đơn gene và nâng cấp `z_prot` của Ý tưởng 2 trên `N = 66` nút:**
   - Trong HAU, `DualEmb_ResGCN` (cổng vô hướng toàn cục $\gamma \approx 0,49$ trên đồ thị đồng xuất hiện plasmid NPMI) đạt NLL ngoài cohort tốt nhất (`-1,0720`), nhưng kéo hiệu ứng đơn gene `floR` từ `+3,95` xuống **`-1,19`** (đổi dấu).
   - Kiểm chứng ba nhánh có kiểm soát trên cùng `N = 66` nút (`n_train >= 3`) và cùng hàm hợp lý logit tích luỹ có kiểm duyệt:
     - `NodeGate_ResGCN_iFeat`: giữ nguyên `Z66_real` (`iFeature + BPE + 3-mer`) và đồ thị NPMI của HAU, chỉ thay cổng vô hướng $\gamma$ bằng **cổng thặng dư riêng từng nút** $\gamma_v = \sigma(g_v)$ khởi tạo tại $g_v = -3,0$ ($\gamma_v \approx 0,047$) có phạt L2 kéo $g_v$ về $-3,0$ (`M = diag(1 - gamma) + diag(gamma) @ A_off`).
     - `DualEmb_NoGraph_ESM2` và đối chứng `DualEmb_NoGraph_ESM2Shuf`: giữ kiến trúc `DualEmb_NoGraph`, thay `Z66_iFeat` bằng `Z66_ESM2` (PCA-32 của ESM-2 35M thật, fit thuần trên train) so với `Z66_ESM2Shuf` (PCA-32 của ESM-2 trên chuỗi xáo trộn AA).
     - `NodeGate_ResGCN_ESM2`: kết hợp cổng từng nút với `Z66_ESM2`.

3. **Phần 3 — Đột phá chính: Đồ thị tương đồng trình tự ESM-2 trên toàn bộ `N = 179` protein không cần danh mục (`ESM2_HomGraph_179`) + Conformal có trọng số tách chiều:**
   - Hai lý do khiến toàn bộ nhánh 66-gene của HAU bỏ sót `156–347` ca trên 10 serovar mới (so với `A = 70`, `C = 43`, `A + quy tắc = 41`): (i) cắt `n_train >= 3` bỏ mù `113` đồng dạng hiếm/mới (như `WP_001747811.1` `floR` xuất hiện 37 lần và `WP_001043265.1` `sul2` xuất hiện 79 lần trên 10 serovar mới, cộng 48 protein có `n_train = 0`); và (ii) đồ thị đồng xuất hiện nối nhầm gene khác cơ chế trên cùng plasmid.
   - Xây dựng **Đồ thị tương đồng tiến hoá ESM-2** hoàn toàn không cần tên gene (`ky_hieu`), không cần họ thủ công (`P1a`), không cần danh mục thuốc–allele (`alB`):
     - Khử dị hướng ESM-2 bằng tâm $\mu_{\text{tr}}$ tính **thuần trên các protein xuất hiện trong tập huấn luyện của fold** (G0b), tính cosine tâm hoá $c_{uv}$.
     - Từ phân bố không giám sát đã kiểm riêng trên 99 protein huấn luyện (không nhìn nhãn hay 48 protein mới: tỉ số cạnh thật/xáo đạt `213/17 = 12,5×` tại `0,85`), khoá ngưỡng cứng $\tau_{\text{esm}} = 0,85$: $A^{\text{hom}}_{uv} = c_{uv} \cdot \mathbb{I}(c_{uv} \ge 0,85)$.
     - Phép gộp cực đại chuẩn hoá theo bậc đồ thị tương đồng (bất biến với số lượng đồng dạng trong cụm dưới phạt L2):
       $$\tilde{X}^{\text{hom}}_{i, v} = \frac{1}{\sqrt{\sum_{v' \in \mathcal{V}_{\text{tr}}} A^{\text{hom}}_{v, v'}}} \max_{u \in \mathcal{P}_i} A^{\text{hom}}_{u, v}, \quad v \in \mathcal{V}_{\text{tr}}.$$
     - So sánh 5 nhánh dưới cùng hàm hợp lý logit tích luỹ cân bằng lớp (`lam = 1,0`) và hiệu chuẩn conformal chéo dòng có trọng số (`alpha = 0,10`):
       1. `Lin179_Raw (w30)`: 179 cột nhị phân rời rạc (không đồ thị, không ESM-2), trọng số mật độ trên `P1a` (30 họ).
       2. `ESM2_HomGraph_179 (w30)`: đồ thị tương đồng ESM-2 ($\tau = 0,85$), trọng số mật độ trên `P1a` (so trực tiếp công bằng với `A`, `B_w30`, `Lin66`, HAU).
       3. `ESM2_HomGraph_179 (w_esm_pca)` (**100% không cần danh mục hay họ thủ công từ đầu tới cuối**): chính mô hình `ESM2_HomGraph_179`, nhưng trọng số tỉ số mật độ tính trên **16 thành phần PCA không giám sát** của $\tilde{X}^{\text{hom}}$ (fit thuần trên tập huấn luyện) để tránh bẫy chiều cao Kish của đợt HAT.
       4. `Kmer3_HomGraph_179 (w30)` (**đối chứng trình tự kinh điển mạnh**): công thức đồ thị tương đồng y hệt, thay ESM-2 bằng cosine 3-mer TF-IDF (fit thuần trên protein huấn luyện, khoá ngưỡng $\tau_{\text{kmer}} = 0,30$ tương ứng 126 cạnh trên train-99).
       5. `ShufESM2_HomGraph_179 (w30)` (**đối chứng âm cốt tử #3**): công thức đồ thị tương đồng y hệt tại $\tau = 0,85$ nhưng chạy trên `esm2_mean_shuf.npy`.
     - Đánh giá thêm phép ghép cứng tầng quyết định `+ quy tắc` (`alB`) cho các nhánh chính và kiểm định lại hiệu ứng đơn gene (`floR`, `sul2`).

## Cổng kiểm kỹ thuật (G0)

- **G0a (đạo hàm giải tích):** Mọi mô hình tối ưu tuỳ chỉnh (`ESM2_Mean_ChemBERTa`, `ESM2_ResCrossAttn`, `NodeGate_ResGCN`) phải khớp đạo hàm sai phân hữu hạn trung tâm với sai số tương đối cực đại **`< 1e-6`** trước khi huấn luyện.
- **G0b (không rò rỉ):** Mọi vector tâm hoá ESM-2, phép chiếu PCA protein, 3-mer TF-IDF, cạnh đồ thị đồng xuất hiện/tương đồng, chuẩn hoá đặc trưng và PCA trọng số mật độ `w_esm_pca` đều được fit **thuần trên tập huấn luyện của từng fold** (không chạm 48 protein mới hay serovar giữ lại).

## Mười dự đoán chốt trước (mỗi cái một độ tin %)

- **HAV1** (tin 75) **ESM-2 tiền huấn luyện vượt xa BPE tự học và đối chứng xáo AA trên zero-shot 48 protein mới:** `ESM2_Mean_ChemBERTa` đạt `ZS_all48_AUROC >= 0,80` VÀ vượt HAU `BPE_CrossAttn` (`0,6732`) ít nhất `+0,10` VÀ vượt đối chứng `ESM2_ShufSeq_ChemBERTa` ít nhất `+0,10`.
- **HAV2** (tin 60) **ESM-2 vượt 3-mer cố định (`Kmer3_CrossAttn = 0,8464`) trên zero-shot 48 protein mới:** `max(ZS_all48(ESM2_Mean_ChemBERTa), ZS_all48(ESM2_ResCrossAttn)) > 0,8464`.
- **HAV3** (tin 65) **Giới hạn định vị túi gắn từ giám sát MIC 7 thuốc ngay cả với ESM-2 từng vị trí:** Trên `blaCMY-2` (`SVSK`/`YAN`/`KTG` ± 5aa), độ giàu chú ý trung bình hai thuốc (`cefoxitin` và `amoxicillin/clavulanic acid`) của `ESM2_ResCrossAttn` vẫn nhỏ hơn `2,0×` (`mean_enrichment < 2,0`).
- **HAV4** (tin 70) **Cổng thặng dư riêng theo từng nút chữa được pha loãng đơn gene `floR`:** Trên `N = 66` nút, `NodeGate_ResGCN_iFeat` đưa hiệu ứng đơn gene `floR` từ `-1,1947` của HAU lên **`> +2,0`** VÀ đạt LOSO log-likelihood trung bình 7 thuốc cao hơn HAU `DualEmb_ResGCN` (`> -1,1942`).
- **HAV5** (tin 65) **Nâng cấp `z_prot` lên ESM-2 trên `N = 66` nút cải thiện chuyển dòng:** Trên 10 serovar mới, `DualEmb_NoGraph_ESM2` đạt drug-mean log-likelihood cao hơn đối chứng xáo AA `DualEmb_NoGraph_ESM2Shuf` VÀ cao hơn `DualEmb_NoGraph` dùng iFeature của HAU (`> -1,1570`).
- **HAV6** (tin 80) **Đồ thị tương đồng ESM-2 trên 179 protein vượt xa rời rạc và đối chứng xáo trên 10 serovar mới:** Dưới cùng trọng số `w30`, `ESM2_HomGraph_179 (w30)` bỏ sót ít ca kháng hơn `Lin179_Raw (w30)`, ít hơn `ShufESM2_HomGraph_179 (w30)`, VÀ giảm ít nhất `50%` số ca bỏ sót so với `Lin66` của HAU (`<= 82` so với `165`).
- **HAV7** (tin 70) **Đồ thị tương đồng ESM-2 không cần danh mục đánh bại mô hình chuẩn 30 họ `A` (`70` ca bỏ sót) của Bản thảo 2 trên 10 serovar mới:** `ESM2_HomGraph_179 (w30)` bỏ sót **`<= 60`** ca trên `2.172` ca kháng (vượt hẳn mốc `70` của `A`) ĐỒNG THỜI giữ độ phủ conformal hai phía trên 62 ô **`>= 0,90`**.
- **HAV8** (tin 65) **Đường ống 100% không danh mục từ đầu tới cuối (`ESM2_HomGraph_179 (w_esm_pca)`) tránh được bẫy Kish của đợt HAT và vẫn thắng `A`:** Đạt trung vị cỡ mẫu hiệu dụng Kish chuẩn hoá **`>= 0,12`** (tránh mức sụp `0,0747` của nhánh `B`), độ phủ hai phía 62 ô **`>= 0,90`**, tỉ lệ gọi chắc **`>= 0,60`**, VÀ bỏ sót **`< 70`** ca trên 10 serovar mới.
- **HAV9** (tin 55) **ESM-2 Homology Graph so với 3-mer Homology Graph và tính bất biến đơn gene:** Trên 10 serovar mới (`w30`), `ESM2_HomGraph_179 (w30)` đạt drug-mean log-likelihood cao hơn `Kmer3_HomGraph_179 (w30)` VÀ giữ nguyên tín hiệu đơn gene không pha loãng (`floR > +3,0` và `sul2 > +2,5`).
- **HAV10** (tin 65) **Trần bất khả quy của 41 ca thiếu allele NDARO:** `ESM2_HomGraph_179 (w30)` một mình vẫn bỏ sót **`>= 41`** ca trên 10 serovar mới, VÀ phép ghép cứng `ESM2_HomGraph_179 (w30) + quy tắc` rơi vào khoảng `[38, 44]` ca bỏ sót (khớp mốc `41` của `A + quy tắc` mà không nới tập quá đà).

Dự báo số lần trượt: `0,25 + 0,40 + 0,35 + 0,30 + 0,35 + 0,20 + 0,30 + 0,35 + 0,45 + 0,35 = 3,30` trên 10 phép thử thật (độ tin trung bình `67,0%`).

## Quy tắc rỗng và quy tắc đọc

- Nếu bất kỳ nhánh tối ưu nào không hội tụ hoặc sinh `NaN` trên bất kỳ thuốc nào, đánh dấu các dự đoán liên quan là `khong_phai_phep_thu` và không suy diễn thêm.
- **Đọc Phần 1:** Nếu `HAV1` đạt (ESM-2 vượt xa cả BPE lẫn `ESM2_ShufSeq`), ta chứng minh được khác biệt bản chất giữa biểu diễn tiến hoá tiền huấn luyện và dấu vân tay thành phần AA của HAU. Nếu `HAV3` đạt (`< 2,0×`), ghi thẳng rằng ngay cả ESM-2 35M cũng chưa thể định vị túi xúc tác chỉ từ giám sát MIC 7 thuốc; nếu `HAV3` trượt theo chiều dương (`>= 2,0×`), đó là bằng chứng định vị túi gắn thực sự cần phân tích sâu từng residue.
- **Đọc Phần 2 & 3:** So sánh song song `Co-occurrence GCN` (HAU) vs `NodeGate-ResGCN` vs `ESM2_HomGraph_179` vs `Kmer3_HomGraph_179` vs `ShufESM2_HomGraph_179` và so trực tiếp với bảng chuẩn Bản thảo 2 (`A = 70`, `B_w30 = 57`, `C = 43`, `A + quy tắc = 41`). Nếu `HAV6`, `HAV7`, `HAV8` cùng đạt, ta có lần đầu tiên trong toàn dự án một **kiến trúc đồ thị sinh học (đồ thị tương đồng tiến hoá ESM-2) thắng rõ mô hình tuyến tính chuẩn 30 họ của Bản thảo 2 trên kiểm định ngoài 10 serovar mới mà hoàn toàn không cần danh mục thuốc–allele thủ công**, giải thích trọn vẹn vì sao đồ thị STRING nhiễm sắc thể (Bản thảo 1) và đồ thị đồng xuất hiện plasmid (HAI/HAU) thất bại còn đồ thị tương đồng trình tự lại thành công.
- Ghi nhận đầy đủ mọi kết quả âm lẫn kết quả dương, kiểm chứng độc lập bằng `verify_hav.py`.
