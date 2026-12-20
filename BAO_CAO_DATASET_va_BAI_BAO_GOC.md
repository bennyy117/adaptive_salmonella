# Báo cáo mô tả: Dataset & Bài báo gốc

*Dự án dự đoán kháng kháng sinh (AMR) ở Salmonella. Tài liệu mô tả nguồn dữ liệu (1167 mẫu nội bộ +
BV-BRC), làm rõ ý nghĩa "hơn 200.000 hàng", và tóm tắt bài báo gốc 2025.*

---

## 1. Tổng quan: dự án dùng HAI nguồn dữ liệu

| | Dataset nội bộ (train) | Dataset ngoài (external validation) |
|---|---|---|
| Nguồn | Repo bài báo gốc 2025 | **BV-BRC** (API) |
| Số genome | **1167** *S.* Typhimurium | **2675** genome, **8 serovar** khác |
| Kháng sinh | 5 gốc (AMP, AUG, AXO, CHL, FOX) | 5 thuốc mở rộng thêm (TET, CIP, NAL, FIS/SSS, GEN…) |
| Nhãn | S/R, **mất cân bằng** (R = 6,1%–17,1%) | S/R theo **tần suất kháng thật** (không cân bằng nhân tạo) |
| Vai trò | Huấn luyện + so sánh với baseline | Kiểm định ngoài, chống rò rỉ, đo tổng quát hóa cross-serovar |

Ý tưởng: huấn luyện trên 1167 Typhimurium rồi **kiểm tra trên các serovar chưa từng thấy** lấy từ BV-BRC —
để biết mô hình có thật sự học cơ chế kháng thuốc hay chỉ học cấu trúc quần thể (dòng clonal).

---

## 2. Dataset nội bộ — 1167 mẫu *Salmonella* Typhimurium

Lấy từ repo công khai của bài báo gốc:
`https://github.com/347251369/Antimicrobial-resistance-prediction-in-Salmonella`.

Với **mỗi trong 5 kháng sinh gốc** (AMP – ampicillin, AUG – amoxicillin/clavulanate, AXO – ceftriaxone,
CHL – chloramphenicol, FOX – cefoxitin), dataset cung cấp 3 kiểu đặc trưng + nhãn, **căn khớp 100% theo
mã genome (accession)**:

1. **50 "paper-ready markers"** — bảng gene/genome do nhóm tác giả 2025 chọn sẵn (baseline chuyên gia).
2. **Ma trận gene phụ trợ (accessory)** — **1167 × 18125** nhị phân (có/không có gene), dựng bằng **Roary**
   (pangenome). Đây là tín hiệu dự đoán **mạnh nhất** (vượt core-SNP) theo kết quả của dự án.
3. **Ma trận core-SNP** — **126.087 vị trí SNP × 1167 genome** (ký tự nucleotide). Dùng để dựng
   **khoảng cách phát sinh loài thật** (Hamming → phân cụm dòng) cho kiểm định leave-lineage-out.
4. **Nhãn S/R** — kháng (R) / nhạy (S), **mất cân bằng mạnh** (tỉ lệ R chỉ 6,1%–17,1% tuỳ thuốc).

**Đặc điểm quan trọng (ảnh hưởng tới cách đọc kết quả):** bộ 1167 này **gần như một dòng (near-clonal)** —
Jaccard trung bình giữa các cặp genome ≈ 0,76, ~97–99% thuộc một dòng chính. Vì vậy split ngẫu nhiên dễ bị
**rò rỉ cấu trúc quần thể** (train/test chung dòng → accuracy ảo cao). Đây là lý do phải kiểm định
leave-lineage-out.

---

## 3. Dataset ngoài — BV-BRC

**BV-BRC** (Bacterial and Viral Bioinformatics Resource Center, `bv-brc.org`) là cơ sở dữ liệu bộ gen vi
khuẩn công khai của NIAID (kế thừa PATRIC). Nó tổng hợp hàng trăm nghìn bộ gen vi khuẩn kèm **chú giải gene,
kiểu hình kháng kháng sinh (AMR), MLST, metadata** và cho truy vấn qua **API REST** (không cần tải reads thô).

Dự án truy vấn BV-BRC bằng API (file `code/seqgraph_pipeline/external_fetch.py`) để lấy cho 2675 genome
thuộc 8 serovar non-Typhimurium:

| Bảng BV-BRC | Lấy gì | Dùng làm |
|---|---|---|
| `genome_amr` | kiểu hình S/R theo từng kháng sinh (và MIC broth-dilution, mg/L) | **nhãn** |
| `sp_gene` (source = NDARO) | determinant thu nhận do **AMRFinderPlus** gọi | đặc trưng cơ chế |
| `genome_feature` (pgfam / CDS) | họ gene chức năng (pgfam_id); chuỗi protein gyrA/parC/DHPS | đặc trưng + mutation QRDR |
| MLST | kiểu trình tự đa locus | **nhóm** cho split leave-MLST-out |

Khác với bộ nội bộ, bộ ngoài **giữ tần suất kháng thật** → đo được hiệu năng trong điều kiện thực tế.

---

## 4. "Hơn 200.000 hàng" nghĩa là gì?

Đây là **bảng kiểu hình AMR dạng DÀI (long-format)** của BV-BRC, không phải "200.000 genome".

**Một dòng = một phép đo kháng kháng sinh**, tức một bộ:
`(genome_id, kháng sinh, phương pháp/chuẩn xét nghiệm, giá trị đo / kết luận R-S-I)`.

Một genome được thử với **nhiều kháng sinh**, mỗi kháng sinh có thể có **nhiều phương pháp** (disk diffusion,
broth dilution…), **nhiều chuẩn** (CLSI/EUCAST) và **nhiều lần đo** → số dòng phình lên rất nhanh.

**Số thật (truy vấn BV-BRC, API genome_amr):**

| Truy vấn | Số bản ghi (hàng) |
|---|---:|
| *Salmonella enterica* (taxon 590) — tất cả bản ghi AMR | **283.729** |
| …trong đó kết luận "Resistant" | 184.597 |

→ Vậy "hơn 200.000 hàng" chính là **quy mô bảng kiểu hình AMR thô của Salmonella trên BV-BRC** (~283 nghìn
dòng). Pipeline **gộp (aggregate/deduplicate)** bảng dài này về **một nhãn S/R cho mỗi cặp (genome × kháng
sinh)**, rồi lọc còn **2675 genome** có kiểu hình dùng được → thu lại **bảng rộng gọn ~2675 hàng × số thuốc**
(file `external_labels.csv`, `external_labels_brothMIC.csv`).

Nói ngắn: **~283 nghìn dòng đo thô (long) → ~2675 genome (wide)** sau khi làm sạch và chuẩn hoá nhãn.

> Lưu ý: con số 283.729 là ảnh chụp tại thời điểm truy vấn (BV-BRC cập nhật liên tục); bậc độ lớn "> 200 nghìn"
> là ổn định. Tuỳ cách lọc taxon (chỉ *S. enterica* vs toàn chi *Salmonella*) con số có thể lớn hơn nhiều.

---

## 5. Tóm tắt bài báo gốc 2025

**Trích dẫn đầy đủ**
> You, Yujie; Tan, Kan; Jiang, Zekun; Zhang, Le. **"Developing a Predictive Platform for Salmonella
> Antimicrobial Resistance Based on a Large Language Model and Quantum Computing."** *Engineering*, 2025,
> 48(5): 174–184. DOI: 10.1016/j.eng.2025.01.013 (Le Zhang, Đại học Tứ Xuyên; open access).

Đây là **reference [1]** của khóa luận và là nguồn của dataset 1167 + 50 marker chuyên gia.

### 5.1. Bài toán
Dự đoán kiểu hình kháng kháng sinh của *Salmonella* trực tiếp từ bộ gen (genotype → phenotype), trên 1167
genome với 5 kháng sinh, trong điều kiện **dữ liệu mất cân bằng** (ít mẫu kháng).

### 5.2. Phương pháp (4 thành phần chính)

1. **Chọn đặc trưng hai bước (two-step feature selection):**
   **Chi-square** (lọc thô theo mức liên hệ với nhãn) → **Conditional Mutual Information Maximization (CMIM)**
   (chọn tinh, giảm dư thừa, giữ gene bổ sung thông tin). Kết quả là bộ marker gọn cho mỗi kháng sinh.
2. **Mô hình ngôn ngữ lớn — SARPLLM:** fine-tune **Qwen2** bằng **LoRA** để học quan hệ gene→kháng thuốc
   (coi đặc trưng gene như "ngôn ngữ"), đây là phần "Large Language Model" trong tiêu đề.
3. **Tăng cường dữ liệu lượng tử — QSMOTEN:** phiên bản **SMOTE "lượng tử hoá"** để sinh thêm mẫu lớp thiểu
   số (kháng) nhằm cân bằng dữ liệu — đây là phần "Quantum Computing" trong tiêu đề.
4. **Nền tảng trực tuyến + Knowledge Graph:** đóng gói mô hình thành **platform dự đoán online** kèm đồ thị
   tri thức (knowledge graph) về gene/kháng thuốc để tra cứu/diễn giải.

### 5.3. Kết quả (bài báo công bố)
- ⚠️ **ĐÃ ĐÍNH CHÍNH 17/11/2026.** Dòng này trước đây ghi "Headline: độ chính xác (accuracy) ~95% trên 5 kháng sinh". **Sai.** Bài báo chỉ báo F1; con số 95% là của báo chí, không có trong bài. Xem `results/gr1_gcn/CORRECTION_20261117.md`.
- Thông điệp: kết hợp LLM + tăng cường dữ liệu lượng tử cho dự đoán AMR chính xác cao, kèm công cụ trực tuyến.

### 5.4. Bối cảnh & lưu ý (theo phần phản biện của khóa luận)
- **"~95% accuracy" là metric DỄ trên dữ liệu mất cân bằng:** với tỉ lệ R chỉ 6–17%, một mô hình "đoán tất cả
  là nhạy (S)" đã đạt accuracy 0,83–0,94. Vì vậy accuracy cao **chưa chứng minh** mô hình bắt được ca kháng.
  Metric đáng tin hơn là **F1 / balanced-accuracy / AUC** trên lớp kháng.
- Bài báo báo cáo trên **split ngẫu nhiên đơn**; chưa kiểm soát rõ **rò rỉ cấu trúc quần thể** (dữ liệu
  near-clonal) và **chọn cấu hình dựa trên test set**.
- Khóa luận này dùng **đúng dataset đó** nhưng kiểm định **nghiêm ngặt hơn** (lặp 5×5 CV + t-test ghép cặp,
  split theo dòng phát sinh loài / MLST, negative control xáo nhãn, mutation QRDR thật) và vẫn đạt
  **accuracy trung bình 0,9855 + F1 0,886–0,971** dưới một giao thức kiểm định chặt hơn. ⚠️ Câu cũ ở đây viết "tức vượt bài gốc **trên chính metric của họ**"; câu đó **sai** và đã bị gỡ, vì bài báo không công bố accuracy. (Chi tiết: `results/accuracy_vs_paper.csv`, `results/STATISTICAL_VALIDATION_C4.md`.)

---

## 6. Tóm tắt một dòng
- **1167** = số genome *S.* Typhimurium (train), kèm accessory 1167×18125 và core-SNP 126.087×1167, nhãn R
  chỉ 6–17%, gần như một dòng.
- **BV-BRC** = nguồn dữ liệu ngoài (2675 genome, 8 serovar) truy vấn qua API, giữ tần suất kháng thật.
- **">200.000 hàng"** = bảng kiểu hình AMR **long-format** của Salmonella trên BV-BRC (**~283.729 dòng đo**),
  gộp lại thành ~2675 genome (wide) sau khi chuẩn hoá nhãn.
- **Bài báo gốc** (You et al., Engineering 2025) = chọn đặc trưng chi²+CMIM → LLM (Qwen2+LoRA, SARPLLM) +
  tăng cường dữ liệu lượng tử (QSMOTEN) + platform/knowledge graph, headline ~95% accuracy (metric lenient
  trên dữ liệu mất cân bằng).

*Các số liệu đã kiểm chứng: 1167/18125/126.087 (README + report/Chapter/3_Methodology.tex); 283.729 & 184.597
(truy vấn trực tiếp BV-BRC API genome_amr, taxon 590, 2026-10); trích dẫn bài báo (reference.bib key
`baseline2025`).*
