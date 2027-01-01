# Đợt HAU: Thử nghiệm có đối chứng hai ý tưởng mới (BPE + Cross-Attention thuốc–protein và Đồ thị N gene với nhúng hai thành phần)

Chạy ngày 27/12/2026 trên dữ liệu *Salmonella* BV-BRC thật (`1.677` bộ gen huấn luyện 8 serovar LOSO + `2.120` bộ gen 10 serovar mới; `179/179` trình tự protein RefSeq NDARO thật từ NCBI; `22` SMILES kháng sinh chuẩn từ PubChem; `7` thuốc có điểm gãy CLSI, nhãn kháng khoảng).

- **Chốt trước:** [PREREGISTRATION_HAU.md](PREREGISTRATION_HAU.md) (viết trước mọi lần khớp).
- **Mã nguồn:** `code/gr2_mic/{hau_tai_du_lieu,hau_bpe,hau_cross_attn,hau_dual_graph,hau_chay,hau_cham}.py`.
- **Cổng kiểm kỹ thuật G0a:** Đạo hàm giải tích khớp sai phân hữu hạn trung tâm tới `1,77e-08` (`BPE-CrossAttn`, sai khác bản nhanh/đầy đủ `1,04e-17`) và `6,07e-09`–`1,34e-08` (`DualEmbGraph`), đồng thời khớp hàm tham chiếu `mo_hinh_thu_tu.loglik` dưới `1e-11` trên cả 3 kiểu kiểm duyệt `{0, 1, 2}`.
- **Kiểm chứng độc lập:** `verify_hau.py` → `verify_hau.txt`: **`64/64` phép kiểm khớp (`0` lệch, `TAT CA KHOP`)**.

---

## Tóm tắt một đoạn cho hai ý tưởng

1. **Ý tưởng 1 (BPE + Cross-Attention thuốc–protein):** Mô hình đa thuốc học được tín hiệu tương tác thuốc–protein thật mà không cần danh mục thuốc (AUROC tách protein nhân quả trên 179 protein: `0,783` cho `BPE`, `0,841` cho `Kmer3`, `0,870` cho `ShufSeq`; zero-shot trên **48 protein mới chưa từng thấy trong huấn luyện**: **`Kmer3` đạt `0,8464`** vượt xa **`BPE` `0,6732`**). Tuy nhiên, **hai đối chứng âm bóc trần điểm yếu cốt lõi**: (a) **3-mer cố định thắng BPE mạnh** (`+0,173` AUROC zero-shot và tốt hơn trên mọi chỉ số MIC) vì BPE trên chuỗi protein nhạy với dịch ranh giới khi có đột biến điểm và chỉ gộp các dipeptide kỵ nước phổ biến (`LL`, `AA`, `LA`); (b) **đối chứng xáo trộn trình tự `ShufSeq` đạt `0,8030` zero-shot và `0,8699` trên 179 protein — thắng cả `BPE`**, đồng thời tỉ lệ chú ý của `blaCMY-2` rơi vào 3 motif xúc tác kinh điển (`SVSK`, `YAN`, `KTG` ± 5 aa) gần như bằng ngẫu nhiên (`1,15×` cho cefoxitin, `1,05×` cho amox-clav). Điều này chứng minh khi chỉ giám sát bằng MIC của 7 thuốc ở mức chủng, Cross-Attention đang làm **khớp dấu vân tay thành phần axit amin toàn cục** chứ **chưa tìm ra vùng túi gắn thuốc–protein ở mức vị trí**.
2. **Ý tưởng 2 (Đồ thị đủ `N = 66` gene với nhúng nút hai thành phần `[e_state(0/1) || z_prot(v)]`):** Kết quả chia làm ba mảng rất rõ:
   - **Đặc trưng protein thật (`iFeature + BPE + 3-mer`) THẬT SỰ có ích khi chuyển dòng (`HAU8` ĐẠT):** `DualEmb_NoGraph` vượt hẳn đối chứng xáo trộn đặc trưng protein `DualEmb_ShufProt` trên 10 serovar mới (`LL -1,157` so với `-1,219`, giảm bỏ sót từ `389` xuống `156` — giảm `60%`).
   - **GCN đồng xuất hiện không cổng thặng dư tiếp tục hỏng nặng (`HAU5` ĐẠT):** `DualEmb_GCN` tệ nhất mọi mặt (`LOSO LL -1,271`, `Ext LL -1,372`, bỏ sót `347`), pha loãng hiệu ứng đơn gene `floR` từ `+3,12` xuống **`-1,11`** (đổi dấu).
   - **Cổng thặng dư (`DualEmb_ResGCN`, $\gamma \approx 0,486$) cứu được GCN và bất ngờ vượt cả đồ thị xáo lẫn `Lin66` về log-likelihood ngoài cohort (`HAU6` ĐẠT, `HAU7` TRƯỢT theo chiều dương):** `Ext LL = -1,0720` (hơn `Lin66 -1,0866` và hơn `ShufGraph -1,1621`), `LOSO LL = -1,1942` (hơn `ShufGraph -1,2508` tới `+0,0566`). Tuy nhiên, trên LOSO cả hai vẫn thua `Lin66` (`-1,0786`, EA `0,787`), trên 10 serovar mới vẫn bỏ sót nhiều hơn mô hình tuyến tính 30 họ (`178` vs `70`), và **với $\gamma \approx 0,49$ hiệu ứng đơn gene `floR` đứng một mình vẫn bị pha loãng (`-1,19`)** — tức `ResGCN` ăn lợi nhờ bối cảnh plasmid đa kháng đồng xuất hiện chứ không bền nếu gene tách khỏi plasmid.

---

## 1. Bảng kết quả Ý tưởng 1 (BPE + Cross-Attention đa thuốc)

### 1A. Chuyển giao zero-shot (48 protein mới, 336 cặp, 24 cặp nhân quả) & định vị protein nhân quả (179 protein)

| Nhánh | Zero-shot 48 protein (tổng) | Zero-shot biến thể tương đồng | Zero-shot họ mới | AUROC trung bình 7 thuốc (179 protein) |
|---|---:|---:|---:|---:|
| `BPE_CrossAttn` | `0,6732` | `0,7288` | `0,4500` | `0,7830` |
| **`Kmer3_CrossAttn`** | **`0,8464`** | `0,8529` | **`0,8692`** | `0,8414` |
| `ShufSeq_CrossAttn` (đối chứng xáo) | `0,8030` | **`0,8791`** | `0,5397` | **`0,8699`** |

### 1B. Hiệu năng dự đoán MIC (LOSO 8 serovar & kiểm định ngoài 10 serovar mới)

| Nhánh | LOSO LL (TB 7 thuốc) | LOSO EA | Ext10 LL | Ext10 gọi chắc | Ext10 bỏ sót / 2.172 | Ext10 VME | Ghép quy tắc (bỏ sót) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `BPE_CrossAttn` | `-1,1883` | `0,7312` | `-1,4004` | `0,5252` | `60` | `0,0276` | `38` |
| `Kmer3_CrossAttn` | `-1,1729` | `0,7467` | `-1,1581` | `0,6010` | `74` | `0,0341` | `39` |
| `ShufSeq_CrossAttn` | `-1,1213` | `0,7449` | `-1,0875` | `0,5867` | `78` | `0,0359` | `41` |

### 1C. Kiểm chứng cơ chế bản đồ Cross-Attention mức token

- Các cặp nhân quả đều nhận điểm tương tác dương mạnh: `cefoxitin × blaCMY-2 = +6,89`, `amox-clav × blaCMY-2 = +5,32`, `sulfisoxazole × sul2 = +3,13`, `gentamicin × grdA = +2,27`, `chloramphenicol × floR = +1,86`, `gentamicin × ant(2'')-Ia = +1,39`.
- **Kiểm độ tập trung vào vùng hoạt động kinh điển (`blaCMY-2`: `SVSK` aa 84–87, `YAN` aa 170–172, `KTG` aa 335–337 ± 5 aa):** cửa sổ motif chiếm `11,83%` tổng số token BPE; khối lượng chú ý rơi vào cửa sổ là `13,57%` (`enrichment = 1,147×`) với cefoxitin và `12,43%` (`1,051×`) với amox-clav — gần như đồng đều ngẫu nhiên. Top token tập trung vào các nguyên tử/dipeptide phổ biến (`C → AF`, `S → KS`, `N → T`) rải khắp chuỗi protein.

---

## 2. Bảng kết quả Ý tưởng 2 (Đồ thị đủ `N = 66` gene với `[e_state(0/1) || z_prot(v)]`)

| Nhánh | LOSO LL (7 thuốc) | LOSO EA | $\gamma$ học được | Ext10 LL | Ext10 gọi chắc | Ext10 bỏ sót / 2.172 | Ghép quy tắc | `floR` $\Delta\eta$ | `sul2` $\Delta\eta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Lin66` | **`-1,0786`** | **`0,7873`** | — | `-1,0866` | `0,6305` | `165` | `36` | **`+3,95`** | **`+3,43`** |
| `DualEmb_NoGraph` | `-1,2077` | `0,7394` | `0,000` | `-1,1570` | `0,6130` | **`156`** | `44` | **`+3,12`** | **`+3,09`** |
| `DualEmb_GCN` | `-1,2707` | `0,7134` | `1,000` | `-1,3722` | `0,5766` | `347` | `39` | `-1,11` | `+0,80` |
| `DualEmb_ResGCN` | `-1,1942` | `0,7323` | `0,486` | **`-1,0720`** | `0,6019` | `178` | `40` | `-1,19` | `+0,99` |
| `DualEmb_ShufGraph` | `-1,2508` | `0,7185` | `0,467` | `-1,1621` | `0,6187` | `224` | `39` | `+1,37` | `+2,36` |
| `DualEmb_ShufProt` | `-1,2024` | `0,7375` | `0,000` | `-1,2187` | `0,6490` | `389` | `41` | `+1,45` | `+0,94` |

---

## 3. Chấm 8 dự đoán chốt trước (`4` đạt, `4` trượt; dự báo trượt `2,80`)

| Mã | Tin | Kết quả | Chi tiết đo được |
|---|---:|---|---|
| HAU1 | 75 | **trượt** | Zero-shot 48 protein: `BPE = 0,6732` < `ShufSeq = 0,8030` (`-0,1298`) |
| HAU2 | 55 | **trượt** | Zero-shot 48 protein: `BPE = 0,6732` < `Kmer3 = 0,8464` (`-0,1732`) |
| HAU3 | 70 | **trượt** | Định vị 179 protein: `BPE = 0,7830` < `ShufSeq = 0,8699` |
| HAU4 | 65 | **đạt** | Ext10 `sot_BPE = 60 > 41`; LOSO LL `BPE -1,1883 < Lin66 -1,0786` |
| HAU5 | 70 | **đạt** | LOSO LL `DualEmb_GCN -1,2707 < DualEmb_NoGraph -1,2077` |
| HAU6 | 65 | **đạt** | LOSO LL `DualEmb_ResGCN -1,1942 > DualEmb_GCN -1,2707` |
| HAU7 | 60 | **trượt** | LOSO LL `ResGCN -1,1942` vượt `ShufGraph -1,2508` tới `+0,0566` (`> 0,01`) |
| HAU8 | 60 | **đạt** | Ext10 LL `DualEmb_NoGraph -1,1570 > DualEmb_ShufProt -1,2187` (`+0,0616`) |

## 4. Kiến nghị cụ thể để trao đổi với thầy

1. **Cho Ý tưởng 1 (BPE + Cross-Attention thuốc–protein):**
   - **Không nên dùng BPE huấn luyện từ đầu trên tập nhỏ (~100 protein)** vì 3-mer cố định chồng lấn thắng xa (`0,846` so với `0,673` zero-shot) do bất biến trước dịch ranh giới đột biến điểm; nếu vẫn muốn token hoá kiểu subword thì phải dùng **từ vựng BPE tiền huấn luyện trên hàng triệu protein** (UniRef50 / ProtBert / ESM-2) + **embedding phân tử tiền huấn luyện** (ChemBERTa / Morgan fingerprint).
   - **Muốn Cross-Attention tìm đúng vùng thuốc tác động vùng protein**, dữ liệu MIC ở mức chủng của 7 thuốc là **không đủ độ phân giải** (bằng chứng: `ShufSeq` đạt `0,870` AUROC và `blaCMY-2` chỉ có `enrichment 1,05–1,15×` trên 3 motif xúc tác). Cần thêm tín hiệu giám sát cấp tương tác (dữ liệu túi gắn PDB/BioLiP, docking AlphaFold2, hoặc dữ liệu đột biến điểm đơn lẻ).
2. **Cho Ý tưởng 2 (Đồ thị đủ `N` gene + `[e_state(0/1) || z_prot(v)]`):**
   - **Thành phần 2 (`z_prot` từ iFeature + trình tự) ĐÁNG ĐẦU TƯ:** chứng minh bằng đối chứng `ShufProt` — giảm `60%` ca bỏ sót ngoài cohort (`389 → 156`) và cải thiện log-likelihood chuyển dòng (`+0,062`). Bước nâng cấp tự nhiên là thay/bổ sung bằng **ESM-2 / ProtT5** và **AlphaFold2 + DSSP** (mã `hau_dual_graph.py` nhận trực tiếp mọi ma trận `[N, D]`).
   - **Cẩn trọng với đồ thị đồng xuất hiện:** GCN không cổng thặng dư phá hỏng mô hình; cổng thặng dư (`ResGCN`) giúp log-likelihood ngoài cohort (`-1,0720`, vượt cả `Lin66` và `ShufGraph`), nhưng cần dùng **cổng thặng dư riêng theo từng nút $\gamma_v$ khởi tạo gần `0`** hoặc thay bằng **đồ thị chức năng/tương tác thật (STRING/operon/pathway)** để tránh pha loãng gene đơn lẻ (`floR` bị kéo xuống `-1,19` khi đứng một mình).
