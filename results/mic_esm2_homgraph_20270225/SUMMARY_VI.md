# Đợt HAV: Mô hình nền tảng ESM-2 (35M) + ChemBERTa-77M, Cổng thặng dư từng nút và Đồ thị tương đồng trình tự ESM-2 toàn bộ 179 protein không cần danh mục

Chạy ngày 29/12/2026 trên dữ liệu *Salmonella* BV-BRC thật (`1.677` bộ gen huấn luyện 8 serovar LOSO + `2.120` bộ gen 10 serovar mới `14.683` quan sát / `2.172` R + `3` serovar đối chứng `6.001` quan sát / `502` R; `179/179` protein RefSeq NDARO thật; `22` SMILES kháng sinh PubChem; `7` thuốc CLSI, nhãn kháng khoảng `kiem_duyet`).

- **Chốt trước:** [PREREGISTRATION_HAV.md](PREREGISTRATION_HAV.md) (viết trước mọi lần khớp mô hình).
- **Mã nguồn:** `code/gr1_mic/{hav_trich_esm2,hav_models,hav_chay,hav_cham}.py`.
- **Cổng kiểm kỹ thuật G0a:** Đạo hàm giải tích khớp sai phân hữu hạn trung tâm tới `1,06e-08` (`MultiDrugBilinearOrdinal`), `1,42e-08` (`MultiDrugResCrossAttnOrdinal`), và `7,15e-09` (`NodeGateDualEmbGraphOrdinal`) — đều `< 1e-6`.
- **Cổng không rò rỉ G0b:** Mọi vector tâm hoá ESM-2, PCA protein (mean và từng residue), 3-mer TF-IDF, cạnh đồ thị đồng xuất hiện/tương đồng, và PCA trọng số mật độ đều được fit **thuần trên tập huấn luyện của từng fold**.
- **Kiểm chứng độc lập:** `verify_hav.py` → `verify_hav.txt`: **`78/78` phép kiểm khớp (`0` lệch, `TAT CA KHOP`)**.

---

## Tóm tắt bốn phát hiện đột phá của đợt HAV

1. **Đột phá 1 — Đồ thị tương đồng trình tự ESM-2 trên toàn bộ 179 protein (`ESM2_HomGraph_w30`, KHÔNG dùng danh mục thuốc–allele hay tên gene) đánh bại cả mô hình 30 họ chuẩn của Bản thảo 2 (`A`) lẫn chính quy tắc allele thủ công trên 10 serovar mới (`HAV6`, `HAV7`, `HAV10` ĐẠT):**
   - Cắt số ca kháng bỏ sót trên 10 serovar mới từ **`166` (`Lin179_Raw`) / `167` (`ShufESM2` đối chứng xáo AA) / `165` (`Lin66` HAU) / `178` (`DualEmb_ResGCN` HAU) xuống còn `48 / 2.172` (`VME = 2,21%`)** — giảm **`71%`** bỏ sót so với rời rạc và đối chứng xáo!
   - **Vượt hẳn mô hình chuẩn 30 họ `A` của Bản thảo 2 (`70 → 48`, giảm `31,4%` tổng và giảm `45,8%` ngoài Typhimurium `48 → 26`)**, vượt nhánh 67 đặc trưng allele `B_w30` của đợt HAT (`57 → 48`), và **vượt cả quy tắc danh mục allele thủ công đứng một mình (`48` so với `49`)** trong khi vẫn giữ **độ phủ conformal hai phía `92,89%` (62 ô)**, độ đồng thuận thiết yếu **`0,8204`** (cao nhất mọi nhánh 179 protein), và **0% pha loãng đơn gene** (`floR = +6,68`, `sul2 = +4,48`, `blaCMY` chưa từng thấy `= +9,00`).
   - **Giải phẫu sinh học vì sao ESM-2 thắng cả 3-mer Homology Graph (`48` so với `53` bỏ sót, riêng chloramphenicol `3` so với `8`):** Với các đồng dạng gần (`>95%` giống nhau như `floR` hiếm `WP_001747811.1`, `sul2` hiếm `WP_001043265.1`, `blaCMY` mới `WP_065102238.1`), cả 3-mer (`cos 0,96–0,99`) lẫn ESM-2 (`cos 0,999+`) đều nối được cạnh. Nhưng với **đồng đẳng tiến hoá xa giữa hai họ khác nhau** (`cmlA1` ↔ `floR`, `cmlA` chưa thấy ↔ `floR`, `aac(3)-IIg` ↔ `aac(3)-IVa`), 3-mer sụp xuống `0,2035 / 0,2012 / 0,0904` (đứt cạnh), trong khi **ESM-2 nhận ra cấu trúc tiến hoá chung (`0,9495 / 0,9522 / 0,9311`)**, cứu trọn **`6/6` ca `cmlA1`** không cần một dòng ánh xạ thủ công nào! Trong tổng số `2.123` ca kháng mang allele NDARO, `ESM2_HomGraph_w30` bắt được **`2.119 / 2.123` (`99,81%`)**; đúng `4` ca còn sót gồm `2` nếp gấp enzyme hoàn toàn mới có `0` mẫu huấn luyện (`catA2` `cos_max = 0,319`, `armA` `cos_max = 0,786`), `1` ca `qnrB` biên trùng chính ca `C` cũng bỏ sót, và `1` ca `sul3` hiếm.
2. **Đột phá 2 — Mô hình nền tảng đa thuốc `ESM2_ResCrossAttn` (ESM-2 35M từng vị trí + ChemBERTa-77M) phá vỡ trần zero-shot và định vị protein nhân quả (`HAV1`, `HAV2`, `HAV3` ĐẠT):**
   - **Zero-shot trên 48 protein mới chưa từng thấy trong huấn luyện (`336` cặp, `24` cặp nhân quả, không dùng danh mục thuốc):** **`ESM2_ResCrossAttn` đạt `0,9431`** (`0,9865` trên biến thể tương đồng, `0,7744` trên họ mới) và **`ESM2_Mean_ChemBERTa` đạt `0,9079`** (`0,8250` trên họ mới so với đối chứng xáo AA `ESM2_ShufSeq_ChemBERTa = 0,4551`, chênh **`+0,370` AUROC trên họ mới**!) — vượt xa HAU `BPE_CrossAttn` (`0,6732`, `+0,270`) và HAU `Kmer3_CrossAttn` (`0,8464`, `+0,097`).
   - **Định vị protein nhân quả trên 179 protein (TB 7 thuốc):** **`ESM2_ResCrossAttn` đạt `0,9508`** (vs HAU BPE `0,7830`, Kmer3 `0,8414`).
   - **Trên dự đoán MIC thực tế 10 serovar mới:** `ESM2_ResCrossAttn` đạt NLL tốt nhất mọi mô hình nơ-ron (`-0,9880`), chỉ bỏ sót **`49 / 2.172`** (`VME = 2,26%`, ngang quy tắc thủ công, gọi chắc `62,8%`, độ phủ `92,88%`), và khi ghép quy tắc đạt **`41`** bỏ sót (ngang chuẩn `A + quy tắc`).
   - **Định vị túi xúc tác `blaCMY-2` (`SVSK`/`YAN`/`KTG` ± 5aa, chiếm `10,50%` chuỗi):** Với `amoxicillin/clavulanic acid`, `ESM2_ResCrossAttn` dồn **`33,30%` khối lượng chú ý vào vùng motif xúc tác (`3,172×` so với ngẫu nhiên; top-1/2/5/7 residue là `E81, G83, S86, F80` bao quanh và nằm trong `S84-V85-S86-K87`!)**, nhưng với `cefoxitin` chỉ đạt `0,680×` (trung bình `1,926× < 2,0×`, đúng `HAV3`). Điều này cho thấy ESM-2 mở khoá được nhạy cảm xúc tác cục bộ nhưng giám sát MIC 7 thuốc vẫn chưa đủ để bảo đảm nhất quán trên mọi cặp thuốc–enzyme.
3. **Đột phá 3 — Chữa dứt điểm lỗi pha loãng đơn gene trên `N = 66` nút (`NodeGate_ResGCN`), nhưng xác nhận giới hạn của đồ thị đồng xuất hiện (`HAV4`, `HAV5` TRƯỢT có ích):**
   - Thay cổng vô hướng $\gamma \approx 0,49$ của HAU bằng cổng từng nút $\gamma_v$ khởi tạo gần `0` (`\bar\gamma \approx 0,050`) **chữa sạch pha loãng đơn gene `floR`**: kéo `floR` từ **`-1,1947` lên `+3,3991`** và `sul2` từ `+0,9874` lên `+3,0788`! `HAV4` chỉ trượt vế hai ở biên `0,0036` LOSO LL (`-1,1978` vs `-1,1942`) vì khi tắt bớt lan truyền đồng xuất hiện, mô hình trả lại đúng phần "đường tắt bối cảnh plasmid" của HAU `ResGCN`.
   - `DualEmb_NoGraph_ESM2` thắng HAU iFeature trên cả LOSO (`-1,1141` vs `-1,2077`), Ext10 LL (`-1,1354` vs `-1,1570`) và bỏ sót (`145` vs `156`), nhưng trên bảng đóng 66 nút không thể vượt `ESM2Shuf` về Ext10 LL (`-1,1094`) — khẳng định giá trị thực sự của ESM-2 nằm ở **chuyển giao sang protein hiếm/mới (Phần 1 & Phần 3)** chứ không nằm trên bảng ID đóng.
4. **Phát hiện âm quan trọng về hiệu chuẩn (`HAV8` TRƯỢT) — Bẫy chiều cao thứ hai trong trọng số tỉ số mật độ (`w_esm_pca`):**
   - Dùng 16 thành phần PCA liên tục của $\tilde{X}^{\text{hom}}$ để ước lượng tỉ số mật độ conformal làm **cỡ mẫu hiệu dụng Kish sụp mạnh xuống `0,0214`** (tệ hơn cả `0,0747` của nhánh `B` đợt HAT!), nới tập lên `3,72` mức, tụt gọi chắc còn `51,0%`, và làm phân vị có trọng số bị nhiễu tới mức bỏ sót vọt từ `48 → 168` dù dùng **chính xác cùng mô hình MIC**.
   - **Bài học kiến trúc cốt lõi cho Bản thảo 2:** Phải **tách rời** không gian dự đoán MIC giàu trình tự (`ESM2_HomGraph_179` / `ESM2_ResCrossAttn`) khỏi không gian ước lượng dịch chuyển miền gọn, thô (`w30`, Kish `0,162`) để giữ ổn định bảo đảm conformal.

---

## 1. Bảng kết quả Phần 1 (Mô hình nền tảng ESM-2 35M + ChemBERTa-77M)

| Nhánh | ZS 48 protein mới | ZS tương đồng | ZS họ mới | Định vị 179 (TB 7 thuốc) | LOSO LL | Ext10 LL | Ext10 gọi chắc | Ext10 bỏ sót / 2.172 | Ext10 phủ (62 ô) | Ghép quy tắc |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `[HAU] BPE_CrossAttn` | `0,6732` | `0,7288` | `0,4500` | `0,7830` | `-1,1883` | `-1,4004` | `0,5252` | `60` | — | `38` |
| `[HAU] Kmer3_CrossAttn` | `0,8464` | `0,8529` | `0,8692` | `0,8414` | `-1,1729` | `-1,1581` | `0,6010` | `74` | — | `39` |
| `ESM2_ShufSeq_ChemBERTa` (đối chứng) | `0,7818` | `0,8660` | `0,4551` | `0,7862` | `-1,4087` | `-1,4495` | `0,4846` | `92` | `0,9175` | `32` |
| `ESM2_Mean_ChemBERTa` | `0,9079` | `0,9279` | **`0,8250`** | `0,9163` | `-1,2733` | `-1,0625` | `0,5367` | `74` | `0,9357` | `35` |
| `ESM2_ResCrossAttn_ShufSeq` (đối chứng) | `0,8930` | `0,9669` | `0,6205` | `0,9010` | `-1,2346` | `-1,1079` | `0,5343` | `50` | `0,9356` | `34` |
| **`ESM2_ResCrossAttn`** | **`0,9431`** | **`0,9865`** | `0,7744` | **`0,9508`** | **`-1,0718`** | **`-0,9880`** | **`0,6283`** | **`49`** | `0,9288` | `41` |

## 2. Bảng kết quả Phần 2 (`NodeGate-ResGCN` & `Z66_ESM2` trên `N = 66` nút)

| Nhánh | LOSO LL | $\bar\gamma$ | Ext10 LL | Ext10 bỏ sót / 2.172 | `floR` $\Delta\eta$ | `sul2` $\Delta\eta$ |
|---|---:|---:|---:|---:|---:|---:|
| `[HAU] DualEmb_ResGCN` | `-1,1942` | `0,486` | `-1,0720` | `178` | **`-1,1947`** | `+0,9874` |
| `NodeGate_ResGCN_iFeat` | `-1,1978` | `0,050` | `-1,1891` | `166` | **`+3,3991`** | **`+3,0788`** |
| `DualEmb_NoGraph_ESM2` | **`-1,1141`** | `0,000` | `-1,1354` | `145` | `+2,8551` | `+2,7424` |
| `DualEmb_NoGraph_ESM2Shuf` | `-1,1325` | `0,000` | `-1,1094` | `174` | `+2,8023` | `+3,1099` |
| `NodeGate_ResGCN_ESM2` | `-1,1302` | `0,049` | `-1,2280` | `142` | `+2,6867` | `+2,5646` |

## 3. Bảng kết quả Phần 3 (Đồ thị tương đồng 179 protein so với chuẩn Bản thảo 2)

| Nhánh | Dùng danh mục thuốc? | LOSO bỏ sót / 868 | Ext10 LL | Ext10 EA | Ext10 gọi chắc | Ext10 bỏ sót / 2.172 | VME | Ngoài Typh (/664) | Phủ 62 ô | Rộng (mức) | Kish | Ghép quy tắc |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `[HAT] A` (30 họ `P1a`) | Họ thủ công | `19` | — | — | `0,6826` | `70` | `0,0322` | `48` | `0,9344` | `2,834` | `0,1617` | **`41`** |
| `[HAT] B_w30` (67 allele) | Họ thủ công | `19` | — | — | `0,6510` | `57` | `0,0262` | `34` | `0,9166` | `2,874` | `0,1617` | `42` |
| `[HAT] C` (30 họ + 7 DM) | **Có (thủ công)** | `17` | — | — | **`0,7108`** | `43` | `0,0198` | `22` | `0,9306` | **`2,730`** | `0,1106` | `42` |
| `Quy tắc allele` (`alB`) | **Có (thủ công)** | `31` | — | — | `0,8456` | `49` | `0,0226` | — | — | — | — | — |
| `Lin179_Raw_w30` | Không | `27` | `-1,0964` | `0,7847` | `0,6152` | `166` | `0,0764` | `91` | `0,9199` | `2,994` | `0,1617` | `36` |
| `ShufESM2_HomGraph_w30` | Không (xáo AA) | `22` | `-1,0875` | `0,7847` | `0,6574` | `167` | `0,0769` | `95` | `0,9163` | `2,890` | `0,1617` | `38` |
| `Kmer3_HomGraph_w30` | Không | `19` | **`-0,9827`** | `0,8009` | `0,6651` | `53` | `0,0244` | `30` | `0,9220` | `2,899` | `0,1617` | `42` |
| **`ESM2_HomGraph_w30`** | **Không** | **`19`** | `-1,0253` | **`0,8204`** | `0,6550` | **`48`** | **`0,0221`** | **`26`** | **`0,9289`** | `3,064` | `0,1617` | `44` |
| `ESM2_HomGraph_wpca` | Không (PCA w) | `48` | `-1,0253` | `0,8204` | `0,5096` | `168` | `0,0773` | `17` | `0,9290` | `3,721` | **`0,0214`** | `34` |

### Kiểm chứng truyền tín hiệu đơn gene & đồng dạng hiếm/chưa thấy ($\Delta\eta$, không có plasmid đi kèm)

| Nhánh | `blaCMY` mới (`n_tr=0`) | `floR` chuẩn | `floR` hiếm (`n_tr=1, ext=37`) | `sul2` chuẩn | `sul2` hiếm (`n_tr=1, ext=79`) |
|---|---:|---:|---:|---:|---:|
| `Lin179_Raw_w30` | `0,00` | `+4,69` | `+0,06` | `+3,44` | `0,00` |
| `ShufESM2_HomGraph_w30` | `+0,19` | `+5,45` | `+1,33` | `+3,73` | `0,00` |
| `Kmer3_HomGraph_w30` | `+8,75` | `+9,04` | `+8,88` | `+3,94` | `+3,92` |
| **`ESM2_HomGraph_w30`** | **`+9,00`** | **`+6,68`** | **`+6,67`** | **`+4,48`** | **`+4,48`** |

## 4. Chấm 10 dự đoán chốt trước (`6` đạt, `4` trượt; dự báo trượt `3,30`)

| Mã | Tin | Kết quả | Chi tiết đo được |
|---|---:|---|---|
| HAV1 | 75 | **đạt** | `ZS48 ESM2_Mean = 0,9079` vượt BPE (`0,6732`, `+0,2346`) & `ShufESM2` (`0,7818`, `+0,1261`) |
| HAV2 | 60 | **đạt** | `max(0,9079, 0,9431) = 0,9431` vượt HAU `Kmer3` (`0,8464`) |
| HAV3 | 65 | **đạt** | `blaCMY-2` enrichment: `cefoxitin = 0,680×`, `amox-clav = 3,172×`, TB `1,926× < 2,0×` |
| HAV4 | 70 | **trượt** | `floR = +3,3991` (chữa sạch pha loãng!), nhưng LOSO LL `-1,1978` thấp hơn HAU `ResGCN -1,1942` đúng `0,0036` |
| HAV5 | 65 | **trượt** | `NoGraph_ESM2` Ext LL `-1,1354` thắng HAU iFeat (`-1,1570`), nhưng thua `ESM2Shuf` (`-1,1094`) trên bảng đóng 66 nút |
| HAV6 | 80 | **đạt** | Ext10 bỏ sót `ESM2_Hom = 48` < `Lin179 = 166`, `ShufESM2 = 167`, HAU `Lin66 = 165` (`<= 82`) |
| HAV7 | 70 | **đạt** | Ext10 `ESM2_Hom(w30)`: bỏ sót `48` (`<= 60`, thắng `A = 70`), độ phủ 62 ô `0,9289` (`>= 0,90`) |
| HAV8 | 65 | **trượt** | `ESM2_Hom(wpca)`: Kish sụp xuống `0,0214`, gọi chắc `0,5096`, bỏ sót vọt lên `168` |
| HAV9 | 55 | **trượt** | `ESM2_Hom` thắng `Kmer3_Hom` về bỏ sót (`48` vs `53`) & EA (`0,820` vs `0,801`) và giữ `floR +6,68, sul2 +4,48`, nhưng Ext LL `-1,0253` < `Kmer3_Hom -0,9827` |
| HAV10 | 65 | **đạt** | `ESM2_Hom(w30)` một mình `48 >= 41`, `+ quy tắc` = `44` nằm trong `[38, 44]` |
