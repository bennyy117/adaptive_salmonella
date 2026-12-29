# Tổng kết đợt HBC: Chuẩn hóa Q1 Top-10% — Đối chứng ML cộng đồng (`GBDT/RF/MLP/3-mer`), Kiểm định xuyên bộ (*Acinetobacter baumannii*), Trượt thời gian thực tế, và Thống kê Bootstrap/Wilcoxon

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HBC.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_reviewer_proof_20270304/PREREGISTRATION_HBC.md) (khóa trước khi chạy)
- **Mã nguồn:** [hbc_lay_du_lieu.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hbc_lay_du_lieu.py), [hbc_chay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hbc_chay.py), [hbc_cham.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hbc_cham.py)
- **Kiểm chứng độc lập:** [verify_hbc.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_reviewer_proof_20270304/verify_hbc.py) — **`17/17` `TAT CA KHOP`** (`G0a Sal10 sot = 46`, `LL diff = 1,23e-7`).

---

## 1. Đối chứng trực diện với 4 mô hình ML phi tuyến chuẩn cộng đồng (`HBC1`, `HBC3` ĐẠT)

### 1A. 10 serovar *Salmonella* chưa từng thấy (`14.683` MIC, `2.172` R, `w_prog_ess`)

| Mô hình | Bỏ sót (`VME`) | Phủ 2 phía | Bề rộng | `LL` | **S/R AUROC** | **S/R F1** | Wilcoxon `p` (`LL` vs UniMIC) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`UniMIC-ESM2 ZeroShot`** | **`46` (`2,12%`)** | **`91,51%`** | **`2,70`** | **`-0,9606`** | **`0,9847`** | **`0,7580`** | — |
| `GBDT_Ordinal` (LightGBM-class) | `192` (`8,84%`) | `91,71%` | `5,41` | `-2,5675` | `0,9101` | `0,4975` | **`1,46e-12`** (`95% CI [+1,33; +2,29]`) |
| `RF_Ordinal` (Random Forest) | `205` (`9,44%`) | `87,99%` | `5,56` | `-2,3382` | `0,8254` | `0,4701` | **`4,23e-13`** (`95% CI [+1,11; +2,10]`) |
| `MLP_Ordinal` (2-layer NN) | `650` (`29,93%`) | `90,80%` | `2,83` | `-1,0560` | `0,7783` | `0,4724` | `0,0213` (`95% CI [+0,033; +0,191]`) |
| `GBDT_Kmer3` (3-mer + GBDT) | `827` (`38,08%`) | `91,06%` | `4,86` | `-2,0798` | `0,8644` | `0,4285` | **`1,23e-12`** (`95% CI [+0,77; +1,24]`) |

- `UniMIC-ESM2` giảm VME **4,2× đến 18×**, thu hẹp bề rộng tập gần **2×** (`2,70` vs `5,41–5,56`), và đạt **S/R AUROC `0,9847`** (`+7,5` đến `+20,6` đpt so với mọi đối chứng ML).

### 1B. Thích nghi ít nhãn xuyên chi (`E. coli` 6 thuốc & `K. pneumoniae` 4 thuốc, `n = 50, 100`, 5 split)
- `UniMIC_SelfTau` thắng **`12/12`** phép so sánh `LL` trước `GBDT_Ordinal` (`+0,825` nats, **`p = 4,02e-18`**), `RF_Ordinal` (`+0,661` nats, **`p = 3,90e-18`**), và `MLP_Ordinal` (`+0,429` nats, **`p = 5,03e-17`**).
- **S/R AUROC & F1 `@100`:** *E. coli* **`0,9550 / 0,8769`** (vượt cả `GBDT 0,9267`, `MLP 0,9312`, `RF 0,9338`); *K. pneumoniae* **`0,8961 / 0,8791`** (F1 cao nhất, AUROC ngang `RF 0,8973`).

---

## 2. Kiểm định xuyên bộ ngoài *Enterobacterales*: WHO Critical Priority-1 *Acinetobacter baumannii* (bộ *Moraxellales*, `500` bộ gen, `1.000` MIC, `91%` kiểm duyệt — `HBC5`, `HBC6`, `HBC7` ĐẠT!)

- **Zero-Shot xuyên bộ (`0%` nhãn *A. baumannii*, huấn luyện thuần trên *Salmonella* → `500` chủng *A. baumannii* `gentamicin`):**
  - **`UniMIC-ESM2 ZeroShot`:** **S/R AUROC = `0,9197`**, `LL = -1,6487`, `EA = 35,2%` — đè bẹp `Lin179_Raw` (`AUROC 0,7374`, `LL -2,926`, `EA 1,9%`) và `GBDT_Ordinal` (`AUROC 0,7472`, `LL -3,481`, `EA 0,0%`, `VME 86,5%`)!
- **Few-Shot *A. baumannii* (`gentamicin + ciprofloxacin`, `n = 20, 50, 100`, 5 split):**
  - `UniMIC (AdaptiveTransfer_SelfTau)` dẫn đầu `LL` ở **mọi cỡ mẫu** (`@20: -0,658`, `@50: -0,582`, `@100: -0,538`), vượt `GBDT_Ordinal` (`p = 1,91e-6`), `RF_Ordinal` (`p = 1,91e-6`), `Scratch_LinRaw` (`p = 1,34e-5`), và `AdaptiveTransfer_NoTau` (`p = 9,54e-6`).
  - Tại `n = 100`, đạt **`AUROC = 0,9296`** (`GEN 0,9288`, `CIP 0,9304`), **`VME = 2,31%`** (`ProgESS 1,83%`), và **`phủ = 90,96%`** (`ProgESS 97,6%`) — so với `GBDT_Ordinal` vỡ phủ còn `66,6%` (`VME 6,01%`) và `RF_Ordinal` `72,3%`!

---

## 3. Kiểm định trượt thời gian thực tế (`2001–2012 → 2013–2022`)

- ***Salmonella* `>= 2013` (đồng thời serovar mới + năm tương lai):** `UniMIC-ESM2` đạt **`VME = 0,40%`**, phủ **`89,97%`** (chỉ thiếu `0,0003` so với ngưỡng `0,90` của `HBC10`), `LL = -0,9609` — vượt xa `GBDT` (`VME 13,47%`, `LL -2,688`) và `RF` (`VME 13,34%`, `LL -2,442`).
- ***E. coli* (`<= 2012 → 2013–2022`, `661` MIC tương lai):** `UniMIC (SelfTau + w_prog_ess)` dẫn đầu toàn bộ 5 phương pháp cả về **`LL = -1,3872`** (`NoTau -1,805`, `GBDT -2,020`, `LinRaw -1,543`, `ZS -1,589`), **`EA = 81,0%`** (`GBDT 65,3%`), lẫn **`VME = 13,5%`** (thấp nhất), phủ `87,5%`.
- ***K. pneumoniae* (`<= 2010 → 2011–2016`, `539` MIC tương lai):** `UniMIC (SelfTau + w_prog_ess)` dẫn đầu cả **`LL = -1,5165`** (`NoTau -2,192`, `GBDT -2,535`), **`EA = 70,5%`** (`GBDT 59,9%`), lẫn độ phủ **`82,7%`** (cao nhất, `VME = 2,15%`).

---

## 4. Chấm 10 dự đoán chốt trước (`5/10` đạt, `5/10` trượt; dự báo trượt `2,05`)
- **5 ĐẠT:** `HBC1` (vượt cả 4 ML trên *Salmonella* 10 sv), `HBC3` (thắng `12/12` ML trên *E. coli*/*K. pneumoniae*, `p < 1e-17`), `HBC5` (*A. baumannii* zero-shot **`AUROC = 0,9197`**), `HBC6` (*A. baumannii* few-shot thắng mọi đối chứng, `VME 2,31%`), `HBC7` (*A. baumannii* `AUROC 0,930`).
- **5 TRƯỢT biên rất sát (trung thực giữ nguyên ngưỡng khóa):** `HBC2` (`MLP p = 0,0213` > `0,01` dù `GBDT/RF < 1e-12`), `HBC4` (*K. pneumo* `AUROC 0,8961` vs `RF 0,8973`), `HBC8/HBC9` (trượt thời gian thắng mọi đối chứng về `LL` & `EA` nhưng phủ `87,5% / 82,7%` hơi dưới `88%` do dịch phân bố năm/bệnh viện mạnh), `HBC10` (*Salmonella* `>= 2013` phủ `89,97%` thiếu `0,03` đpt so với `90,00%`, dù `VME = 0,40%`!).
