# Tổng kết đợt HBD: Đối chứng ML hiệu chuẩn công bằng (`class_weight=None` + `GBDT_on_ESM2_HomGraph`) và Cao nguyên bền vững siêu tham số

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HBD.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_fair_sensitivity_20270305/PREREGISTRATION_HBD.md)
- **Kiểm chứng độc lập:** [verify_hbd.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_q1_fair_sensitivity_20270305/verify_hbd.py) — **`13/13` `TAT CA KHOP`** (`6/8` đạt, `2/8` trượt vs dự báo `1,50`).

## 1. Đối chứng ML hiệu chuẩn công bằng — Xóa sổ hoàn toàn phản biện về `class_weight` (`HBD1`, `HBD3` ĐẠT)

Khi loại bỏ `class_weight="balanced"` khỏi `GBDT` và `RF` (cho phép tối ưu hiệu chuẩn xác suất tốt nhất cho `LL`):
- **Trên 10 serovar *Salmonella* mới (`14.683` MIC):** `GBDT_Fair` và `RF_Fair` cải thiện mạnh `LL` (`-2,568 → -1,180` và `-2,338 → -1,032`), **NHƯNG VME nổ vọt lên `49,4%` (`1.072` và `1.073` ca kháng bị bỏ sót!)**, trong khi **`UniMIC-ESM2`** vẫn vượt tất cả một cách có ý nghĩa thống kê trên **cả 3 trục cùng lúc**: **`LL = -0,9606`** (`p = 0,0019` vs `GBDT_Fair`, `p = 0,0030` vs `RF_Fair`, `p = 0,0213` vs `MLP_Fair`, `p = 2,94e-8` vs `GBDT_Kmer3_Fair`), **`AUROC = 0,9847`**, và **`46` VME (`2,12%` — thấp hơn 23×!)**.
- **Tách bạch Biểu diễn vs Bộ phân loại (`GBDT_on_ESM2_HomGraph`):** Cấp đặc trưng đồ thị ESM-2 cho `GBDT_Fair` nâng mạnh S/R AUROC *Salmonella* từ `0,9116 → 0,9823` (`+7,1` đpt) và nâng *E. coli* `@100` EA từ `89,4% → 91,5%`, chứng minh giá trị độc lập của biểu diễn ESM-2; tuy nhiên `UniMIC-ESM2` vẫn vượt `GBDT_on_ESM2_HomGraph` về `LL` trên cả 3 mặt trận (`p = 0,0166` *Salmonella*, **`p = 2,41e-17`** xuyên chi, **`p = 0,0020`** *A. baumannii*) và giảm VME *Salmonella* **20×** (`906 → 46`).
- **Xuyên chi (`n = 50, 100`):** `UniMIC_SelfTau` thắng **`16/16`** phép so sánh `LL` trước cả 4 đối chứng công bằng (`p <= 1,52e-12`). Trên *A. baumannii* zero-shot `GEN`, `UniMIC` (`AUROC 0,9197`, `LL -1,649`) vượt xa `GBDT_Fair` (`0,7954`, `-4,432`); tại `n = 100`, `UniMIC` (`-0,5381`, phủ `90,96%`) vượt `GBDT_Fair` & `GBDT_on_ESM2` (`p = 0,0020`) và `RF_Fair` (`-0,5877`, `95% CI [+0,002; +0,104]`).

## 2. Cao nguyên bền vững siêu tham số (`HBD5`, `HBD6`, `HBD7`, `HBD8` — `4/4` ĐẠT!)

- **`SelfCoreDecouple` (`tau_tight ∈ [0,95; 0,98]`, `p_core ∈ [0,70; 0,90]`):** **Bất biến tuyệt đối đến 4 chữ số thập phân** trên cả 5/5 điểm lưới (`Sal10 sot = 46`, phủ `91,51%`; *E. coli* `FOX = 78,53%`, `AUG = 50,53%`, `LL = -1,4627`).
- **`SelfTau` (`λ_δ ∈ [0,5; 8,0]` — dải rộng `16×`):** Trên 4 hướng xuyên lục địa, `LL` giữ ổn định trong `[-1,381; -1,342]` (vượt `NoTau -2,282` từ `+0,90` đến `+0,94` nats) với phủ `89,5%–90,5%`; tại `n = 20`, vượt `NoTau` `+0,79..+0,92` nats (*E. coli*) và `+1,52..+1,55` nats (*K. pneumoniae*) trên toàn dải.
- **`w_prog_ess` (`ρ_min ∈ [0,05; 0,35]` — dải rộng `7×`):** Độ phủ 4 hướng xuyên lục địa nằm chặt trong **`90,27%–90,58%`** (`VME 6,5%–7,1%`), còn *Salmonella* 10 sv giữ đúng **`46` bỏ sót** và phủ `91,40%–91,74%` ở mọi mức `ρ_min`.
