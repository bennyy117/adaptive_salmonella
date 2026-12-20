> **Đính chính 06/12/2026:** streptomycin nội bộ không được đo từ 2020 (0 trên 295 bộ gen), nên "báo nhầm 38" là "báo nhầm 7" khi chỉ tính 2015 tới 2019; nhãn đo thật của cohort ngoài nhiều hơn nhiều lần so với con số ở đây; và E2 ở CHL, GEN chỉ lệch trên nhóm agar dilution. Xem `results/gr1_residual_20261206/CORRECTION_cho_20261129.md`.

# Chốt trước: streptomycin (STR), thuốc mà luật tra catalog hỏng cả hai chiều

Viết ngày 29/11/2026. Đã biết trước khi viết (thăm dò trên cohort nội bộ, 1.167 Typhimurium,
nhãn STR lấy từ cột `Resistance Pattern`): dự đoán chính thức của NARMS bắt 124, bỏ sót 29,
báo nhầm 38; `aadA2` một mình kháng 80%, `aph(3'')-Ib + aph(6)-Id` kháng 77%.
CHƯA xem bất kỳ nhãn STR nào của cohort ngoài.

## Dữ liệu mới
Kiểu hình streptomycin của 2.675 bộ gen 8 serovar ngoài, tải từ BV-BRC `genome_amr`
(giữ cả MIC, dấu, phương pháp). Kiểu gen: `unified_raw_calls.csv` (AMRFinderPlus của NCBI).

## Luật STR (cố định)
Dự đoán kháng nếu mang ít nhất một trong: `aadA*`, `ant(3'')-*`, `aph(3'')-I*`, `aph(6)-I*`
(tên cũ `strA`, `strB`). Không tính `aac(6')-Iaa` (nội tại, câm).

## Dự đoán và quy tắc
- S1 (lặp lại sự bất đồng): trên cohort ngoài, nhãn broth dilution, luật có VME ≥ 0,10 VÀ
  tỉ lệ báo nhầm (FP trên số ca nhạy) ≥ 0,03. Nếu cả hai dưới ngưỡng: bất đồng STR là chuyện
  riêng của Typhimurium, bác S1.
- S2 (sát breakpoint): trong các ca báo nhầm có MIC, ≥ 60% có MIC = 16 mg/L (một bậc dưới
  breakpoint 32). Trong các ca bỏ sót có MIC, ≥ 60% có MIC = 32. Nếu đạt: bất đồng là sai số
  một bậc pha loãng quanh breakpoint, không phải cơ chế thiếu.
- S3 (mô hình học không cứu): hồi quy logistic trên họ gene thống nhất, giữ lại một serovar,
  không bắt thêm được ca kháng nào mà không tăng báo nhầm so với luật ở ≥ 6/8 serovar.
- S4 (allele): tỉ lệ kháng của bộ gen chỉ mang `aadA` thấp hơn bộ gen mang cặp
  `aph(3'')-Ib + aph(6)-Id` ít nhất 0,10. (Nội bộ hai nhóm ngang nhau, 0,80 và 0,77; em đoán
  ngoài cohort `aadA1` kéo nhóm `aadA` xuống.)

## Không được nói
Nhãn STR nội bộ chỉ có R / không R, không có MIC; mọi kết luận về breakpoint đến từ cohort ngoài.
