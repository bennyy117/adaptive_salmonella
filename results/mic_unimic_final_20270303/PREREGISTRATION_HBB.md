# Chốt trước đợt HBB: Đánh giá toàn diện hệ thống thống nhất 5 thành phần `UniMIC-ESM2` (`ESM-2 150M HomGraph + SelfCoreDecouple + AdaptiveTransfer + SelfTau + w_prog_ess`)

Viết ngày 29/12/2026 (TRƯỚC mọi lần khớp hay đánh giá mô hình của đợt này). Không sửa tệp này sau khi chạy.

## Mục tiêu

Đợt `HBA` phát hiện neo khoảng cách bậc pha loãng không cần loài nguồn **`SelfTau`** ($\lambda_{\tau_0} = 0,05,\, \lambda_\delta = 2,0$ quanh $\text{softplus}(\bar{r}) = 1,0$) vượt `SalTau` trên cả 4 hướng xuyên lục địa thực tế (`LL -1,355` vs `-1,465`, phủ `90,5%`, `VME 6,76%`) lẫn thí nghiệm cắt bỏ Vitek (`6/6` thuốc) và `Scratch_ESM2` (`n = 20, 50`). Tuy nhiên, tổ hợp vô địch đầy đủ **`UniMIC-ESM2` (`AdaptiveTransfer_SelfTau` kèm `SelfCoreDecouple` + `w_prog_ess`)** chưa được chạy trên toàn bộ đường cong ít nhãn `n_lab ∈ {20, 50, 100, 200}` và trên bước huấn luyện *Salmonella* gốc (`n_lab = 0`).

Đợt `HBB` khép kín mảnh ghép cuối cùng này để hoàn thiện bảng cắt bỏ đầy đủ cho Bản thảo 3:
1. **Phần 1 — Đưa `SelfTau` vào chính mô hình nguồn *Salmonella* (`n_lab = 0`, `w_prog_ess`):** Kiểm định mù trên 10 serovar *Salmonella* mới (`14.683` obs), *E. coli* (`2.944` obs), và *K. pneumoniae* (`2.400` obs) với `SelfCoreDecouple`.
2. **Phần 2 — Toàn bộ đường cong `n_lab ∈ {20, 50, 100, 200}` (đúng 5 split phân tầng của `HAY`/`HAZ`/`HBA`):** Chạy **`AdaptiveTransfer_SelfTau`** (cả Unweighted lẫn `w_prog_ess`) và **`Scratch_ESM2_Decoupled_SelfTau`** (bổ sung `n = 100, 200` còn thiếu từ `HBA`) trên *E. coli* (6 thuốc) và *K. pneumoniae* (4 thuốc), so trực diện với `NoTau`, `SalTau`, và `Scratch_LinRaw`.

## Cổng kiểm kỹ thuật (G0)

- **G0a:** Tái lập `0` sai khác `HAW` (`46` bỏ sót) và `HBA` (`E. coli@20 Scratch_SelfTau LL = -1,3194`, `K. pneumo@20 = -0,9852`).
- **G0b:** Kiểm đạo hàm giải tích `< 1e-6` cho `fit_ordinal_with_tau_prior` (`SelfTau`).
- **G0c:** Giữ nguyên 0% rò rỉ tập test (`SelfCoreDecouple` chỉ trên `pool_idx`, inner-CV 3-fold lồng trong 5-fold OOF).

## Tám dự đoán chốt trước (`HBB1`–`HBB8`)

- **HBB1** (tin 85) **Không hồi quy trên *Salmonella* khi đưa `SelfTau` vào huấn luyện gốc:** Trên 10 serovar *Salmonella* mới (`14.683` obs, `w_prog_ess`), `UniMIC_ZeroShot` (`ESM2_150M_SelfDecouple + SelfTau`) đạt `sot <= 47`, `cov62 >= 0,915`, `chac >= 0,70`, và `LL >= -0,985`.
- **HBB2** (tin 85) **`UniMIC` (`AdaptiveTransfer_SelfTau`) vượt CẢ `NoTau` lẫn `SalTau` trên *E. coli* tại `n_lab = 20` và `50`:** Trên *E. coli* (6 thuốc, 5 split), `AdaptiveTransfer_SelfTau` đạt `LL` cao hơn CẢ `NoTau` lẫn `SalTau` tại cả `n_lab = 20` (đồng thời vượt `ZeroShot_CoreMask` `-1,8074`) lẫn `n_lab = 50`.
- **HBB3** (tin 85) **`UniMIC` chữa dứt điểm tụt `EA` của `SalTau` trên *E. coli* `@100` và thống trị tuyệt đối:** Tại `n_lab = 100` trên *E. coli*, `AdaptiveTransfer_SelfTau` đạt **`EA >= 0,885`** (so với `SalTau` `0,827`), `LL > LL(NoTau)` (`-1,0454`), `LL > LL(SalTau)` (`-1,1108`), `LL > LL(Scratch_ESM2_Decoupled_SelfTau)`, `VME <= 0,05`, và `cov >= 0,91`.
- **HBB4** (tin 80) **`UniMIC` thống trị *K. pneumoniae* tại `n_lab = 20, 50, 100`:** Trên *K. pneumoniae*, `AdaptiveTransfer_SelfTau` vượt `NoTau` về `LL` ở cả 3 mức `20, 50, 100`, vượt `SalTau` về `LL` ở `20` và `50`, và tại `n_lab = 100` đạt `VME <= 0,025`, `cov >= 0,91`, bề rộng **`< 4,70`** (hẹp hơn `NoTau` `5,68` gần 1 bậc).
- **HBB5** (tin 80) **Tại `n_lab = 200`, `UniMIC` không hồi quy so với `NoTau` và vượt `Scratch_LinRaw` trên cả hai chi:** Tại `n_lab = 200`, `AdaptiveTransfer_SelfTau` vượt `Scratch_LinRaw` về `LL` & `EA` trên cả 2 chi, đạt `LL >= LL(NoTau) - 0,01` trên cả 2 chi, `VME <= 0,04` (*E. coli*) & `<= 0,02` (*K. pneumoniae*), và `cov >= 0,89` trên cả 2 chi.
- **HBB6** (tin 80) **Giữ vững ưu thế chuyển giao dương ở `n_lab = 20` ngay cả sau khi `Scratch` được nâng bằng `SelfTau`:** Trên *E. coli* tại `n_lab = 20`, `AdaptiveTransfer_SelfTau` vượt `Scratch_ESM2_Decoupled_SelfTau` trên cả 3 trục: `LL` cao hơn (`> -1,3194`), `EA` cao hơn (`> 0,7571`), và `VME` thấp hơn (`< 0,0637`).
- **HBB7** (tin 75) **Đơn điệu tuyệt đối theo cỡ mẫu `LL(0) < LL(20) < LL(50) < LL(100)` (*E. coli* 6 thuốc) VÀ `LL(0) < LL(20) < LL(50) < LL(100) < LL(200)` (*K. pneumoniae* 4 thuốc):** `UniMIC` phá bỏ hoàn toàn nghịch lý thêm nhãn bị giảm `LL` ở cả hai chi.
- **HBB8** (tin 75) **Phủ danh nghĩa `>= 90%` đồng nhất trên toàn bộ 6 chế độ triển khai với `w_prog_ess`:** `UniMIC + w_prog_ess` đạt độ phủ `>= 0,90` trên đồng thời cả 6 chế độ: *Salmonella* 10 sv (`>= 0,915`), *E. coli* `@50`, *E. coli* `@100`, *K. pneumoniae* `@50`, *K. pneumoniae* `@100`, và trung bình 4 hướng xuyên lục địa (`0,9050` từ `HBA`).

Dự báo số lần trượt: `0,15 + 0,15 + 0,15 + 0,20 + 0,20 + 0,20 + 0,25 + 0,25 = 1,55` trên 8 phép thử thật (độ tin trung bình `80,6%`).
