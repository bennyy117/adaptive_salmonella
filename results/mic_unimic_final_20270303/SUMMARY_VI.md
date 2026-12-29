# Tổng kết đợt HBB: Hệ thống thống nhất 5 thành phần `UniMIC-ESM2`

- **Ngày thực hiện:** 29/12/2026
- **Tệp chốt trước:** [PREREGISTRATION_HBB.md](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_unimic_final_20270303/PREREGISTRATION_HBB.md) (khóa trước khi chạy)
- **Mã nguồn:** [hbb_chay.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hbb_chay.py), [hbb_cham.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/code/gr1_mic/hbb_cham.py)
- **Kiểm chứng độc lập:** [verify_hbb.py](file:///c:/Users/naryl/Downloads/adaptive_salmonella/results/mic_unimic_final_20270303/verify_hbb.py) — **`15/15` `TAT CA KHOP`** (`G0a sal_sot_diff = 0`, `hba_diff = 2,22e-16`, `G0b <= 3,59e-8`).

## 1. Kết quả nổi bật (`6/8` đạt, `2/8` trượt; dự báo trượt `1,55`)

1. **Zero-shot `UniMIC` (`n_lab = 0`, `SelfTau` ngay trong huấn luyện *Salmonella* + `SelfCoreDecouple` + `w_prog_ess`) — `HBB1` ĐẠT:**
   - ***Salmonella* 10 serovar mới (`14.683` obs):** `46/2.172` bỏ sót (`VME = 2,12%`), gọi chắc `71,08%`, phủ `91,51%`, bề rộng `2,703` (hẹp hơn `HAW` `2,783`), và **`LL = -0,9606`** (kỷ lục mới!).
   - ***E. coli* (`n_lab = 0`):** độ phủ nhảy lên **`80,82%`** (so với `77,34%` không `SelfTau` và `66,82%` thô), **`LL = -1,4627`** (`+0,90` nats so với thô `-2,3616`).
   - ***K. pneumoniae* (`n_lab = 0`):** giảm bỏ sót xuống **`508`** (`VME 32,15%` vs `40,13%` thô), `LL = -2,7955`.
2. **Đường cong thích nghi đơn điệu tuyệt đối & dẫn đầu `LL` ở mọi cỡ mẫu (`HBB2, HBB4, HBB5, HBB7` ĐẠT):**
   - ***E. coli* (`LL`):** `-1,807 (0) → -1,264 (20) → -1,102 (50) → -1,002 (100) → -0,958 (200)` — dẫn đầu cả 7 đối chứng ở `20, 50, 100`, hồi phục `EA@100` lên `0,8692` (`+4,2` đpt so với `SalTau 0,8271`), `ProgESS` thu hẹp bề rộng còn `3,35` (`@100`) và `2,97` (`@200`).
   - ***K. pneumoniae* (`LL`):** `-2,912 (0) → -0,975 (20) → -0,876 (50) → -0,825 (100) → -0,774 (200)` — **dẫn đầu cả 8 đối chứng ở MỌI cỡ mẫu `20, 50, 100, 200`**, đạt kỷ lục `EA@200 = 0,7233`, `VME = 1,57%`, `ProgESS` bề rộng `3,999` bậc (`< 4` bậc trên MDR *K. pneumoniae*!).
3. **Bảo đảm phủ `>= 90%` đồng nhất trên toàn bộ 6 chế độ triển khai (`HBB8` ĐẠT):** *Salmonella* 10 sv **`91,51%`**, *E. coli* `@50` **`90,54%`**, *E. coli* `@100` **`90,86%`**, *K. pneumoniae* `@50` **`90,61%`**, *K. pneumoniae* `@100` **`91,66%`**, và 4 hướng xuyên lục địa **`90,50%`**.
4. **Hai lần trượt trung thực (`HBB3`, `HBB6`):** `AdaptiveTransfer_SelfTau` vượt `ScrSelf` & `NoTau` & `SalTau` về `LL` ở cả `20` và `100` trên *E. coli*, chỉ hụt nhẹ vế `EA` (`0,8692` vs ngưỡng `0,885` ở `HBB3`; `0,7518` vs `0,7571` ở `HBB6`, dù VME tốt hơn rõ: `4,41%` vs `6,37%`).
