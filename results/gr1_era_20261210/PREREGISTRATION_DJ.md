# Chốt trước, đợt DJ: bảng tra mà em bênh suốt hai mươi hai đêm có vững không (10/12/2026, đêm thứ hai mươi ba)

## Chuyện gì đang treo

Hai mươi hai đêm qua em đo mô hình học bằng mọi cách và kết luận bảng tra gene ngang hoặc hơn. Nhưng **chính bảng tra ấy cũng là một thứ khớp từ dữ liệu**:
danh mục gốc `canon.FAM_DRUG` được `K.audit` soát rồi `K.revise` sửa trên cohort ngoài, bỏ ba cặp và thêm một cặp. Nếu phép sửa ấy không vững qua phép lấy
mẫu lại thì lợi thế của luật bị thổi lên. Đêm nay em tấn công phía của chính mình.

## Những gì em đã biết trước khi chạy

- Danh mục gốc có **51 cặp** họ gene nhân thuốc. Trên toàn cohort ngoài, phép soát **bỏ** `(AXO, blaHERA)`, `(CIP, gyrA)`, `(GEN, aph)` và **thêm**
  `(GEN, ant)`; bốn chỗ đổi.
- Ngưỡng đã chốt từ lâu, không đổi: `N_MIN` 10, `P_SAI` 0,25, `P_THIEU` 0,75, `P_NEN` 0,25.
- Một lần soát mất 0,06 giây, nên một nghìn lần rút lại là chuyện vài phút.
- Em **chưa** rút lại lần nào.

## Định nghĩa, chốt trước khi chạy

- Rút lại 2.518 bộ gen của cohort ngoài **có hoàn lại**, 1.000 lần, `np.random.default_rng(20261210)`. Mỗi lần chạy đúng `K.audit` rồi `K.revise` như cũ.
- Ghi: với mỗi cặp trong 51 cặp gốc, số lần nó **bị bỏ**; với mỗi cặp ngoài danh mục, số lần nó **được thêm**.
- Với từng danh mục rút được, chấm luật trên **cohort nội bộ** (ngoài mẫu với phép rút), bảy thuốc chính, ghi tổng bỏ sót và tổng báo nhầm.

## Dự đoán, viết trước khi chạy

**DJ1.** Cả bốn chỗ đổi thấy trên toàn cohort xuất hiện ở **ít nhất 80 phần trăm** số lần rút. Tin chừng 55 phần trăm.

**DJ2.** Có **ít nhất ba** cặp khác (không nằm trong bốn chỗ ấy) đổi ở **ít nhất 5 phần trăm** số lần rút. Tin chừng 60 phần trăm.

**DJ3.** Tổng bỏ sót của luật trên cohort nội bộ biến thiên **nhiều nhất 5 ô** giữa phân vị 2,5 và 97,5. Tin chừng 65 phần trăm.

**DJ4.** Tổng báo nhầm của luật trên cohort nội bộ biến thiên **nhiều nhất 15 ô** giữa phân vị 2,5 và 97,5. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DJ3 và DJ4 đạt: bảng tra vững, và mọi câu so luật với mô hình trong hai mươi hai đêm đứng nguyên.
- DJ3 hoặc DJ4 trượt: **con số của luật phải báo kèm biên độ danh mục**, và các bảng so sánh cũ phải đọc lại với biên độ ấy.
- DJ2 đạt: danh mục không phải một vật cố định; báo cáo phải nói nó là một thứ khớp từ dữ liệu với ngưỡng chốt trước.

## Không được nói

- Phép rút lại chỉ đo dao động lấy mẫu của **cùng một cohort**; nó không đo chuyện danh mục có đúng về sinh học hay không.
- Ngưỡng `N_MIN` 10 làm các cặp hiếm không bao giờ đổi được, nên "không đổi" ở cặp hiếm là chuyện của ngưỡng, không phải bằng chứng vững.
