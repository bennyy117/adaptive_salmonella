# Chốt trước, đợt DP: chỗ luật bỏ sót có phải chính là chỗ nhãn không đáng tin không (11/12/2026, đêm thứ hai mươi tư)

## Chuyện gì đang treo

Nếu phần sai còn lại của luật là nhãn sai, thì các ca luật bỏ sót phải dồn vào những bộ gen có **sinh đôi nhãn khác**. Nếu không dồn thì phần sai ấy là
sinh học mà 30 họ gene không thấy, và đó mới là chỗ đáng đi tiếp.

## Những gì em đã biết trước khi chạy

- Số ca luật gọi âm mà kháng: nội bộ 38 ô trên bảy thuốc, ngoài cohort 54 ô (AMP 11, AUG 1, AXO 8, CHL 2, FIS 11, FOX 2, TET 19).
- `gr1_residual_20261206` đã cho một lời giải thích cho phần nội bộ: 20 bộ gen trống gene ở lô 2015 tới 2016, tỉ số chênh 16,9 so với lô sau.
- Em **chưa** ghép các ca bỏ sót với nhóm sinh đôi.

## Định nghĩa, chốt trước khi chạy

- Dùng đúng nhóm sinh đôi của đợt DO.
- Với từng thuốc: chia bộ gen có nhãn thành hai nhóm, "có ít nhất một sinh đôi lệch nhãn" và "không có". Đo tỉ lệ ca luật bỏ sót trong mỗi nhóm, và tỉ số
  chênh kèm Fisher hai phía.
- Làm riêng cho hai cohort, và gộp bảy thuốc chính.

## Dự đoán, viết trước khi chạy

**DP1.** Ca luật bỏ sót **dồn** vào nhóm có sinh đôi lệch nhãn, tỉ số chênh **ít nhất 3**, gộp cohort ngoài. Tin chừng 70 phần trăm.

**DP2.** Fisher hai phía cho **p dưới 0,001** ở cohort ngoài. Tin chừng 70 phần trăm.

**DP3.** **Ít nhất một nửa** số ca luật bỏ sót ngoài cohort có một sinh đôi lệch nhãn. Tin chừng 55 phần trăm.

**DP4.** Cùng chiều ấy đứng ở cohort nội bộ (tỉ số chênh ít nhất 3). Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- DP1 và DP3 đạt: phần sai còn lại của luật phần lớn là chuyện nhãn, và báo cáo phải nói rằng con số 0,5 tới 2 phần trăm ấy là **chặn trên** của sai số
  sinh học.
- DP1 trượt: phần sai ấy không phải nhãn, và điều treo số 26 (muốn vượt trần phải đổi đầu vào) là hướng đúng.

## Không được nói

- Tỉ số chênh ở đây không phải quan hệ nhân quả; "có sinh đôi lệch nhãn" vừa có thể là dấu của nhãn hỏng vừa có thể là dấu của một nhóm sinh học khó.
