# Chốt trước, đợt AU: hai bộ gen không nhạy ciprofloxacin mà QRDR kiểu dại (08/12/2026, đêm thứ sáu)

## Chuyện gì đang treo

Đợt AS để lại hai bộ gen có MIC ciprofloxacin trung gian mà bốn vị trí QRDR (`gyrA` 83, 87, `parC` 80,
84) đều kiểu dại và không mang gene quinolone trên plasmid: Newport 28901.8326 (MIC 0,12) và Saintpaul
590.14817 (MIC 0,25). Cả hai kháng nalidixic acid. Ứng viên quen thuộc là đột biến trong vùng QRDR của
`gyrB` hoặc `parE`.

## Những gì em đã biết trước khi chạy

- `results/external_qrdr_extended.csv` có cột `gyrB_qrdrwin_diffs` và `parE_qrdrwin_diffs` (khác biệt
  trong cửa sổ QRDR so với chuỗi đồng thuận). Đếm cột, chưa ghép với nhãn hay với hai bộ gen trên:
  `gyrB_qrdrwin_diffs` bằng 1 ở **2** bộ gen trên 2.445 có dữ liệu, `parE_qrdrwin_diffs` bằng 1 ở **2**
  trên 2.434.
- Exp F (tháng 11, `results/EXPERIMENTS_OVERNIGHT_LOG.md`) dùng cột "biến thể bất kỳ" (`gyrB_variant`,
  387 bộ gen), thô hơn nhiều, và thấy trong nhóm QRDR `gyrA`, `parC` kiểu dại, có hay không có biến thể
  `gyrB` thì tỉ lệ kháng NAL gần như bằng nhau (0,100 so với 0,104), trên một bảng nhãn cũ có lẫn nhãn máy.
- Em **chưa** nhìn giá trị của hai cột ấy ở bất kỳ bộ gen cụ thể nào.

## Định nghĩa

- **Có đột biến QRDR mở rộng** = `gyrB_qrdrwin_diffs` từ 1 hoặc `parE_qrdrwin_diffs` từ 1.
- Lớp MIC CIP và NAL: như đợt AS (`as_bo_gen.csv`). QRDR bốn vị trí kiểu dại: `n_dot` bằng 0.

## Dự đoán

**AU1.** Ít nhất một trong hai bộ gen trên có đột biến QRDR mở rộng. Tin chừng 30 phần trăm. *Nếu
đúng thì với 4 bộ gen mang đột biến ấy trên chừng 2.440, khả năng trúng do tình cờ là rất nhỏ.*

**AU2.** Trong các bộ gen kháng NAL theo MIC mà bốn vị trí QRDR kiểu dại và không mang gene plasmid,
không quá 10 phần trăm có đột biến QRDR mở rộng. Tin chừng 75 phần trăm.

## Phải báo

- Giá trị hai cột ở hai bộ gen, kèm `gyrB_variant`, `parE_variant`, `marR_variant`, `acrR_variant`.
- Bảng chéo: kháng NAL theo MIC (có, không) với có đột biến QRDR mở rộng, trong nhóm QRDR kiểu dại.
- Bốn bộ gen mang đột biến QRDR mở rộng: serovar, lớp MIC CIP, lớp MIC NAL.

## Không được nói

- Cột khác biệt trong cửa sổ QRDR không nói vị trí hay axit amin nào đổi. Không được gọi tên đột biến.
- Hai bộ gen là hai ca; trúng hay trượt cũng chỉ nói về hai ca ấy.
