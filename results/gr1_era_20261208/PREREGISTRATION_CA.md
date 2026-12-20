# Chốt trước, đợt CA: triển khai từng năm với mô hình có họ gene (08/12/2026, đêm thứ mười bảy)

## Chuyện gì đang treo

Đợt BU: triển khai từng năm, L1 trên ma trận accessory bỏ sót 64 so với 9 của luật. Đợt BT: cho L1 thêm 30 cột họ gene
thì mức phạt chiều xuôi gần hết, và chia hai khối nó bỏ sót 22 (cộng họ gene) hoặc 17 (chỉ họ gene). Câu hỏi thực dụng
cuối cùng của nhánh mô hình: mô hình tốt nhất có, triển khai từng năm, cách luật bao xa.

## Những gì em đã biết trước khi chạy

- Đợt BU, sáu năm 2017 tới 2022: luật bỏ sót 9 và báo nhầm 7 trên 508 ô kháng; L1 accessory 64 và 30; mức phạt +0,0305.
- Đợt BT, hai khối chiều xuôi ở 0,5: không gian (e) bỏ sót 22, không gian (b) 17.

## Định nghĩa, chốt trước khi chạy

Y hệt đợt BU (gốc lăn 2016 tới 2021, C chọn trong cửa sổ, nhánh chia ngẫu nhiên ba hạt), với hai mô hình: L1 trên không
gian (e) accessory cộng 30 họ, và L1 trên không gian (b) 30 họ một mình.

## Dự đoán, viết trước khi chạy

**CA1.** Gộp sáu năm, không gian (b) bỏ sót **nhiều nhất 18** ô (gấp đôi luật). Tin chừng 60 phần trăm.

**CA2.** Không gian (e) bỏ sót **nhiều nhất 18**. Tin chừng 55 phần trăm.

**CA3.** Mức phạt ở chỗ cắt bằng nhau của không gian (e), gộp sáu năm, **nhiều nhất 0,015**. Tin chừng 65 phần trăm.

**CA4.** Luật bỏ sót **ít hơn** không gian (b) ở **ít nhất 4 trên 6** năm. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- CA1 hoặc CA2 đạt: có họ gene thì mô hình học đến trong vòng gấp đôi luật khi triển khai thật; luật vẫn hơn.
- Cả hai trượt: ngay cả mô hình tốt nhất cũng không lại gần luật ở triển khai từng năm.

## Không được nói

- Mỗi năm kiểm là một mẫu nhỏ; năm 2022 có 49 bộ gen.
