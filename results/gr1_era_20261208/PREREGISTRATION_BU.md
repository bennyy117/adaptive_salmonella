# Chốt trước, đợt BU: triển khai từng năm một, luật so với mô hình (08/12/2026, đêm thứ mười lăm)

## Chuyện gì đang treo

Mọi phép chia theo thời kỳ của dự án tới nay là **hai khối**: 2015 và 2016 so với 2017 tới 2022. Một lần
triển khai thật thì khác: huấn luyện trên mọi năm đã có, dùng cho năm kế tiếp, rồi năm sau huấn luyện lại.
Đợt BR thấy L1 bị phạt xếp hạng ở chiều xuôi; câu hỏi thực dụng là cái giá ấy còn không khi cửa sổ huấn
luyện lớn dần, và luật tra gene có giữ được chỗ hơn ở từng năm không.

## Những gì em đã biết trước khi chạy

- Số bộ gen theo năm: 2015 217, 2016 237, 2017 118, 2018 165, 2019 135, 2020 144, 2021 102, 2022 49.
- Hai khối, chiều xuôi (đợt BN, BR): L1 bỏ sót 73 và báo nhầm 51 ở 0,5, L2 bỏ sót 83 và báo nhầm 85; mức
  phạt của L1 ở chỗ cắt bằng nhau +0,0650. Luật bỏ sót 9 trên 508 ô kháng ở 2017 tới 2022.
- Em **chưa** chạy một phép chia nào theo từng năm.

## Định nghĩa, chốt trước khi chạy

- **Gốc lăn:** với t từ 2016 tới 2021, huấn luyện trên mọi bộ gen năm nhỏ hơn hoặc bằng t, kiểm trên năm t
  cộng 1. Sáu năm kiểm: 2017 tới 2022.
- **Ba phương pháp:** luật tra gene (danh mục sửa, không huấn luyện); L1 liblinear, C chọn trong cửa sổ huấn
  luyện như đợt BR; L2 liblinear ở C bằng 1. Ma trận accessory 4.073 cột, bảy thuốc.
- **Nhánh chia ngẫu nhiên để so:** CV 5 phần trên mọi bộ gen có nhãn của cả tám năm, ba hạt 20261208, 1, 2,
  lấy trung bình xác suất, cùng C với cửa sổ ấy, chấm trên đúng các ô của năm kiểm.
- **Chỗ cắt bằng nhau** và **mức phạt** như đợt BR.

## Dự đoán, viết trước khi chạy

**BU1.** Luật bỏ sót **ít ô hơn** L1 ở ngưỡng 0,5 ở **cả sáu** năm kiểm. Tin chừng 85 phần trăm.

**BU2.** Gộp sáu năm, mức phạt của L1 ở chỗ cắt bằng nhau **ít nhất 0,03**. Tin chừng 60 phần trăm.

**BU3.** Mức phạt gộp của L1 ở chỗ cắt bằng nhau trên ba năm cuối (2020 tới 2022) **nhỏ hơn** trên ba năm đầu
(2017 tới 2019). Tin chừng 55 phần trăm.

**BU4.** L2 bỏ sót **nhiều hơn** L1 ở ngưỡng 0,5 ở **ít nhất 4 trên 6** năm kiểm. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- BU2 đạt và BU3 trượt: cái giá xếp hạng ở chiều xuôi không tan khi có thêm năm huấn luyện; huấn luyện lại
  hằng năm không đủ để thay luật.
- BU2 trượt: mức phạt +0,0650 của hai khối là chuyện của cách cắt hai khối (một bước nhảy năm năm), không
  phải của triển khai thật.

## Phải báo dù kết quả thế nào

- Bảng từng năm: bỏ sót và báo nhầm của luật, L1, L2 ở 0,5; bỏ sót của L1 ở chỗ cắt bằng nhau, hai nhánh; C
  đã chọn.

## Không được nói

- Năm 2022 chỉ có 49 bộ gen; mỗi năm kiểm là một mẫu nhỏ, nên con số từng năm dao động nhiều.
- Một cohort, một serovar.
