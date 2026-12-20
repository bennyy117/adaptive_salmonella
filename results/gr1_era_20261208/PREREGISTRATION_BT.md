# Chốt trước, đợt BT: vì sao L1 mất xếp hạng ở chiều xuôi thời gian (08/12/2026, đêm thứ mười lăm)

## Chuyện gì đang treo

Đợt BR (đêm qua) thấy mô hình đang khuyến nghị, L1 chọn C trung thực trên ma trận accessory, bị phạt
**+0,0650** ở chỗ cắt bằng nhau khi học trên 2015 và 2016 rồi kiểm 2017 tới 2022 (65 bỏ sót so với 32
của nhánh chia ngẫu nhiên), và **0** ở chiều ngược. Đó là mất xếp hạng, không phải chỗ cắt.

Giả thuyết của em: **L1 dựa vào các cột "đánh dấu" (bối cảnh di truyền đi kèm gene kháng ở các dòng
2015 và 2016) thay vì chính cơ chế**, và sang thời kỳ mới các cột đánh dấu ấy tách khỏi cơ chế.

## Những gì em đã biết trước khi chạy

- Đợt BR, L1 nội bộ, chiều xuôi, chỗ cắt bằng nhau: CHL, FIS, TET gộp **+0,0800** (40 so với 18 trên 275
  ô kháng); AMP, AUG, AXO, FOX gộp **+0,0472** (25 so với 14 trên 233).
- **Trên đĩa từ đêm thứ mười ba** (`bn_bon_khong_gian.csv`, ngưỡng 0,5, L1, chiều xuôi): thêm tám cột
  beta lactamase vào ma trận accessory đưa mức phạt của bốn thuốc beta lactam từ +0,0687 xuống +0,0129;
  ma trận 30 cột họ gene một mình cho mức phạt 0 và chỉ 17 bỏ sót trên 508. Nghĩa là với bốn thuốc beta
  lactam, câu trả lời ở ngưỡng 0,5 **đã biết**, và nó ủng hộ giả thuyết.
- Ma trận accessory **không** có cột beta lactamase, nhưng **có** cột cơ chế cho CHL (1 cột), FIS (2),
  TET (3) (đợt BK, BN). Nên với ba thuốc này, L1 vốn đã có cột cơ chế mà vẫn bị phạt nặng nhất. Đó là
  phần chưa biết, và là phép thử thật của đợt này.
- Luật tra gene (danh mục sửa) bỏ sót 29 trên 413 ở thời kỳ cũ, 9 trên 508 ở thời kỳ mới.

## Định nghĩa, chốt trước khi chạy

- **Ba không gian:** (a) accessory 4.073 cột như đợt BR; (e) accessory cộng **cả 30 cột họ gene**; (b) 30
  cột họ gene một mình.
- **Mô hình và phép chia:** y hệt đợt BR và BN: L1 liblinear, C chọn một lần bằng CV 5 phần trong thời kỳ
  huấn luyện theo F1 ở 0,5, dùng chung cho nhánh vượt thời kỳ và nhánh chia ngẫu nhiên (CV 5 phần trên mọi
  bộ gen có nhãn, ba hạt 20261208, 1, 2, lấy trung bình xác suất). Bảy thuốc.
- **Chỗ cắt bằng nhau** và **mức phạt** như đợt BR, nhóm điểm hòa chia đều.
- **Ô luật bắt được:** ô kháng mà bộ gen mang ít nhất một họ gene của thuốc ấy trong danh mục sửa.
- **Họ gene của chính thuốc:** các họ trong danh mục sửa của thuốc ấy.
- Kiểm nhất quán: không gian (a) phải ra đúng các con số của đợt BR.

## Dự đoán, viết trước khi chạy

**BT1, phép thử chính.** Với CHL, FIS, TET gộp, thêm 30 cột họ gene (từ (a) sang (e)) cắt mức phạt chiều xuôi
ở chỗ cắt bằng nhau **ít nhất một nửa** (từ +0,0800 xuống nhiều nhất +0,0400). Tin chừng 50 phần trăm.

**BT2, đã được thông tin sẵn.** Với AMP, AUG, AXO, FOX gộp, cũng cắt ít nhất một nửa (từ +0,0472 xuống nhiều
nhất +0,0236). Tin chừng 80 phần trăm. Không tính là phép thử mới.

**BT3.** Ở không gian (a), chiều xuôi, tỉ phần ô luật bắt được trong các ô bỏ sót của nhánh vượt thời kỳ
**cao hơn** tỉ phần ấy trong các ô bỏ sót của nhánh chia ngẫu nhiên. Tin chừng 70 phần trăm.

**BT4.** Ở không gian (e), học trên thời kỳ cũ, L1 cho hệ số **dương** cho ít nhất một họ gene của chính thuốc
ở **ít nhất 5 trên 7** thuốc. Tin chừng 75 phần trăm.

**BT5, đã được thông tin sẵn.** Ở không gian (b), mức phạt chiều xuôi ở chỗ cắt bằng nhau **dưới 0,02**. Tin
chừng 70 phần trăm. Không tính là phép thử mới.

## Luật đọc kết quả, chốt trước

- BT1 và BT3 cùng đạt: giả thuyết cột đánh dấu đứng ở cả ba thuốc mà ma trận vốn đã có cột cơ chế, tức họ
  gene gộp mang sang được qua thời kỳ còn allele lẻ thì không.
- BT1 trượt mà BT2 đạt: chỗ hỏng chỉ là **thiếu cơ chế** ở bốn thuốc beta lactam; với ba thuốc kia, mức phạt
  chiều xuôi có nguồn khác và phải ghi là chưa giải thích được.

## Phải báo dù kết quả thế nào

- Mức phạt theo từng thuốc ở ba không gian, hai chiều, ở chỗ cắt bằng nhau và ở 0,5; số bỏ sót tuyệt đối.
- Ở không gian (a), chiều xuôi: các cột L1 chọn với hệ số lớn nhất cho CHL, FIS, TET, và cột cơ chế có nằm
  trong đó không.

## Không được nói

- Một cohort, một cách cắt thời kỳ; ba thuốc thử thật là một mẫu nhỏ.
- Ba mươi cột họ gene là mức họ, không phải chú giải lại.
