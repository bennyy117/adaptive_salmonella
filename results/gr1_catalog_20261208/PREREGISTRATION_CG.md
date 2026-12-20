# Chốt trước, đợt CG: ô luật sai có dồn vào nhãn chữ ở cả chín thuốc chính không (08/12/2026, đêm thứ mười chín)

## Chuyện gì đang treo

Đợt CE thấy với streptomycin, báo nhầm của luật dồn vào nhãn chữ phòng thí nghiệm ghi (50 trên 56), vì phòng thí nghiệm dùng ngưỡng
khác. Nếu điều đó đúng rộng hơn một thuốc, thì một phần đáng kể "sai số còn lại" của luật ở cohort ngoài là chuyện nguồn nhãn, và có
một cách soát nhãn rẻ: ô nào luật bất đồng với nhãn chữ thì nên tìm MIC.

## Những gì em đã biết trước khi chạy

- Đợt CE: streptomycin, tỉ phần nhãn nhạy khi luật gọi kháng là 0,246 ở nhãn chữ, 0,014 ở nhãn MIC.
- Nhãn chín thuốc chính của cohort ngoài lấy từ `external_labels_lab_plus_mic_clsi.csv` (chữ cộng MIC theo CLSI); nguồn từng ô không ghi
  trong tệp ấy.
- Em **chưa** tách sai số của luật theo nguồn nhãn ở chín thuốc chính.

## Định nghĩa, chốt trước khi chạy

- Cohort ngoài, chín thuốc (bỏ CIP), nhãn dự án, luật là danh mục máy mức allele.
- **Nguồn nhãn của một ô:** "chữ" nếu bộ gen có bản ghi phòng thí nghiệm ghi kiểu hình (kháng, nhạy hoặc trung gian) cho thuốc ấy trong
  bảng thô, ngược lại "MIC".
- **Tỉ lệ báo nhầm:** trong các ô có nhãn mà luật gọi kháng, tỉ phần nhãn nhạy. **Tỉ lệ bỏ sót:** trong các ô nhãn kháng, tỉ phần luật
  không gọi.

## Dự đoán, viết trước khi chạy

**CG1.** Gộp chín thuốc, tỉ lệ báo nhầm ở nhãn chữ **ít nhất gấp đôi** ở nhãn MIC. Tin chừng 55 phần trăm.

**CG2.** Gộp chín thuốc, tỉ lệ bỏ sót ở nhãn chữ **ít nhất gấp rưỡi** ở nhãn MIC. Tin chừng 45 phần trăm.

**CG3.** Ở **ít nhất 5 trên 9** thuốc, tỉ lệ báo nhầm ở nhãn chữ cao hơn ở nhãn MIC. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- CG1 và CG3 đạt: chuyện của streptomycin là chuyện chung; nhãn chữ là nguồn sai số chính của luật ở cohort ngoài.
- CG1 trượt: streptomycin là trường hợp riêng của một thuốc có ngưỡng đổi qua các năm.

## Không được nói

- Nguồn nhãn đi cùng lô gửi và serovar, nên đây là liên hệ, không phải nhân quả.
