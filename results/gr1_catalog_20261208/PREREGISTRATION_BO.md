# Chốt trước, đợt BO: mức phạt thời kỳ có xuất hiện ở cohort ngoài không (08/12/2026, đêm thứ mười ba)

## Chuyện gì đang treo

Toàn bộ câu chuyện "chia theo thời kỳ làm hỏng mô hình" của dự án đứng trên **một** cohort, một cách
cắt năm, một serovar. Cohort ngoài có 2.463 bộ gen biết năm, trải từ 1949 tới 2024, và chưa đêm nào
dùng trục thời gian của nó.

Đợt BL hôm qua cho thấy ở cohort ngoài, giữ lại một serovar thì danh mục hơn mô hình rõ rệt. Đợt này
hỏi trục còn lại: **cắt theo năm thì mô hình có bị phạt như ở cohort nội bộ không, và danh mục có miễn
nhiễm không.**

Có một lý do để nghĩ là không: ma trận 30 cột họ gene của cohort ngoài **chứa đủ tám họ beta
lactamase**, tức nó là không gian "có cơ chế", đúng cái mà đợt BN đang thử ở cohort nội bộ.

## Những gì em đã biết trước khi chạy

- Cohort ngoài: 2.463 bộ gen có năm; phân bố theo năm đã đếm, đỉnh ở 2015 (296), 2013 (251), 2012
  (174), 2014 (170), 2009 (164).
- Ma trận 30 cột của cohort ngoài có tám họ beta lactamase.
- Đợt BL: giữ lại một serovar, danh mục máy sai 157 ô, mô hình tốt nhất sai 257 ô.
- Mức phạt nội bộ ở ma trận accessory là +0,1186 (L2, ngưỡng 0,5, thời kỳ cũ) và ở ma trận 30 cột là
  +0,0136 (đợt S).
- Em **chưa** cắt cohort ngoài theo năm, và chưa huấn luyện mô hình nào theo trục thời gian ở đó.

## Định nghĩa, chốt trước khi chạy

**Cắt.** Bỏ các bộ gen không có năm. Cắt ở **trung vị năm** của các bộ gen còn lại, sao cho hai nửa
cân nhất: thời kỳ cũ là các năm từ trung vị trở xuống, thời kỳ mới là trên trung vị. Báo rõ năm cắt và
cỡ hai nửa.

**Dữ liệu.** Ma trận 30 cột họ gene, chín thuốc (mười thuốc trừ CIP).

**Bốn mốc.** (a) danh mục máy của đợt AV; (b) mô hình L2 ở C bằng 1; (c) mô hình L1 với C chọn trung
thực bằng CV trong thời kỳ huấn luyện, lưới 0,01 tới 10; (d) mô hình L2 với C chọn trung thực.

**Hai nhánh.** Chia ngẫu nhiên (CV 5 phần, ba hạt 20261208, 1, 2) và vượt thời kỳ. **Mức phạt** =
bỏ sót vượt thời kỳ trừ bỏ sót chia ngẫu nhiên, trên cùng tập kiểm.

## Dự đoán, viết trước khi chạy

**BO1, phép chính.** Mức phạt thời kỳ của mô hình tốt nhất ở cohort ngoài, ở ít nhất một trong hai
thời kỳ, **nhỏ hơn 0,05**. Tin chừng 60 phần trăm.

**BO2.** Danh mục máy ít ô sai hơn mọi mô hình, ở **cả hai** thời kỳ, nhánh vượt thời kỳ. Tin chừng 70
phần trăm.

**BO3.** Mức phạt lớn nhất trong bốn ô (hai mô hình nhân hai thời kỳ) **nhỏ hơn** +0,1186 của cohort
nội bộ ở ma trận accessory. Tin chừng 65 phần trăm.

**BO4.** Tỉ lệ kháng gộp chín thuốc chênh giữa hai thời kỳ ngoài **ít nhất 0,03**. Tin chừng 55 phần
trăm.

**BO5.** Bất đối xứng (mức phạt thời kỳ cũ trừ mức phạt thời kỳ mới) ở cohort ngoài **không cùng dấu**
với bất đối xứng của L2 ở cohort nội bộ (vốn là dương). Tin chừng 50 phần trăm.

**BO6.** Tỉ lệ bỏ sót của danh mục máy khác nhau giữa hai thời kỳ ngoài dưới 0,02 (tức độ khó của hai
thời kỳ gần nhau, không như cohort nội bộ nơi luật bỏ sót 0,0702 so với 0,0177). Tin chừng 50 phần
trăm.

## Luật đọc kết quả, chốt trước

- BO1 và BO3 đạt: mức phạt thời kỳ **không** là một tính chất chung của bài toán; nó là tính chất của
  cohort nội bộ với không gian accessory thiếu cơ chế. Ghép với đợt BN thì câu chuyện khép lại.
- BO1 trượt: mức phạt có ở cả hai cohort kể cả khi không gian có cơ chế, và lời giải thích của đêm qua
  phải hẹp lại.

## Phải báo dù kết quả thế nào

- Năm cắt, cỡ hai nửa, tỉ lệ kháng mỗi nửa.
- Bảng bốn mốc nhân hai nhánh nhân hai thời kỳ: bỏ sót, báo nhầm, ô sai.
- Mức phạt theo từng thuốc.

## Không được nói

- Cohort ngoài gộp từ nhiều nguồn nộp, nên cắt theo năm cũng là cắt theo nguồn; đây là một hạn chế
  không gỡ được bằng dữ liệu đang có.
- Cohort ngoài **không** có ma trận accessory, nên phép so "ít chiều với nhiều chiều" không lặp được ở
  đây.
