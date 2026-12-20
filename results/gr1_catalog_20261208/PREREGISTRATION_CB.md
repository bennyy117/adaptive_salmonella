# Chốt trước, đợt CB: chuông báo không cần nhãn khi đổi serovar (08/12/2026, đêm thứ mười bảy)

## Chuyện gì đang treo

Đợt BY thấy tỉ lệ bất đồng giữa mô hình và luật là một chuông báo không cần nhãn cho chỗ mô hình mục khi đổi thời kỳ, trên
cohort nội bộ. Đó là một cohort và một kiểu dịch chuyển. Đợt này thử kiểu dịch chuyển kia: mang mô hình sang một **serovar
chưa thấy** ở cohort ngoài.

## Những gì em đã biết trước khi chạy

- Đợt BL: bỏ từng serovar, luật ít ô sai hơn mô hình (157 so với 257).
- Đợt BY: trên cohort nội bộ, chuông kêu 1,63 lần đúng ở chỗ mô hình mục, và theo sát mức phạt (Spearman 0,81).
- Em **chưa** đo bất đồng giữa mô hình và luật ở cohort ngoài.

## Định nghĩa, chốt trước khi chạy

- Cohort ngoài, 30 cột họ gene, chín thuốc (bỏ CIP), tám serovar. **Mô hình:** L1 liblinear, C chọn bằng CV 5 phần trong các
  serovar huấn luyện theo F1 ở 0,5. **Luật:** danh mục sửa ở mức họ, trên cùng 30 cột.
- Với mỗi serovar giữ lại: **bất đồng triển khai** trên serovar ấy; **bất đồng nền** giữa dự đoán CV 5 phần bên trong các serovar
  huấn luyện và luật, trên chính các serovar huấn luyện. Gộp chín thuốc.
- **Mức phạt serovar:** tổng lỗi (bỏ sót cộng báo nhầm) trên mỗi ô có nhãn của serovar giữ lại, nhánh bỏ serovar trừ nhánh chia
  ngẫu nhiên (CV 5 phần trên mọi serovar, ba hạt, cùng C), cùng tập ô.

## Dự đoán, viết trước khi chạy

**CB1.** Gộp mọi serovar, bất đồng triển khai **ít nhất 1,5 lần** bất đồng nền. Tin chừng 50 phần trăm.

**CB2.** Qua tám serovar, Spearman giữa mức tăng bất đồng (triển khai trừ nền) và mức phạt serovar **ít nhất 0,5**. Tin chừng
50 phần trăm.

**CB3.** Serovar có mức phạt lớn nhất cũng có mức tăng bất đồng lớn nhất. Tin chừng 35 phần trăm.

## Luật đọc kết quả, chốt trước

- CB2 đạt: chuông báo của đợt BY mang sang được một kiểu dịch chuyển khác và một cohort khác.
- CB2 trượt: chuông chỉ đứng ở cohort nội bộ khi đổi thời kỳ, và phải ghi hẹp lại như vậy.

## Không được nói

- Tám serovar là tám điểm; các ô của cùng một bộ gen không độc lập.
