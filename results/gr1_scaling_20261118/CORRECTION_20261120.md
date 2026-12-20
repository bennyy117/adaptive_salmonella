# Đính chính ngày 20/11/2026 cho `SUMMARY_VI.md` của thư mục này

Tệp này là tệp **mới**; không tệp nào của 18/11 bị sửa. Chi tiết, phép đo và mã
nguồn ở `../gr1_reannot_20261120/SUMMARY_VI.md`.

**Kết luận Tám** ("lỗ hổng chú giải ở cohort huấn luyện phá ngưỡng chứ không phá
thứ tự") **chưa đủ**. Đã làm phép can thiệp: chú giải lại `sul` trên cả 2.675 bộ
gen ngoài (tỉ lệ mang 4,75 lên 19,78 phần trăm, trọng số `sul` 0,49 lên 6,19). VME
của FIS khi chuyển vào Typhimurium chỉ từ 0,8213 xuống **0,6280**. Nguyên nhân
thật là **lệch từ vựng giữa hai pipeline**: mô hình dựa vào `qac`, `ant`, `aac`,
ba cột NDARO ghi còn NARMS thì không. Bỏ ba cột đó thì VME còn 0,0386 khi `sul`
đã vá và 0,0725 khi `sul` **chưa** vá.

**Kết luận Bốn** ("chỉ số lâm sàng tốn dữ liệu gấp mấy lần chỉ số xếp hạng") chỉ
đúng cho mô hình đủ 31 họ. Che cột không nhân quả khi huấn luyện cho VME 0,1336 ở
175 bộ gen, so với 0,1282 ở toàn bộ dữ liệu.

**Mục 7 điểm 3** ("việc đáng làm nhất là chạy lại chú giải determinant") **bị bác
ở chiều ngoài sang Typhimurium** và **được xác nhận ở chiều ngược lại** (FIS, VME
0,7629 xuống 0,0100). Khuyến nghị thay thế: đối chiếu từ vựng trước, chú giải lại
khi cohort đích thiếu lượt gọi gene nhân quả, và luôn báo VME cùng AP.

**Mục 6 và kết luận Chín** (chiều ngược, AP 0,9623) không đổi về số, nhưng cột VME
0,82 của FIS và 0,45 của AMP trong bảng mục 6 nay có lời giải thích: lệch từ
vựng, không phải lỗ hổng `sul`.

Các kết luận Một, Hai, Ba, Năm, Sáu, Bảy không bị ảnh hưởng. Riêng kết luận Bảy
được **củng cố**: sau chú giải lại, độ nhạy catalog FIS là 0,99 trên mọi nhãn
(nhãn FIS sạch), còn CHL vẫn 0,4867 (nhãn CHL bẩn).
