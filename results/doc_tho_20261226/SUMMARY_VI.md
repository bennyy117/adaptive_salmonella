# Đêm thứ ba mươi tám (26/12/2026): chủng giải trình tự hồi cứu có hay mang plasmid dưới mức một bản sao hơn không

Chốt trước: `PREREGISTRATION_FS.md`, viết xong trước khi tải đọc thô của 80 bộ gen.

**4 dự đoán, 4 phép thử thật, 2 sai**; độ tin trung bình 48,75 phần trăm.

## Kết quả chính, một đoạn

Nếu lưu trữ lâu và hồi sinh làm chủng rơi plasmid, thì bộ gen gọi kháng đúng của lô hồi cứu phải hay mang gene trên plasmid ở dưới mức một bản sao. **Không
phải vậy, mà ngược lại**: trên 120 bộ gen nội bộ gọi đúng (80 bộ mới và 40 bộ của đợt FQ), **0 trên 59 bộ gen hồi cứu** có gene của luật dưới mức một bản
sao, so với **8 trên 61 bộ gen giải trình tự ngay** (hậu nghiệm, Fisher hai phía p 0,0061); trung vị độ phủ ở bộ gen hồi cứu còn cao hơn (1,264 so với
0,943). Theo luật đọc đã chốt, không có dấu mất plasmid dần ở canh cấy hồi cứu, nên với bộ gen trống gene của lô 2015 tới 2016, **nhầm chủng là cách đọc
đứng đầu**, hợp với phép thử dòng và mẫu đứng cạnh. Vì hồi cứu trùng với thời kỳ và với nơi giải trình tự (CDC so với phòng thí nghiệm bang), điều này chỉ
được viết là "đi cùng".

## Chi tiết

- **FS1 trượt** (tin 30): hồi cứu 0 trên 59, ngay 8 trên 61, p một phía 1,00.
- **FS2 trượt** (tin 35): ở mức ô, độ phủ của bộ gen hồi cứu cao hơn, không thấp hơn.
- **FS3 đạt** (tin 70): không ô gọi đúng nào trong 80 bộ gen mới ở mức vết hay vắng.
- **FS4 đạt** (tin 60): 8 trên 120 bộ gen (6,7 phần trăm) có plasmid dưới mức một bản sao.
- Tám bộ gen giải trình tự ngay có plasmid dưới mức một bản sao rải từ 2017 tới 2021 (`part_fs_console.txt`).
- Một chi tiết nối với đêm 36: hai trong ba bộ gen báo nhầm ở mức vết thuộc lô hồi cứu 2016, trong khi không bộ gen hồi cứu gọi đúng nào có gene dưới mức
  một bản sao. Ở lô hồi cứu, gene dưới mức một bản sao chỉ xuất hiện ở nơi kiểu hình là nhạy.

## Em đoán sai ở đâu

- **FS1, FS2:** em đặt độ tin thấp cho chính giả thuyết mất plasmid khi lưu trữ, và kết quả còn đi ngược chiều. Kết quả tạm trên 29 bộ gen (0 trên 36 so
  với 4 trên 33) đã cùng chiều với kết quả cuối.

## Điều em phải khai ngay

- **Máy ngủ từ 03:12 tới 14:28** (sự kiện Kernel-Power 42 và Power-Troubleshooter 1 trong nhật ký hệ thống), năm phút sau khi lượt làm việc cuối của em
  kết thúc, dù em đã gọi giữ máy thức và có một vòng chờ chạy nền. Bốn tiến trình đọc thô đứng lại sau 29 trên 80 bộ gen và chạy tiếp khi máy thức dậy.
- **Vòng chờ in nhãn "FS XONG" lúc 14:29 là sai nhãn**: nó thoát vì quá hạn giờ trong lúc máy ngủ, không phải vì các tiến trình đã xong.
- **Em đã chạy mã chấm một lần trên 29 bộ gen đầu** (cộng 40 bộ gen nội bộ của đợt FQ) trước khi phát hiện chuyện trên, nên em đã thấy một kết quả tạm:
  hồi cứu 0 trên 36 bộ gen có plasmid dưới mức một bản sao, giải trình tự ngay 4 trên 33. Kết quả chính thức sẽ chấm trên đủ tập đã chốt; không đổi định
  nghĩa nào.
- Sau khi máy thức dậy, bốn tiến trình vẫn treo trên các kết nối cũ (CPU không tăng); em dừng chúng lúc 14:36 và chạy lại, tiến trình mới bỏ qua 29 bộ gen
  đã xong và hoàn tất 80 trên 80 lúc 15:35, không lỗi.
