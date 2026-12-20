# Readout ba feature AMR vừa khôi phục, 07/11/2026

Đây là nghiên cứu khám phá sau chú giải, không phải mô hình GCN mới. Ba feature là B6M27_24515 (blaPSE), B7S82_24940 (fosA7), GXP82_004878 (blaCMY), hiện diện lần lượt ở 11, 1, 1 genome theo matrix cluster gốc. Không suy từ đó ra tần suất toàn bộ family.

Dùng cùng các fold của 816 mẫu train từng thuốc. Baseline là OOF hiện diện protein đã lưu từ thí nghiệm chính. Readout mới giữ nguyên C=1, L2, cân bằng lớp và threshold 0,5. Kế hoạch trước fit: [PLAN.md](PLAN.md).

| Thuốc | AP baseline | AP thêm 3 feature | F1 baseline | F1 thêm 3 feature |
| --- | --- | --- | --- | --- |
| AMP | 0,7994 | 0,7994 | 0,7596 | 0,7596 |
| AUG | 0,8143 | 0,8157 | 0,8159 | 0,8159 |
| AXO | 0,7826 | 0,7826 | 0,7156 | 0,7156 |
| CHL | 0,7235 | 0,7247 | 0,6765 | 0,6765 |
| FOX | 0,7151 | 0,7147 | 0,6387 | 0,6387 |

F1 và recall không thay đổi ở cả năm thuốc. AP biến động nhỏ, chưa có bằng chứng cải thiện đáng tin cậy. Đối chứng thêm khối feature xáo cũng được giữ nguyên:

| Thuốc | AP thêm feature thật | AP thêm feature xáo | Recall trước và sau |
| --- | --- | --- | --- |
| AMP | 0,7994 | 0,7991 | 0,7842 |
| AUG | 0,8157 | 0,8145 | 0,8454 |
| AXO | 0,7826 | 0,7826 | 0,7800 |
| CHL | 0,7247 | 0,7224 | 0,7841 |
| FOX | 0,7147 | 0,7150 | 0,7600 |

Không fit hoặc đánh giá trên validation/test gốc. Không chọn lại ngưỡng hoặc bỏ gene sau khi xem kết quả. Những điểm này không so trực tiếp với test GCN cũ. [Báo cáo nguồn query và chú giải](../query_recovery_20261107/SUMMARY_VI.md).
