# So sánh cặp AMP seed42/seed7 — 07/11/2026

Đây là đối chứng khám phá tiếp nối, biết trước kết quả seed42 và baseline seed7. Seed7 là baseline khác42 duy nhất đã có; không chọn seed tốt nhất trong một tập lớn và không coi hai seed là đủ ước lượng độ ổn định.

Áp đúng ba rule native0,5/native train prior/weighted0,5 lên prediction train/validation AMP seed7 sau khi model mới được kiểm chứng. Threshold train prior giữ139/816. Báo toàn bộ F1/precision/recall/AP/AUROC/BCE, confusion matrix và bất đồng theo mẫu. Không tìm threshold mới, không fit calibration hay đổi checkpoint. Chưa có prediction test hoặc kiểm chứng ngoài.

So với kết quả AMP seed42 đã hoàn tất bằng bảng hai seed; không chọn seed thắng hoặc thay kết quả chính bằng best seed. Nếu gain không lặp lại hoặc có metric xấu đi, giữ và báo rõ. Không chạy t-test hai seed, không coi các prediction lặp lại là mẫu độc lập, không kết luận tổng quát hóa từ validation đã dùng chọn checkpoint.

Ghi hash nguồn/config/mã/prediction và giữ nguyên hai đợt báo cáo trước. Kết quả mới ở thư mục riêng; CPU2 cho model, phân tích bảng một luồng. Không chạy job nặng đồng thời.
