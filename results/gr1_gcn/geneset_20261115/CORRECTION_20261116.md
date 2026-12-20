# Đính chính 16/11/2026: hai cột đếm McNemar bị hoán vị

## Lỗi

Trong `code/gr1_geneset/compare_to_bar.py`, biến `only_a` đếm số trường hợp mà
**chỉ mô hình mới** quyết định đúng (vì `pa` là mô hình), còn `only_b` đếm số
trường hợp mà **chỉ mốc hồi quy logistic** đúng. Dòng ghi kết quả gán ngược:

```python
mcnemar_model_only_correct=only_b, mcnemar_bar_only_correct=only_a
```

Hai cột đó trong `comparison_G3_wide_attn_vs_lr18125_test.csv` và
`..._validation.csv` của ngày 15/11/2026 vì vậy bị đổi chỗ cho nhau.

## Ảnh hưởng

**Giá trị p không đổi.** Kiểm định McNemar đối xứng theo hai số đếm, nên
`mcnemar_p` và mọi cột khác, gồm `delta_ap` cùng khoảng tin cậy bootstrap, đều
giữ nguyên từng chữ số. Đã kiểm bằng cách so sánh từng cột với bản lưu.

**Hướng thì đổi.** Số đã sửa trên tập test:

| Thuốc | Chỉ mô hình mới đúng | Chỉ mốc LR đúng | p |
|---|---|---|---|
| AMP | 1 | 3 | 0,6250 |
| AUG | 0 | 0 | 1,0000 |
| AXO | 2 | 3 | 1,0000 |
| CHL | 0 | 1 | 1,0000 |
| FOX | 2 | 0 | 0,5000 |

Trên validation:

| Thuốc | Chỉ mô hình mới đúng | Chỉ mốc LR đúng | p |
|---|---|---|---|
| AMP | 2 | 0 | 0,5000 |
| AUG | 0 | 0 | 1,0000 |
| AXO | 2 | 0 | 0,5000 |
| CHL | 0 | 2 | 0,5000 |
| FOX | 0 | 0 | 1,0000 |

## Kết luận có phải sửa không

**Không.** Kết luận đã công bố là parity và "không được nói là vượt hồi quy
logistic". Số đã sửa **củng cố** kết luận đó chứ không mâu thuẫn: trên tập test,
tổng số quyết định mà chỉ mô hình mới đúng là 5, còn chỉ mốc LR đúng là 7, tức
mô hình mới nếu có lệch thì lệch về phía kém hơn một chút. Trước khi sửa, bảng
đọc ngược lại thành 7 so với 5.

Không phát biểu nào trong `SUMMARY_VI.md`, trong deck 49 hay trong kịch bản
thuyết trình dựa vào hai cột này, nên không tài liệu nào phải sửa theo.

## Đã làm gì

1. Lưu nguyên bản đã công bố thành
   `comparison_G3_wide_attn_vs_lr18125_test_asPublished_20261115.csv` và
   `..._validation_asPublished_20261115.csv`, để còn truy vết.
2. Sửa `compare_to_bar.py` và chạy lại, ghi đè hai tệp `comparison_*.csv`.
3. Đối chiếu từng cột: chỉ hai cột đếm thay đổi, mọi cột khác trùng khít.

Phiên bản đúng của hàm này nằm ở `code/gr1_lineage/metrics.py`, nơi hai số đếm
được trả về theo tên chứ không theo vị trí, để lỗi cùng loại không tái diễn.
