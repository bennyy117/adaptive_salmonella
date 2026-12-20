# Validation: graph trùng train có giải thích mức tăng F1 không?

Ngày 07/11/2026. Kiểm tra ba cặp đã hoàn tất: AMP seed42, AMP seed7, AUG seed42. Mỗi cặp giữ đúng 117 mẫu validation gốc; không huấn luyện thêm hoặc tính test. **Mức tăng F1 của weighted so với native ở 0,5 vẫn xuất hiện trên nhóm không trùng membership ở cả ba cặp; không thể quy toàn bộ tăng F1 này cho exact duplicate train/validation.**

## Số mẫu thực sự trong từng nhóm

| drug | model_seed | subgroup | n | n_positive | n_unique_memberships |
| --- | --- | --- | --- | --- | --- |
| AMP | 42 | not_seen_in_train | 100 | 19 | 99 |
| AMP | 42 | seen_in_train | 17 | 1 | 14 |
| AMP | 7 | not_seen_in_train | 100 | 19 | 99 |
| AMP | 7 | seen_in_train | 17 | 1 | 14 |
| AUG | 42 | not_seen_in_train | 100 | 12 | 100 |
| AUG | 42 | seen_in_train | 17 | 2 | 17 |

Mỗi thuốc có 17/117 mẫu validation trùng membership với train, 100 mẫu không trùng. Nhóm trùng chỉ có 1 nhãn1 ở AMP và 2 ở AUG; các metric ở nhóm này rất nhạy với từng mẫu. AMP hai seed dùng cùng các mẫu/nhãn, không phải hai cohort độc lập.

## Nhóm không trùng membership với train

| drug | model_seed | rule | n | n_positive | tp | fp | f1 | recall | average_precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 7 | lookup_train_signature | 100 | 19 | 0 | 0 | 0.0000 | 0.0000 | 0.1900 |
| AMP | 7 | native_050 | 100 | 19 | 0 | 1 | 0.0000 | 0.0000 | 0.7614 |
| AMP | 7 | native_train_prior | 100 | 19 | 18 | 13 | 0.7200 | 0.9474 | 0.7614 |
| AMP | 7 | weighted_050 | 100 | 19 | 11 | 3 | 0.6667 | 0.5789 | 0.7663 |
| AMP | 42 | lookup_train_signature | 100 | 19 | 0 | 0 | 0.0000 | 0.0000 | 0.1900 |
| AMP | 42 | native_050 | 100 | 19 | 8 | 1 | 0.5714 | 0.4211 | 0.7932 |
| AMP | 42 | native_train_prior | 100 | 19 | 18 | 9 | 0.7826 | 0.9474 | 0.7932 |
| AMP | 42 | weighted_050 | 100 | 19 | 15 | 3 | 0.8108 | 0.7895 | 0.7783 |
| AUG | 42 | lookup_train_signature | 100 | 12 | 0 | 0 | 0.0000 | 0.0000 | 0.1200 |
| AUG | 42 | native_050 | 100 | 12 | 1 | 0 | 0.1538 | 0.0833 | 0.7349 |
| AUG | 42 | native_train_prior | 100 | 12 | 11 | 17 | 0.5500 | 0.9167 | 0.7349 |
| AUG | 42 | weighted_050 | 100 | 12 | 5 | 2 | 0.5263 | 0.4167 | 0.7092 |

## Nhóm có membership trong train

| drug | model_seed | rule | n | n_positive | tp | fp | f1 | recall | average_precision |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 7 | lookup_train_signature | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.0588 |
| AMP | 7 | native_050 | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.2500 |
| AMP | 7 | native_train_prior | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.2500 |
| AMP | 7 | weighted_050 | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.1000 |
| AMP | 42 | lookup_train_signature | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.0588 |
| AMP | 42 | native_050 | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.0714 |
| AMP | 42 | native_train_prior | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.0714 |
| AMP | 42 | weighted_050 | 17 | 1 | 0 | 0 | 0.0000 | 0.0000 | 0.1667 |
| AUG | 42 | lookup_train_signature | 17 | 2 | 2 | 0 | 1.0000 | 1.0000 | 1.0000 |
| AUG | 42 | native_050 | 17 | 2 | 0 | 0 | 0.0000 | 0.0000 | 1.0000 |
| AUG | 42 | native_train_prior | 17 | 2 | 2 | 3 | 0.5714 | 1.0000 | 1.0000 |
| AUG | 42 | weighted_050 | 17 | 2 | 2 | 1 | 0.8000 | 1.0000 | 1.0000 |

`lookup_train_signature` chỉ lấy tỷ lệ nhãn1 của các mẫu train có cùng signature; nếu không có, dùng prevalence train. Không fit bằng validation labels. Ở nhóm không trùng, baseline này trở thành hằng số train-prior và gọi toàn nhãn 0 tại ngưỡng 0,5. Đây là baseline kiểm tra khả năng ghi nhớ signature, không phải mô hình mới được chọn làm mặc định.

## Cách hiểu kết quả

Định nghĩa trùng ở đây là **cùng tập protein hiện diện theo graph audit gốc**. Nhóm không trùng chưa được tách theo dòng vi khuẩn, thời gian hoặc cohort; cũng chưa kiểm tra đẳng cấu graph khác membership. Không gọi đây là kiểm chứng ngoài hoặc loại hết rò rỉ. Mapping/annotation và validation gốc vẫn thuộc cohort đã được xem.

Cần đọc kết quả này cùng [đối chứng hai seed](../loss_seed_recheck_20261107/SUMMARY_VI.md): ở seed7, weighted F1=0,6471 thấp hơn native chỉ hạ ngưỡng theo train (0,7059), trong khi seed42 có 0,7895 so với 0,7660. Việc một mức tăng so với threshold0,5 còn xuất hiện ở nhóm không trùng không tự chứng minh loss mới tốt hơn mọi baseline hoặc ranking được cải thiện.

Kế hoạch phân tích chốt sau khi đã biết toàn-validation, trước tính subgroup mới. Vì vậy đây là audit sau quan sát; không báo p-value/CI xác nhận và không chọn subgroup thắng để thay kết quả chính. Các bảng đầy đủ 36 trường hợp, gồm cả toàn-validation và mọi subgroup, ở `metrics.csv`.

Đã kiểm tra lại membership/train support của 1.404 prediction instances (các rule áp lên cùng mẫu), baseline chỉ dùng train, 36 metric cases và ranh giới split. Không tạo prediction test. Hai unit test cho lookup và nhóm một class đã qua. `final_verification.json` ghi kiểm chứng; `final_manifest.json` ghi hash các tệp hoàn tất.

Ghi chú provenance: receipt gốc chụp stdout log trước dòng in kết quả cuối. Scientific files được đối chiếu đúng hash gốc; hash log sau khi process kết thúc được ghi riêng trong kiểm chứng/final manifest. Receipt gốc được giữ nguyên.
