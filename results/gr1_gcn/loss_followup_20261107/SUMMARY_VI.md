# Nghiên cứu tiếp: loss cân bằng lớp và ngưỡng quyết định

Ngày 07/11/2026. Đợt này đã hoàn thành **một GCN AUG mới, 200 epoch**, và đối chứng ngưỡng trên cả AMP/AUG. Kết quả quan trọng là cần so với việc đổi ngưỡng mô hình gốc trước khi kết luận tăng F1 do học được biểu diễn tốt hơn.

## AMP: hạ ngưỡng cũng tăng F1 rõ rệt

| rule | threshold | precision | recall | f1 | average_precision | auroc | bce_from_probabilities | tp | fp | fn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Gốc, ngưỡng 0,5 | 0.5000 | 0.8889 | 0.4000 | 0.5517 | 0.7633 | 0.9062 | 0.2834 | 8 | 1 | 12 |
| Gốc, ngưỡng theo train | 0.1703 | 0.6667 | 0.9000 | 0.7660 | 0.7633 | 0.9062 | 0.2834 | 18 | 9 | 2 |
| Weighted, ngưỡng 0,5 | 0.5000 | 0.8333 | 0.7500 | 0.7895 | 0.7523 | 0.9144 | 0.2661 | 15 | 3 | 5 |

Ở AMP, native hạ ngưỡng xuống139/816 đã đạt F1 **0.7660**, so với **0.5517** khi giữ 0,5 và **0.7895** ở weighted. Hạ ngưỡng có recall **0.9000** nhưng precision **0.6667**; weighted có recall **0.7500**, precision **0.8333**. Không suy ra phần trăm tác động nhân quả của loss từ những chênh lệch này.

## AUG: đối chứng trên thuốc tiếp theo

| rule | threshold | precision | recall | f1 | average_precision | auroc | bce_from_probabilities | tp | fp | fn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Gốc, ngưỡng 0,5 | 0.5000 | 1.0000 | 0.0714 | 0.1333 | 0.7679 | 0.9112 | 0.2314 | 1 | 0 | 13 |
| Gốc, ngưỡng theo train | 0.1189 | 0.3939 | 0.9286 | 0.5532 | 0.7679 | 0.9112 | 0.2314 | 13 | 20 | 1 |
| Weighted, ngưỡng 0,5 | 0.5000 | 0.7000 | 0.5000 | 0.5833 | 0.7574 | 0.9105 | 0.2119 | 7 | 3 | 7 |

GCN weighted chọn epoch **193** theo validation BCE thấp nhất. So native ở 0,5, F1 tăng **0.1333→0.5833**. So native ở ngưỡng97/816, F1 weighted **cao hơn** (**0.5833** so với **0.5532**). Xem đồng thời precision, recall, AP/AUROC và BCE trong bảng; cải thiện ở một metric không bảo đảm tốt hơn ở mọi mục tiêu.

So từng mẫu weighted với native ở ngưỡng theo train:

| drug | n_disagreement | resistant_lost | resistant_gained | false_positive_removed | false_positive_added |
| --- | --- | --- | --- | --- | --- |
| AMP | 9 | 3 | 0 | 6 | 0 |
| AUG | 23 | 6 | 0 | 17 | 0 |

Các cột `resistant_lost/gained` là số nhãn1 weighted bỏ sót thêm/tìm thêm; `false_positive_removed/added` là số báo nhầm nhãn0 được loại/thêm khi đổi từ native theo train sang weighted. Đếm bất đồng trên cùng mẫu giúp thấy rõ tradeoff, không chỉ so hai F1.

![Ba quy tắc quyết định trên validation AMP và AUG](threshold_control.png)

## Cách chốt đối chứng

Ba quy tắc cố định: native 0,5; native ở tỷ lệ nhãn1 train; weighted 0,5. Không dò threshold bằng validation/test. AMP dùng139/816, AUG97/816. Rule theo train chỉ đổi predicted label; probability/ranking/BCE của native giữ nguyên. Các mốc train được tính từ nhãn gốc, không dùng kết quả validation để fit.

Lý do chọn ngưỡng train-prior là quan hệ lý thuyết của positive-weighted BCE: nếu tối ưu đúng tại từng đầu vào, q=w·p/(1−p+w·p); q≥0,5 tương ứng p≥1/(1+w). Với w=n0/n1, mốc này bằng prevalence train. Đây là phép suy ra từ objective trong [tài liệu PyTorch](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html), không phải bằng chứng hai GCN thực tế tương đương hoặc xác suất đã calibrated.

Ngưỡng theo train là **mốc đối chứng đã cố định, không phải ngưỡng tối ưu F1**. [Lipton, Elkan và Narayanaswamy (2014)](https://arxiv.org/abs/1402.1892) phân tích quan hệ giữa threshold và F1; kết quả threshold bằng nửa F1 tối ưu chỉ áp dụng trong trường hợp xác suất có điều kiện được hiệu chỉnh tốt. Chưa xác lập điều kiện đó cho hai GCN này nên không áp trực tiếp công thức hoặc dò ngưỡng mới từ validation.

[Guo và cộng sự (ICML2017)](https://proceedings.mlr.press/v70/guo17a.html) nghiên cứu calibration như một tính chất riêng của xác suất dự đoán và đánh giá các cách hiệu chỉnh, gồm temperature scaling. Từ đó, hướng nghiên cứu tiếp của dự án là đánh giá calibration bằng một quy trình tách biệt; chưa fit calibration trong đợt này và chưa suy ra sigmoid weighted là xác suất kháng đã được xác nhận.

AUG giữ graph/ba feature/kiến trúc/optimizer/split/seed của bản gốc; chỉ đổi loss train. Checkpoint vẫn chọn bằng unweighted validation BCE thấp nhất trong 200 epoch. Không chọn theo F1 hoặc ngưỡng mới. [Kế hoạch AUG](../loss_pilot/AUG_posweight_seed42/PLAN.md) và [kế hoạch đối chứng ngưỡng](PLAN.md) lưu phạm vi trước khi chạy phần tương ứng.

## Kết luận được phép rút ra

Đã bổ sung một baseline quyết định rất đơn giản, giúp phân biệt thay đổi tại ngưỡng 0,5 với thay đổi ranking/xác suất. Với AMP, F1 native sau hạ ngưỡng đã gần weighted; weighted có tradeoff precision/recall khác. Kết quả AUG ở trên là một quan sát bổ sung, chưa đủ xác nhận phương pháp hiệu quả ổn định cho cả năm thuốc.

So với native ở ngưỡng theo train, chênh F1 của weighted là **+0.0235** ở AMP và **+0.0301** ở AUG. Weighted có ít báo nhầm hơn nhưng recall thấp hơn quy tắc hạ ngưỡng trong cả hai lượt. **AP weighted trên validation đều giảm** ở AMP/AUG dù F1 tại0,5 tăng, nên chưa có bằng chứng cải thiện ranking đồng nhất. Các đối chứng này gợi ý phải xem riêng quyết định tại một ngưỡng, khả năng xếp hạng và chất lượng xác suất khi đánh giá cải tiến.

Đối chứng ngưỡng được chốt **sau khi biết AMP weighted**, cohort/validation đã được xem trước và dùng chọn checkpoint. Validation chỉ có 20 nhãn1 ở AMP, 14 ở AUG. Đây là phân tích khám phá; không gắn p-value hoặc khoảng tin cậy xác nhận độc lập. Chưa đánh giá test, chưa thay graph/feature/kết quả chính, chưa kiểm tra trên nhiều seed, split theo dòng hoặc cohort ngoài.

Bước tiếp theo hợp lý là đối chứng nhiều seed trên cùng quy tắc đã cố định, rồi đánh giá split theo dòng vi khuẩn/cohort ngoài. Khi nghiên cứu đầu vào, cần so với baseline hiện diện protein và cân nhắc thông tin identity/trình tự mà ba feature hiện tại chưa thể hiện. Không chọn seed, threshold hoặc model dựa trên test đã xem.

## Tệp và kiểm chứng

`metrics.csv` có 12 trường hợp (2 thuốc×2 split×3 quy tắc). Mỗi thư mục AMP/AUG giữ prediction, disagreement, config/source hash và kiểm tra độc lập. Có5.598 prediction instances từ việc áp ba quy tắc lên cùng các mẫu, không phải 5.598 genome mới. Lượt AUG đã replay 4 cặp checkpoint/split trên 1.866 prediction instances; không có dự đoán test mới.

Kết quả AMP và báo cáo đợt trước được giữ nguyên. [Báo cáo GCN AUG](../loss_pilot/AUG_posweight_seed42/SUMMARY_VI.md), [đối chứng AMP](AMP/SUMMARY_VI.md), [code/cách chạy](../../../code/gr1_loss_followup/README.md). `final_manifest.json` ghi hash kết quả và các nguồn cũ đã kiểm tra.
