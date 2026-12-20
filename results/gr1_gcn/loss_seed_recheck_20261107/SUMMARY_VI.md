# AMP: kiểm tra lại loss cân bằng lớp ở model seed 7

Ngày 07/11/2026. Đã hoàn tất thêm **một model weighted AMP seed7, 200 epoch**, so cặp với model unweighted seed7 có sẵn. F1 validation tại 0,5 **tăng: 0.0000→0.6471**. Native seed7 chỉ đổi ngưỡng theo train đạt F1 **0.7059**. Dấu tăng F1 tại ngưỡng 0,5 lặp lại ở hai seed đã có, nhưng hai seed và một validation chưa đủ để kết luận ổn định.

## Cặp đối chứng và cấu hình

Trong cặp seed7 giữ model/dropout RNG 7, minibatch-order RNG 42, cùng graph/ba feature node, scaler AMP train, GR1 GCN, ReLU/dropout0,3, Adam lr0,001, batch 32, 200 epoch, split 816/117/234. **Chỉ thay objective train từ BCE sang BCE có pos_weight=677/139**, vẫn chọn checkpoint bằng **unweighted validation BCE thấp nhất**. Không chọn theo F1/trace, không thay threshold sau khi thấy điểm và không retrain baseline.

Seed7 được chọn vì đây là baseline AMP khác42 duy nhất đã có đủ 200 epoch; đã biết baseline đó F1 validation bằng 0. Vì vậy đây là kiểm tra cặp có sẵn sau quan sát, không phải một mẫu seed ngẫu nhiên hoặc kiểm chứng độc lập được chọn mà chưa biết kết quả. So giữa seed42 và seed7 thay cả initialization lẫn chuỗi dropout; chưa tách riêng hai yếu tố.

## Cả hai seed, cùng ba quy tắc

| model_seed | rule | threshold | precision | recall | f1 | average_precision | auroc | bce_from_probabilities | tp | fp | fn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 42 | native_050 | 0.5000 | 0.8889 | 0.4000 | 0.5517 | 0.7633 | 0.9062 | 0.2834 | 8 | 1 | 12 |
| 42 | native_train_prior | 0.1703 | 0.6667 | 0.9000 | 0.7660 | 0.7633 | 0.9062 | 0.2834 | 18 | 9 | 2 |
| 42 | weighted_050 | 0.5000 | 0.8333 | 0.7500 | 0.7895 | 0.7523 | 0.9144 | 0.2661 | 15 | 3 | 5 |
| 7 | native_050 | 0.5000 | 0.0000 | 0.0000 | 0.0000 | 0.7373 | 0.9119 | 0.3397 | 0 | 1 | 20 |
| 7 | native_train_prior | 0.1703 | 0.5806 | 0.9000 | 0.7059 | 0.7373 | 0.9119 | 0.3397 | 18 | 13 | 2 |
| 7 | weighted_050 | 0.5000 | 0.7857 | 0.5500 | 0.6471 | 0.7389 | 0.9072 | 0.2759 | 11 | 3 | 9 |

Mỗi seed dùng native 0,5; native ở prevalence train **139/816=0,170343**; weighted 0,5. Không dò threshold bằng validation/test. Native hạ ngưỡng giữ nguyên probability, AP/AUROC/BCE; chỉ đổi predicted label. Các bảng dùng cùng 117 mẫu validation với 20 nhãn1. Mỗi nhãn1 tương ứng 5 điểm phần trăm recall; các hàng là rule/model khác nhau trên cùng mẫu, không phải các cohort độc lập.

Chênh F1 weighted−native ở0,5: seed42 **+0.2377**, seed7 **+0.6471**. Nếu so với native đã hạ threshold theo train, chênh F1 còn **+0.0235** ở seed42 và **-0.0588** ở seed7. Cần xem đồng thời precision/recall và AP trong bảng, không quy toàn bộ chênh F1 cho cải thiện ranking hoặc biểu diễn.

Ở seed7, weighted **không vượt baseline hạ ngưỡng về F1**:0,6471 so với0,7059. Dấu tăng F1 so với native 0,5 vẫn có, nhưng ưu thế so với đối chứng ngưỡng đơn giản chưa lặp lại. Weighted có ít báo nhầm hơn, đồng thời bỏ sót nhiều nhãn1 hơn; chưa đủ cơ sở chọn loss mới làm mặc định hoặc chọn seed42 vì có điểm đẹp hơn.

![Hai model seed và ba quy tắc quyết định](seed_threshold_control.png)

## Riêng checkpoint seed7 mới

Checkpoint weighted được chọn tại epoch **198**, unweighted validation BCE **0.2759** so với native seed7 **0.3397**. Weighted nhận đúng **11/20** nhãn1, báo nhầm **3** nhãn0. Native ở0,5 nhận đúng **0/20**, báo nhầm **1**; native ở ngưỡng theo train nhận đúng **18/20**, báo nhầm **13**. Các xác suất weighted chưa được coi là calibrated posterior.

![Validation BCE của cặp AMP seed7](seed7_loss_control.png)

Train và validation từ hai checkpoint seed7:

| variant | split | eval_bce | average_precision | auroc | precision | recall | f1 | tp | fp | fn | tn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed7 | train | 0.3574 | 0.6517 | 0.8538 | 0.0000 | 0.0000 | 0.0000 | 0 | 1 | 139 | 676 |
| native_seed7 | val | 0.3397 | 0.7373 | 0.9119 | 0.0000 | 0.0000 | 0.0000 | 0 | 1 | 20 | 96 |
| weighted_seed7 | train | 0.3194 | 0.6408 | 0.8548 | 0.7083 | 0.4892 | 0.5787 | 68 | 28 | 71 | 649 |
| weighted_seed7 | val | 0.2759 | 0.7389 | 0.9072 | 0.7857 | 0.5500 | 0.6471 | 11 | 3 | 9 | 94 |

## Phạm vi và hướng tiếp theo

Giữ toàn bộ kết quả của cả hai seed, không chọn best seed để thay mô hình chính. Không chạy t-test từ hai seed, không gán CI xác nhận từ validation đã được dùng chọn checkpoint. Chưa đánh giá test, chưa kiểm tra split theo dòng hoặc cohort ngoài. Kết quả hiện chỉ cho biết cách hai khởi tạo đã có phản ứng với loss và quy tắc quyết định.

Bước tiếp theo cần mở rộng tập seed/split theo một kế hoạch cố định và giữ ngưỡng/cách chọn checkpoint trước đánh giá. Khi nghiên cứu thêm đầu vào, cần so với baseline hiện diện protein và chú giải gene đầy đủ hơn; cả hai lượt ở đây vẫn dùng ba feature `[degree, mean incident STRING score, protein length]`.

[Xu và cộng sự (ICLR2019)](https://arxiv.org/abs/1810.00826) phân tích giới hạn phân biệt của các GNN gồm GCN. Từ kết quả readout hiện diện protein và bộ ba feature đang dùng, giả thuyết tiếp theo của dự án là thử thêm thông tin identity protein trong một ablation riêng, đối chứng với bản không thêm identity và baseline hiện diện protein. Đây là **đề xuất chưa chạy**, không phải bằng chứng giới hạn đó đang gây lỗi trong cohort này. Graph/topology vẫn có thể chứa thông tin identity gián tiếp; chưa có embedding ID hoặc trình tự tường minh trong model hiện tại.

## Tái lập và kiểm chứng

Kế hoạch model ở [PLAN của pilot seed7](../loss_pilot/AMP_posweight_seed7/PLAN.md), kế hoạch phân tích ở [PLAN.md](PLAN.md). `metrics_by_seed.csv` có 12 trường hợp (2 seed×2 split×3 rule); mỗi seed áp rule lên cùng 933 mẫu train/validation. `AMP/` giữ prediction, disagreements, source hash và kiểm tra độc lập. Model mới và trạng thái resume ở [thư mục checkpoint](../loss_pilot/AMP_posweight_seed7/).

Đã replay native/weighted seed7 trên train/validation, tính lại metric và kiểm tra đủ 200 epoch, argmin validation loss, optimizer/RNG, weight/scaler train và nguồn. Không có prediction test mới. `final_verification.json` và `final_manifest.json` ghi kiểm chứng nguồn/kết quả cũ cùng hash tài sản mới.

[Đợt AUG và đối chứng ngưỡng trước](../loss_followup_20261107/SUMMARY_VI.md) được giữ nguyên. Giải thích lý thuyết về weighted BCE và threshold cũng nằm trong báo cáo đó; đợt này lặp cùng quy tắc, không thêm calibration hoặc tìm threshold mới.
