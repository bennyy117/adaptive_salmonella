# GCN bổ sung identity protein — pilot AMP

Ngày 08/11/2026. Đã chạy đủ **200 epoch**, seed42, giữ graph và BCE không trọng số. Tại checkpoint chọn bằng validation BCE, **AP validation tăng: 0.7633→0.8903**; BCE **0.2834→0.1491**. F1 tại ngưỡng 0,5 **0.5517→0.9231**. Đây là một pilot đầu vào, chưa phải kết quả test hoặc kiểm chứng độc lập.

Baseline LR unweighted dùng cùng 810 protein presence và split có **AP 0.8982, F1 tại 0,5 0.8947**. Các kết quả cần đọc cùng baseline đơn giản này trước khi kết luận ưu thế của graph.

Ở ngưỡng 0,5, identity GCN nhận đúng **18/20** nhãn1 và báo nhầm **1** nhãn0; LR nhận đúng **17/20**, báo nhầm **1**. F1 của GCN cao hơn ở lượt này nhưng AP của LR nhỉnh hơn; chênh số ca tìm đúng chỉ một mẫu nhãn1. Chưa có ưu thế đồng nhất trên các metric hoặc bằng chứng riêng cho topology STRING.

## Feature và kiến trúc đề xuất

Giữ ba feature node cũ: **degree trong graph của isolate, mean incident STRING combined score, chiều dài protein tham chiếu**. Z-score ba chiều bằng train như cũ. Thêm **embedding protein ID 16 chiều**, học end-to-end trên nhãn train; cùng protein tham chiếu dùng chung vector giữa các isolate. Đây không phải sequence embedding, allele/mutation feature hoặc annotation AMR mới. Membership và adjacency gốc không thay; STRING score vẫn là node feature, không đổi thành edge weight.

```mermaid
flowchart LR
  S[3 structural features] --> G1[GCN 19 to 128]
  I[Protein ID from train vocabulary] --> E[Embedding 16]
  E --> G1
  G1 --> R1[ReLU]
  R1 --> G2[GCN 128 to 128]
  G2 --> R2[ReLU and mean pooling]
  R2 --> H[Linear 128 to 64, ReLU, Dropout 0.3]
  H --> O[Linear 64 to 1]
```

GCN đầu dùng `ReLU(A_norm X_struct W_struct + A_norm E_id W_id + b1)`, tương đương input 19 chiều với trọng số tách hai khối. Backbone khởi tạo bitwise giống native seed42; E_id dùng RNG riêng 20261108 và `Normal(mean=0, std=0.05)`; W_id khởi tạo 0. Việc tạo embedding khôi phục Torch RNG để giữ luồng dropout ban đầu. Kiểm tra trên 32 graph train cho chênh logit ban đầu **0**, không chỉ kiểm tra trên ví dụ nhỏ.

| model | node_input | parameters |
| --- | --- | --- |
| Native GR1 | 3 structural | 25345 |
| Identity extension | 3 structural + 16 ID | 40305 |
| LR presence control | 810 protein presence, 718 train-variable | 719 |

Vocabulary chỉ fit từ **806 protein có trong train AMP**, thêm UNK index 0 luôn bằng vector 0. Tập tham chiếu graph có 810 protein. Đã kiểm tra thứ tự ID theo mapping gốc bằng signature, số node và protein length toàn cohort. Validation có 0 unknown nodes, trên 0 graph; do đó lượt này chưa kiểm tra khả năng gặp protein ID mới.

Đây là **extension của đầu vào và parameterization**, không phải kiến trúc GR1 nguyên bản. Số parameter tăng cùng input nên một pilot này chưa tách riêng tác động identity khỏi capacity/optimization.

## Cấu hình và checkpoint

Một model AMP seed42, minibatch-order seed42, Adam lr0,001, batch 32, 200 epoch, split 816/117/234 như cũ. **BCE không trọng số**, giữ tiêu chí minimum validation BCE; không kết hợp weighted loss. Checkpoint identity chọn tại epoch **66**. Không chọn theo AP/F1, đổi dimension hoặc thử seed/threshold khác sau khi thấy điểm.

Native được replay trên structural view, identity trên cùng graph có thêm ID; scaler chỉ fit train. Hai threshold cố định là 0,5 và 139/816=0,170343, để đối chiếu với việc chỉ đổi quyết định. Không dò threshold trên validation/test, fit calibration hoặc ensemble.

LR dùng L2 C=1, liblinear, class_weight=None, max_iter2000, tol1e-4, seed42; binary protein presence không scale, constant columns lọc train-only. Không chọn C theo validation. Baseline được chốt trước khi fit sau khi đã biết loss GCN giữa lượt, nên cũng là đối chứng khám phá. GCN chọn checkpoint bằng validation; LR chỉ fit một cấu hình, regularization/capacity khác nhau. [Kế hoạch và kiểm chứng LR](../identity_presence_control_20261108/SUMMARY_VI.md).

## Validation — cùng 117 mẫu, 20 nhãn1

| variant | rule | threshold | precision | recall | f1 | average_precision | auroc | BCE_logits | tp | fp | fn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed42 | 050 | 0.5000 | 0.8889 | 0.4000 | 0.5517 | 0.7633 | 0.9062 | 0.2834 | 8 | 1 | 12 |
| native_seed42 | train_prior | 0.1703 | 0.6667 | 0.9000 | 0.7660 | 0.7633 | 0.9062 | 0.2834 | 18 | 9 | 2 |
| identity_seed42 | 050 | 0.5000 | 0.9474 | 0.9000 | 0.9231 | 0.8903 | 0.9335 | 0.1491 | 18 | 1 | 2 |
| identity_seed42 | train_prior | 0.1703 | 0.8571 | 0.9000 | 0.8780 | 0.8903 | 0.9335 | 0.1491 | 18 | 3 | 2 |
| lr_presence | 050 | 0.5000 | 0.9444 | 0.8500 | 0.8947 | 0.8982 | 0.9335 | 0.1648 | 17 | 1 | 3 |
| lr_presence | train_prior | 0.1703 | 0.7826 | 0.9000 | 0.8372 | 0.8982 | 0.9335 | 0.1648 | 18 | 5 | 2 |

AP/AUROC và BCE của cùng model giữ nguyên khi đổi ngưỡng; chỉ predicted label thay đổi. BCE trong bảng là BCE ổn định từ logits, đúng criterion chọn checkpoint. Metric readout theo saved probabilities được lưu riêng trong CSV. Không so trực tiếp các điểm validation này với test trong bài báo gốc hoặc với OOF của readout LR có fold khác.

![Loss và các quy tắc quyết định](identity_control.png)

Train và validation tại checkpoint đã chọn:

| variant | split | eval_bce | average_precision | auroc | precision | recall | f1 | tp | fp | fn | tn |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| native_seed42 | train | 0.3254 | 0.6186 | 0.8515 | 0.6897 | 0.2878 | 0.4061 | 40 | 18 | 99 | 659 |
| native_seed42 | val | 0.2834 | 0.7633 | 0.9062 | 0.8889 | 0.4000 | 0.5517 | 8 | 1 | 12 | 96 |
| identity_seed42 | train | 0.2067 | 0.8402 | 0.9284 | 0.8425 | 0.7698 | 0.8045 | 107 | 20 | 32 | 657 |
| identity_seed42 | val | 0.1491 | 0.8903 | 0.9335 | 0.9474 | 0.9000 | 0.9231 | 18 | 1 | 2 | 96 |

## Điểm mạnh, giới hạn và nghiên cứu tiếp

Pilot cung cấp protein identity tường minh mà ba feature cũ không có dưới dạng ID/embedding. Cách khởi tạo giữ cùng hàm dự đoán và backbone ban đầu; vocabulary train-only, UNK cố định0 và mapping được audit theo dữ liệu gốc. Các kết quả ở bảng cần được đọc cùng precision/recall và AP, không chỉ accuracy hoặc F1 tại 0,5.

Vẫn chỉ một thuốc, một seed và validation đã được xem nhiều lần, đồng thời dùng chọn checkpoint qua 200 epoch. Có 17 mẫu validation trùng membership train; nhóm không trùng cũng chưa được tách theo dòng. Validation không có protein ID mới. Hai isolate có đầu vào graph giống hệt nhau vẫn không được thêm ID phân biệt từ nhánh này. Mapping vẫn chỉ 810 protein/812 cluster, chưa giải quyết 15.773 cột chưa có sequence query hoặc tái lập đầy đủ AMRFinder/VFDB của GR1. Không diễn giải learned embedding như cơ chế kháng thuốc đã xác nhận.

Đã bổ sung baseline LR hiện diện protein trên cùng split; chưa có đối chứng capacity tương đương hoặc bỏ message passing, nên **không quy lợi ích cho STRING topology riêng**. Cần thêm ablation truyền thông tin graph, nhiều seed/split theo dòng và cohort ngoài trước kết luận tổng quát. Nếu nghiên cứu tiếp architecture, mỗi thay đổi cần kế hoạch riêng; giữ kết quả âm và không chọn best seed để thay model chính.

## Tệp và kiểm chứng

`PLAN.md` chốt phạm vi trước training; `config.json` ghi nguồn/hash/scaler/vocabulary; `initialization_validation.json` ghi equality/RNG; `vocabulary.csv` ánh xạ protein sang embedding. `history.csv` đủ 200 epoch; `best.pt` và `last.pt` giữ optimizer/RNG để resume. `comparison.csv`, `predictions_train_val.csv`, `threshold_metrics.csv` và prediction theo threshold chỉ có train/validation.

Đã replay 4 cặp model/split trên 1.866 prediction instances; kiểm tra vocabulary, UNK, checkpoint minimum BCE và tính lại 8 trường hợp threshold. Không có prediction test mới, kết quả/checkpoint chính giữ nguyên. Bốn quy tắc áp lên cùng 933 mẫu, không phải thêm genome. `independent_verification.json`, `threshold_independent_verification.json` và `final_verification.json` ghi bằng chứng; `final_manifest.json` ghi hash tệp hoàn tất.

Mã và cách chạy: [code/gr1_identity](../../../code/gr1_identity/README.md). Các đợt [loss/ngưỡng](../loss_followup_20261107/SUMMARY_VI.md), [hai seed](../loss_seed_recheck_20261107/SUMMARY_VI.md) và [audit graph trùng](../validation_graph_audit_20261107/SUMMARY_VI.md) được giữ nguyên.
