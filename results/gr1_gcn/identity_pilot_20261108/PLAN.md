# Pilot bổ sung identity protein vào GCN — 08/11/2026

Chốt trước huấn luyện/đánh giá model mới. Các đối chứng loss/ngưỡng ngày07/11 cho thấy tăng F1 tại0,5 chưa đồng nghĩa tăng ranking và ưu thế weighted không lặp đầy đủ qua hai seed. Chọn **AMP seed42**, thuốc đầu tiên và baseline gốc, để kiểm tra một giả thuyết đầu vào. Đây là khám phá trên cohort/validation đã xem nhiều lần, chưa xác nhận độc lập.

## Đầu vào và kiến trúc đề xuất

Giữ nguyên membership, adjacency, ba feature node và scaler train gốc. Tái dựng protein ID theo chính thứ tự `sorted(STRING IDs)` và `flatnonzero(presence)` của prepare_graphs gốc; kiểm tra signature, số node và protein length toàn cohort. Không sửa graphs.npz hoặc mapping chính.

Thêm embedding identity **16 chiều**, vocabulary chỉ fit từ protein hiện diện trong **train AMP**. Protein chưa thấy trong train dùng UNK index0 với embedding luôn0. Không fit vocabulary bằng validation/test hoặc dùng nhãn để chọn protein. Đây là ID protein tham chiếu, không phải sequence/allele embedding hoặc annotation AMR mới.

GCN đầu tương đương input19→128: `ReLU(A_norm X_struct W_struct + A_norm E_id W_id + b1)`; GCN thứ hai128→128 và mean pooling/head/dropout giữ nguyên. Giữ toàn bộ initialization backbone như native seed42. E_id khởi tạo Normal(0,0,05) bằng RNG riêng seed20261108; W_id khởi tạo0 để hàm dự đoán ban đầu bằng native. Khôi phục Torch RNG sau khởi tạo embedding để không đổi chuỗi dropout gốc. Phải kiểm tra equivalence và RNG trước chạy thật.

Embedding trainable làm tăng số parameter; đây là một extension đầu vào/parameterization, chưa tách riêng tác động identity khỏi capacity/optimization. Không gọi là tái lập nguyên bản GR1. Không thay mean pooling, thêm fusion từ mô hình cũ hoặc dùng cohort ngoài.

## Training và đánh giá chốt trước

Một model AMP seed42, minibatch-order seed42, Adam lr0,001, batch32, đủ200 epoch, **BCE không trọng số như baseline gốc**, checkpoint minimum validation BCE. Không ghép thay input với weighted loss, không tune dimension/lr/weight/seed/epoch theo kết quả. CPU tối đa2 luồng, không GPU/chi phí hoặc job nặng song song.

Chỉ train/validation. Replay native seed42 trên structural view và model identity trên cùng split. Báo BCE/AP/AUROC, precision/recall/F1/confusion matrix ở cả hai threshold cố định0,5 và139/816. Không dò ngưỡng, fit calibration, ensemble hoặc tính prediction test. Các score xác suất giữ nguyên khi đổi threshold.

Lưu vocabulary và UNK statistics train/validation, source/config hashes, history đủ200 epoch, best/last và optimizer/dropout/batch RNG để resume, lock chống trùng. Unit tests về vocabulary train-only/UNK, equality với native khi W_id=0 và bảo toàn RNG, split guard. Kiểm chứng độc lập metrics, checkpoint và nguồn trước báo cáo. Giữ cả kết quả âm và toàn bộ model/report cũ.
