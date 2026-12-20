# Đối chứng tiếp theo trên AUG — 07/11/2026

Chốt trước huấn luyện và trước xem điểm AUG mới. Sau pilot AMP, chọn **AUG vì là thuốc tiếp theo trong thứ tự cố định AMP/AUG/AXO/CHL/FOX**. Một model seed42, 200 epoch; không sàng lọc thuốc/seed theo kết quả mới. Đây là follow-up khám phá trên cohort/validation đã được xem, chưa phải xác nhận độc lập.

Giữ graph gốc, ba feature node, kiến trúc GR1, ReLU/dropout0,3, Adam lr0,001, batch32, seed model/dropout42, minibatch-order seed42 và split gốc816/117/234. Scaler chỉ tính train AUG. Chỉ đổi training BCE thành `BCEWithLogitsLoss(pos_weight=n_negative/n_positive)`; số nhãn train AUG là719/97, weight=7,4123711340. Không sửa nhãn, input hoặc sampler.

Chạy đủ 200 epoch; checkpoint chọn bằng **unweighted validation BCE thấp nhất**, giữ như native baseline và pilot AMP. Không chọn theo F1/recall hoặc trace. Lưu best/last, optimizer, dropout/batch RNG và config hash, history đầy đủ; lock chống chạy trùng. Dùng tối đa CPU2 luồng, không GPU/chi phí, không chạy song song với việc nặng khác.

Replay checkpoint gốc và weighted trên train/validation AUG, báo BCE, AP, AUROC, precision/recall/F1 tại0,5, confusion matrix và head activity. Validation AUG có14 nhãn1 nên mỗi mẫu tương ứng khoảng7,14 điểm phần trăm recall. **Không suy luận hoặc tính metric test**, không thử thêm weight/seed sau khi thấy điểm. Giữ nguyên mọi kết quả/checkpoint đã có; nguồn và output ghi SHA256, kiểm chứng replay riêng.

Đối chứng ngưỡng AMP/AUG được chốt riêng ở `results/gr1_gcn/loss_followup_20261107/PLAN.md`. Không dùng nó để chọn checkpoint, tune threshold hoặc thay kết quả chính.

Phương pháp weight: [PyTorch BCEWithLogitsLoss](https://docs.pytorch.org/docs/stable/generated/torch.nn.BCEWithLogitsLoss.html). Sigmoid của weighted loss chưa được coi là xác suất đã hiệu chỉnh.
