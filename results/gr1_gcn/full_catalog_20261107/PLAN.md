# Catalog toàn bộ query và readout theo family, 07/11/2026

Tiếp tục sau pilot 304 gene và ba cluster AMR hiếm không tăng F1/recall. Đây là nghiên cứu khám phá, không phải kiểm chứng độc lập. Chốt kế hoạch trước khi xem chú giải của tập query gốc hoặc kết quả readout family mới.

## Chú giải không dùng phenotype

Đối chiếu toàn bộ 2.869 cặp feature/sequence gốc và 314 cặp mới khôi phục: 2.352 feature, 3.183 sequence-query. Dùng lại snapshot NCBI 2026-10-29.1, reference FASTA/DIAMOND database và hàm phân loại đã dùng ở pilot. Không hạ ngưỡng: identity ≥95%, query/subject coverage ≥90%, E-value ≤1e-10; hit khác family/loại gần ngang điểm giữ mơ hồ. Phân biệt AMR, STRESS, VIRULENCE, point/disruption và Salmonella-suppressed references. Tất cả sequence đại diện của một feature phải cùng family và loại để được tổng hợp.

Thêm positive control reference đã dùng và một phép xáo amino acid cho mỗi query, seed 20261107. Lưu cả hit không xác nhận, trường hợp mất đồng thuận và gene không có homolog. Không gọi đây là chạy executable AMRFinderPlus hoặc VFDB, không suy ra phenotype từ homolog.

Tổng hợp family bằng OR hiện diện của các cluster được chú giải đồng thuận. Khóa tên family theo catalog, không gộp tên bằng heuristic và không chọn theo nhãn. Audit số cluster/family, độ phủ và phần được/không được mapping STRING giữ lại. Mỗi call vẫn dựa trên protein đại diện của cluster, chưa gọi allele theo từng isolate.

## Readout train-only, chốt trước khi xem điểm mới

Dùng đúng các fold theo signature graph đã lưu trong input_probe_20261107, trên 816 mẫu train gốc từng thuốc. Không dùng validation/test gốc. Baseline tái sử dụng OOF hiện diện 810 protein gốc đã kiểm chứng.

Ba readout mới: `amr_family_only`, `mapped_plus_amr_families`, `mapped_plus_shuffled_amr_families`. Chỉ dùng family có loại AMR; STRESS/VIRULENCE báo riêng. Khối family xáo như một block, riêng trong fit/evaluation của từng fold, seed 20261107 + thứ tự thuốc nhân 10 + fold. Giữ đúng cấu hình LR L2 C=1, balanced, liblinear, max_iter=2000, tol=1e-4, seed42, threshold0,5. Feature hằng chỉ lọc trên fit; nếu cả block hằng dùng prior fit và ghi lại. Không tune ngưỡng, C, seed hoặc bỏ family sau khi xem kết quả.

Báo AP, AUROC, F1, recall từ OOF gộp; giữ cả kết quả âm. Không coi các fold là các quan sát độc lập để chạy t-test hoặc so trực tiếp với test GCN cũ. Đây là kiểm tra thông tin đầu vào, chưa phải thay GCN chính.

## Bảo toàn và tài nguyên

Mọi nguồn/config ghi SHA256. Không sửa kết quả cũ. DIAMOND tối đa hai luồng, readout một luồng; không GPU hoặc chi tiền. Mapping và annotation vẫn dùng genotype cohort cũ nên chưa là kiểm chứng ngoài hoặc split theo dòng vi khuẩn.
