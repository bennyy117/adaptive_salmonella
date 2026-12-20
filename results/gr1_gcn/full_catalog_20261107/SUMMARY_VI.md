# Kiểm tra toàn bộ protein đại diện và tổng hợp family AMR

Ngày 07/11/2026. **Mở rộng từ ba cluster mới sang toàn bộ trình tự hiện có vẫn chưa tạo cải thiện F1 hoặc recall ở cả năm thuốc.** AP khi thêm family chỉ thay đổi từ −0,00040 đến +0,00170. Đây là kết quả readout Logistic Regression trên train, chưa phải kết quả GCN mới.

## Đã làm thêm những gì

Đối chiếu **3.183 cặp feature–sequence thuộc 2.352 cột gene**: 2.869 cặp gốc từ sáu genome nguồn và 314 cặp đã khôi phục từ 13 genome. Dùng lại snapshot NCBI **2026-10-29.1**, DIAMOND 2.2.8, ngưỡng identity ≥95%, coverage cả query/reference ≥90%, E-value ≤1e-10. Các reference gần điểm nhưng khác family/loại hoặc thuộc ngữ cảnh bị loại được giữ mơ hồ. Một cluster chỉ được chú giải khi mọi sequence đại diện cùng đồng thuận.

Có **59 cluster có homolog đồng thuận**: 9 AMR, 27 VIRULENCE, 23 STRESS. Chúng tạo 8, 26 và 20 family tương ứng. Có 2.287 cluster không qua bộ lọc và 6 cluster thiếu đồng thuận/mơ hồ. Positive control tìm lại đúng reference; **0/3.183 query xáo amino acid** qua ngưỡng. Các control này kiểm tra quy trình ở điều kiện hiện tại, không xác lập độ nhạy hay độ đặc hiệu trên dữ liệu thực chưa biết.

Đây là homology matching với protein catalog, **chưa chạy executable AMRFinderPlus hoặc VFDB**. Pipeline AMRFinderPlus chính thức còn có HMM, phân cấp family và các quy tắc theo ngữ cảnh; vì vậy không coi cách đối chiếu này là tương đương toàn bộ công cụ. Xem [phương pháp của NCBI](https://github.com/ncbi/amr/wiki/Methods).

## Tám family AMR đang chú giải được

| gene_family | n_clusters | n_clusters_mapped_original | n_present_genomes | n_genomes_only_unmapped_cluster |
| --- | --- | --- | --- | --- |
| aac(6') | 1 | 1 | 1154 | 0 |
| blaCMY | 1 | 0 | 1 | 1 |
| blaPSE | 1 | 0 | 11 | 11 |
| dfrA17 | 2 | 0 | 1 | 1 |
| fosA7 | 1 | 0 | 1 | 1 |
| mdsA | 1 | 1 | 1165 | 0 |
| mdsB | 1 | 1 | 1164 | 0 |
| qnrB | 1 | 0 | 1 | 1 |

Các cột cuối là số genome có ít nhất một cluster thuộc family, gộp bằng OR từ ma trận gene gốc. Chúng **chỉ phản ánh các cluster đã có sequence và được chú giải**, không phải kết quả tìm gene trực tiếp trên đủ 1.167 assembly. Không gọi allele hay phenotype theo từng isolate từ một protein đại diện.

Ba family đã được graph gốc giữ lại (`aac(6')`, `mdsA`, `mdsB`) gần như có ở mọi mẫu. Năm family còn lại chỉ được ghi nhận ở tổng cộng **15/1.167 genome**; `dfrA17` có hai cluster nhưng OR chỉ có một genome. Các gene liên quan kháng thuốc ngoài năm thuốc nghiên cứu vẫn được giữ vì annotation không dùng phenotype để chọn feature.

Các sequence đại diện hiện mới phủ **12,98% số cột gene** (2.352/18.125); còn **15.773 cột chưa có query**. Vì vậy không tìm thấy một family trong bảng không chứng minh family đó vắng mặt trong cohort. Annotation này cũng chưa bổ sung đột biến điểm, biến thể điều hòa, biểu hiện gene hoặc copy number.

## Readout trên cùng fold train đã cố định

Dùng đúng ba fold theo signature graph trong **816 mẫu train gốc mỗi thuốc**, LR L2 C=1, balanced, liblinear, threshold 0,5. Feature hằng chỉ lọc bằng phần fit của fold. Validation/test gốc không tham gia. Baseline 810 protein tái sử dụng OOF đã kiểm chứng; family presence dùng khóa catalog chính xác và OR cluster, không chọn theo nhãn. Khối family của control được xáo riêng trong fit/evaluation từng fold.

| Thuoc | AP_810 | AP_810_family | delta_AP | AP_shuffle | F1_810 | F1_810_family | recall_810_family | AP_family_only |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| AMP | 0.7994 | 0.7993 | -0.0001 | 0.7993 | 0.7596 | 0.7596 | 0.7842 | 0.2101 |
| AUG | 0.8143 | 0.8160 | 0.0017 | 0.8151 | 0.8159 | 0.8159 | 0.8454 | 0.1877 |
| AXO | 0.7826 | 0.7826 | 0.0000 | 0.7826 | 0.7156 | 0.7156 | 0.7800 | 0.0616 |
| CHL | 0.7235 | 0.7244 | 0.0010 | 0.7235 | 0.6765 | 0.6765 | 0.7841 | 0.1920 |
| FOX | 0.7151 | 0.7147 | -0.0004 | 0.7156 | 0.6387 | 0.6387 | 0.7600 | 0.0601 |

F1 và recall khi thêm family bằng baseline ở cả năm thuốc. AP tăng nhẹ ở AUG/AXO/CHL, giảm ở AMP/FOX; các chênh lệch chưa đủ để kết luận có lợi ích ổn định. Control xáo còn nhỉnh hơn ở một số metric. Family-only có AP 0,0601–0,2101 và AUROC khoảng 0,4883–0,5338, thể hiện sức phân biệt thấp trong readout này.

Ba family thuộc protein đã có trong baseline tạo các cột hiện diện trùng thông tin; thêm cột có thể thay đổi tác động của regularization. Vì thế một dao động AP rất nhỏ chưa tách được lợi ích sinh học khỏi tác động biểu diễn/penalty. Control xáo cũng chỉ có một phép xáo cố định, không phải phân bố kiểm định. Không dùng ba fold như ba quan sát độc lập để chạy t-test.

## Điểm đã làm rõ và hướng tiếp theo

Kết quả mở rộng giúp xác định cụ thể phần annotation hiện có quá hẹp để kỳ vọng cải thiện lớn bằng cách nối thêm vài gene AMR. Đây là chẩn đoán giới hạn đầu vào, không phủ nhận giá trị của AMR determinants nói chung. Readout gene chưa map trước đó vẫn có tín hiệu; ưu tiên kế tiếp là khôi phục sequence cho thêm cluster từ nguồn pangenome đáng tin cậy và gọi AMR trên từng assembly trước khi thay graph chính.

Song song về phương pháp, đối chứng riêng loss cân bằng lớp cho GCN AMP được chốt trước trong [kế hoạch](../loss_pilot/AMP_posweight_seed42/PLAN.md), giữ nguyên cách chọn checkpoint. Kết quả của đối chứng đó được báo riêng để tránh trộn cải tiến đầu vào với thay đổi training.

Đã kiểm tra lại **3.183 cặp sequence, 59 chú giải cluster, 54 khối OR family và 20 trường hợp metrics** từ 16.320 prediction instances. Không có dự đoán validation/test gốc trong readout; hash nguồn và kết quả cũ giữ nguyên. Chi tiết ở `independent_verification.json`, `annotation_validation.json`, `validation.json`. Kế hoạch đóng băng ở `PLAN.md`; mọi hit và trường hợp không xác nhận vẫn được lưu.
