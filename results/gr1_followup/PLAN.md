# Kế hoạch đóng băng trước đợt thử tiếp — 17/10/2026

Đây là các thí nghiệm khám phá sau khi đã thấy bản STRING ban đầu không tốt. Không gọi các fold mới trong cùng cohort là bộ kiểm chứng hoàn toàn mới. Giữ nguyên `results/string_pilot/`.

1. **STRING có shrinkage và cổng fallback.** LR C={0.01,0.1,1}; trọng số block mạng sau scaling={0.05,0.2,1}. Chọn bằng inner OOF 3 fold, chỉ cho dùng mạng nếu inner F1 tăng ít nhất 0.01 so với baseline được tune C tương ứng. So mạng thật và một mạng xáo degree. Outer 2×5 fold, core-SNP K100 và K200; 5 thuốc gốc. Không tối ưu grid sau khi xem outer score.
2. **MIC với mục tiêu ±1 dilution.** So hồi quy RF, phân phối RF và logistic cumulative, chọn giá trị MIC tối đa hóa khối xác suất trong ±1 dilution. Có baseline hằng số tối ưu trên train. Dùng 7 thuốc, 2×5 CV theo K100/K200, chọn gene trên train. Dữ liệu nguồn chỉ có số MIC, không có dấu ≤/≥ nên không thể chạy hoặc tuyên bố xử lý censoring đúng.
3. **Chuyển ngưỡng có bảo vệ.** Train từ Typhimurium; kiểm tra trên các nhãn MIC-filtered external đã lưu. Dành eval cố định theo hash accession, chọn calibration k=10/20/50 ngẫu nhiên, không resample để ép có ca R. So giữ nguồn, tune F1, shrink về nguồn, và guard tối thiểu 3R+3S. Giữ nguyên mô hình dự đoán, không train trên eval; ghi riêng các calibration không đủ lớp.

Giới hạn tài nguyên: CPU tối đa hai tiến trình đơn luồng, không GPU/MD, không chi tiền, không sửa báo cáo/slide chính, không publish. Lưu dữ liệu, dự đoán, config và kết quả cả khi không có cải thiện. Số lần resampling thể hiện biến thiên theo calibration, không phải số mẫu độc lập cho t-test.

## Bổ sung sau khi API POST hoạt động, trước khi xem các kết quả mới

4. Lấy AST gốc và trình tự DHPS cho **toàn bộ 2.675 genome đã có**, không chọn theo R/S. Chỉ dùng broth dilution và đơn vị mg/L trong phân tích MIC mới. Giữ dấu `<`, `<=`, `>`, `>=`; dữ liệu lặp được lấy giao khoảng, loại các giao rỗng và ghi audit.
5. Train RF hồi quy, RF phân phối và logistic cumulative trên **cùng family features nguồn**, cố định tham số như thử MIC trước. Test trên MIC ngoài: báo EA chỉ cho giá trị xác định chính xác; với giá trị censored chỉ báo giới hạn EA chắc chắn/có thể, không gán dấu `>256` thành đúng 256.
6. Đối chiếu toàn bộ DHPS với protein sul trong AMRFinder reference hiện tại bằng DIAMOND: identity/coverage ≥95%/90%, giữ native folP làm negative control. Đây là sequence matching tới catalog, không được gọi là đã chạy executable AMRFinderPlus. Bổ sung sul vào genotype đích rồi dự đoán lại bằng **cùng mô hình nguồn**, không tune theo nhãn đích. Lưu cả kết quả không hồi phục hoặc không transfer.

## Bổ sung sau audit tradeoff EA–S/R, trước khi chạy decoder mới

7. EA tăng nhưng decoder tối ưu ±1 có thể chọn giá trị ngay dưới ngưỡng R, làm mất phát hiện R. Kiểm tra MAP/median từ cùng phân phối và decoder EA có ràng buộc S/R. Probability(R) lấy tổng xác suất các mức MIC ở vùng R; threshold 0.5 hoặc tune trên inner OOF nguồn, không dùng outer/target test. Chỉ coi là hướng hữu ích nếu cải thiện MIC đồng thời không hi sinh S/R. Giữ kết quả decoder EA không ràng buộc để minh họa hạn chế của metric.
