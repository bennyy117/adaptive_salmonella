# Nghiên cứu tiếp: đối chiếu toàn bộ các trường hợp metric với S/I/R

Ngày **10/11/2026**, giờ Việt Nam. Tiếp nối [đối chiếu nhãn nguồn](../44_label_audit_20261110/NGHIEN_CUU_TIEP_VI.md).

Đã đối chiếu dự đoán từng mẫu cho **406/406 dòng metric dùng nhãn thật**, bao gồm train, validation, test, OOF, các threshold đã lưu và nhóm con. **80 dòng đối chứng xáo nhãn** được đánh dấu riêng. Đồng thời kiểm tra giới hạn phân biệt giữa các mẫu có cùng membership graph. Không huấn luyện, đổi threshold hoặc tạo embedding mới.

Kết quả mới có ý nghĩa nhất: ở validation AUG, weighted tăng F1 nhị phân **0,1333 → 0,5833**, nhưng vẫn bỏ sót **7/7 mẫu R**. Phần tăng true positive đến từ I.

## 1. Những trường hợp đã được đối chiếu

| Phần kết quả | Cách kiểm tra |
| --- | --- |
| Mô hình gốc, các split và nhóm test | Dự đoán đã lưu, accession, split và membership graph |
| GCN native/weighted, hai seed, các quy tắc ngưỡng | Probability, threshold và predicted label đã lưu |
| GCN protein ID và LR presence | Dự đoán train/validation, variant và quy tắc ngưỡng |
| Các readout OOF | Drug, representation, fold và label scheme trong file OOF |
| Nhóm validation trùng/không trùng train | Drug, seed, rule và subgroup đã được định nghĩa trước trong kết quả |

Với mỗi dòng dùng nhãn thật, số mẫu và TP/FP/FN/TN tính lại từ dự đoán phải khớp bảng metric gốc. Nhãn từng accession phải khớp S so với I/R của AST nguồn. Tất cả 406 dòng đều đạt các điều kiện này.

Confusion matrix của 80 dòng đối chứng cũng khớp khi tính lại theo nhãn đã xáo của chính chúng; các nhãn đó không được dùng như kết luận AST thật.

486 là số **bản ghi báo cáo**, không phải số thí nghiệm độc lập. Các bảng tổng hợp, bảng thành phần, fold và subgroup có thể chứa lại cùng mẫu hoặc cùng dự đoán. Không cộng chúng thành một cohort, không lấy trung bình chung để chọn phương pháp.

## 2. Quy ước VME/ME trong bản cập nhật

Đích huấn luyện gốc vẫn là **S so với I/R**. Để báo cáo một phép đánh giá R/S có điều kiện:

1. Giữ nguyên dự đoán và threshold đã lưu.
2. Loại mẫu I tham chiếu khỏi riêng tập R/S.
3. Trong phép đánh giá này, đọc dự đoán 0 là S, 1 là R.
4. Tính VME R/S bằng số R→0 chia n R; ME R/S bằng số S→1 chia n S.

Đây là quy ước phân tích. Nó không khôi phục đầu ra ba mức S/I/R của mô hình. Nếu giữ nguyên nghĩa 1=I/R, S→1 vẫn chỉ là báo động không-S; không tự đồng nhất với ME S→R đã quan sát. Định nghĩa sai khác S/I/R được đối chiếu với [FDA AST Systems, Glossary](https://www.fda.gov/files/Guidance-for-Industry-and-FDA--Class-II-Special-Controls-Guidance-Document--Antimicrobial-Susceptibility-Test-%28AST%29-Systems.pdf).

Workbook mới bổ sung n S, n I, n R và sáu ô đếm S/I/R→0/1 cho từng dòng dùng nhãn thật. **Không còn trạng thái cần tách R/I ở 406 dòng này.**

## 3. AUG validation: tăng F1 chưa đồng nghĩa nhận diện tốt hơn nhóm R

Cùng 117 mẫu validation gồm **103 S, 7 I, 7 R**:

| Quy tắc đã lưu | S→1 | I→1 | R→1 | F1 trên I/R | VME R/S | ME R/S |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Native, threshold 0,5 | 0 | 1 | 0 | 0,1333 | 7/7 = 100,00% | 0/103 = 0,00% |
| Weighted, threshold 0,5 | 3 | 7 | 0 | 0,5833 | 7/7 = 100,00% | 3/103 = 2,91% |
| Native, train-prior | 20 | 7 | 6 | 0,5532 | 1/7 = 14,29% | 20/103 = 19,42% |

Weighted nhận thêm sáu mẫu I và báo động thêm ba mẫu S; số R nhận đúng vẫn bằng 0. Vì thế, không dùng mức tăng F1 này làm bằng chứng tăng khả năng nhận diện R.

Train-prior là đối chứng ngưỡng đã tồn tại trong kết quả cũ, không phải một ngưỡng mới được chọn trong đợt này. Nó thể hiện sự đánh đổi giữa phát hiện R và báo động ở S. Bảng không xác lập một ngưỡng triển khai hay một phương pháp thắng: chỉ có bảy mẫu R, validation đã được sử dụng trong nghiên cứu/chọn checkpoint, và các quy tắc chia sẻ cùng dữ liệu.

Phát hiện này bổ sung cho [báo cáo test trước](../44_label_audit_20261110/NGHIEN_CUU_TIEP_VI.md): ở test AUG, hai true positive nhị phân của mô hình gốc cũng đều là I, trong khi 15/15 R bị bỏ sót.

## 4. Có năm dòng không tính được VME vì không có mẫu R

Năm dòng báo cáo thuộc hai nhóm mẫu AUG:

- Nhóm test trùng membership với train: **26 S, 2 I, 0 R**; một dòng metric.
- Nhóm validation trùng membership với train: **15 S, 2 I, 0 R**; bốn dòng cho các quy tắc khác nhau.

Ở các dòng này, n R bằng 0 nên **VME R/S = n.a.**, không phải 0%. F1 cao ở một nhóm có hai nhãn 1 nhưng cả hai là I không cung cấp bằng chứng về phát hiện R.

80 dòng xáo nhãn không được gán VME/ME theo AST thật. Chúng vẫn được giữ để đọc kết quả đối chứng. Tỷ lệ lỗi với nhãn đã xáo không thay thế sai khác với AST nguồn.

## 5. Giới hạn của việc thêm embedding tham chiếu trên graph hiện có

Toàn cohort có **1.167 mẫu, 1.045 membership khác nhau**. Có **64 nhóm membership lặp**, chứa 186 mẫu. Signature đang dùng được tạo từ tập protein hiện diện trong graph đã map; nó không phải khoảng cách di truyền hay chứng nhận hai genome giống nhau.

| Thuốc | Nhóm có nhãn nhị phân mâu thuẫn | Lỗi nhị phân tối thiểu trong toàn cohort | Nhóm S/I/R mâu thuẫn | Lỗi S/I/R tối thiểu trong toàn cohort |
| --- | ---: | ---: | ---: | ---: |
| AMP | 7 | 7 | 7 | 7 |
| AUG | 5 | 5 | 6 | 6 |
| AXO | 2 | 2 | 2 | 2 |
| CHL | 7 | 8 | 7 | 8 |
| FOX | 2 | 2 | 2 | 2 |

Đây là một giới hạn toán học của đầu vào: nếu một bộ dự đoán tất định nhận cùng đầu vào, nó phải đưa cùng dự đoán. Trong một nhóm có nhãn mâu thuẫn, số lỗi tối thiểu bằng số mẫu của nhóm trừ số mẫu ở lớp đông nhất. Với nhị phân, số đó là min(n S, n I+n R).

**Hệ quả cho đề xuất embedding:** nếu chỉ thêm vector của protein tham chiếu dùng chung vào chính các node graph hiện tại, hai mẫu có toàn bộ đầu vào giống nhau vẫn không được phân biệt chỉ nhờ vector tham chiếu đó. Điều này không phủ nhận việc embedding có thể mang thông tin có ích giữa các graph khác nhau.

Kết luận trên không tự áp dụng cho trình tự riêng từng isolate, cho những gene ngoài graph hoặc các đầu vào khác. Chưa có thí nghiệm ESM-2/DNABERT mới để đo các trường hợp đó. Các cận lỗi ở bảng tính trên toàn cohort, không phải điểm test của một mô hình; cũng không giải thích toàn bộ lỗi GCN đang có.

Khác membership chưa đồng nghĩa độc lập về dòng di truyền. Nghiên cứu gần đây cũng cho thấy cấu trúc quần thể và cách lấy mẫu có thể làm sai lệch đánh giá AMR, nên kết quả trong cùng cohort cần được diễn giải theo đúng phạm vi. [Nghiên cứu gốc trên PLOS Biology](https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.3003539).

## 6. Phần MIC vẫn cần quy ước riêng

Các kết quả nhị phân đã có thể đối chiếu đầy đủ với AST nguồn. Nhánh hồi quy MIC vẫn có vấn đề khác: 28 dự đoán không dương ở AXO, thiếu dấu censoring và chưa xác minh phiên bản AST lịch sử. Không dùng việc hoàn thành bảng nhị phân để suy rằng bảng VME/ME của hồi quy cũng đã hoàn tất.

MIC thực nghiệm phụ thuộc phương pháp đo và thường được diễn giải trên thang nồng độ chuẩn hóa. Quy tắc làm tròn của một phương pháp xét nghiệm không mặc nhiên là quy tắc xử lý đầu ra liên tục của một mô hình. Đây là suy luận về phạm vi áp dụng; không áp dụng phép làm tròn mới trong đợt này. Tham khảo [EUCAST MIC Determination](https://www.eucast.org/bacteria/methodology-and-instructions/mic-determination/) và [CDC Reference AST Data](https://www.cdc.gov/healthcare-associated-infections/php/lab-resources/reference-ast-data.html).

## 7. Tệp bàn giao và kiểm chứng

[Workbook cập nhật toàn bộ trường hợp](../../outputs/01a1c392-2156-7a30-b07d-b8cb6be15d59/Table2_VME_ME_all_cases_20261110.xlsx) giữ các bảng tham chiếu, bổ sung:

- VME/ME R/S cho toàn bộ 406 dòng dùng nhãn thật ở `Saved_metrics`.
- n S/I/R và số ca theo từng kết luận AST ở cột AD:AO của sheet đó.
- Dấu `n.a.` cho năm dòng không có R và trạng thái đối chứng cho 80 dòng xáo nhãn.
- Bảng AUG validation tách I khỏi R trong sheet `Salmonella`.
- Bảng giới hạn phân biệt membership trong sheet `Label_audit`.

[ALL_CASES_AUDIT.json](ALL_CASES_AUDIT.json) lưu kết quả và SHA256 nguồn; [audit_all_cases.py](audit_all_cases.py) đối chiếu từ các file dự đoán cũ, không chạy mô hình. Các phép kiểm tra bắt buộc gồm số mẫu, accession duy nhất trong từng trường hợp, nhãn nguồn, threshold/predicted label đã lưu và sự khớp của toàn bộ TP/FP/FN/TN.

[Kiểm tra bản xuất](WORKBOOK_CHECKS.json) xác nhận số đếm và các tỷ lệ trong file Excel khớp JSON, không có lỗi công thức và bản workbook nguồn không thay đổi. Các view đã bổ sung được render và kiểm tra trực quan.

Báo cáo định kỳ từ đây cần mô tả riêng hiệu năng trên R và I khi đích gốc gộp I/R. Các thay đổi biểu diễn chưa chạy vẫn để trạng thái chưa có kết quả. Việc hoàn tất đối chiếu này cung cấp bảng đánh giá đúng nghĩa nhãn để đọc các thí nghiệm sau, chưa phải bằng chứng về lợi ích của embedding mới.
