# Lời thuyết trình cập nhật nghiên cứu GCN

Script tiếng Việt cho 15 slide tiếng Anh. Ngày 8 tháng 11 năm 2026.

Các kết quả mô hình mới thuộc validation. Nội dung từng phần khớp với số slide trong bản trình chiếu tiếng Anh.

## Slide 1 Cập nhật nghiên cứu GCN

Trên slide: GCN research update

Dạ thầy, hôm nay em xin trình bày những phần em đã làm thêm sau báo cáo trước. Em tập trung kiểm tra lại đầu vào của mô hình, thử cách xử lý mất cân bằng nhãn và bổ sung thông tin để mô hình phân biệt được từng protein.

Em cũng đưa một mẫu Salmonella cụ thể lên slide để giải thích dữ liệu đi vào mô hình như thế nào và chiều dài protein lấy từ đâu. Các kết quả GCN mới trong báo cáo này đều trên validation, tức là tập dùng để theo dõi và chọn mô hình. Em chưa chấm bản thêm ID trên tập test.

## Slide 2 Các thử nghiệm bổ sung

Trên slide: Additional experiments

Các phần làm thêm được tóm tắt trong bảng này. Đầu tiên, em khôi phục thêm trình tự truy vấn để kiểm tra độ phủ của dữ liệu. Sau đó, em so sánh loss có trọng số với cách thay đổi ngưỡng dự đoán, vì cả hai đều có thể ảnh hưởng đến việc phát hiện mẫu kháng.

Thay đổi chính ở đầu vào là thêm embedding ID protein, tức một vector giúp mô hình nhận biết từng protein. Cuối cùng, em chạy thêm Logistic Regression, em gọi tắt là LR. Mô hình này chỉ dùng thông tin protein có mặt hay không, nên là một đối chứng để xem GCN đem lại thêm được bao nhiêu.

## Slide 3 Khôi phục query và bổ sung chú giải AMR

Trên slide: Query recovery and AMR annotation

Ở phần dữ liệu, em khôi phục thêm trình tự truy vấn cho 304 gene. Vì một gene có thể có hơn một trình tự đại diện nên tổng cộng có 314 cặp gene và trình tự. Danh sách ánh xạ ứng viên nhờ đó có thêm 46 gene và 40 protein STRING. Tuy nhiên, em chưa đưa phần này vào graph GCN chính, nên tập protein tham chiếu của graph vẫn giữ 810 protein.

Em cũng tìm được 9 cụm gene khớp với 8 họ AMR, là các họ có chú giải liên quan đến kháng kháng sinh. Khi thử thêm thông tin hiện diện của các họ này vào LR, F1 và recall chưa thay đổi trên cả năm kháng sinh. Phần này được kiểm tra bằng cách chia fold trong train, nên em trình bày riêng với các kết quả validation ở phía sau.

## Slide 4 Loss có trọng số và ngưỡng quyết định

Trên slide: Class weighting and decision thresholds

Ở slide này, em kiểm tra hai cách xử lý khi số mẫu kháng ít hơn số mẫu không kháng. Cách thứ nhất là tăng trọng số cho mẫu kháng trong lúc huấn luyện. Cách thứ hai là giữ loss cũ, nhưng đổi ngưỡng phân loại từ 0,5 sang tỷ lệ mẫu kháng trong train. Ngưỡng này tính từ train, không dò ngưỡng tốt nhất trên validation.

Với AMP seed 42, loss có trọng số cho F1 khoảng 0,79. Nhưng ở seed 7, cách đổi ngưỡng đạt khoảng 0,71, cao hơn mức 0,65 của loss có trọng số. AUG seed 42 cũng cải thiện so với cách dùng ngưỡng 0,5 ban đầu. Như vậy, em thấy cần xem cả loss lẫn ngưỡng, và chưa thể kết luận loss có trọng số luôn tốt hơn. Seed 7 là một lượt đã có sẵn để kiểm tra thêm, chưa đại diện cho nhiều lần chạy độc lập.

## Slide 5 Feature mới cho node

Trên slide: Updated node features

Trong mô hình, mỗi node đại diện cho một protein đã ánh xạ vào STRING. Em vẫn giữ ba feature ban đầu: số liên kết của node trong graph của mẫu, điểm STRING trung bình của các cạnh kề và chiều dài protein tham chiếu.

Phần em bổ sung là vector ID protein 16 chiều. Có thể hiểu là mỗi protein có một mã để tra ra một vector, và mô hình học vector đó trong quá trình huấn luyện. Cùng một protein dùng chung vector giữa các mẫu. Từ vựng chỉ lấy từ train, gồm 806 protein và một mã dành cho protein chưa biết. Như vậy, đầu vào tăng từ 3 lên 19 chiều. Vector này được học theo ID, chưa chứa thông tin rút ra trực tiếp từ trình tự protein.

## Slide 6 Nguồn chiều dài protein

Trên slide: Source of protein length

Về câu hỏi chiều dài protein lấy ở đâu, em đã kiểm tra lại code. Em lấy cột protein_size trong tệp protein info của STRING v12.0, thuộc chủng tham chiếu Salmonella Typhimurium LT2. Đơn vị ở đây là số axit amin. Sau khi ánh xạ gene sang STRING protein ID, em tra chiều dài tương ứng trong bảng này.

Ví dụ, protein yaaH có chiều dài tham chiếu 188 axit amin, ileS là 944 và rihC là 306. Các protein này đều có trong graph của mẫu em sẽ trình bày tiếp theo. Điểm cần làm rõ là cùng một STRING ID đang dùng cùng chiều dài giữa các mẫu. Vì vậy, mô hình hiện tại chưa phản ánh thay đổi chiều dài riêng của từng allele trong từng chủng.

## Slide 7 Mẫu Salmonella PNUSAS057436

Trên slide: Example isolate PNUSAS057436

Để thầy dễ đối chiếu, em chọn một mẫu thực tế trong cohort là PNUSAS057436. Mẫu có mã assembly GCA_003737005.1 và BioSample SAMN10320078 trên NCBI. Theo bảng nguồn của bài báo, mẫu thuộc serotype Typhimurium, năm 2018. Trong cách chia dữ liệu hiện tại, mẫu này thuộc tập train AMP.

FASTA genome của mẫu có 76 contig, tổng chiều dài khoảng 4,8 triệu cặp base. Contig có thể hiểu là một đoạn trình tự trong bản lắp ráp genome. FASTA protein có 4.647 bản ghi. Em gửi kèm cả genome, protein và chú giải GFF để thầy có thể mở kiểm tra. LT2 ở slide trước là chủng tham chiếu của STRING, còn PNUSAS057436 là mẫu cụ thể trong dữ liệu nghiên cứu.

## Slide 8 Từ mẫu Salmonella đến graph và feature node

Trên slide: How this isolate becomes a graph

Trong cách xây dựng hiện tại, em bắt đầu từ ma trận hiện diện gene do bài báo cung cấp. Với mẫu PNUSAS057436, có 2.240 cột gene accessory hiện diện. Em dùng bảng ánh xạ đã có để xác định các protein tương ứng trong STRING. Sau bước này, graph của mẫu gồm 741 node protein và 17.260 cạnh. Vì có bước chọn theo ánh xạ nên graph chỉ chứa một phần số protein của mẫu.

Bảng bên dưới cho thấy feature thực tế của ba node. Lấy yaaH làm ví dụ: số 21 là số node mà nó liên kết trong graph của mẫu, khoảng 249,48 là điểm STRING trung bình của các cạnh kề, còn 188 là chiều dài protein tham chiếu. Ba số đó tạo thành đầu vào ban đầu của node. Khi huấn luyện, em chuẩn hóa chúng bằng thống kê của train, rồi bổ sung vector ID 16 chiều như đã trình bày.

## Slide 9 Kiến trúc GCN bổ sung ID protein

Trên slide: GCN architecture with protein identity

Về kiến trúc, em giữ hai lớp GCN, mỗi lớp tạo biểu diễn 128 chiều cho node và dùng ReLU. Có thể hiểu là qua mỗi lớp, node cập nhật biểu diễn của mình từ thông tin của các node kề. Sau đó, mô hình lấy trung bình các node để tạo một vector đại diện cho cả mẫu, rồi đưa qua các lớp tuyến tính để dự đoán nhãn kháng thuốc.

Em giữ dropout 0,3. Nhánh đưa thông tin ID vào lớp GCN đầu tiên được khởi tạo với trọng số bằng 0, nên đầu ra ban đầu khớp bản gốc trên batch đã kiểm tra. Tuy nhiên, tổng số tham số tăng từ 25.345 lên 40.305. Em lưu ý điểm này vì cần thêm đối chứng để tách ảnh hưởng của thông tin ID khỏi ảnh hưởng của việc tăng số tham số.

## Slide 10 Thiết kế đối chứng trên AMP

Trên slide: Controlled comparison on AMP

Để so sánh, em giữ nguyên graph và cách chia dữ liệu của GCN: 816 mẫu train, 117 mẫu validation và 234 mẫu test được giữ riêng cho các thử nghiệm mới. Lượt GCN thêm ID dùng seed 42, Adam với learning rate 0,001, batch 32 và chạy 200 epoch. Em chọn checkpoint có BCE validation thấp nhất, rơi vào epoch 66.

Với LR, mỗi mẫu là một vector cho biết protein nào có mặt. Em dùng L2 với C bằng 1 và không tăng trọng số lớp kháng. Em báo cáo ở ngưỡng 0,5, đồng thời có thêm đối chứng ở ngưỡng bằng 139 chia 816, là tỷ lệ mẫu kháng trong train. Cách làm này giúp đặt GCN cạnh một mô hình đơn giản dùng cùng thông tin hiện diện protein.

## Slide 11 Kết quả trên validation AMP

Trên slide: AMP validation results

Trên 117 mẫu validation, có 20 mẫu kháng. Ở cùng ngưỡng 0,5, GCN ba feature đạt F1 khoảng 0,552. Sau khi thêm ID protein, F1 tăng lên khoảng 0,923, recall tăng từ 0,4 lên 0,9 và precision đạt khoảng 0,947. Nói dễ hiểu, mô hình phát hiện được nhiều mẫu kháng hơn, trong khi vẫn giữ ít trường hợp báo nhầm.

Đây là mức cải thiện rõ so với GCN cũ trên cùng split. Tuy nhiên, LR cũng đạt F1 khoảng 0,895, khá gần với GCN thêm ID. Vì vậy, em xem đây là kết quả có triển vọng của đầu vào mới. Em chưa coi mức F1 này là kết quả cuối cùng hoặc bằng chứng GCN vượt trội trên dữ liệu khác.

## Slide 12 F1 và AP trên validation AMP

Trên slide: F1 and AP on AMP validation

Em đặt AP cạnh F1 để xem kết quả dưới hai góc độ. F1 phản ánh việc phân loại tại ngưỡng 0,5 đang dùng. Còn AP đánh giá khả năng xếp mẫu kháng lên phía có điểm dự đoán cao, khi xét qua nhiều ngưỡng.

So với GCN cũ, bản thêm ID cải thiện cả hai chỉ số. Nhưng khi so với LR, GCN thêm ID có F1 cao hơn một chút, còn AP lại thấp hơn một chút. Vì vậy, thứ tự giữa hai mô hình còn phụ thuộc vào tiêu chí đánh giá. Kết quả hiện tại chưa cho phép em xác định phần cải thiện nào đến từ cách truyền thông tin trên graph.

## Slide 13 Phát hiện đúng và bỏ sót mẫu kháng

Trên slide: Detected and missed resistant isolates

Để dễ hình dung hơn, em chuyển các chỉ số thành số lượng mẫu. Trong 20 mẫu kháng của validation, GCN cũ phát hiện đúng 8 mẫu và bỏ sót 12. Bản thêm ID phát hiện đúng 18 mẫu, còn LR phát hiện đúng 17 mẫu.

Trên 97 mẫu không kháng còn lại, cả ba mô hình đều báo nhầm một mẫu thành kháng. Như vậy, ở ngưỡng này, khác biệt chính của bản thêm ID là giảm số mẫu kháng bị bỏ sót. Khi so với LR, chênh lệch chỉ là một mẫu phát hiện đúng, nên em vẫn cần kiểm tra thêm để biết khác biệt này có ổn định hay không.

## Slide 14 Giới hạn hiện tại

Trên slide: Current limitations

Kết quả hiện tại còn một số giới hạn. Bản thêm ID mới chạy trên AMP với một seed, và tập validation chỉ có 117 mẫu, đã được dùng qua nhiều thử nghiệm. Mô hình mới cũng có nhiều tham số hơn bản cũ, nên em chưa tách riêng được ảnh hưởng của thông tin ID và dung lượng mô hình.

Ngoài ra, có 17 mẫu validation trùng tập protein trong graph với mẫu ở train. Validation cũng chưa có protein ID ngoài từ vựng train. Vì vậy, lượt này chưa kiểm tra được khả năng xử lý protein mới. Để đánh giá khả năng tổng quát hóa, em cần thêm cách chia theo nhóm và dữ liệu ngoài khi có điều kiện phù hợp.

## Slide 15 Kết luận và hướng nghiên cứu tiếp theo

Trên slide: Conclusions and next experiments

Qua phần làm thêm, kết quả rõ nhất là bổ sung ID protein giúp GCN cải thiện so với đầu vào ba feature trên validation AMP. Em cũng đã làm rõ nguồn chiều dài protein và đưa một mẫu cụ thể vào báo cáo để đối chiếu cách tạo graph và feature.

Bước tiếp theo, em sẽ ưu tiên mô hình có số tham số tương đương và một mô hình tắt truyền thông tin qua cạnh. Sau đó, em cần chạy thêm seed và kiểm tra cách chia dữ liệu theo nhóm. LR vẫn là đối chứng quan trọng vì đang cho kết quả khá gần GCN. Khi chốt được cấu hình, em mới đánh giá bản thêm ID trên test. Hiện tại, em xin giữ kết luận trong phạm vi validation đã trình bày.
