# Nghiên cứu tiếp: đọc theo S/I/R, cận lỗi theo từng split, và bảng VME/ME đầu tiên cho nhánh MIC

Ngày **15/11/2026**, giờ Việt Nam. Tiếp nối [đối chiếu toàn bộ trường hợp metric với S/I/R](../45_all_cases_sir_20261110/NGHIEN_CUU_TIEP_VI.md).

Báo cáo 45 kết thúc bằng ba điều. Một, từ đó về sau mọi báo cáo phải mô tả riêng hiệu năng trên R và trên I, vì đích huấn luyện gộp I với R. Hai, các thay đổi biểu diễn chưa chạy thì giữ trạng thái chưa có kết quả. Ba, ở mục 6, nhánh hồi quy MIC vẫn cần một quy ước riêng trước khi có bảng VME/ME.

Đợt này làm cả ba. Thay đổi biểu diễn mà báo cáo 45 để ngỏ chính là [thí nghiệm toán tử readout](../../results/gr1_gcn/readout_20261114/PLAN.md), chốt kế hoạch ngày 14/11/2026 và chạy xong 30 lượt 200 epoch ngày 15/11/2026, nên mục 3 nay có số thật.

Kết quả mới có ý nghĩa nhất: cận lỗi do trùng membership mà báo cáo 45 công bố là **hiện tượng phía train**. Trên validation nó bằng **0 ở cả năm thuốc**, trên test bằng 0 ở bốn thuốc và bằng 1 ở CHL. Kể cả khi tính thêm các mẫu trùng membership với train nhưng nhãn mâu thuẫn, số lỗi bị ép nhiều nhất là 4 trên 117 mẫu validation và 4 trên 234 mẫu test. Vì vậy trùng membership **không giải thích được** mức yếu của kết quả validation và test.

Kết quả thứ hai: đọc nhánh hồi quy MIC qua đúng bộ breakpoint mà báo cáo 44 đã xác minh cho ra bảng VME/ME đầu tiên của nhánh này. VME R→S của hồi quy là **0,045 đến 0,375**, so với **0,775 đến 1,000** của nhánh phân loại trên cùng 234 mẫu test. Nhưng phần lớn khoảng cách đó đến từ việc ca R bị đẩy vào vùng I chứ không phải được gọi đúng là R; chỉ AXO gọi đúng 12 trong 14 ca R.

Không huấn luyện mô hình, không dò ngưỡng, không tạo embedding mới trong đợt này.

## 1. Nhãn S/I/R dựng lại độc lập, khớp báo cáo 44

Dựng lại từ cột `<thuốc> Concl` của bảng AST nguồn, nối accession bằng `SAMN2GCA.txt`, bằng một script riêng không dùng lại code của báo cáo 44.

| Thuốc | n S | n I | n R | Khớp báo cáo 44 | Sai khác nhãn nhị phân |
| --- | ---: | ---: | ---: | :---: | ---: |
| AMP | 968 | 0 | 199 | có | 0 |
| AUG | 1.028 | 68 | 71 | có | 0 |
| AXO | 1.096 | 0 | 71 | có | 0 |
| CHL | 1.041 | 11 | 115 | có | 0 |
| FOX | 1.096 | 8 | 63 | có | 0 |

Quy tắc nhãn 1 bằng I hoặc R đúng với **0 sai khác trên 5.835 nhãn**, xác nhận lại kết luận của báo cáo 44 bằng một đường tính độc lập.

Thành phần từng split, cần cho mọi phép đọc về sau:

| Thuốc | train S/I/R | validation S/I/R | test S/I/R |
| --- | --- | --- | --- |
| AMP | 677 / 0 / 139 | 97 / 0 / 20 | 194 / 0 / 40 |
| AUG | 719 / 48 / 49 | 103 / 7 / 7 | 206 / 13 / 15 |
| AXO | 766 / 0 / 50 | 110 / 0 / 7 | 220 / 0 / 14 |
| CHL | 728 / 5 / 83 | 104 / 3 / 10 | 209 / 3 / 22 |
| FOX | 766 / 6 / 44 | 110 / 0 / 7 | 220 / 2 / 12 |

Bảng này cho một hệ quả dùng được ngay: **AMP và AXO không có mẫu I nào trong toàn cohort**, và validation của FOX cũng không có mẫu I. Ở ba trường hợp đó, nhãn 1 đúng bằng R, nên một mức tăng F1 là mức tăng trên R theo định nghĩa, không cần tách. Chỉ AUG và CHL mới cần tách, và AUG là nơi báo cáo 45 đã tìm ra vấn đề.

## 2. Cận lỗi do trùng membership: con số của báo cáo 45 nằm ở phía train

Toàn cohort có 1.167 mẫu, **1.045 membership khác nhau**, **64 nhóm trùng** chứa **186 mẫu**. Các số này và các cận lỗi toàn cohort tái lập đúng bảng ở mục 5 của báo cáo 45 cho cả năm thuốc.

Phần mở rộng là tính cùng đại lượng đó **trong từng split**, điều báo cáo 45 chưa làm.

| Thuốc | Cận lỗi nhị phân toàn cohort | train | validation | test | Trùng membership với train (val / test) | Lỗi bị ép nếu khớp train (val / test) |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| AMP | 7 | 4 | **0** | **0** | 17 / 28 | 2 / 4 |
| AUG | 5 | 2 | **0** | **0** | 17 / 28 | 1 / 3 |
| AXO | 2 | 1 | **0** | **0** | 22 / 37 | 0 / 3 |
| CHL | 8 | 4 | **0** | **1** | 29 / 29 | 4 / 2 |
| FOX | 2 | 1 | **0** | **0** | 22 / 35 | 1 / 2 |

Cần phân biệt hai đại lượng khác nhau, vì chúng dễ bị đọc lẫn:

1. **Cận lỗi trong một split.** Hai mẫu cùng split, cùng membership, khác nhãn thì một bộ dự đoán tất định buộc phải sai ở một trong hai. Trên validation con số này bằng 0 ở cả năm thuốc.
2. **Trùng membership với train.** Một mẫu validation hoặc test có thể có cùng membership với một mẫu train. Điều này làm kết quả **lạc quan** chứ không ép lỗi, và nó đã được ghi trong kết quả cũ với 28 đến 37 mẫu test. Cột áp chót tái lập đúng các con số đó. Cột cuối là phần mâu thuẫn nhãn của chính nhóm này, tức số lỗi bị ép nếu mô hình khớp hoàn toàn tập train.

Cả hai cột cuối đều nhỏ: nhiều nhất 4 lỗi trên 117 mẫu validation và 4 trên 234 mẫu test. So với 31 ca R bị bỏ sót ở test AMP hay 15 trên 15 ở test AUG, trùng membership không giải thích được mức yếu của mô hình. Đây là phần làm rõ của mục 5 báo cáo 45: các số 7, 5, 2, 8, 2 là cận lỗi **toàn cohort**, và nếu đọc chúng như giới hạn của một split thì sẽ đánh giá quá nhẹ phần lỗi thuộc về mô hình.

Kết luận của báo cáo 45 về embedding vẫn giữ nguyên hiệu lực: thêm một vector protein tham chiếu dùng chung vào chính các node hiện có thì hai mẫu có đầu vào y hệt vẫn không được phân biệt. Thí nghiệm readout đang chạy cũng nằm trong giới hạn này, vì trọng số node của nó là một hàm của tập protein hiện diện; nó chỉ đổi cách tổng hợp, không thêm thông tin phân biệt hai mẫu trùng membership.

## 3. Thí nghiệm readout, đọc theo S/I/R

Thí nghiệm giữ nguyên backbone, split 816/117/234, Adam, 200 epoch và seed 42; chỉ
đổi toán tử readout. Cơ sở là một lỗi đã đo được: hai genome chỉ khác nhau trung
bình 27,9 node trong khoảng 744, nên phép trung bình đều co thành phần phân biệt lại
hệ số 0,0376, và 36 đến 41 trong 64 đơn vị ẩn của head chết với toàn bộ 1.167 graph.
Trần xác suất của head trên toàn cohort là 0,073 ở AXO, 0,152 ở FOX và 0,434 ở CHL,
đều dưới 0,5. Dẫn giải ở [PLAN.md](../../results/gr1_gcn/readout_20261114/PLAN.md)
mục 2; kết quả đầy đủ ở
[SUMMARY_VI.md](../../results/gr1_gcn/readout_20261114/SUMMARY_VI.md).

Thang 6 cấu hình, 30 lượt 200 epoch, đã chạy xong ngày 15/11/2026. Cấu hình được
validation chọn theo quy tắc chốt trước là **chuẩn hóa vector readout**. Dưới đây là
phép đọc mà báo cáo 45 yêu cầu, trên validation tại ngưỡng 0,5.

| Thuốc | Thành phần S/I/R | Cấu hình | R→1 | I→1 | S→1 | F1 trên I/R | VME R/S | AP |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 97 / 0 / 20 | Gốc | 8 | 0 | 1 | 0,5517 | 0,600 | 0,7392 |
| AMP | 97 / 0 / 20 | Chuẩn hóa | **18** | 0 | 1 | 0,9231 | 0,100 | 0,9143 |
| AUG | 103 / 7 / 7 | Gốc | **0** | 1 | 0 | 0,1333 | 1,000 | 0,7679 |
| AUG | 103 / 7 / 7 | Chuẩn hóa | **3** | 6 | 2 | 0,7200 | 0,571 | 0,8024 |
| AXO | 110 / 0 / 7 | Gốc | **0** | 0 | 0 | 0,0000 | 1,000 | 0,0466 |
| AXO | 110 / 0 / 7 | Chuẩn hóa | **2** | 0 | 2 | 0,3636 | 0,714 | 0,3656 |
| CHL | 104 / 3 / 10 | Gốc | **0** | 0 | 0 | 0,0000 | 1,000 | 0,4504 |
| CHL | 104 / 3 / 10 | Chuẩn hóa | **8** | 1 | 3 | 0,7200 | 0,200 | 0,7178 |
| FOX | 110 / 0 / 7 | Gốc | **0** | 0 | 0 | 0,0000 | 1,000 | 0,1767 |
| FOX | 110 / 0 / 7 | Chuẩn hóa | **6** | 0 | 2 | 0,8000 | 0,143 | 0,7102 |

Gộp năm thuốc, số ca **R nhận đúng đi từ 8 trên 51 lên 37 trên 51**, và VME R/S trung
bình từ 0,914 xuống 0,346.

**Đây là điểm khác bản chất so với đợt cân trọng số lớp ngày 07/11.** Báo cáo 45 đã
chỉ ra rằng ở AUG, weighted làm F1 tăng 0,1333 lên 0,5833 nhưng R nhận đúng vẫn bằng
**0**, toàn bộ phần tăng đến từ nhóm I. Lần này R nhận đúng tăng ở **cả năm thuốc**,
nên theo đúng quy tắc của báo cáo 45, lần này mới được nói là nhận diện R tốt hơn.

Hai điều phải nói kèm, cả hai đã đo trong cùng thí nghiệm:

1. **Mức tăng không đến từ graph.** Hai rung đối chứng thay adjacency bằng ma trận
   đơn vị, tức bỏ toàn bộ 19.461 cạnh. Average precision trung bình chỉ giảm 0,013,
   và bản bỏ cạnh chạy nhanh gấp đôi. Giữ cạnh chỉ tốt hơn ở 3 trong 5 thuốc.
2. **Vẫn chưa vượt mốc trung thực.** Hồi quy logistic trên vector hiện diện protein
   đạt F1 trung bình 0,7767 và AP 0,7587, so với 0,7053 và 0,7021 của cấu hình đã
   sửa. Cấu hình đã sửa chỉ cao hơn mốc ở AMP và CHL.

Mốc đó, tính lại cho cả năm thuốc trên validation tại ngưỡng 0,5:

| Thuốc | n R ở validation | F1 | Recall | Precision | Average precision | AUROC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | 20 | 0,8947 | 0,8500 | 0,9444 | 0,8982 | 0,9335 |
| AUG | 14 (7 I + 7 R) | 0,8889 | 0,8571 | 0,9231 | 0,8734 | 0,9362 |
| AXO | 7 | 0,6000 | 0,4286 | 1,0000 | 0,5295 | 0,6766 |
| CHL | 13 (3 I + 10 R) | 0,6667 | 0,6154 | 0,7273 | 0,6625 | 0,8669 |
| FOX | 7 | 0,8333 | 0,7143 | 1,0000 | 0,8301 | 0,8571 |

Số AMP tái lập đúng kết quả LR presence ngày 08/11 (F1 0,8947, AP 0,8982, AUROC
0,9335), nên pipeline của đợt này khớp với kết quả cũ.

Trên tập test, đánh giá đúng một lượt cho cấu hình đã chọn, F1 trung bình đi từ
0,0942 lên 0,6767 và VME trung bình từ 0,941 xuống 0,338. Bảng test theo từng thuốc ở
SUMMARY_VI.md mục 4; phần tách S/I/R của test thuộc đợt báo cáo sau, vì mục 2 ở trên
cho thấy cận lỗi của test chỉ là 0 hoặc 1 nên không có rào cản nào ở phía dữ liệu.

## 4. Bảng VME/ME đầu tiên cho nhánh hồi quy MIC

Báo cáo 44 đã xác minh rằng tiêu chí CDC/NARMS, trang ngày 27/02/2025, tái lập đúng toàn bộ kết luận S/I/R của bảng nguồn từ giá trị MIC dạng số. Đợt này tái lập lại phép kiểm đó rồi áp **cùng một quy tắc** lên MIC dự đoán.

Tiêu chí dùng: S khi MIC nhỏ hơn hoặc bằng ngưỡng dưới, R khi lớn hơn hoặc bằng ngưỡng trên, I ở giữa. AMP, AUG, CHL, FOX dùng 8 và 32; AXO dùng 1 và 4. Kiểm lại trên 1.167 mẫu mỗi thuốc: **0 sai khác** so với kết luận nguồn.

Hai quy ước được báo song song, và **không quy ước nào được chọn làm chuẩn**:

- **Liên tục**: so trực tiếp đầu ra liên tục với tiêu chí.
- **Làm tròn bậc pha loãng**: đưa đầu ra về bậc 2^k gần nhất trước khi so, vì đó là thang mà một MIC đo được báo cáo.

Một dự đoán không hữu hạn hoặc không dương **giữ nguyên trong hạng mục riêng** và không bao giờ được đọc là S.

| Thuốc | Quy ước | n R | R→R | R→I | R→S | S→R | Ngoài miền | VME R→S | ME S→R | VME nhánh phân loại |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AMP | liên tục | 40 | 0 | 26 | 14 | 2 | 0 | 0,350 | 0,010 | 0,775 |
| AMP | làm tròn | 40 | 11 | 14 | 15 | 3 | 0 | 0,375 | 0,015 | 0,775 |
| AUG | liên tục | 15 | 0 | 11 | 4 | 0 | 0 | 0,267 | 0,000 | 1,000 |
| AUG | làm tròn | 15 | 0 | 10 | 5 | 0 | 0 | 0,333 | 0,000 | 1,000 |
| AXO | liên tục | 14 | 12 | 1 | 1 | 11 | 28 | 0,071 | 0,050 | 1,000 |
| AXO | làm tròn | 14 | 12 | 0 | 2 | 12 | 28 | 0,143 | 0,055 | 1,000 |
| CHL | liên tục | 22 | 0 | 21 | 1 | 0 | 0 | 0,045 | 0,000 | 1,000 |
| CHL | làm tròn | 22 | 1 | 17 | 4 | 1 | 0 | 0,182 | 0,005 | 1,000 |
| FOX | liên tục | 12 | 0 | 9 | 3 | 0 | 0 | 0,250 | 0,000 | 1,000 |
| FOX | làm tròn | 12 | 0 | 9 | 3 | 0 | 0 | 0,250 | 0,000 | 1,000 |

Ba điều đọc được, và một điều **không** được đọc.

**Một.** VME R→S của nhánh hồi quy thấp hơn nhánh phân loại ở cả năm thuốc, ở mọi quy ước. Lý do có tính cơ học và đã được định vị: nhánh phân loại bị chặn trên bởi bias cuối nên với bốn thuốc nó không thể gọi R, trong khi nhánh hồi quy tối ưu MSE trên thang MIC và không có cái chặn đó.

**Hai.** Phần lớn khoảng cách đó **không** phải nhận diện R. Ở AMP quy ước liên tục, 26 trong 40 ca R rơi vào vùng I và 0 ca được gọi là R. Ở AUG, CHL và FOX quy ước liên tục, số ca R được gọi đúng là R lần lượt là 0, 0 và 0. Theo định nghĩa của FDA thì gọi một ca R là I không phải very major error, nhưng nó vẫn là một kết luận sai. Cột R→R mới là cột đo nhận diện R, và nó gần như bằng 0 trừ AXO.

**Ba.** Chỉ **AXO** cho một mức nhận diện R thật: 12 trong 14 ca, so với 0 của nhánh phân loại. Nhưng đúng AXO là thuốc có **28 dự đoán ngoài miền** trên 234 mẫu, giá trị nhỏ nhất là −1,1712, và có 11 đến 12 ca S bị gọi thành R, tức ME khoảng 5%. Không được trình bày AXO như một kết quả sạch.

**Điều không được đọc.** Quy ước không phải chuyện hình thức. Ở CHL quy ước liên tục, 89 trong 209 ca S bị đẩy vào vùng I nên mức khớp ba mức chỉ còn 0,521; làm tròn bậc pha loãng đưa nó lên 0,829 nhưng đồng thời đẩy VME từ 0,045 lên 0,182. Vì hai quy ước đổi kết luận theo hai chiều ngược nhau, không được chọn một quy ước sau khi đã xem bảng này. Cả hai được giữ lại, đúng cảnh báo ở mục 6 của báo cáo 45 rằng quy tắc làm tròn của một phương pháp xét nghiệm không mặc nhiên là quy tắc xử lý đầu ra liên tục của một mô hình.

## 5. Giới hạn

- Bảng ở mục 4 là **đọc lại** các dự đoán test đã công bố dưới một quy ước nhãn chốt trước, không phải một lượt huấn luyện mới và không chọn mô hình nào theo các số này.
- Phiên bản breakpoint lịch sử vẫn chưa xác định được. Việc khớp với một bảng công khai hiện hành không chứng minh tác giả đã dùng đúng phiên bản đó, như báo cáo 44 đã ghi. Dấu censoring của phép đo gốc cũng chưa khôi phục được.
- 28 dự đoán ngoài miền ở AXO vẫn là một lỗi chưa xử lý của nhánh hồi quy, không phải một hạng mục kết quả.
- Cận lỗi ở mục 2 tính trên membership của graph **đã map**, gồm 810 protein. Nó không phải khoảng cách di truyền, và khác membership không đồng nghĩa độc lập về dòng.
- Toàn bộ số ở đây thuộc một cohort gần như một dòng và một split duy nhất. Không có kết luận nào về dòng vi khuẩn mới hay serovar mới.
- Mục 3 đọc trên validation, chính split đã được dùng để chọn checkpoint, nên các con số ở đó không phải tuyên bố ngoài mẫu. Phần test chỉ được chạy một lượt và chưa tách S/I/R.

## 6. Tệp bàn giao và cách kiểm chứng

| Tệp | Nội dung |
| --- | --- |
| [audit_sir_readout.py](audit_sir_readout.py) | Dựng lại nhãn S/I/R, kiểm với báo cáo 44, tính cận lỗi theo split, đọc thang readout theo S/I/R |
| [audit_mic_sir.py](audit_mic_sir.py) | Kiểm quy tắc breakpoint rồi áp lên MIC dự đoán theo hai quy ước |
| [SIR_READOUT_AUDIT.json](SIR_READOUT_AUDIT.json) | Kết quả kiểm nhãn, cận lỗi và SHA256 nguồn |
| [MIC_SIR_AUDIT.json](MIC_SIR_AUDIT.json) | Tiêu chí, kết quả kiểm quy tắc và toàn bộ ô của bảng mục 4 |
| [error_floor_by_split.csv](error_floor_by_split.csv) | Cận lỗi và số trùng membership theo từng split |
| [split_composition.csv](split_composition.csv) | Thành phần S/I/R của train, validation và test |
| [mic_breakpoint_sir.csv](mic_breakpoint_sir.csv) | Bảng mục 4 dạng máy đọc |
| [sir_readout_cases.csv](sir_readout_cases.csv) | Các ô S/I/R của toàn bộ 30 lượt thang readout, trên train và validation, hai quy tắc ngưỡng |

Hai script đều dừng với lỗi nếu nhãn dựng lại không khớp báo cáo 44, nếu quy tắc breakpoint không tái lập được kết luận nguồn, hoặc nếu MIC đã lưu trong file dự đoán test không tái lập được kết luận nguồn. Chúng không huấn luyện mô hình.

Báo cáo tiếp theo cần điền mục 3 bằng số của lượt 200 epoch, kèm phép loại trừ bỏ cạnh, một seed thứ hai cho cấu hình thắng, và chỉ một lượt đánh giá test duy nhất cho cấu hình đã chọn bằng validation.
