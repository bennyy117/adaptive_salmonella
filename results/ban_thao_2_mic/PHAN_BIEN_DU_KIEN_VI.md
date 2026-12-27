# Mười ba câu phản biện dự kiến, và bài đang trả lời được tới đâu

Viết 13:22 ngày 14/12/2026. Mỗi câu kèm chỗ trong bản thảo đã trả lời, và mức vững của câu trả lời.

## 1. "Có phải chỉ vì mô hình nền yếu không?"

**Đã thử bốn hướng, cả bốn đều không cho mô hình mạnh hơn đều trên các thuốc.** Làm giàu đặc trưng:
độ đồng thuận 0,9428 xuống 0,9261. Bỏ tỉ lệ odds: xuống 0,7935. Tăng cường gradient trên chính hàm
hợp lý có kiểm duyệt: log hợp lý giữ lại chỉ tốt lên ở 4 trên 10 thuốc (và dưới nhãn khoảng CLSI làm
tăng bỏ sót sulfisoxazole lên 0,109 so với 0,014). Mạng đồ thị đồng xuất hiện họ gene (`HAI`): độ
đồng thuận giảm còn 0,9359 và bỏ sót tăng 0,035 → 0,054; mạng ẩn không đồ thị (`HAP`) trên 10 serovar
mới không an toàn hơn (69 so với 70). Mỗi lần đều có quy tắc đọc chốt **trước** buộc ghi đúng như vậy.
**Vững, và đã viết vào Giới hạn.**

## 2. "Sao không dùng conformal có trọng số, phép chuẩn cho dịch chuyển hiệp biến?"

**Đã dùng, và nó thắng cách của chính dự án.** Độ phủ 0,8644 lên 0,9158 so với 0,9014 của gộp chéo
dòng. Cộng cả hai thì tốt nhất: 0,9220 và 9 trên 10 thuốc. **Vững.**

## 3. "Sao không dùng Mondrian theo nhãn, phép chữa cho lớp thiểu số?"

**Đã dùng, và nó không chuyển (đã chạy lại trên đủ 6 thuốc theo nhãn khoảng CLSI, đợt HAS).** Tỉ lệ
bỏ sót y hệt nền trên cả sáu thuốc, không sai một chữ số, dù nó làm tụt dám quyết tới 0,29 điểm ở
amox clav; riêng sulfisoxazole có 0 điểm hiệu chuẩn kháng đo chính xác ở 8/8 fold nên buộc lùi 100%
về ngưỡng biên. **Vững, và là một trong năm kết quả âm có đối chứng.**

## 4. "Một đoàn hệ, tám dòng. Có khái quát được không?"

**Đã kiểm định ngoài mù trên 10 serovar mới của BV-BRC (2.120 bộ gen, 2.172 ca kháng, đợt HAG/HAL).**
Độ phủ hai phía chuyển rất vững (`0,927` so với `0,876` chia đôi chuẩn, thắng 10/10 serovar), nhưng
bỏ sót ngoài Typhimurium tăng gấp ba (`0,072`) và lời gọi chắc giảm còn `0,683` do trọng số tỉ số mật
độ. Bài nói rõ phép kiểm này ngoại tuyến về **dòng** chứ chưa ngoại tuyến về **phòng thí nghiệm/nguồn
dữ liệu** (vẫn cùng BV-BRC và bảng vi pha loãng), và giữ rõ lý do loại đoàn hệ NARMS nội bộ (thang
MIC thưa và đứt quãng). **Đã được giảm nhẹ mạnh so với bản đầu.**

## 5. "74 ô nhưng chỉ 8 dòng, trị p của anh lạc quan."

**Đúng, và bài ghi rõ.** Hướng của chuyện ấy làm kết quả âm chắc hơn. Hai tương quan có p dưới 0,05
được dặn **không** đọc là có ý nghĩa. **Vững.**

## 6. "Độ phủ tốt lên mà độ chính xác điểm tệ đi thì có phải cải thiện không?"

**Chính là câu hỏi trung tâm của bài, và bài trả lời bằng một thước.** Xếp bốn phép chữa theo tỉ lệ
bề rộng thì xếp đúng theo giá mỗi đơn vị bỏ sót. Phép nào nới tập thì mua bằng dè dặt. **Vững, và là
đóng góp chính.**

## 7. "Tỉ lệ sai nghiêm trọng của anh cao hơn ngành báo nhiều."

**Khác mẫu số và khác quy tắc quyết định**, và bài nói rõ: con số của ngành tính trên dự đoán điểm
cho mọi chủng, con số của bài tính trên chủng được một cận trên phân phối tự do cho lời gọi chắc
nhạy. **Nhưng** bài cũng chỉ ra rằng chính cách gộp mới là vấn đề: cùng một phép đo cho 32,3% khi
trung bình theo thuốc và 10,3% khi gộp theo ca. **Vững.** Việc còn phải làm: đọc bản gốc Nguyễn 2019
để trích con số của họ cho đúng.

## 8. "Vì sao chỉ 30 họ gene? Sao không k-mer hay học sâu?"

**Đã so, từ trước, và kết quả nằm sẵn trong dự án.** `results/loso_kmer_vs_mechanism.csv`, dựng bằng
`code/seqgraph_pipeline/exp_kmer.py` với phác đồ FracMinHash 21-mer:

| | k-mer tham chiếu tự do | ma trận 30 họ gene |
|---|---|---|
| AUC, chia ngẫu nhiên | **0,968** | 0,948 |
| AUC, bỏ một serovar | 0,900 | **0,926** |
| độ chính xác cân bằng, bỏ một serovar | 0,793 | **0,837** |

Và dự án **tự dặn mình** trong `ASSESSMENT_AND_ROADMAP.md`: chênh lệch chuyển dòng là delta F1 +0,073
với p 0,19, **không có ý nghĩa**, nên *không được tuyên "mechanism hơn tham chiếu tự do"*. Giá trị của
ma trận 30 họ là **diễn giải được** và kiểm soát được sai nghiêm trọng, không phải là mạnh hơn.

Nhưng chính bảng ấy lại là **một ví dụ nữa của luận điểm bài này**: k-mer **hơn** khi chia ngẫu nhiên
và **kém** khi chia theo dòng. Thứ trông tốt hơn ở phép kiểm dễ lại tệ hơn ở phép kiểm đúng.

Và `loso_pangenome_vs_mechanism.csv` cho thấy đặc trưng có-mặt-hay-không ở mức họ pangenome **sập**
khi chuyển dòng: F1 0,549 so với 0,734, thắng 48 trên 70 ô.

Và **biểu diễn học được cũng đã thử**: `results/transfer_bipartite_gnn.csv`, một GraphSAGE trên đồ thị
hai phía bộ gene với họ quyết định, cạnh họ với họ theo tương đồng 3-mer. Trên cùng bảy thuốc và cùng
cách chia bỏ một serovar:

| | GraphSAGE học được | ma trận 30 họ |
|---|---|---|
| độ chính xác | 0,870 | **0,932** |
| F1 | 0,519 | **0,724** |

Thắng F1 ở 5 trên 7 thuốc, và hai chỗ thua thì một là chênh 0,001. **Kết quả âm có chứng minh, giờ
vững qua cả embedding lẫn GNN huấn luyện.**

**Vững hơn nhiều sau các đợt HAI, HAP và HAT.** Cả hai khoảng trống cũ đều đã được kiểm nghiệm trực
tiếp trên chính bài toán MIC thứ tự có kiểm duyệt: (1) biểu diễn học được dạng GCN đồng xuất hiện
(`HAI`) làm mô hình tệ đi và mạng ẩn (`HAP`) không an toàn hơn tuyến tính; (2) mở rộng sang **67 đặc
trưng mức allele** (`HAT`, nhánh `B` và `B_w30`) bắt được `15/17` ca gentamicin `grdA` nhưng dính bẫy
chiều cao trong trọng số mật độ (Kish giảm một nửa `0,162 → 0,075`, gọi chắc tụt `0,683 → 0,460`);
đưa **7 cột danh mục** vào mô hình (`C`) tránh được bẫy đó (gọi chắc `0,711`) nhưng vẫn không an toàn
bằng ghép cứng tầng quyết định (`43` so với `41`). Phần còn mở giờ thu hẹp rất gọn: chỉ còn **k-mer
tham chiếu tự do và trình tự thô** cho bài toán MIC thứ tự.

## 9. "Hiệu chuẩn theo nhóm với cỡ nhóm nhỏ thì phân vị vô nghĩa."

**Đúng, và bài đo luôn chuyện đó.** Công thức ngưỡng của dự án cần nhóm từ 19 điểm, công thức chuẩn
cần 9. Đợt HU đặt ngưỡng lui ở 19 và đếm số lần lui. **Vững.**

## 10. "Kết quả có phụ thuộc cách chọn ngưỡng conformal không?"

**Đã đo trực tiếp.** Chạy cả hai công thức trên cùng một nhánh: chênh 0,68 điểm phần trăm độ phủ,
khác ở 13 trên 74 ô, theo hướng bảo thủ. Không đổi kết luận nào. **Vững.**

## 11. "Tăng cường giúp ở chloramphenicol thì sao không dùng?"

**Vì không biết trước chỗ nào nó giúp.** Lợi ích trên tập giữ lại không tương quan với lợi ích trên
tập huấn luyện (am 0,083) cũng không với số vòng đã giữ (am 0,125); chọn theo thuốc bằng bỏ-một-ô
đúng 55,4%, thua quy tắc "không bao giờ bật" (56,8%). **Vững, và đã đo chứ không đoán.**

## 12. "Làm sao tin con số nào trong bài này?"

**Mỗi con số có một phép tính lại độc lập.** `code/gr1_catalog/verify.py` kết hợp các bộ kiểm chứng
độc lập cho từng đợt mới (`verify_hag/hah/hal/ham/han/has/hat.py`) và bộ kiểm toán nhất quán văn bản
`soat_ban_thao_2.py` kiểm lại từng bảng, từng hình và từng con số từ tệp nguồn. Mỗi đợt có chốt trước
ghi số dự đoán, độ tin, quy tắc rỗng và quy tắc đọc, viết **trước** khi chạy. Sổ cái tích luỹ **993
phép thử thật với 311 sai** (cả 5 băng độ tin bảo thủ +3,8 đến +9,5 điểm phần trăm), và chính độ tin
ấy được soát lại trong Phương pháp. **Vững, và là điểm bán của bài.**

## 13. "Thế quy tắc gene mà các phòng thí nghiệm đang dùng thì sao? Có cần conformal không?"

**Đây là câu nặng nhất, và câu trả lời thẳng là: một mình thì không.** Dưới nhãn khoảng CLSI (11.563
quan sát, 868 ca kháng trong cohort), quy tắc "không mang allele nào của thuốc thì báo nhạy" cho lời
gọi chắc **0,9183** và bỏ sót **0,0346** (`30/868`), còn đường ống cho `0,7593` và `0,0219` (`19/868`,
tốn `167` xét nghiệm mỗi ca kháng bắt thêm). Ngoài cohort (10 serovar mới, `2.172` ca kháng), đường
ống một mình thậm chí bỏ sót nhiều hơn quy tắc (`70` so với `49`).

**Nhưng hai thứ bỏ sót những ca khác nhau, và bài khuyến nghị ghép chúng.** Chỉ báo nhạy khi cả hai
cùng nói nhạy: bỏ sót **13/868** (`0,0150`) trong cohort (mất `17` lời gọi chắc trên `11.563`), và
**41/2.172** (`0,0189`) trên 10 serovar mới (chỉ mất `3` ca nhạy để bắt thêm `29` ca kháng). Ngay cả
khi đưa thẳng 7 cột danh mục vào mô hình (`HAT`, nhánh `C`), mô hình một mình vẫn bỏ sót nhiều hơn
phép ghép cứng (`43` so với `41` ngoài cohort; `17` so với `15` trên LOSO). Ở `alpha = 0,20`, phép
ghép còn trội hoàn toàn đường ống ở `0,10` trên cả hai trục. **Vững, đã chốt trước qua `HAK`, `HAL`,
`HAR` và `HAT`.**

Chỗ còn yếu: so sánh này ở mức gọi nhạy hay kháng. Quy tắc không cho MIC, còn đường ống cho cả khoảng
MIC; giá trị ấy bài chưa định lượng.

## Ba chỗ yếu thật còn lại (cập nhật 27/12/2026), xếp theo mức nghiêm trọng

1. **Ngoại tuyến về dòng (10 serovar mới) nhưng vẫn cùng một nguồn cơ sở dữ liệu (BV-BRC) và bảng vi
   pha loãng.** Chưa có kiểm định độc lập từ phòng thí nghiệm khác hoặc loài vi khuẩn khác (đoàn hệ
   NARMS nội bộ bị loại có căn cứ vì thang MIC đứt quãng).
2. **Chưa thử biểu diễn tham chiếu tự do (k-mer hoặc trình tự thô) cho bài toán MIC thứ tự có kiểm
   duyệt.** (GCN, mạng ẩn, 67 đặc trưng allele và 7 cột danh mục đều đã được kiểm nghiệm trực tiếp
   trong `HAI`, `HAP`, `HAT`.)
3. **Bản gốc Nguyễn và cộng sự 2019 (JCM) chưa tải được bản PDF** để xác nhận mốc so sánh VME của
   ngành trước khi đưa con số đó vào bản thảo (hiện bản thảo không trích số chưa kiểm chứng ấy).
