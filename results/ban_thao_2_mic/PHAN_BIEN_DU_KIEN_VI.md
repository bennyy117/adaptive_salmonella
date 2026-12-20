# Mười ba câu phản biện dự kiến, và bài đang trả lời được tới đâu

Viết 13:22 ngày 14/12/2026. Mỗi câu kèm chỗ trong bản thảo đã trả lời, và mức vững của câu trả lời.

## 1. "Có phải chỉ vì mô hình nền yếu không?"

**Đã thử ba hướng, cả ba cho mô hình yếu hơn.** Làm giàu đặc trưng: độ đồng thuận 0,9428 xuống
0,9261. Bỏ tỉ lệ odds: xuống 0,7935. Tăng cường gradient trên chính hàm hợp lý có kiểm duyệt: log hợp
lý giữ lại chỉ tốt lên ở 4 trên 10 thuốc. Mỗi lần đều có quy tắc đọc chốt **trước** buộc ghi đúng như
vậy. **Vững, và đã viết vào Giới hạn.** Chỗ yếu còn lại: không bài nào chứng minh được là không tồn
tại mô hình mạnh hơn.

## 2. "Sao không dùng conformal có trọng số, phép chuẩn cho dịch chuyển hiệp biến?"

**Đã dùng, và nó thắng cách của chính dự án.** Độ phủ 0,8644 lên 0,9158 so với 0,9014 của gộp chéo
dòng. Cộng cả hai thì tốt nhất: 0,9220 và 9 trên 10 thuốc. **Vững.**

## 3. "Sao không dùng Mondrian theo nhãn, phép chữa cho lớp thiểu số?"

**Đã dùng, và nó không chuyển.** Tỉ lệ bỏ sót y hệt nền trên cả năm thuốc, không sai một chữ số, dù
nó làm tụt dám quyết tới 0,29 điểm ở amox clav. **Vững, và là một trong năm kết quả âm có đối chứng.**

## 4. "Một đoàn hệ, tám dòng. Có khái quát được không?"

**Không, và bài nói thế, kèm lý do thật.** Đoàn hệ ngoài có đúng tám serovar vì **kịch bản lấy dữ
liệu của một đợt trước ghi cứng tám serovar ấy và chặn mỗi serovar ở 350 bộ gene**; trước khi lọc,
Saintpaul đứng đúng 350 và Heidelberg 349. BV-BRC **còn** serovar khác có MIC. Bài nói thẳng chuyện
ấy thay vì ngụ ý dữ liệu đã cạn, và nói rõ vì sao không mở rộng: mọi con số gắn với đoàn hệ này và
với một bộ kiểm chứng tính lại từng con số từ nó. **Đây là chỗ một người phản biện có tài khoản
BV-BRC sẽ kiểm trong năm phút, nên phải nói đúng.** Đoàn hệ nội bộ đã kiểm
và loại vì thang MIC thưa và đứt quãng. **Đây là giới hạn chính của bài.** Cái giảm nhẹ: mọi kết quả
âm được làm mạnh thêm, chứ không yếu đi, bởi tính không độc lập của các ô.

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

**Vững hơn em tưởng.** Chỗ còn thật sự thiếu, và phải nói rõ vì nó hẹp hơn nhiều so với câu phản biện
chung chung: phép so GNN ấy là **gọi kháng hay nhạy nhị phân**, không phải dự đoán MIC thứ tự. Chưa ai
thử một biểu diễn học được **cho chính bài toán MIC thứ tự có kiểm duyệt** của bài này.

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

**Mỗi con số có một phép tính lại độc lập.** `code/gr1_catalog/verify.py` chạy hơn 1.500 phép kiểm,
mỗi phép tính lại từ tệp nguồn rồi so với trị đã báo. Mỗi đợt có chốt trước ghi số dự đoán, độ tin,
quy tắc rỗng và quy tắc đọc, viết **trước** khi chạy. Sổ cái tích luỹ 859 phép thử thật với 291 sai,
và chính độ tin ấy được soát lại trong Phương pháp. **Vững, và là điểm bán của bài.**

## 13. "Thế quy tắc gene mà các phòng thí nghiệm đang dùng thì sao? Có cần conformal không?"

**Đây là câu nặng nhất, và câu trả lời thẳng là: một mình thì không.** Với danh mục allele đúng của dự
án, quy tắc "không mang allele nào của thuốc thì báo nhạy" cho lời gọi chắc **0,9286** và bỏ sót
**0,0380**, còn đường ống cho 0,7504 và 0,0222. Đường ống một mình mua mỗi ca kháng bắt thêm bằng **178**
xét nghiệm. Người phản biện có quyền nói đó là giá quá đắt, và bài **nói trước** điều ấy.

**Nhưng hai thứ bỏ sót những ca khác nhau, và bài khuyến nghị ghép chúng.** Chỉ báo nhạy khi cả hai cùng
nói nhạy: bỏ sót **8 trên 631** (0,0127), mất **17** lời gọi chắc trên 9.999 so với đường ống một mình,
trội ở cả sáu thuốc và cả tám dòng giữ lại, không tham số, và **thừa hưởng** bảo đảm conformal vì nó chỉ
rút bớt lời gọi. Nên câu trả lời đúng là: **conformal không thay quy tắc, nó gác cổng sau quy tắc**, và
thứ nó thêm mà quy tắc không có là một tỉ lệ sai được nói trước. **Vững, đã chốt trước (đợt HAK).**

Chỗ còn yếu: so sánh này ở mức gọi nhạy hay kháng. Quy tắc không cho MIC, còn đường ống cho cả khoảng
MIC; giá trị ấy bài chưa định lượng.

## Ba chỗ yếu thật, xếp theo mức nghiêm trọng

1. **Một đoàn hệ, tám dòng.** Không khắc phục được bằng dữ liệu đang có.
2. **Chưa ai thử biểu diễn học được cho chính bài toán MIC thứ tự.** K-mer, pangenome và một GNN
   huấn luyện thì **đã so**, và đều không hơn ma trận 30 họ khi chia theo dòng; nhưng cả ba phép so ấy
   đều ở mức gọi kháng nhạy nhị phân, không ở mức MIC.
3. **Hai khẳng định (M12, M15) là cực đại hậu nghiệm**, đang được thử lại trên fold mới ở đợt HAC.
