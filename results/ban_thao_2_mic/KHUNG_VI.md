# Khung bài thứ hai: độ bất định có bảo đảm cho dự đoán MIC từ bộ gen

Viết 10:32 ngày 14/12/2026. Đây là **khung**, không phải bản thảo. Mọi con số dưới đây truy được về
một tệp trong `results/` và đã được `code/gr2_catalog/verify.py` tính lại độc lập.

## Vì sao đây là bài riêng, không phải một mục của bài một

Bài một (`results/ban_thao_q1/`) là bài **phân tích phần dư**: cái gì còn lại sau danh mục gene, và
tại sao. Nó đã soát 13 lần và đã đóng.

Vòng cung HI tới HS hỏi một câu khác hẳn: khi một mô hình dự đoán MIC trả về một tập mức pha loãng,
**tập ấy có đáng tin không, và tin được ở đâu**. Đó là câu hỏi phương pháp, dùng chung dữ liệu nhưng
không chung luận điểm. Nên nó là bài thứ hai.

## Tên tạm

Dự đoán MIC từ bộ gen: bảo đảm phân phối tự do vỡ khi đổi dòng vi khuẩn, cái gì chữa được, cái gì
không, và cái gì không thấy trước được

## Tạp chí nhắm tới, theo thứ tự

*Microbial Genomics*; *Journal of Antimicrobial Chemotherapy*; *mSystems*; *Briefings in
Bioinformatics*. Khung là bài phương pháp có đối chứng âm, không phải bài giới thiệu công cụ: năm
trong hai mươi mốt khẳng định là kết quả **âm** (M2, M4, M6, M11, M14), và đó là phần làm bài đáng tin.

## Một đoạn tóm

Dự đoán MIC từ bộ gen ngày càng được báo cáo kèm một khoảng tin, nhưng khoảng ấy thường được kiểm
bằng cách chia ngẫu nhiên, trong khi lúc triển khai thì dòng vi khuẩn mới mới là chuyện xảy ra. Trên
2.518 bộ gen *Salmonella* thuộc tám serovar và mười thuốc, chúng tôi cho thấy một lớp hiệu chuẩn
conformal đạt đúng mức danh nghĩa khi chia ngẫu nhiên (10 trên 10 thuốc) nhưng **vỡ khi chia theo
dòng** (9 trên 10 tụt). Gộp điểm lệch chéo bảy dòng chữa được, nhưng phải trả giá độ rộng cho mọi ô.
Quan trọng hơn, phép chấm thông thường **che mất 72,6% số ca kháng** vì MIC của bộ gen kháng hay bị
kiểm duyệt trên, và thước đo thay thế thì gần như rỗng. Khi đo tử tế bằng cận trên một phía, tỉ lệ ca
thật sự kháng bị gọi là nhạy chạy từ 1,4% tới 100% theo độ phổ biến của kháng thuốc, trong khi một
hồi quy logistic thường trên **cùng** ma trận gene bắt được 100% số ca ấy ở thuốc tệ nhất. Chỗ hỏng
là phương pháp, không phải đặc trưng. Một chốt chặn ở **tầng quyết định** đưa bỏ sót trung bình từ
0,323 xuống 0,085 với giá 2,9 điểm phần trăm số ca dám quyết. Cuối cùng, chỗ vỡ theo dòng **không
chứng nhận trước được** từ bộ gen chưa gắn nhãn: năm đại lượng, kể cả phép thử dịch chuyển hiệp biến
chuẩn, đều dưới ngưỡng, và không phải vì đích đo nhiễu.

## Luận điểm trung tâm, phát biểu gọn

Cập nhật 11:17 ngày 14/12/2026, sau các đợt HS, HT, HU.

Bảo đảm conformal cho dự đoán MIC từ bộ gen hỏng theo **hai kiểu độc lập nhau**, và hai kiểu ấy cần
**hai loại phép chữa khác hẳn nhau**. Ranh giới giữa chúng là điều bài này dựng được:

> **Phép chữa nào làm tập rộng ra thì nó mua bằng dè dặt; phép nào không nới tập thì nó mua bằng
> phân biệt.**

Phát biểu này **sửa lúc 13:07 ngày 14/12/2026** sau đợt HAB. Bản trước viết "lớp hiệu chuẩn phân phối
lại mức dè dặt, nó không tạo ra khả năng phân biệt", tức gán sự khác nhau cho chỗ **nằm** của phép
chữa. Đợt HAB bác câu ấy: bỏ tỉ lệ odds và tăng cường gradient đều sửa ở **mô hình**, mà một cái mua
bằng dè dặt (tỉ lệ bề rộng 1,922, giá 0,677) còn cái kia mua bằng phân biệt (1,011 và 0,053). Tiêu
chí đúng là **có nới tập hay không**, và nó kiểm được chỉ bằng cách in thêm một cột bề rộng (M21).

Lớp hiệu chuẩn thì **luôn** rơi về phía dè dặt, vì nới tập là cách duy nhất nó có.

1. **Hỏng theo dòng là chuyện của hiệu chuẩn, nên hiệu chuẩn chữa được.** Bảo đảm biên giữ khi chia
   ngẫu nhiên và vỡ khi chia theo dòng. Ba cách chữa nằm trên một biên đánh đổi, và cách tốt nhất là
   **cộng hai cách lại** (M13): gộp chéo dòng cộng trọng số tỉ số hợp lý đạt độ phủ 0,9220 và 9 trên
   10 thuốc đúng mức danh nghĩa, với giá độ rộng +0,400, trong khi trọng số một mình tốn +0,887 mà
   chỉ đạt 0,9158.

2. **Hỏng theo lớp thì hiệu chuẩn chỉ chữa được bằng dè dặt, không bằng phân biệt.** Phát biểu này
   đã **sửa lúc 12:12 ngày 14/12/2026** sau thiết kế giai thừa của đợt HY; bản trước viết "hiệu
   chuẩn không chữa được", và câu ấy quá mạnh.

   Độ phủ chung đúng mức danh nghĩa trong khi tỉ lệ ca kháng bị gọi là nhạy chạy từ 1,4% tới 100%
   theo độ hiếm (M7). Hai cách hiệu chuẩn **không nới rộng tập**, phạt lệch bất đối xứng (M10 nhánh
   C) và Mondrian theo nhãn thật (M14), để lại tỉ lệ bỏ sót **y hệt nền tới từng chữ số** dù chúng
   xê dịch ranh giới quyết định ở rất nhiều bộ gen. Lý do đo được: ca bị bỏ sót là ca mô hình **tự
   tin mà sai**, khối xác suất dưới mức thật xấp xỉ 1, nên không phân vị nào kéo cận trên lên được.

   Nhưng một cách hiệu chuẩn **có** nới rộng tập thì **có** giảm bỏ sót: gộp chéo dòng cộng trọng số
   đưa nó từ 0,331 xuống 0,147 (M18). Nó làm thế bằng cách nới tập từ 2,15 lên 2,68 mức và trả bằng
   0,0437 tỉ lệ dám quyết. Tức nó mua bằng **dè dặt**.

   Đổi **hàm mục tiêu** thì mua bằng **phân biệt**: bỏ sót xuống 0,038 mà chỉ mất 0,0080 tỉ lệ dám
   quyết. Trên mỗi đơn vị bỏ sót giảm được, nó **rẻ hơn 8,7 lần**. Và nó không động gì tới độ phủ
   (tác động chéo +0,0005 trên nền +0,0754), nên về phía ấy nó sạch hoàn toàn.

   Cộng cả hai vẫn tốt nhất ở cả hai cột, nhưng **dưới cộng tính** (tương tác +0,1746), nên không
   được hứa là cộng dồn.

**Và không kiểu nào thấy trước được.** Năm đại lượng chưa gắn nhãn, kể cả phép thử dịch chuyển hiệp
biến chuẩn, đều dưới ngưỡng, với trần nhiễu nằm giữa 0,804 và 0,973 đã đo nên không đổ cho cỡ mẫu
được (M11).

## Khẳng định, bằng chứng, trạng thái

| # | Khẳng định | Bằng chứng | Trạng thái |
|---|---|---|---|
| M1 | Lớp conformal với điểm lệch chịu được kiểm duyệt đạt mức danh nghĩa khi chia ngẫu nhiên (10 trên 10 thuốc, lệch dưới 0,03) nhưng tụt khi chia theo dòng (9 trên 10, trung bình am 0,033, tệ nhất nalidixic am 0,139) | `results/mic_phu_hop_20270128/` | chốt trước, vững |
| M2 | Hiệu chuẩn trên **một** dòng giữ lại tệ hơn đối chứng trộn cùng cỡ: 4 trên 10 thuốc đúng danh nghĩa so với 8 trên 10. Nguyên nhân đo được trên 10 trên 10 thuốc: ngưỡng tản gấp **1,73 lần** | `results/mic_hieu_chuan_dong_20270129/` | chốt trước, **âm**, vững |
| M3 | Gộp điểm lệch chéo bảy dòng chữa được: hơn conformal chuẩn ở 8 trên 10 thuốc, số thuốc đúng danh nghĩa từ 6 lên 8, Kentucky ở nalidixic từ 0,465 lên **0,918**. Giá: tập rộng thêm **0,280** mức | `results/mic_cheo_dong_20270130/` | chốt trước, vững; **không còn là phép chữa được khuyến nghị**, xem M13 |
| M4 | Conformal thích ứng không giúp, **ở hai biến thể đã thử**. Mondrian theo **mức dự đoán** không thu hẹp độ tản của độ phủ (2 trên 9) vì nhóm **suy biến** (chloramphenicol chia 1, 1366, 1). Chuẩn hoá bám đúng độ khó (0,425 lên 0,759) nhưng làm tập rộng gấp 1,8 lần (0 trên 10) | `results/mic_thich_ung_20270131/` | chốt trước, **âm**, vững; **phạm vi hẹp**, Mondrian theo nhãn thật chưa đo |
| M5 | Phép chấm chỉ tính số đo chính xác **xoá 72,6% số ca kháng** trên bảy thuốc của bài: 631 ca kháng, chỉ 173 ca đo chính xác; chloramphenicol 2 trên 66; sulfisoxazole 0 trên 0. (Bản đầu ghi 79,5% vì tính trên cả bảng điểm gãy, vốn chứa ba thuốc ngoài bộ mười thuốc của bài; đã sửa 14:33 ngày 14/12/2026.) Cả sáu dự đoán của đợt ấy thành **không phải phép thử**, và chính chỗ nổ là phát hiện | `results/mic_quyet_dinh_20270201/` | chốt trước, phát hiện từ quy tắc rỗng |
| M6 | Thước đo tính cả kiểm duyệt **gần như rỗng**: quan sát chặn trên thoả tiêu chí một cách tầm thường ở **96,8%** (7 trên 7 thuốc). Thuốc duy nhất không thoả tầm thường, nalidixic ở 0,278, cũng đúng là thuốc mà độ phủ ca kháng sụp xuống 0,278 | `results/mic_kiem_duyet_lai_20270202/` | chốt trước, **âm**, vững |
| M7 | Cận trên một phía không thoả tầm thường được, nên đo được thật: độ phủ **0,9029**, không vô dụng ở 9 trên 10 thuốc, **84,9%** bộ gen được gọi chắc nhạy với sai số 0,4 tới 3,5%. Nhưng tỉ lệ ca kháng bị bỏ sót làm thành **bậc thang theo độ phổ biến**: nalidixic (1,4% kháng) **100%**, chloramphenicol (3,9%) 56,25%, cefoxitin (7,9%) 2,3%, gentamicin (15,3%) 1,6% | `results/mic_can_tren_20270203/` | chốt trước, vững; đây là hình chính |
| M8 | Chỗ hỏng là **phương pháp**, không phải đặc trưng. Hồi quy logistic thường cân bằng lớp trên **cùng** ma trận gene đạt AUC **1,000** và bắt **100%** ca kháng chloramphenicol (`floR` tương quan 0,968) trong khi đường ống bỏ sót 56,25%. Nhưng nó **kém hơn** khi kháng thuốc phổ biến (gentamicin 0,750 so với 0,984) | `results/mic_tach_loi_20270204/` | chốt trước, vững |
| M9 | Chốt chặn ở **tầng quyết định** đưa bỏ sót trung bình từ **0,323 xuống 0,085**, chloramphenicol 0,5625 xuống **0,000**, nalidixic 1,000 xuống 0,389, giá chỉ **2,9 điểm phần trăm** số ca dám quyết. Đưa cùng tín hiệu ấy vào mô hình như một **cột đặc trưng** thì không giúp (2 trên 5) và làm hỏng độ phủ chung (2 trên 5) | `results/mic_ghep_20270205/` | chốt trước, vững |
| M10 | Đổi thẳng **hàm mục tiêu**: trọng số cân bằng lớp trong hàm hợp lý có kiểm duyệt đưa bỏ sót từ **0,323 xuống 0,039**, hơn hẳn chốt chặn (0,085), **và rẻ hơn** (dám quyết 0,878 so với 0,858). Cơ chế đo được: ở chloramphenicol ngưỡng **không dịch** (+0,0016) còn hệ số `floR` tăng từ 4,897 lên **6,206**, tức trọng số nới rộng hệ số **dốc** chứ không lệch hệ số **chặn**, nên conformal không nuốt được nó. Ngược lại, phạt lệch bất đối xứng cho bỏ sót **y hệt nền trên cả 25 ô** dù nó đổi độ phủ ở 13 ô và dám quyết ở 9 ô | `results/mic_doi_muc_tieu_20270207/` | chốt trước, vững; 4 trong 6 dự đoán trượt theo hướng **tốt** |
| M13 | **Conformal có trọng số** (Tibshirani 2019), phép chữa chuẩn của ngành, dùng được: độ phủ 0,8644 lên **0,9158**, số thuốc đạt danh nghĩa từ 0 lên 8 trên 10, tức **hơn** gộp chéo dòng (0,9014). Nhưng đắt gấp hơn hai lần về độ rộng (+0,887 so với +0,371). **Cộng cả hai thì trội nhất**: 0,9220 và **9 trên 10** thuốc với giá chỉ +0,400. Cơ chế của cái giá: cỡ mẫu hiệu dụng Kish dưới 50% ở **10 trên 10** thuốc, trung vị 0,21 | `results/mic_trong_so_20270209/` | chốt trước, vững; **đây là khuyến nghị của bài** |
| M14 | **Mondrian theo nhãn thật**, phép chữa của công trình gần nhất, **không chuyển**: tỉ lệ bỏ sót y hệt nền trên cả năm thuốc, không sai một chữ số, dù nó đổi dám quyết tới 0,29 điểm ở amox clav. Mondrian theo từng mức có nhóm suy biến ở **9 trên 10** thuốc | `results/mic_theo_nhan_20270208/` | chốt trước, **âm**, vững |
| M11 | Chỗ vỡ theo dòng **không chứng nhận trước được** từ bộ gen chưa gắn nhãn. Năm đại lượng, mạnh nhất \|rho\| **0,272** so với ngưỡng 0,30. Phép thử dịch chuyển hiệp biến **chuẩn của ngành** là cái **yếu nhất** (0,099) dù các dòng tách rất rõ (trung vị AUC vượt 0,80 ở 10 trên 10). Và **không phải tại nhiễu**: độ tin cậy của đích đo nằm giữa **0,647 và 0,947** tuỳ cỡ mẫu hiệu dụng giả định, nên trần trên của mọi \|rho\| nằm giữa **0,804 và 0,973**, vẫn cao hơn hẳn 0,272 | `results/mic_bao_truoc_20270206/` | chốt trước, **âm**, vững |
| M21 | **Lần thử thứ ba (tăng cường gradient trên chính hàm hợp lý có kiểm duyệt) cũng không mạnh hơn ĐỀU, nhưng nó sửa lại tiêu chí.** Log hợp lý giữ lại chỉ tốt lên ở 4 trên 10 thuốc, nên giới hạn đứng. Nhưng nó **không nới tập** (tỉ lệ 1,011) và giá mỗi đơn vị chỉ **0,053**, đứng nhì sau trọng số cân bằng. Nó hạ bỏ sót 0,108 xuống 0,054 với 0,3 điểm dám quyết. Lợi ích tập trung ở chloramphenicol (bỏ sót 0,5625 xuống **0,0469**, trùng đúng kết quả của trọng số cân bằng bằng một đường khác) và hại ở gentamicin. **Xếp bốn phép chữa theo tỉ lệ bề rộng thì xếp đúng theo giá** (1,011 / 1,067 / 1,247 / 1,922 so với 0,053 / 0,027 / 0,237 / 0,677) | `results/mic_tang_cuong_20270216/` | chốt trước; **sửa tiêu chí của vòng cung** |
| M20 | **Lần thử thứ hai tìm mô hình mạnh hơn cũng hỏng, và hỏng cùng kiểu.** Bỏ giả định tỉ lệ odds (K trừ 1 bộ phân loại riêng cho từng ngưỡng tích luỹ, cả hai kiểu kiểm duyệt vào đúng chỗ) cho mô hình **yếu hơn**: độ đồng thuận gộp theo ca 0,9428 xuống **0,7935**. Nó hạ bỏ sót (0,1080 xuống 0,0331) nhưng bằng cách nới tập gần **gấp đôi** (2,107 lên 4,050 mức) và làm 19 trên 74 ô vô dụng hẳn. **Thang giá mỗi đơn vị bỏ sót giảm được**: trọng số cân bằng lớp **0,027**, hiệu chuẩn 0,237, bỏ tỉ lệ odds **0,677** (ba tập ô khác nhau nên là xếp hạng chỉ báo) | `results/mic_bo_ti_le_odds_20270215/` | chốt trước; **đóng câu hỏi vào phần Giới hạn** |
| M19 | **Câu "có phải vì mô hình nền yếu không" VẪN ĐỂ NGỎ**, và đợt thử nó nói đúng như vậy. Thêm 28 cột tương tác từng đôi giữa tám họ gene mạnh nhất (chọn hoàn toàn trong tập huấn luyện) **không** cho mô hình mạnh hơn: độ đồng thuận gộp theo ca **giảm** 0,9428 xuống 0,9261, chỉ 2 trên 10 thuốc khá lên. Nên việc bậc thang (0,969) và chỗ vỡ theo dòng (8 trên 10) còn nguyên chỉ là bằng chứng **yếu**. Nhưng đợt này cho một thứ khác: ánh xạ giàu hơn làm **dự đoán điểm tệ đi mà độ phủ tốt lên** (7 trên 10), bằng cách nới tập, tức cùng mẫu hình "mua bằng dè dặt" của M18. Kiểm sức khoẻ: thuật toán chọn gene trong fold tìm lại đúng các họ của đợt HP ở 5 trên 5 thuốc | `results/mic_dac_trung_giau_20270213/` | chốt trước; **quy tắc đọc buộc kết luận hạn chế** |
| M18 | **Thiết kế giai thừa hai nhân hai đo thẳng sự tách rời, và nó BẤT ĐỐI XỨNG.** Sửa hàm mục tiêu không động tới độ phủ (tác động chéo +0,0005 trên nền +0,0754). Sửa hiệu chuẩn CÓ giảm bỏ sót (0,331 xuống 0,147) nhưng bằng **dè dặt** chứ không bằng phân biệt: giá mỗi đơn vị bỏ sót giảm được là 0,237 tỉ lệ dám quyết, so với 0,027 của hàm mục tiêu, tức **đắt hơn 8,7 lần**. Tương tác +0,1746 nên hai phép chữa **dưới cộng tính**. Nhánh có cả hai tốt nhất ở cả hai kết cục (độ phủ 0,9192, bỏ sót 0,0283) | `results/mic_giai_thua_20270211/` | chốt trước, vững; **sửa lại luận điểm trung tâm** |
| M17 | **Thêm dòng huấn luyện không mua được độ phủ, nó mua được sự hữu dụng.** Độ phủ của cách tốt nhất gần như phẳng theo số dòng (0,9581 ở hai dòng, 0,9356 ở bảy), nhưng **tỉ lệ tập phủ trọn lưới giảm đơn điệu** qua cả năm mức: **0,375 xuống 0,073**, và bề rộng 4,13 xuống 2,68 mức. Đúng với lý thuyết: bảo đảm giữ theo cấu trúc ở mọi số dòng, dữ liệu mua **hiệu quả**. Quy tắc đọc chốt trước đã bác lời giải thích dễ dãi (ngưỡng hoá vô dụng vì tập hiệu chuẩn nhỏ: không ô nào dưới 19 điểm) và dẫn tới lời giải đúng (chặn nghiệm loại 40 trên 106 ô ở k bằng 2 so với 2 trên 74 ở k bằng 7) | `results/mic_bao_nhieu_dong_20270210/`, hình 3 | chốt trước, vững; **5 trong 6 dự đoán trượt** |
| M16 | **Mô hình nền nằm đúng tầm ngành báo**, nên bài không phải chuyện hiệu chuẩn một mô hình tồi: độ đồng thuận thiết yếu (trong vòng một bậc pha loãng, chia theo serovar) là **0,9428** gộp theo ca, hoặc **0,9615** trung bình theo thuốc khi bỏ ciprofloxacin. Nhưng ciprofloxacin ở **0,0032**, và ngày 14/12 truy được cơ chế chính xác: mô hình đoán **đáy bảng** (0,0078 mg/L) cho **308 trên 317** bộ gene, quan sát đo chính xác nằm ở **0,0312** cho **283 trên 317**, tức lệch **đúng hai bậc** trong khi phép đo chỉ cho một. Nới lên hai bậc thì **0,003 thành 0,8991**; sai lệch trung vị đúng 2. Nên đây là **độ lệch hệ thống**, không phải mô hình sụp, và nó là bài toán hai quần thể của chính bài hiện ra trong một thước đo truyền thống | `results/mic_do_dong_thuan_20270212/GHI_CHU_VI.md` | **mô tả**, phép kiểm sức khoẻ, không chốt trước |
| M15 | **Độ rộng tập và độ phủ là hai chuyện khác nhau.** Độ rộng của cách tốt nhất bám độ tản MIC **trong** từng dòng (rho **0,770**, p 0,009) chứ không bám độ tản **giữa** các dòng (0,491, p 0,150). Tức độ rộng phản ánh bất định **không rút gọn được** mà ma trận gene không giải thích nổi, nên tập rộng là đúng chứ không phải hỏng. Streptomycin cao ở cả hai cột nên nó rộng nhất (4,065 mức) | `results/mic_trong_so_20270209/SUMMARY_VI.md` phần thêm | **hậu nghiệm**, hai đại lượng thử trên mười điểm; cần một đợt chốt trước |
| M12 | Cơ chế của hai ô tệ nhất là dịch chuyển ở **nhãn**, vô hình trong hiệp biến. Enteritidis ở streptomycin: 26 trên 27 bộ gen ở một mức mà bảy serovar huấn luyện gần như không có, độ phủ 0,037. Kentucky ở chloramphenicol: 196 trên 231 ở mức thấp hơn đỉnh huấn luyện đúng một bậc, độ phủ 0,472 | `results/mic_bao_truoc_20270206/SUMMARY_VI.md` phần thêm | **hậu nghiệm**, mô tả; năm đại lượng cần nhãn đã thử, cực đại 0,299 |

## Ba điều làm bài này khác bài thường

1. **Ba khẳng định âm có đối chứng** (M2, M4, M6) và mỗi cái đều kèm **nguyên nhân đo được**, không
   phải chỉ "không có ý nghĩa thống kê". M2 có hệ số tản 1,73; M4 có bảng nhóm suy biến; M6 có tỉ lệ
   thoả tầm thường 96,8%.
2. **M5 là một phát hiện sinh ra từ quy tắc rỗng chốt trước**, không phải từ phân tích. Cả sáu dự
   đoán của đợt ấy thành không phải phép thử, và lý do chúng nổ chính là kết quả. Cái này nên viết
   thành một đoạn riêng trong Phương pháp vì nó là lời khuyên dùng được cho người khác.
3. **M11 có trần nhiễu**. Hầu hết bài báo cáo kết quả âm đều để ngỏ chuyện "có thể do cỡ mẫu". Bài
   này đóng chuyện đó bằng số học suy giảm cổ điển: độ tin cậy 0,947, trần 0,973.

## Tài liệu: ai đã làm gì, và bài này đứng ở đâu

Tra ngày 14/12/2026.

**Conformal cho kháng thuốc đã có, nhưng ở MALDI-TOF chứ không ở bộ gen.** Nhóm Borgwardt dựng
ConformalAMR trên phổ khối MALDI-TOF, có bản hội nghị và bản tạp chí 2026, mã mở trên GitHub. Và
chính họ ghi rõ bảo đảm của họ là **biên**, tức đúng trung bình trên tập hiệu chuẩn và tập test, chứ
không đúng cho từng chủng. Đó chính là chỗ M1 và M3 của bài này lấp: bảo đảm biên giữ khi chia ngẫu
nhiên và **vỡ** khi chia theo dòng, tức đúng cái xảy ra lúc triển khai.

- `https://link.springer.com/chapter/10.1007/978-3-031-90252-9_5`
- `https://journals.sagepub.com/doi/full/10.1177/15578666251396558`
- `https://github.com/BorgwardtLab/ConformalAMR`

**Dự đoán MIC từ bộ gen thì đã nhiều, nhưng không kèm bảo đảm.** GeneBac (học sâu), một bài XGBoost
2026 trên Nature, các mô hình k-mer của NARMS cho Salmonella (chừng 95% trong vòng một bậc pha
loãng), Klebsiella, Acinetobacter. Không bài nào trong số tra được dùng conformal.

**Có một công trình rất gần, và nó KHÔNG phủ bài này.** Một tiền ấn 2026 cho thấy conformal biên bỏ
rơi lớp thiểu số trên dữ liệu phân tử: BBBP phủ chung 90,2% mà lớp thiểu số chỉ 64,8%, Tox21 còn
38,9%; phép chữa là Mondrian **theo nhãn thật**, kéo 64,8% lên 90,3%. Nhưng nó là **phân lớp nhị
phân trên phân tử**, không ordinal, không kiểm duyệt, không sinh học, không kháng thuốc; nó **không**
thử đoán trước chỗ vỡ từ dữ liệu chưa gắn nhãn, và **không** nhắc tới conformal có trọng số. Nên M7,
M9 và M11 của bài này không trùng với nó, còn M4 thì cần sửa phạm vi (xem dưới).

- `https://arxiv.org/html/2607.06605v1`

**Hai phép chữa chuẩn của ngành: đã thử cả hai, ngày 14/12/2026.** Kết quả ở M13 và M14. Tóm lại:
conformal có trọng số **dùng được và nên dùng kèm** gộp chéo dòng; Mondrian theo nhãn thật **không
chuyển** sang bài toán này. Phần dưới giữ lại lý do vì sao hai phép ấy bắt buộc phải thử.

1. **Conformal có trọng số** dưới dịch chuyển hiệp biến (Tibshirani và cộng sự, NeurIPS 2019; Barber
   và cộng sự). Hiệu chuẩn lại bằng tỉ số hợp lý giữa phân bố test và phân bố huấn luyện. Đợt HR đã
   đo được rằng tỉ số ấy **ước lượng được** ở đây (AUC phân biệt miền vượt 0,80 ở 10 trên 10 thuốc),
   nên phép này áp thẳng được.
2. **Mondrian theo nhãn thật.** Đợt HL chạy Mondrian theo **mức dự đoán** và nó hỏng vì nhóm suy
   biến. Biến thể theo **nhãn thật**, tức biến thể mà công trình gần nhất dùng, chưa được đo. Đã gắn
   ghi chú làm rõ vào `results/mic_thich_ung_20270131/SUMMARY_VI.md`.

- `https://proceedings.neurips.cc/paper_files/paper/2019/file/8fb21ee7a2207526da55a679f0332de2-Paper.pdf`
- `https://arxiv.org/pdf/1904.06019v1`

## Mốc so sánh của ngành, và một điểm phương pháp đi kèm

Tra ngày 14/12/2026. Ngành báo cáo **tỉ lệ sai nghiêm trọng**, tức ca kháng bị gọi là nhạy. Mô hình
XGBoost trên Salmonella không thương hàn báo trung bình **2,7%** (khoảng tin 2,4 tới 3,0); một bài
trên Acinetobacter baumannii báo 0,0 tới 5,71%. FDA khuyến nghị sai nhẹ dưới 3%.

> **CHƯA XÁC NHẬN TỪ BẢN GỐC.** Ba con số trên lấy từ bản tóm tắt tra cứu, không phải từ bài báo.
> Thử đọc bản gốc lúc 11:07 ngày 14/12/2026 thì ASM trả 403 và bản OSTI không tới được. **Không
> được trích ba con số này vào bản thảo cho tới khi đọc được bản gốc.** Việc cần làm: lấy bản PDF
> (qua thư viện của trường, hoặc PMC nếu có bản mở) rồi kiểm lại tỉ lệ sai nghiêm trọng, tỉ lệ sai
> nhẹ, số bộ gen, số thuốc, cách chia tập, và quan trọng nhất là họ gộp theo **thuốc** hay theo
> **ca**, vì chính chỗ ấy là điểm so sánh.

- `https://journals.asm.org/doi/10.1128/jcm.01260-18`
- `https://journals.asm.org/doi/10.1128/cmr.00179-21`

So trực tiếp thì không đúng: con số của ngành tính trên dự đoán điểm cho **mọi** chủng, còn con số
của bài này tính trên những chủng được một cận trên phân phối tự do cho một lời **gọi chắc nhạy**.
Khác mẫu số, khác quy tắc quyết định.

Nhưng có một điểm phương pháp đáng nói, và nó đo được trên chính dữ liệu này. Cùng một phép đo, gộp
theo hai cách:

| cách gộp | tỉ lệ bỏ sót của nền |
|---|---|
| trung bình theo **thuốc**, mỗi thuốc một phiếu | **32,3%** |
| gộp theo **ca**, dồn hết ca kháng lại | **10,3%** |

Chênh **ba lần**, và cách thứ hai là cách ngành đang báo. Lý do là số ca kháng rất lệch: gentamicin
có 255 ca, nalidixic acid chỉ 18. Gộp theo ca thì gentamicin lấn át, và chuyện nalidixic acid bỏ sót
**100%** biến mất khỏi con số tổng.

Nên khuyến nghị của bài là: báo tỉ lệ sai nghiêm trọng **theo từng thuốc kèm độ phổ biến kháng
thuốc**, không báo một con số gộp. Hình 1 là đúng hình ấy.

## Ô không độc lập

**Ô không độc lập, và hướng của chuyện đó có lợi cho kết luận.** Đo lúc 10:59 ngày 14/12/2026: đoàn
hệ ngoài có **đúng 8 serovar**, 1.677 bộ gen có nhãn, không còn serovar nào khác để thêm. Nên 74 ô
của đợt HR đến từ 8 dòng nhân 10 thuốc, và chúng **không độc lập**. Một phép xử lý gộp cụm sẽ làm
giảm bậc tự do hiệu dụng, nên các trị p đã in là **lạc quan**.

Hướng của chuyện này quan trọng. Kết quả chính của HR là một kết quả **âm**: không đại lượng nào đạt
ngưỡng. Một đại lượng đã trượt ngay cả với trị p lạc quan thì càng trượt với trị p dè dặt. Nên tính
không độc lập làm kết luận âm **chắc hơn**, không yếu đi. Điều cần dè dặt là chiều ngược lại: hai
đại lượng có p dưới 0,05 (`nghi_ngo` 0,019 và `kc_gene` 0,027) **không** được đọc là có ý nghĩa, vì
chính chúng mới là thứ trị p lạc quan nâng đỡ.

## Một chi tiết cài đặt phải ghi vào Phương pháp

Hàm ngưỡng dùng chung cho mọi đợt lấy bậc thống kê thứ tự **cao hơn đúng một bậc** so với công thức
chuẩn, vì `np.quantile` nội suy theo `(n-1)*q`. Mức danh nghĩa thực tế do đó là 0,9046 ở cỡ tập hiệu
chuẩn trung vị của nhánh hẹp (240 điểm) và 0,9012 ở nhánh rộng (961 điểm).

Hướng của lỗi làm mọi kết quả âm **mạnh hơn**: nhánh hẹp được ưu ái mà vẫn phủ kém hơn. Chi tiết và
bảng số ở đầu `results/mic_cheo_dong_20270130/SUMMARY_VI.md`. Bản thảo phải ghi rõ bậc đã dùng, và
đợt tiếp theo chạy cả hai công thức trên cùng một nhánh để đo thẳng chênh lệch.

## Một chỗ yếu phản biện chắc chắn hỏi, và đợt thử nó chưa đóng được

"Có phải mọi chuyện này chỉ là vì mô hình nền quá yếu không? Dùng mô hình mạnh hơn thì lớp hiệu chuẩn
có còn cần không?"

Hiện bài trả lời được **một nửa**: đợt HP cho thấy một hồi quy logistic thường trên **cùng** ma trận
gene mạnh hơn hẳn ở thuốc kháng thuốc hiếm (chloramphenicol AUC 1,000 so với đường ống bỏ sót 56,25%)
nhưng **kém hơn** ở thuốc kháng thuốc phổ biến (gentamicin 0,750 so với 0,984). Tức không có mô hình
nào trong hai cái thống trị, và chỗ hỏng không đơn giản là "mô hình yếu".

Nhưng chưa có phép thử với một mô hình nền **mạnh hơn hẳn** vẫn giữ được phần kiểm duyệt. Cách định
làm, chưa chạy:

- Giữ nguyên hàm hợp lý có kiểm duyệt, nhưng làm giàu ánh xạ đặc trưng: thêm tương tác từng đôi giữa
  tám họ gene tương quan mạnh nhất, tức 30 lên 58 đặc trưng, với phạt L2 mạnh hơn.
- Không dùng mô hình bỏ qua kiểm duyệt (ví dụ tăng cường gradient đa lớp trên chỉ số mức), vì kiểm
  duyệt là **trung tâm** của bài toán này và một mô hình bỏ qua nó không phải phép so công bằng.
- Nếu bậc thang bỏ sót theo độ phổ biến **vẫn còn** với ánh xạ giàu hơn, thì khẳng định "chỗ hỏng ở
  hàm mục tiêu chứ không ở sức mô hình" được chống thêm một bậc.

**Đã thử HAI hướng, 14/12/2026, cả hai cho mô hình YẾU HƠN.** Làm giàu đặc trưng (M19): độ đồng thuận
0,9428 xuống 0,9261. Bỏ tỉ lệ odds (M20): xuống 0,7935. Nên câu hỏi này **đóng vào phần Giới hạn**:
trong tầm với của dự án, không tìm được mô hình nào mạnh hơn mà vẫn giữ được kiểm duyệt.

**Nhưng hai lần hỏng cùng một kiểu, và đó là kết quả.** Cả hai làm dự đoán điểm tệ đi, tập rộng ra,
và nhờ đó bỏ sót giảm, tức **mua bằng dè dặt**. Cộng với nhánh hiệu chuẩn của M18, có ba thứ rất
khác nhau cùng một hành vi. Chỉ **một** thứ trong cả vòng cung mua được bằng **phân biệt**: trọng số
cân bằng lớp trong hàm hợp lý, và nó rẻ hơn chừng hai mươi lăm lần.

Hướng chưa thử: tăng cường gradient trên chính hàm hợp lý có kiểm duyệt, tức phải tự viết đạo hàm.

## Việc còn thiếu trước khi viết bản thảo

**Đã xong trong buổi 14/12/2026** (giữ lại để biết việc nào đã làm):

- ~~Gộp lại phần Kết quả~~. Xong 12:55: `KET_QUA_GON_EN.md`, **8 mục, 2.471 chữ**, đúng tám mục đã
  đề xuất. Bản dài 22 mục giữ làm vết soát. Đã kiểm bằng phép so tập số: không con nào trong bản gọn
  mà vắng ở bản dài, và hai chỗ mất thật đã bổ sung lại.
- ~~M10 chưa có số~~. Xong, xem M10.
- ~~Hai phép chữa chuẩn của ngành chưa thử~~. Xong, xem M13 và M14.
- ~~Chưa có hình~~. Xong: bốn hình kèm tệp số liệu và chú thích tiếng Anh.
- ~~Chưa có Bảng 1~~. Xong: `bang_1.csv`.
- ~~Chưa có thư gửi toà soạn~~. Xong: `THU_GUI_TOA_SOAN_EN.md`, còn các chỗ trong ngoặc vuông.
- ~~Chưa có mã người khác chạy lại được~~. Xong: `code/gr2_mic/bo_du_doan_mic.py`, đã chạy thử trên
  dữ liệu thật và dựng lại được bảng giai thừa.

**Còn lại:**

- **Một đợt chốt trước cho M12 và M15.** Cả hai là cực đại hậu nghiệm trên vài lần thử, nên là giả
  thuyết chứ chưa phải phép thử. Một đợt chia fold khác (bỏ hai serovar một lúc) sẽ cho tập ô mới để
  thử lại cho sạch.
- **Đọc bản gốc Nguyễn và cộng sự 2019** để xác nhận con số tỉ lệ sai nghiêm trọng, hiện đang bị
  chặn truy cập tự động.
- **Tên tác giả, đơn vị, tạp chí, kho mã nguồn.**
- **Đoàn hệ thứ hai: đã kiểm, và không dùng được. Đo lúc 10:58 ngày 14/12/2026.**

  Đoàn hệ NARMS nội bộ có 1.167 bộ gen Typhimurium. Chuyện chia theo dòng thì **được**: tệp
  `results/seqgraph_data/lineage_clusters.csv` cho 6 cụm đạt từ 20 bộ gen ở cả K bằng 150 lẫn K bằng
  200, tức đủ gấp để chia kiểu bỏ một cụm, gần bằng tám serovar của đoàn hệ ngoài.

  Nhưng **thang MIC thì không**. Theo `results/gr2_era_20261215/ek_thang_mic.csv`, thang đo của
  NARMS thưa và đứt quãng chứ không phải thang nhân đôi liên tục:

  | thuốc | các mức đo được |
  |---|---|
  | AMP | 1 / 2 / 4 / 32 |
  | AUG | 1 / 2 / 4 / 8 / 32 |
  | AXO | 0,25 / 4 / 8 / 16 / 32 / 64 |
  | CHL | 2 / 4 / 8 / 32 |
  | FIS | 16 / 32 / 64 / 128 / 256 |
  | FOX | 1 / 2 / 4 / 8 / 32 |
  | TET | 4 / 16 / 32 |

  TET chỉ có ba mức, AMP nhảy thẳng từ 4 lên 32. Mô hình thứ tự của bài này đặt trên **lưới pha
  loãng nhân đôi**, nên nó không áp được lên thang như vậy. Và nhãn nội bộ lưu trong
  `results/seqgraph_data/labels.csv` là **nhị phân**, không phải giá trị MIC.

  Nên đây không còn là việc còn thiếu, nó là một **giới hạn có lý do đo được** và phải viết vào phần
  Giới hạn đúng như vậy. Nó cũng là một điểm phương pháp đáng nói: bảng đo của chương trình giám sát
  thường chỉ báo vài nồng độ, nên phương pháp conformal trên lưới pha loãng cần đoàn hệ có thang
  mịn. BV-BRC có, NARMS không.
- Cần một đợt **chốt trước** cho M12: năm đại lượng cần nhãn đã thử hậu nghiệm, nên 0,299 là cực đại
  trên năm lần thử, không phải một phép thử. Đây là đợt tiếp theo nên làm.
- Hình: M7 (bậc thang theo độ phổ biến) và M9 (đánh đổi bỏ sót với dám quyết) là hai hình chính.
  Chưa vẽ.
- **Hai đợt bắt buộc trước khi nộp**: conformal có trọng số (Tibshirani 2019), và Mondrian theo nhãn
  thật. Cả hai là thực hành chuẩn và cả hai chưa đo. Xem mục tài liệu ở trên.

## Phụ lục khung: ba sự thật từ giai đoạn trước của dự án, nay dùng được cho bài này

Thêm 13:28 ngày 14/12/2026, sau khi đọc `results/ASSESSMENT_AND_ROADMAP.md`. Ba thứ này **không** phải
khẳng định mới của vòng cung HR tới HAB; chúng là kết quả cũ của dự án, nay thành chỗ dựa cho bài.

**P1. Bộ lọc của bài tự loại hết đĩa khuếch tán.** Trong 29.123 bản ghi phòng thí nghiệm đơn vị mg/L
thì 29.109 là vi pha loãng và 14 ghi "MIC", **không một bản ghi đĩa khuếch tán hay thạch pha loãng
nào**. Một đợt soát nguồn gốc trước đây phát hiện vài lời gọi kháng bất thường là giả do đo bằng đĩa,
và khuyến nghị chỉ giữ vi pha loãng. Điều kiện đơn vị thi hành đúng khuyến nghị ấy như một hệ quả phụ.
→ viết vào Phương pháp. Đã viết.

**P2. K-mer tham chiếu tự do đảo chiều giữa hai cách chia.** Hơn ma trận 30 họ khi chia ngẫu nhiên
(AUC 0,968 so với 0,948) và kém khi bỏ một serovar (0,900 so với 0,926; độ chính xác cân bằng 0,793 so
với 0,837). Dự án tự dặn không được tuyên mechanism hơn, vì chênh lệch chuyển dòng không có ý nghĩa.
**Cái đáng viết là dấu đổi chiều, không phải thứ hạng.** → viết vào Bàn luận. Đã viết.

**P3. Một biểu diễn học được đã được huấn luyện và thua.** GraphSAGE trên đồ thị hai phía bộ gene với
họ quyết định: F1 0,519 so với 0,724, thua ở 5 trên 7 thuốc. Nhưng phép so ở mức **nhị phân**, nên nó
**không** đóng câu hỏi cho bài toán MIC thứ tự. → viết vào Giới hạn, kèm đúng chỗ hẹp còn mở. Đã viết.

Cả ba đều có phép kiểm trong `code/gr2_catalog/verify.py` tính lại từ tệp nguồn.

**Bài học khung:** trước khi viết "bài này không làm X" vào phần Giới hạn, hãy tìm trong chính dự án
xem X đã làm chưa. Lần này tìm ra ba thứ, và một trong ba biến một chỗ yếu thành một chỗ dựa.


## Cập nhật 13:52 ngày 14/12/2026, sau đợt HAC: hai khẳng định hậu nghiệm đã được thử trên fold mới

Đợt HAC bỏ **hai** serovar một lúc, 278 ô chạy được, 258 ô sau chặn nghiệm suy biến.

**M12 lên hạng, và đổi nội dung.** Giả thuyết cũ: tỉ lệ mức hiếm báo được chỗ vỡ ở rho 0,299 (hậu
nghiệm, 74 ô). Trên fold mới: **0,336 trên 258 ô**, tức **vượt** ngưỡng 0,30 mà cả năm đại lượng chưa
gắn nhãn đều trượt (mạnh nhất 0,282). Em đã chốt trước rằng nó cũng sẽ trượt, và **sai**.
→ Khẳng định mới, chặt hơn M11: **chỗ vỡ đoán trước được từ dữ liệu ĐÃ gắn nhãn, và không đoán trước
được từ dữ liệu CHƯA gắn nhãn, trên cùng ô, cùng kết cục, cùng ngưỡng.** Lúc triển khai thì không có
nhãn, nên kết luận thực hành không đổi; nhưng nó chỉ đúng một chỗ để giám sát: lấy vài chục nhãn từ
dòng mới.

**M11 lặp lại được.** Năm đại lượng chưa gắn nhãn vẫn dưới 0,30 trên fold hoàn toàn khác, và AUC miền,
phép kiểm chuẩn của ngành, vẫn yếu nhất (am 0,024, p 0,70). Trần nhiễu lên **0,969**, nên chỗ trống
không phải do thiếu dữ liệu.

**M15 hạ hạng.** Phần sống: bề rộng bám độ tản MIC, rho **0,588**. Phần chết: mệnh đề "**trong** dòng
chứ không phải **giữa** dòng". Hậu nghiệm hai trị cách nhau 0,279; trên fold mới cách nhau **0,0107**,
bootstrap 4.000 lần cho khoảng [am 0,079, +0,104] trùm số không, chiều giữ được 57,3 phần trăm, và hai
đại lượng tương quan với nhau 0,66. Quy tắc đọc chốt trước nói cả hai đạt thì được nâng; em chấm đúng
như đã viết (HAC2 ĐẠT) nhưng **không nâng**, vì chứng cứ không đỡ nổi. Bản thảo đã sửa.

## Thêm 14:18 ngày 14/12/2026: một khẳng định mới, và nó đang chờ được thử lại

**M22 (mới, mô tả, CHƯA chốt trước).** Quan hệ bề rộng với giá đúng **cả bên trong một phép chữa**:
quét độ mạnh của trọng số lớp qua bốn mức cho tương quan hạng **1,000**, sạch hơn 0,800 giữa bốn phép
chữa. Độ dốc **không** chuyển được (4,103 so với 0,712) vì đường trong phép chữa leo một đường lợi ích
bão hoà. **Cái chuyển được là hình dạng và chiều.**
→ `results/mic_quet_trong_so_20270217/SUMMARY_VI.md`, hình 5 bảng B.

**M23 (mới, mô tả — ĐÃ BỊ SỬA, đọc phần cập nhật bên dưới trước).** Phép quét mô tả 22 ô nói nửa
trọng số cân bằng cho **đúng cùng** tỉ lệ bỏ sót (0,0269 từ nền 0,1131) mà nới tập 1,5 phần trăm thay
vì 14,3; giá 0,129 so với 0,196. **Phần "đúng cùng" là tạo tác của mẫu nhỏ và đã bị đợt HAD bác.**
→ cùng tệp, và `results/mic_do_manh_trong_so_20270218/SUMMARY_VI.md` cho bản đã sửa.

**Đã thử lại xong ở đợt HAD lúc 14:22**, trên 107 ô thay vì 22. Kết quả:

- **M22 lên chốt trước, vững.** Tương quan hạng vẫn **1,000**, giá vẫn tăng đơn điệu (0,128; 0,159;
  0,780; 2,067), tỉ lệ đầu cuối **16,1 lần**.
- **M23 phải đổi chữ, không bị gỡ.** Nửa trọng số vẫn **rẻ hơn** (0,128 so với 0,159) và gần như không
  nới tập (0,999 so với 1,066), nhưng **không** cho cùng tỉ lệ bỏ sót: **0,0401 so với 0,0285**, chênh
  0,0116 so với ngưỡng 0,01 đã chốt. Nên nó là **một điểm khác trên đường đánh đổi**, không phải món
  lợi không mất gì. Câu "đúng cùng tỉ lệ bỏ sót" của phép quét 22 ô là **tạo tác của mẫu nhỏ**.

Em viết M23 vào bản thảo **trước khi** có kết quả, và đó là chỗ mạo hiểm có chủ ý. Quy tắc đọc đã viết
sẵn **đúng câu chữ phải đổi thành gì** cho đúng tình huống này, trước khi em biết kết quả. Đã sửa ở
`KET_QUA_GON_EN.md`, `KET_QUA_EN.md`, `BAN_LUAN_EN.md` và chú thích hình 5.

## Thêm 14:55 ngày 14/12/2026: ví dụ dùng thử, và một khẳng định mới về bản chất chỗ bỏ sót

**M24 (mới, mô tả).** Chạy đường ống khuyến nghị trên hai dòng giữ lại và đọc từng bộ gene một:

- **chloramphenicol với Newport giữ lại, 80 ca: không sai ca nào.** 45 lời gọi chắc nhạy đều đúng, 35
  ca bị gắn cờ đều thật sự kháng. Mọi ca bị gắn cờ đều mang `floR` và nhận tập trùm cả lưới; mọi ca
  được gọi chắc đều **không mang gene kháng nào** và nhận tập hai mức.
- **nalidixic acid với Infantis giữ lại, 128 ca: bỏ sót đúng một ca.** Ca ấy nhận cận trên 4 mg/L
  trong khi MIC đo được **trên 64**.

**M25 (mới, và đây mới là phần đáng).** Ca bị bỏ sót ấy **không mang `gyrA`** trong khi **cả chín** ca
bị gắn cờ đều mang, và nó còn **hoang dại ở cả bốn vị trí QRDR** (gyrA 83, gyrA 87, parC 80, parC 84).
Nên cơ chế kháng của nó **không biểu diễn được** bằng ma trận 30 họ gene lẫn bằng đột biến điểm kinh
điển. Khớp với một phát hiện cũ của dự án: kháng nalidixic độc lập QRDR ở Infantis quy về `gyrB` hoặc
bơm tống.

→ **Một ca bỏ sót ở đây không phải bằng chứng rằng hiệu chuẩn sai, mà là bằng chứng rằng không gian
đặc trưng thiếu cơ chế ấy.** Hai thứ có hai cách chữa khác nhau, và chỉ một trong hai là cách chữa
thống kê. Đây là câu trả lời sắc nhất bài có cho câu hỏi "vậy phải làm gì tiếp".

→ `results/ban_thao_2_mic/bang_2.csv`, `vi_du_dung_thu.csv`, dựng bằng
`code/gr2_mic/vi_du_dung_thu.py`, có phép kiểm trong `verify.py`.

## Sửa 15:14 ngày 14/12/2026 sau đợt HAE: M25 đúng chiều nhưng sai cấp độ

Đợt HAE đo thẳng chuyện M25 nói. **Cả sáu dự đoán thành "không phải phép thử"** vì đường ống khuyến
nghị chỉ bỏ sót 14 ca trên 631, dưới ngưỡng 20 đã chốt. Nên không có dòng nào vào sổ cái, và mọi con
số dưới đây là **mô tả**.

**M25 giữ chiều, sửa cấp độ.** Hiệu ứng có thật và rất mạnh, nhưng nó nằm ở **từng ca**, không ở
**từng thuốc**:

| | ca kháng | bỏ sót, nền | bỏ sót, có trọng số |
|---|---|---|---|
| mang cơ chế | 585 | 0,0342 | **0,0085** |
| thiếu cơ chế | 46 | 0,2174 | **0,1957** |

**Trọng số lớp cắt ba phần tư số ca bỏ sót ở nhóm mang cơ chế và gần như không chạm nhóm thiếu.** Nên
phép chữa thống kê **chỉ với tới được** những ca mà đặc trưng có mang cơ chế. Đó là câu sắc nhất bài
có cho câu hỏi "vậy phải làm gì tiếp": phần còn lại không phải việc của thống kê.

Câu em viết lúc 14:55, "các **thuốc** bỏ sót nhiều nhất là các thuốc có cơ chế ngoài ma trận", **sai
cấp độ** và đã sửa: không thuốc nào phần lớn kháng bằng đường ngoài ma trận, nhóm thiếu cơ chế chỉ là
46 trên 631 ca, rải trên bốn thuốc.

## Sửa 19:05 ngày 14/12/2026 sau đợt HAJ và HAK: M24, M25 dùng nhầm danh mục, và một khẳng định mới

**M25 giữ chiều, đổi toàn bộ con số.** HAE và HAF dùng bản đồ `FAM_DRUG`, mà dự án đã đính chính từ
08/12 (gán `aph` cho gentamicin, bỏ `ant(2'')-Ia`). Với danh mục allele đúng: nhóm thiếu cơ chế **24 ca**
chứ không phải 46; bỏ sót 0,3333 so với 0,0099, tỉ số **33,7**; trọng số lớp cắt **71%** ở nhóm mang và
**11%** ở nhóm thiếu. Câu "Saintpaul là tầng yếu nhất" của HAF **là tạo tác** (tỉ số thật 128, dưới
ngưỡng tầng nên không phải phép thử).

**Nhánh đối chứng theo quy tắc gene đổi hẳn.** Quy tắc đúng có lời gọi chắc **0,9286**, bỏ sót
**0,0380**. Đường ống một mình mua mỗi ca kháng bắt thêm bằng **178** xét nghiệm, không phải 48. Tức
**một mình đường ống không đáng giá** so với quy tắc đúng.

**M26 (mới, đã chốt trước, đợt HAK): ghép quy tắc với đường ống.** Chỉ gọi nhạy khi **cả hai** cùng nói
nhạy. Bỏ sót **8 trên 631** (0,0127) so với 14 của đường ống một mình, mất **17** lời gọi chắc trên
9.999, tức **3 xét nghiệm mỗi ca bắt thêm**, trội đường ống một mình ở **cả sáu** thuốc. Không có tham
số, không học gì. Theo quy tắc đọc đã chốt, **phép ghép là cấu hình khuyến nghị mới** của bản thảo.
→ `results/mic_sua_danh_muc_20270221/SUMMARY_VI.md`.

## Cập nhật 27/12/2026 — Hoàn chỉnh vòng cung đến HAG–HAR, WL, HAS và HAT

Các khẳng định bổ sung đã đưa đầy đủ vào bản nộp hợp nhất (`KET_QUA_GON_EN.md` mục 10–13, `BAN_LUAN_EN.md`, `PHUONG_PHAP_EN.md`, `HINH_BANG_EN.md`, `bang_1.csv`, `BAN_NOP_GHEP_EN.md`):

- **M27 (`HAG`, `HAL`, `HAR` — kiểm định ngoài 10 serovar mới, 2.120 bộ gen, 2.172 ca kháng):** Độ phủ chuyển tốt (`0,927` so với `0,876` chia đôi chuẩn, thắng 10/10 serovar), nhưng bỏ sót ngoài Typhimurium tăng gấp ba (`0,072`) và lời gọi chắc giảm còn `0,683` vì trọng số tỉ số mật độ. Đường ống một mình bỏ sót nhiều hơn quy tắc (`70` so với `49`), nhưng phép ghép thắng cả hai (`41/2.172`, chỉ tốn `3` ca nhạy để bắt thêm `29` ca kháng).
- **M28 (`HAH`, `WL` — kiểm soát rủi ro conformal trực tiếp cho VME):** Phá vỡ khi đổi dòng (`0,118–0,156` ở mức `0,05–0,10` so với `0,022` của đường ống độ phủ). Pilot dòng xấu nhất (`WL`, đã verify độc lập trong `verify_has.py`) giảm VME 31% (`0,129 → 0,088` ở mức `0,05`) nhưng vẫn vượt xa mức đặt và kém hơn 4 lần đường ống độ phủ (`0,020`).
- **M29 (`HAI`, `HAP` — mạng đồ thị và mạng ẩn cho MIC thứ tự):** GCN trên đồ thị đồng xuất hiện làm mô hình tệ đi (`EA 0,936`, bỏ sót `0,054`), vì lan truyền pha loãng hệ số gene cơ chế (`floR 5,70 → 0,24`, `sul 6,51 → 1,28`). Mạng ẩn không đồ thị trên 10 serovar mới không an toàn hơn (`69` so với `70`), chỉ sắc hơn nhẹ (`0,712` so với `0,683`).
- **M30 (`HAM`, `HAN`, `HAS` — thống nhất toàn bộ bản thảo theo nhãn khoảng CLSI):** Sulfisoxazole có `227` ca kháng (`14,5%`), cefoxitin `142` (`8,5%`), tổng `868` ca kháng; bậc thang 6 thuốc `0,271` so với gộp `0,078` (`3,5×`); giai thừa `0,918 / 0,025`, hiệu chuẩn đắt gấp `10,0×`; 4 phép chữa `r = 0,965` (`boosting 0,229`, phụ thuộc điểm neo rộng); quét độ mạnh trọng số 135 ô (`HAS`, `rho = 1,000`, `r = 0,996`, giá `0,146 / 0,182 / 0,945 / 2,488`, nửa trọng số `0,0357` vs đầy đủ `0,0276`); Mondrian trùng nền 6/6 thuốc và sulfisoxazole có `0` điểm kháng đo chính xác ở `8/8` fold.
- **M31 (`HAT` — đặc trưng mức allele 67 cột và 7 cột danh mục trong mô hình):** Mở rộng mức allele thô (`B`) dính **bẫy chiều cao trong trọng số tỉ số mật độ** — cắt bỏ sót ngoài cohort `70 → 43` nhưng làm sụp Kish `0,162 → 0,075`, nới tập `2,83 → 4,04` mức và mất `22,2` điểm lời gọi chắc (`0,683 → 0,460`). Đối chứng `B_w30` tách rõ phân biệt thật (`15/17` ca `grdA`, tổng `70 → 57`, LOSO `19` không đổi) khỏi sự quá dè dặt do chiều cao. Đưa 7 cột danh mục vào mô hình (`C`) tránh bẫy chiều cao (hẹp `2,73` mức, gọi chắc `0,711` ngoài cohort / `0,804` LOSO, bắt trọn `armA`/`catA`), nhưng vẫn chưa an toàn bằng phép ghép cứng `A + quy tắc` (`43` vs `41`; LOSO `17` vs `15`).
- Sổ cái tích luỹ: **993 phép thử thật, 682 đạt, 311 sai**, cả 5 băng độ tin bảo thủ (`+3,8` đến `+9,5` điểm phần trăm).
