# Kịch bản thuyết trình

Deck: `slides/49_dataset_and_new_architecture.pptx`, 11 trang, slide tiếng Anh.
Thời lượng dự kiến khoảng 14 phút rưỡi nói, chưa tính hỏi đáp.
Cách dùng: phần **Nói** là lời thoại, đọc trôi được luôn. Phần *Ghi chú* là việc tay và việc mắt, đừng đọc lên.

---

## Trang 01. Bìa

*Khoảng 30 giây. Đứng yên, chưa bấm chuyển trang vội.*

**Nói.**
Em chào thầy. Hôm nay em báo cáo ba phần.

Phần đầu em xin nói kỹ về bộ dữ liệu, vì có mấy chi tiết trong đó mà đợt trước em chưa nói rõ, và chính mấy chi tiết đó quyết định cách đọc toàn bộ kết quả phía sau.

Phần hai là tóm tắt lại báo cáo tuần trước, em giữ nguyên slide cũ, chỉ lấy ba trang cốt lõi.

Phần ba là kiến trúc mới em đề xuất và chạy trong tuần này, gồm một trang sơ đồ và một trang kết quả.

Em xin bắt đầu từ dữ liệu.

---

## Trang 02. Dữ liệu từ đâu ra

*Khoảng 90 giây. Chỉ tay theo từng đoạn, đừng đọc hết chữ trên màn hình.*

**Nói.**
Dữ liệu gốc là của bài báo năm 2025 trên tạp chí Engineering, em để sẵn đường dẫn ở cuối trang.

Kiểu hình kháng thuốc lấy từ NARMS Now, là hệ thống giám sát kháng kháng sinh quốc gia của CDC Hoa Kỳ. Toàn bộ mẫu là Salmonella Typhimurium, phân lập từ bệnh nhân ở Mỹ. Nghĩa là dữ liệu thật, không phải dữ liệu mô phỏng, nhưng cũng chỉ là một serovar thôi, chỗ này lát nữa em sẽ quay lại vì nó là giới hạn nặng nhất của cả bài báo gốc lẫn của em.

Người ta giữ lại những mẫu vừa có kết quả kháng sinh đồ vừa có bộ gen giải trình tự đạt chuẩn, cuối cùng còn đúng 1.167 mẫu.

Từ 1.167 bộ gen đó, Roary dựng pangenome ra ma trận 20.515 nhân 1.167. Bỏ đi các gene lõi mà bộ gen nào cũng có, vì những gene đó không phân biệt được gì, thì còn 18.125 cột. Đây là ma trận gene phụ trợ, và đây là đầu vào chính của em.

Song song đó còn một ma trận SNP lõi 126.087 vị trí, cộng với bộ 50 marker mà nhóm tác giả tự chọn. Các đợt trước của dự án em đã đo cả ba, và ma trận gene phụ trợ cho tín hiệu mạnh nhất, nên lần này em chỉ dùng nó.

Một điều cần nhớ: mỗi ô của ma trận đó chỉ là 0 hoặc 1. Có mang cụm gene đó hay không mang. Không có số bản sao, không có vị trí trên nhiễm sắc thể. Thông tin rất thô.

*Nếu thầy hỏi vì sao chọn 5 thuốc: vì chỉ 5 thuốc này đủ số ca kháng để học, các thuốc còn lại quá ít ca dương.*

---

## Trang 03. Nhãn theo từng kháng sinh

*Khoảng 90 giây. Đây là trang quan trọng nhất của phần dữ liệu, nói chậm lại.*

**Nói.**
Bảng này là số mẫu nhạy, trung gian và kháng của từng thuốc, ba cột đầu em lấy từ bảng S1 trong phụ lục bài báo gốc.

Chỗ em muốn thầy để ý là cột thứ tư. Đó mới là nhãn nhị phân thật sự đưa vào mô hình, và nó bằng trung gian cộng kháng, chứ không phải chỉ cột kháng.

Em kiểm lại từng thuốc với ma trận nhãn trong kho thì đúng như vậy. AUG trong bài báo ghi 71 ca kháng, nhưng nhãn thật mà mô hình nhìn thấy là 139, vì có 68 ca trung gian được xếp vào lớp dương. CHL là 126 chứ không phải 115. FOX là 71 chứ không phải 63.

Em nói chỗ này ra vì hai lý do. Thứ nhất, nếu thầy đối chiếu số của em với bảng trong bài báo mà thấy lệch thì đây là nguyên nhân, không phải em tính sai. Thứ hai, về mặt lâm sàng thì gộp trung gian vào nhóm dương là chọn thiên về an toàn, tức là thà cảnh báo nhầm còn hơn bỏ sót.

Và con số cuối cùng cần nhớ cho cả buổi hôm nay: lớp dương chỉ chiếm từ 6,1 phần trăm đến 17,1 phần trăm. Dữ liệu lệch rất nặng. Nên accuracy ở đây là một thang dễ, còn F1 và recall trên lớp dương mới là thang đáng tin. Trang sau em sẽ chứng minh bằng số.

---

## Trang 04. Nhìn kỹ ma trận gene phụ trợ

*Khoảng 100 giây. Đây là trang giải thích vì sao phải đổi kiến trúc, nói kỹ hai dòng cuối bảng.*

**Nói.**
Bảng này là em đo trực tiếp trên ma trận, không lấy lại từ bài báo.

18.125 cột, nhưng mỗi bộ gen chỉ có mặt khoảng 2.238 gene, tức là ma trận thưa, mật độ chỉ 12,4 phần trăm.

Dòng thứ tư là chỗ đáng chú ý. Có 7.504 cột chỉ xuất hiện ở đúng một bộ gen duy nhất. Một gene mà cả cohort chỉ một mẫu có thì gần như chắc chắn là nhiễu lắp ráp chứ không phải tín hiệu học được, nên em loại. Sau khi lọc giữ lại những gene có tần suất từ 1 đến 99 phần trăm thì còn 4.073 cột, và mỗi bộ gen có khoảng 884 gene nằm trong dải đó.

Bây giờ là phần quan trọng nhất. Cohort này gần như một dòng, các bộ gen giống nhau rất nhiều.

Ở cách biểu diễn cũ, tức là mô hình đồ thị trên 810 protein, hai bộ gen bất kỳ chỉ khác nhau trung bình 27,9 trên 744 phần tử. Tỉ lệ 0,0376. Nghĩa là gần 96 phần trăm là giống nhau. Khi mình lấy trung bình để đọc ra một vectơ cho cả bộ gen, thì phần khác biệt chỉ còn chưa tới 4 phần trăm độ lớn, gần như bị xóa sạch. Đó chính là lý do mô hình cũ dự đoán toàn nhãn nhạy, em đã trình bày ở báo cáo trước.

Còn trên dải gene phụ trợ này, hai bộ gen khác nhau trung bình 563,6 trên 884 phần tử. Tỉ lệ 0,6375. Lớn gấp khoảng 17 lần.

Kết luận em rút ra từ con số này, và nó định hướng toàn bộ phần sau: vấn đề không nằm ở chỗ chọn lớp mạng nào, mà nằm ở chỗ biểu diễn cái gì. Mô hình đồ thị cũ chỉ chạm được 812 trong 18.125 cột, vì chỉ chừng đó cột ánh xạ được sang protein trong STRING. Mở rộng độ phủ mới là việc đáng làm.

---

## Trang 05. Cách chia tập và vì sao accuracy là thang dễ

*Khoảng 80 giây. Chỉ vào cột cuối cùng khi nói đoạn thứ hai.*

**Nói.**
Chia 816 huấn luyện, 117 validation, 234 test. Phân tầng riêng theo từng thuốc, nên phép chia của AMP không giống phép chia của FOX. Em giữ y nguyên cách chia của mọi nhánh trước trong dự án để kết quả còn so sánh được với nhau.

Quy trình thì train để học, validation để chọn checkpoint và chọn cấu hình, còn test chỉ chạy đúng một lần sau khi đã chốt xong mọi thứ.

Thầy để ý giúp em là validation chỉ có từ 7 đến 20 ca dương thôi. Ít như vậy thì mọi chênh lệch nhỏ đo trên validation đều phải coi là nhiễu, em sẽ không đi kết luận gì từ những chênh lệch đó.

Cột cuối cùng là phần em muốn nhấn. Đó là accuracy của một mô hình không học gì cả, chỉ luôn luôn trả lời là nhạy. Trung bình nó đã đạt 0,8966. Riêng AXO và FOX thì đạt 0,9402.

Nghĩa là accuracy ở bài toán này nghe cao thì cao, nhưng phần lớn là cho không. Vì vậy em có báo cáo accuracy, nhưng chỉ để đặt cạnh mức sàn này, chứ không đặt cạnh bất cứ con số nào của bài báo. Lý do là bài báo gốc không công bố accuracy, họ nói rõ vì nhãn lệch lớp nên họ đánh giá bằng F1. Thang chính của em vẫn là F1, recall và tỉ lệ bỏ sót ca kháng.

---

## Trang 06. Một mẫu cụ thể, và chiều dài protein nằm ở đâu

*Khoảng 80 giây. Đây là trang chốt phần dữ liệu. Chỉ vào bảng trên trước, bảng dưới sau.*

**Nói.**
Nãy giờ em toàn nói số trung bình trên cả 1.167 mẫu. Trang này em lấy đúng một chủng ra, để thầy thấy một mẫu thật thì trông như thế nào.

Chủng này em không chọn bằng tay. Em đặt quy tắc rồi để máy chọn: kháng cả năm thuốc, nằm trong tập huấn luyện của cả năm thuốc, và có số gene ở mức trung vị trong nhóm đó. Đặt quy tắc như vậy để ví dụ không đụng vào tập validation hay tập test.

Bảng trên là toàn bộ những gì dự án có về chủng đó. Nó mang 2.339 cột gene phụ trợ trên tổng 18.125. Sau khi lọc tần suất thì 989 cột nằm trong dải dùng được. Trong số đó chỉ 730 cột ánh xạ được sang protein trong STRING, trên từ vựng 810 protein. Đồ thị riêng của chủng này có 16.991 cạnh.

Bảng dưới là chỗ thầy hỏi. Mỗi node trong mô hình đồ thị cũ chỉ có đúng ba con số, em lấy ba protein ra làm ví dụ.

Bậc của node là số protein khác nối vào nó trong chính chủng này. Điểm STRING trung bình là độ tin cậy trung bình của những cạnh đó. Còn chiều dài protein là số axit amin: marA 144, acrD 1.037, barA 918.

Chiều dài đó lấy từ đâu ra. Lấy từ file thông tin protein của STRING, phần taxon 99287, tức là bộ protein tham chiếu của chủng Salmonella Typhimurium LT2, cột tên là protein_size. Nó là chú giải sẵn có, không phải thứ em đo trên từng mẫu.

Và đây là điều em muốn thầy nhớ ở trang này. Con số chiều dài là thuộc tính của protein tham chiếu, không phải của chủng này. marA dài 144 axit amin ở cả 1.167 bộ gen, không mẫu nào khác mẫu nào. Cả 810 protein cộng lại cũng chỉ có 484 giá trị chiều dài khác nhau.

Nghĩa là trong ba đặc trưng node đó, không có đặc trưng nào thật sự đo chủng này. Thứ duy nhất thay đổi giữa các mẫu là protein nào có mặt. Bậc và điểm trung bình chỉ đổi theo, vì hàng xóm biến mất thì bậc giảm. Đó là toàn bộ đầu vào của nhánh đồ thị cũ, và nó khớp với con số 0,0376 em vừa nói ở trang trước.

---

## Trang 07. Đặc trưng node đã bổ sung

*Khoảng 60 giây. Từ đây là ba trang slide cũ, nói nhanh hơn.*

**Nói.**
Ba trang tiếp theo là báo cáo tuần trước, em giữ nguyên slide cũ nên nó bằng tiếng Anh, em xin tóm tắt lại thôi.

Lúc đó mô hình đồ thị chỉ có ba đặc trưng cho mỗi node: bậc của node trong đồ thị, điểm STRING trung bình của các cạnh nối vào nó, và chiều dài protein tham chiếu.

Ba con số đó là thuộc tính của protein, không nói được protein nào là protein nào. Nên em thêm một vectơ danh tính 16 chiều cho mỗi protein, học trong lúc huấn luyện. Từ vựng là 806 protein cộng một ký hiệu cho protein lạ. Đầu vào mỗi node đi từ 3 chiều lên 19 chiều.

Em cho phép chiếu của phần danh tính khởi tạo bằng 0, nên ở bước đầu tiên mô hình mới cho logit trùng khít với mô hình cũ. Như vậy mọi cải thiện sau đó là do huấn luyện chứ không phải do khởi tạo khác nhau.

---

## Trang 08. Kiến trúc đồ thị có danh tính protein

*Khoảng 60 giây.*

**Nói.**
Đây là sơ đồ của mô hình đó. Đầu vào 19 chiều, hai lớp tích chập đồ thị lên 128 chiều, gộp trung bình toàn đồ thị thành một vectơ 128 chiều, rồi hai lớp tuyến tính ra một logit.

Số tham số đi từ 25.345 lên 40.305.

Chỗ em muốn thầy nhớ là bước gộp trung bình ở góc phải, vì đúng chỗ đó là chỗ hỏng mà em đã nói ở trang 04, và cũng là chỗ em thay đổi trong kiến trúc mới.

---

## Trang 09. Kết quả validation trên AMP

*Khoảng 70 giây.*

**Nói.**
Đây là kết quả trên AMP, 117 mẫu validation, trong đó 20 ca kháng, ngưỡng 0,5.

Mô hình đồ thị ba đặc trưng cho F1 0,5517, recall chỉ 0,4. Thêm danh tính protein vào thì F1 lên 0,9231, recall 0,9.

Nhưng dòng dưới cùng mới là dòng em phải nói thật. Hồi quy logistic thường, chạy trên vectơ hiện diện của 810 protein, cho F1 0,8947 và AP cao hơn cả mô hình đồ thị.

Nghĩa là tới thời điểm đó, phần cải thiện là nhờ cho mô hình biết gene nào đang có mặt, chứ chưa chứng minh được là nhờ cấu trúc đồ thị. Em đã chạy thêm ba phép kiểm chứng độc lập, gồm bỏ toàn bộ cạnh, kiểm định chéo lồng nhau, và 50 lần hoán vị cạnh, cả ba đều nói đồ thị protein không mang thông tin dự đoán đo được.

Đó là lý do tuần này em đổi hẳn cách biểu diễn, chứ không đi chỉnh thêm lớp mạng nữa.

---

## Trang 10. Kiến trúc mới

*Khoảng 90 giây. Đi theo sáu ô trong sơ đồ, theo chiều mũi tên.*

**Nói.**
Ý tưởng một câu: coi một bộ gen là một tập hợp các gene đang có mặt, chứ không phải một đồ thị, và cũng không phải một vectơ 18.125 chiều.

Đi theo sơ đồ. Ô thứ nhất, mỗi bộ gen là một tập khoảng 884 gene, lấy trên từ vựng 4.073 cột đã lọc tần suất. Từ vựng này em tính riêng trên tập train của từng thuốc, nên không có rò rỉ.

Ô thứ hai, mỗi gene được gán một vectơ 64 chiều. Vectơ này em học từ ma trận đồng xuất hiện của các gene, bằng thông tin tương hỗ theo điểm dương rồi phân rã trị riêng. Bước này không dùng nhãn, chỉ dùng dữ liệu train. Ý tưởng là những gene hay đi cùng nhau, ví dụ cùng nằm trên một plasmid, thì sẽ có vectơ gần nhau.

Ô thứ ba, thay vì lấy trung bình, em cho mô hình học một trọng số cho mỗi gene, các trọng số cộng lại bằng một trong phạm vi từng bộ gen. Đây chính là chỗ sửa cái hỏng ở trang 04: phép trung bình thì bắt buộc phải chia đều, nên phần khác biệt 4 phần trăm bị chìm; còn attention thì được phép dồn trọng số vào đúng những gene khác nhau.

Ba ô dưới là tổng có trọng số thành vectơ 64 chiều, chuẩn hóa, qua một lớp ẩn 64 sang 32, rồi cộng với một đường tuyến tính rộng chạy thẳng trên vectơ hiện diện.

Đường rộng đó em để có chủ đích. Nhờ nó mà mô hình chứa hồi quy logistic như một trường hợp riêng, nên nhánh attention chỉ phải học phần dôi ra. Và nhờ nó mà em đo được riêng phần đóng góp của attention, lát nữa có số.

Cả mô hình khoảng 10.247 tham số, bằng chừng 40 phần trăm mô hình đồ thị cũ.

---

## Trang 11. Kết quả

*Khoảng 120 giây. Đây là trang cuối, đừng vội. Đọc xong hai dòng đầu thì dừng một nhịp rồi mới sang phần kết quả âm.*

**Nói.**
Bảng này là trung bình của 5 kháng sinh, trên tập test, và em xin nhấn là test chỉ chạy đúng một lần, sau khi đã chốt cấu hình trên validation theo một quy tắc viết ra giấy trước khi chạy.

Dòng một là mô hình đồ thị bản gốc, F1 0,0942, gần như đoán toàn nhãn nhạy. Dòng hai là sau khi em sửa bước đọc ra ở báo cáo trước, 0,6767. Dòng bốn là mô hình mới, 0,8543.

Cột em quan tâm nhất là cột cuối, tỉ lệ bỏ sót ca kháng. Từ 0,3381 xuống 0,1637. Tức là trong số ca kháng thật, tỉ lệ bị mô hình đọc nhầm thành nhạy giảm đi một nửa. Về lâm sàng thì đây mới là cột có ý nghĩa, vì bỏ sót một ca kháng nghĩa là kê một kháng sinh không có tác dụng.

Trên validation, số ca kháng thật nhận đúng đi từ 44 lên 54 trên tổng 61, và không thuốc nào bị giảm. Đây là điều kiện em tự đặt ra từ đầu, nếu có thuốc nào giảm thì em đã không được phép gọi đây là cải tiến.

Accuracy của em là 0,9709, và như đã nói ở trang 05, con số này phải đọc kèm mức sàn 0,8966. Để chứng minh mô hình không ăn may nhờ đoán nhạy, em tính thêm balanced accuracy, được 0,9114. Em không đặt con số này cạnh bài báo gốc, lý do em đã nói ở trang 05.

Bây giờ em xin nói phần kết quả âm, và em nghĩ phần này quan trọng không kém.

Thứ nhất, mô hình mới chỉ ngang bằng hồi quy logistic chạy trên đủ 18.125 cột, xem dòng ba. Chênh AP trung bình chỉ 0,0045, và kiểm định McNemar không có ý nghĩa ở cả 5 thuốc. Nên em không được phép nói kiến trúc này tốt hơn mô hình tuyến tính. Nó chỉ là ngang.

Thứ hai, phần học biểu diễn gene bằng PPMI là null. Em có một cấu hình đối chứng, xáo ngẫu nhiên việc gán vectơ cho gene, và nó cho kết quả tương đương. Nghĩa là cái giúp mô hình chạy được là attention và đường rộng, chứ không phải vectơ gene mà em kỳ vọng.

Dòng cuối trang là phép đo tách riêng: cấu hình chỉ có đường rộng cho F1 0,8358, nên riêng attention đóng góp thêm 0,0186.

Em xin kết lại. Việc đã làm được là chẩn đoán đúng nguyên nhân bằng số đo, rồi sửa đúng chỗ đó, và kết quả đi từ gần như vô dụng lên ngang mốc tuyến tính mạnh nhất. Việc chưa làm được là vượt qua mốc đó.

Hướng tiếp theo em đã viết sẵn kế hoạch nhưng chưa chạy, là đánh giá theo kiểu bỏ ra cả một dòng phát sinh loài, và thử chuyển sang serovar khác. Vì toàn bộ kết quả hôm nay vẫn đo trên một phép chia ngẫu nhiên của một cohort gần như một dòng, nên nó vẫn chịu đúng cái rò rỉ cấu trúc quần thể mà bài báo gốc cũng chịu. Em nghĩ đó mới là chỗ kiến trúc này có cơ hội tạo ra đóng góp thật.

Em xin hết. Em cảm ơn thầy.

---

# Chuẩn bị hỏi đáp

**Mô hình phức tạp vậy mà chỉ ngang hồi quy logistic, thì làm nó để làm gì.**
Dạ đúng là về điểm số thì chỉ ngang. Giá trị của đợt này là ở chỗ khác. Thứ nhất, nó cho em một phép đo giải thích được vì sao nhánh đồ thị hỏng, chứ không phải đoán. Thứ hai, mô hình mới nhận đúng nhiều ca kháng hơn trên validation, 54 so với 51 của hồi quy logistic, dù chênh lệch đó chưa có ý nghĩa thống kê. Thứ ba, nó chỉ có khoảng 10.000 tham số, và nó mở ra chỗ để thử chuyển sang serovar khác, là chỗ mô hình tuyến tính trên 18.125 cột sẽ gặp khó vì từ vựng gene đổi. Nhưng ở thời điểm này em không dám nói nó tốt hơn.

**Dữ liệu gần như một dòng thì kết quả còn ý nghĩa gì không.**
Dạ đây là giới hạn nặng nhất và em không chống chế được bằng dữ liệu hiện có. Nó ảnh hưởng y hệt tới bài báo gốc. Cách kiểm đúng là chia theo dòng phát sinh loài, tức là huấn luyện trên các dòng này và kiểm trên dòng chưa từng thấy. Em đã có sẵn kết quả phân cụm dòng trong kho và đã viết kế hoạch, nhưng em chưa chạy vì em muốn chốt kế hoạch trước rồi mới chạy một lần.

**Vì sao không dùng luôn cả 18.125 cột cho mô hình mới.**
Dạ 7.504 cột trong đó chỉ xuất hiện ở đúng một bộ gen. Giữ lại thì mô hình học thuộc mẫu đó chứ không học được quy luật. Em lọc theo tần suất 1 đến 99 phần trăm, và quan trọng là tần suất được tính chỉ trên tập train, nên không rò rỉ. Đường tuyến tính rộng trong mô hình vẫn chạy trên toàn bộ từ vựng 4.073 cột đó.

**Làm sao chắc là không rò rỉ dữ liệu.**
Dạ em có hai kiểm tra đơn vị riêng cho việc này. Một là đảo toàn bộ nhãn và giá trị của validation với test rồi kiểm tra từ vựng không đổi. Hai là kiểm tra vectơ gene chỉ là hàm của dữ liệu train. Ngoài ra em có dựng lại toàn bộ phép tính bằng NumPy để đối chiếu với PyTorch, 25 trên 25 lượt khớp, sai khác mọi chỉ số bằng 0.

**Vì sao tin con số, chạy mấy lần.**
Dạ mỗi cấu hình em chạy một hạt giống ngẫu nhiên, nên đây là giới hạn. Ở nhánh trước em có chạy hai hạt giống và chênh nhau 0,0013, nên em cho rằng phương sai do hạt giống nhỏ so với các chênh lệch em đang bàn. Dù vậy kết luận chính của em là parity, tức là không có cải thiện có ý nghĩa, nên nó không phụ thuộc vào việc chọn hạt giống.

**Vậy so với bài báo gốc thì hơn hay kém.**
Dạ em không so được, và em xin nói rõ vì sao. Bài báo gốc không công bố accuracy. Trong phần kết quả họ ghi là vì nhãn lệch lớp nên họ đánh giá bằng F1. Con số 95 phần trăm mà thầy có thể đã đọc ở đâu đó là của báo chí viết lại, không có trong bài. Nên đặt accuracy của em cạnh con số đó là so hai thứ khác nhau, em đã bỏ phép so đó khỏi slide.

Còn so F1 với F1 thì vẫn không công bằng, vì họ đo bằng kiểm định chéo lặp nhiều lần trên 50 đặc trưng chọn lọc, lại có sinh thêm mẫu lớp thiểu số, còn em đo một lần trên tập test giữ riêng và không sinh thêm mẫu. Sinh thêm mẫu lớp thiểu số trước khi đánh giá thì đẩy F1 lên rất mạnh. Em nghĩ muốn so cho đúng thì phải chạy lại quy trình của họ trên đúng phép chia của em, việc đó em chưa làm.

**Có điểm nào trong bài báo gốc đáng chú ý không.**
Dạ có một điểm em thấy đáng nói. Trong phụ lục của chính họ có bảng so sánh các mô hình, và trên ampicillin thì hồi quy logistic cùng mạng perceptron nhiều lớp của chính họ đều đạt điểm cao hơn mô hình ngôn ngữ lớn mà bài báo đề xuất. Nghĩa là chuyện mô hình phức tạp chỉ ngang mô hình tuyến tính đã có sẵn trong bài gốc. Em nói chỗ này không phải để chê bài báo, mà vì nó cho thấy kết quả parity của em tuần này không phải do em làm hỏng, mà là đặc điểm của bài toán trên bộ dữ liệu này.

**Attention học được gì, có diễn giải được không.**
Dạ em có đo độ tập trung của attention. Hai mươi gene có trọng số cao nhất chỉ chiếm khoảng 1,1 đến 2,1 lần so với mức chia đều. Tức là attention có tập trung, nhưng tập trung nhẹ. Em chưa dám diễn giải thành sinh học, và em nghĩ muốn diễn giải thì cần đối chiếu với danh sách gene kháng thuốc đã biết, đó là việc em chưa làm.

---

# Ghi chú lúc trình bày

Tổng thời gian nói khoảng 14 phút rưỡi. Nếu bị rút ngắn còn khoảng 12 phút rưỡi thì bỏ trang 07 và 08, nói gộp một câu là tuần trước đã thêm danh tính protein vào mô hình đồ thị, rồi nhảy thẳng sang trang 09.

Ba chỗ nên nói chậm hẳn lại: cột thứ tư của trang 03, hai dòng cuối bảng của trang 04, và phần kết quả âm ở trang 11.

Đừng xin lỗi vì kết quả chỉ ngang. Nói thẳng là parity, nói kèm bằng chứng, rồi nói hướng tiếp theo. Một kết quả âm có kiểm chứng tử tế vẫn là một kết quả.

Mọi con số trong kịch bản này lấy từ `results/gr1_gcn/geneset_20261115/` và `results/gr1_gcn/readout_20261114/`, khớp với slide.

---

# Phụ lục. Bài báo gốc đánh giá bằng metric gì

*Phần thêm, không nằm trong 11 trang slide. Chuẩn bị để nếu thầy hỏi tới bài báo gốc thì trả lời được cho chặt. Khoảng 90 giây nếu phải nói.*

**Họ đã làm gì.**
Bài báo You và cộng sự, tạp chí Engineering năm 2025. Quy trình của họ có bốn phần. Chọn đặc trưng hai bước, chi bình phương lọc thô rồi CMIM chọn tinh, lấy ra 50 đặc trưng. Tinh chỉnh một mô hình ngôn ngữ lớn Qwen2 bằng LoRA, họ đặt tên là SARPLLM. Sinh thêm mẫu lớp thiểu số bằng một biến thể SMOTE lượng tử hóa, gọi là QSMOTEN. Và đóng gói thành nền tảng trực tuyến kèm đồ thị tri thức.

**Họ đánh giá bằng gì.**
Bằng F1, và chỉ F1. Trong phần kết quả họ viết rõ: vì nhãn kháng và nhạy lệch nhau nên họ dùng F1 để đánh giá. Cả bài không báo cáo accuracy, không báo cáo AUC, không báo cáo precision hay recall riêng.

**Vậy còn con số 95 phần trăm.**
Con số đó không có trong bài. Nó xuất hiện trên mấy trang tin viết lại về bài báo, đặt tít là độ chính xác 95 phần trăm. Thông cáo báo chí của chính nhà xuất bản thì chỉ nói mô hình đạt F1 cao. Em có kiểm lại toàn văn bài báo, phần kết quả chỉ có một con số dạng phần trăm là lớn hơn 85, mà cũng không gắn với metric nào.

**Vì sao em không đối chiếu số.**
Ba lý do, nói theo thứ tự này.

Một, metric khác nhau. Họ công bố F1, em từng đặt accuracy của em cạnh con số 95 phần trăm kia, đó là so hai thứ khác nhau nên em đã bỏ khỏi slide.

Hai, tập test khác nhau. Họ chia theo cách của họ, em chia theo cách của em. Cùng bộ dữ liệu nhưng không cùng phép thử.

Ba, quy trình đánh giá khác nhau, và đây là chỗ nặng nhất. Họ đo bằng kiểm định chéo lặp nhiều lần, trên 50 đặc trưng đã chọn lọc, lại có bước sinh thêm mẫu lớp thiểu số. Em đo một lần trên tập test giữ riêng, không chọn lọc đặc trưng theo nhãn, không sinh thêm mẫu. Sinh thêm mẫu lớp thiểu số trước khi đánh giá thì đẩy F1 lên rất mạnh, nên dù có đặt F1 cạnh F1 thì hai con số vẫn không cùng thang.

**Điểm đáng chú ý trong phụ lục của họ.**
Trong phụ lục bài báo có một bảng so sánh các mô hình, chỉ cho hai thuốc là ampicillin và cefoxitin. Trên ampicillin, hồi quy logistic và mạng perceptron nhiều lớp của chính họ đều đạt điểm cao hơn mô hình ngôn ngữ lớn mà bài báo đề xuất. Trên cefoxitin thì XGBoost ngang bằng.

Em nói chỗ này không phải để chê bài báo. Em nói vì nó đúng y hệt chuyện em gặp tuần này. Em cũng chỉ ngang hồi quy logistic. Hiện tượng đó không phải do em làm hỏng, mà là đặc điểm của bài toán này trên bộ dữ liệu này: tín hiệu kháng thuốc nằm ở chỗ có hay không có vài gene, quan hệ đó gần như tuyến tính, nên mô hình tuyến tính đã chạm trần sẵn.

**Nếu chỉ được nói một câu.**
Dạ em không tuyên bố hơn hay kém bài báo, vì họ đánh giá bằng F1 trên quy trình khác hẳn quy trình của em. Điều em thấy đáng giá là ngay trong phụ lục của chính họ, mô hình tuyến tính đã ngang mô hình ngôn ngữ lớn, và kết quả của em tuần này nói lại đúng điều đó một lần nữa.

**Nếu thầy hỏi nguồn.**
Dạ em đọc toàn văn bài trên trang của tạp chí và bảng phụ lục trong file mmc1 kèm theo bài. Trang tạp chí có một dòng ghi bài đã bị rút, nhưng ô ngày để trống và các đường dẫn tới thông báo rút đều trỏ về chỗ rỗng, em tra Crossref thì không có thông báo rút nào. Em kết luận đó là ô mẫu chưa điền, bài vẫn bình thường.
