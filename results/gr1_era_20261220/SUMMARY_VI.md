# Đêm thứ ba mươi ba (20/12/2026): cần bao nhiêu nhãn của chính mình, đợt FC tới FF

Chốt trước: `PREREGISTRATION_FC.md` tới `_FF.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 12 phép thử thật, 3 sai, 4 không phải phép thử.** Độ tin trung bình 60,6 phần trăm, dự báo 4,7 lần trượt.

## Câu hỏi của đêm nay

Đêm thứ ba mươi hai chốt rằng danh mục phải soát **trên chính quần thể sẽ áp dụng**. Câu kế tiếp là câu thực dụng nhất của cả dự án: **phải có bao nhiêu
bộ gen có nhãn thì phép soát mới ăn**. Câu trả lời hóa ra không phải một con số, mà là một công thức: nó được đặt bởi **độ hiếm** của họ gene cần bắt, và
bị đổi rất mạnh bởi **cách lấy mẫu**.

## Đợt FC: đúng bằng độ hiếm, không hơn

Toàn bộ phần lãi của phép soát ngoài nằm ở việc bỏ **(AXO, blaHERA)**, và phép soát chỉ dám bỏ khi có từ **10** bộ gen mang họ ấy **một mình**. Toàn
cohort có **23** bộ gen như thế trên 2.518.

| cỡ mẫu | tỉ lệ thấy, 50 lần bốc | kỳ vọng siêu bội |
|---|---|---|
| 400 | 0,00 | 0,00 |
| 600 | 0,00 | 0,03 |
| 800 | 0,16 | 0,16 |
| 1.000 | 0,36 | 0,43 |
| 1.200 | 0,74 | 0,73 |
| 1.500 | 0,96 | 0,96 |

Đường thật bám đường siêu bội trong vòng **0,072** ở mọi cỡ, nên chuyện này **thuần túy là chuyện hiếm**: muốn thấy thì phải gom đủ mười, không có cơ chế
nào khác. **N50 bằng 1.200** và **N90 bằng 1.500**, tức gần **ba phần năm** cả cohort cho đúng một họ gene.

FC1, FC3, FC4 đạt. **FC2 trượt** đúng ở biên: em đoán N90 trên 1.500, nó bằng đúng 1.500.

## Đợt FD: ngưỡng mười là một vách đá

Chia đôi cố định, soát trên nửa A rồi chấm trên nửa B: **không một lần bốc nào** trong 140 lần, ở mọi cỡ tới 1.259, đổi được dù chỉ một ô. FD1, FD2, FD4
đạt. **FD3 em chấm là không phải phép thử**: nó nói "mỗi khi có cải thiện thì..." mà không hề có cải thiện nào, nên tập cần kiểm là tập rỗng.

### Phần làm sau: con số ấy là của riêng một phép chia

Lý do không phải "soát vô dụng" mà là nửa A của hạt giống 2026 chỉ chứa **9** bộ gen mang blaHERA một mình, **thiếu đúng một** so với ngưỡng 10. Chạy
lại với mười hạt giống khác:

| | số phép chia |
|---|---|
| nửa A gom đủ 10 bộ gen đơn | 7 trên 10 |
| phép soát bỏ được blaHERA | **đúng 7 phép chia ấy** |

Trung vị số ô sai sau khi soát là **42,5** so với **53** của danh mục chuẩn. Vậy với một nửa cohort (1.259 bộ gen), phép soát ăn chừng bảy lần trên mười,
đúng như đường siêu bội của đợt FC nói. Con số "không bao giờ cải thiện" của đợt FD phải đọc kèm câu này.

## Đợt FE: cách lấy mẫu đổi mọi thứ, và em đặt sai cỡ

**Ba trên bốn dự đoán của đợt này không có đơn vị để chạy.** Bản chốt đặt cỡ so sánh là 800 bộ gen cho mẫu một serovar, mà serovar lớn nhất của cohort
ngoài chỉ có **349**. Em đã ghi vào bộ nhớ phương pháp đúng cái lỗi này sau đêm thứ hai mươi bảy, rồi lặp lại nó ở đây: **đếm số đơn vị trước khi chốt**.
FE1, FE3, FE4 ghi là không phải phép thử.

**FE2 trượt**, và trượt rất mạnh. Em đoán mẫu tích theo thời gian cần **nhiều** bộ gen hơn mẫu ngẫu nhiên:

| cỡ 800, 50 lần bốc | tỉ lệ thấy |
|---|---|
| mẫu ngẫu nhiên | 0,06 (kiểm lại với 200 lần bốc: **0,150**, khớp kỳ vọng 0,162) |
| mẫu theo thời gian, lấy bộ gen cũ nhất | **1,00** |

### Phần làm sau: vì sao

23 bộ gen mang blaHERA một mình **không rải đều**. Chúng nằm ở **Saintpaul 12, Heidelberg 10, Newport 1**, và ở các năm **2006 tới 2012**, trong đó 17
bộ ở 2006 tới 2009. Nên 800 bộ gen **cũ nhất** chứa **20** trong 23 bộ, trong khi 800 bộ gen ngẫu nhiên chỉ kỳ vọng **7,3**.

Chạy lại phép so một serovar ở cỡ **200**, là cỡ lớn nhất mà cả tám serovar đều đủ: chỉ **Saintpaul** từng thấy (4 trên 50 lần), bảy serovar còn lại
**không bao giờ**, và mẫu ngẫu nhiên tám serovar cỡ 200 cũng không bao giờ. Nghĩa là mẫu hẹp **thắng** mẫu rộng khi cái cần bắt nằm đúng trong chỗ hẹp ấy.

## Đợt FF: quy tắc chung cho cả danh mục

| | số cặp |
|---|---|
| soát được, tức có từ 10 bộ gen mang một mình | **11 trên 20** |
| không soát được ở bất kỳ cỡ mẫu nào trong cohort này | **9 trên 20** |
| trong số soát được, bị phép soát thật sự động vào | **1** |

Cỡ mẫu cần (để đạt xác suất 0,90) đi từ **40** bộ gen cho (TET, tet) tới **1.770** cho (AMP, blaHERA), trung vị **250**. Trung vị đếm đơn của 20 cặp là
**20**.

**FF1 trượt** (em đoán dưới một nửa soát được; là 11 trên 20). FF2, FF3, FF4 đạt.

## Em đoán sai ở đâu

- **FE1, FE3, FE4 không phải phép thử, và đó là lỗi của em.** Em đặt cỡ 800 cho mẫu một serovar mà không đếm trước serovar lớn nhất có bao nhiêu. Đây
  đúng là bài học em đã ghi vào bộ nhớ sau đêm thứ hai mươi bảy, và em vẫn lặp lại. Lần sau, mọi cỡ mẫu trong bản chốt phải kèm một dòng chứng minh rằng
  dữ liệu có đủ.
- **FE2:** em đoán mẫu theo thời gian kém hơn mẫu ngẫu nhiên. Nó tốt hơn tuyệt đối, vì thứ cần bắt nằm gọn trong quá khứ.
- **FC2 và FF1:** hai lần lệch ở biên, một lần đúng bằng ngưỡng, một lần 11 so với 10.

## Kết luận của đêm

Câu "cần bao nhiêu bộ gen có nhãn" **không có câu trả lời độc lập với quần thể**. Nó được đặt bởi hai thứ: họ gene cần bắt **hiếm đến đâu** trong quần
thể của bạn, và cách bạn lấy mẫu có **dồn vào chỗ chứa nó** hay không. Ở cohort này, cho đúng một họ gene, mẫu ngẫu nhiên cần chừng 1.200 bộ gen để ăn
một nửa số lần, mẫu theo thời gian cần 800 để ăn mọi lần, và mẫu một serovar đúng chỗ cần 200 để thỉnh thoảng ăn.

Và quy tắc chung: **9 trên 20 cặp của danh mục không thể soát được ở bất kỳ cỡ mẫu nào trong cohort này**. Không soát được không có nghĩa là sai, nó có
nghĩa là **không biết**, và bản giao phải nói ra điều đó thay vì để người đọc tưởng danh mục đã được kiểm toàn bộ.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **954 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này đếm lại số bộ gen mang một họ gene **một mình** bằng vòng
lặp viết riêng thay vì qua `K.audit`, tính thẳng phân phối siêu bội để đối chiếu đường thấy, và kiểm rằng bảy phép chia có đủ mười bộ gen đơn đúng là bảy
phép chia bỏ được blaHERA. Console: `results/gr1_era_20261220/verify_console.txt`.
