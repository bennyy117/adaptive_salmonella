# Đêm thứ bốn mươi mốt (29/12/2026): mười ba lượt giải trình tự bị xoay một vị trí, và bộ gen "không phải Salmonella" là Salmonella phân loài IIIa

Chốt trước: `PREREGISTRATION_FW_FZ.md`, viết xong trước khi mở bất kỳ bản ghi BV-BRC nào ngoài cohort, trước khi lấy BioSample và lượt chạy ENA, và
trước khi đối chiếu MLST với đợt FU. **14 dự đoán, 12 phép thử thật, 5 sai**; độ tin trung bình của 12 phép thử 53,8 phần trăm.

## Kết quả chính, một đoạn

Mô hình "trượt một vị trí" của đêm trước đã đoán đúng **bộ gen của hai bản ghi em chưa từng mở**: bộ gen của 590.12894 và của 590.12898 đều là
Enteritidis, đúng serovar ghi của bản ghi kế tiếp (FW1, FW2; mỗi dự đoán chỉ có chừng 5 phần trăm cơ hội đúng ngẫu nhiên). Đọc tiếp danh sách lượt chạy
của dự án (hậu nghiệm), chuỗi hiện ra trọn vẹn: **mười ba lượt chạy liền nhau của một lô FDA CVM năm 2012** (SRR3664702 tới SRR3664714, mẫu thịt bán lẻ
của NARMS) có bộ gen khớp serovar ghi của **lượt kế tiếp ở cả 13 trên 13**, và bộ gen của lượt cuối vòng về đúng serovar của lượt đầu; bộ gen khớp bản
ghi của chính nó chỉ 1 trên 13 (một trùng hợp vì hai mẫu IIIa đứng liền nhau). Đó là dấu của một bảng mẫu bị xoay một hàng trong một nhóm giải trình tự.
Serovar và kháng sinh đồ đi cùng tên chủng; bộ gen thì lệch một bậc, nên mỗi ô sai của luật trong lô này (ba bộ gen có ô sai) là hệ quả trực tiếp của
phép xoay. MLST, cách định type chuẩn, đồng ý với phép gọi k-mer: mọi bản ghi lệch phân giải được đều lệch MLST (10 trên 10 theo quy tắc đã chốt, 14 trên
14 theo quy tắc đa số), so với 4 trên 2.377 ở bản ghi không lệch. Và hai bộ gen em gọi là "không phải *Salmonella*" ở đêm thứ ba mươi tư và ba mươi chín
thật ra là ***Salmonella* phân loài IIIa (arizonae)**: chứa 80 phần trăm k-mer của bộ gen tham chiếu arizonae, so với 18 phần trăm của LT2 và 1,5
phần trăm của *E. coli*.

## Từng dự đoán

| Mã | Dự đoán | Tin | Kết quả |
|---|---|---|---|
| FW1 | Bộ gen 590.12894 là Enteritidis | 50 | **Đạt**: đa số Enteritidis, gần nhất cách 0,00038 |
| FW2 | Bộ gen 590.12898 là Enteritidis | 50 | **Đạt**: đa số Enteritidis, gần nhất cách 0,00072 |
| FW3 | Bản ghi 590.12894 ghi Saintpaul | 40 | **Trượt**: ghi Typhimurium var. 5- (xem dưới) |
| FW4 | Bộ gen 590.12897 khớp serovar ghi của 590.12898 | 45 | Không phải phép thử: bộ gen dưới 100.000 k-mer, serovar ghi ngoài bảng |
| FW5 | Ngoài đoạn, bản ghi ngoài cohort khớp chính mình ít nhất 80 phần trăm | 70 | Không phải phép thử: không bản ghi nào có serovar bảng |
| FX1 | Bản ghi lệch FU phân giải được lệch MLST ít nhất 70 phần trăm | 65 | **Đạt**: 10 trên 10 |
| FX2 | Bản ghi không lệch FU lệch MLST nhiều nhất 2 phần trăm | 70 | **Đạt**: 4 trên 2.377 |
| FX3 | Bản ghi lệch theo quy tắc đa số lệch MLST ít nhất 70 phần trăm | 60 | **Đạt**: 14 trên 14 |
| FX4 | Lệch MLST hay gặp hơn ở bộ gen có ô sai | 55 | **Trượt**: 1 trên 68 so với 13 trên 2.319, p 0,33 |
| FY1 | Lượt chạy thuộc đúng BioSample của bản ghi | 70 | **Đạt**: 8 trên 8 |
| FY2 | Serovar ở BioSample trùng BV-BRC | 75 | **Đạt**: 8 trên 8 |
| FY3 | 590.12643 và 590.12896 cùng lượt chạy hoặc cùng BioSample | 30 | **Trượt**: khác cả hai |
| FZ1 | Hai bộ gen 36.600 k-mer là *E. coli* | 55 | **Trượt**: chứa 1,5 phần trăm k-mer *E. coli* |
| FZ2 | Hai bộ gen ấy là chủng kiểm chuẩn ATCC 25922 | 25 | **Trượt**: chứa 1,3 phần trăm |

Vì sao FW3 trượt mà mô hình vẫn đúng: em dự đoán bằng serovar đa số trong tám serovar của bảng, nên bộ gen 590.12893 (193 nghìn k-mer LT2) bị gán
Saintpaul. Thật ra đó là bộ gen **Typhimurium** (ST19, như mọi bản ghi Typhimurium trong cửa sổ), và bản ghi 590.12894 ghi đúng Typhimurium. Em chấm
FW3 trượt theo đúng chữ đã chốt. FX4 trượt vì phần lớn bản ghi lệch ở bộ gen có ô sai mang ST của serovar ngoài bảng (ST19 Typhimurium, ST869 IIIa),
nên quy tắc phân giải bằng chính cohort không gán được serovar cho chúng; đó là giới hạn của quy tắc, không phải chuyện MLST bất đồng với k-mer.
FY1 và FY2 đạt nghĩa là cơ sở dữ liệu không làm lệch gì: lượt chạy mang tên chủng nào thì thuộc BioSample của chủng ấy, và serovar ở BioSample trùng
BV-BRC. Phép xoay vì thế nằm **trước** khi nộp lên cơ sở dữ liệu: đọc mang nhãn chủng N39850 chứa DNA của chủng N39851, hoặc bảng metadata đã lệch
một hàng so với tên chủng; dữ liệu công khai không cho phân biệt hai khả năng ấy.

## Chuỗi xoay (hậu nghiệm, `fw_ena_du_an_console.txt`, `part_fw_hau_nghiem_console.txt`)

| lượt chạy | chủng | bản ghi | serovar ghi | ST của bộ gen | kiểu bộ gen | serovar ghi của lượt kế tiếp |
|---|---|---|---|---|---|---|
| SRR3664702 | CVM N39589 | 28901.8768 | Infantis | 869 | IIIa | IIIa 18:z4,z23:- |
| SRR3664703 | CVM N39847 | 590.12892 | IIIa 18:z4,z23:- | 15 | Heidelberg | Heidelberg |
| SRR3664704 | CVM N39848 | 590.12893 | Heidelberg | 19 | Typhimurium | Typhimurium var. 5- |
| SRR3664705 | CVM N39849 | 590.12894 | Typhimurium var. 5- | 11 | Enteritidis | Enteritidis |
| SRR3664706 | CVM N39850 | 590.12895 | Enteritidis | 15 | Heidelberg | Heidelberg |
| SRR3664707 | CVM N39851 | 590.12896 | Heidelberg | 869 | IIIa | IIIa 18:z4,z23:- |
| SRR3664708 | CVM N39852 | 590.12897 | IIIa 18:z4,z23:- | 869 | IIIa | IIIa 18:z4,z23:- |
| SRR3664709 | CVM N39853 | 590.12898 | IIIa 18:z4,z23:- | 11 | Enteritidis | Enteritidis |
| SRR3664710 | CVM N39854 | 590.12899 | Enteritidis | 27 | Saintpaul | Saintpaul |
| SRR3664711 | CVM N39855 | 590.12900 | Saintpaul | 1973 | Enteritidis (k-mer) | Enteritidis |
| SRR3664712 | CVM N39856 | 590.12901 | Enteritidis | 152 | Kentucky | Kentucky |
| SRR3664713 | CVM N39857 | 590.12902 | Kentucky | 15 | Heidelberg | Heidelberg |
| SRR3664714 | CVM N39858 | 590.12903 | Heidelberg | 32 | Infantis | (vòng về lượt đầu) Infantis |

Lượt đầu là một mẫu sườn heo (N39589) nằm ngoài dãy số N39847 tới N39858, và lượt kế sau nhóm (SRR3664715) mang tên N39860, bỏ qua N39859: mười ba
mẫu này là một nhóm được xử lý cùng nhau, và bộ gen của mẫu đầu nhóm hiện ra ở vị trí cuối nhóm. Các lượt chạy ngay trước và sau nhóm khớp bản ghi của
chính chúng (8 trên 8 trong 590.12886 tới 590.12906 ngoài nhóm). ENA ghi cả nhóm dưới BioProject PRJNA292661, dù BV-BRC để trống trường BioProject của
sáu bản ghi; con số "12 trong 36 bản ghi lệch không có BioProject" của đêm trước phần lớn là chỗ trống của BV-BRC.

## Đính chính các đêm trước

- **Đêm thứ ba mươi tư (đợt FL)** viết rằng lượt đọc của 590.12643 "nhiều khả năng không phải *Salmonella*" vì không đọc nào khớp mdsA, mdsB. Sai: bộ
  gen ấy là *Salmonella* phân loài IIIa (ST869), loại không mang mdsAB khớp ở k bằng 31 với cơ sở dữ liệu.
- **Đêm thứ ba mươi chín** gọi 590.12643 và 590.12896 là "không phải *Salmonella*"; đúng ra là **ngoài phân loài enterica** (IIIa). Bộ gen thứ ba và thứ
  tư cùng dòng ST869 là 590.12897 và 28901.8768.
- **Đêm thứ bốn mươi** đặt tiêu chí "dưới 100.000 k-mer: không giống *S. enterica*"; tiêu chí ấy đo khoảng cách tới phân loài enterica, không tới loài.
- **Tiền đăng ký đêm này** đoán bộ gen 590.12893 "có thể là bộ gen trộn" vì 193 nghìn k-mer; thật ra đó là Typhimurium.
- Bốn bản ghi có ô báo nhầm mang bộ gen khoảng 193 nghìn k-mer (590.12893, 590.14659, 149539.890, 590.13820; tổng cộng 15 ô báo nhầm) đều ghi
  Enteritidis hoặc Heidelberg nhưng mang **bộ gen kiểu Typhimurium** (ST19, hoặc không có ST); "serovar đa số" Saintpaul của chúng chỉ là serovar gần
  nhất trong tám. Tức là một phần báo nhầm ngoài là gene kháng của một bộ gen Typhimurium gắn vào bản ghi của một chủng serovar khác, nhạy thuốc.

## Điều không được nói

Không có xác nhận phòng thí nghiệm. "Xoay một vị trí" là cách đọc của dữ liệu công khai: hoặc DNA của mỗi mẫu đã được nạp lệch một chỗ so với nhãn,
hoặc bảng metadata (serovar, kháng sinh đồ) lệch một hàng so với tên chủng. Em không biết lỗi xảy ra ở phòng thí nghiệm nào, bước nào. Bộ gen IIIa của
590.12643 (năm 2010, lô khác) giống bộ gen của 590.12896 tới 99,8 phần trăm k-mer, nhưng khác lượt chạy và BioSample; em chưa biết đó là cùng một dòng
IIIa được phân lập nhiều lần hay một lỗi khác.

## Ý nghĩa cho bài

Đây là lần đầu tiên trong dự án một cơ chế cụ thể của "bộ gen không phải chủng đem đo" được chỉ ra đến từng lượt chạy, và được kiểm bằng dự đoán trên
bản ghi chưa mở. Nó giải thích ba bộ gen có ô sai ngoài (590.12893, 590.12899, 590.12900; cùng 590.12643 thuộc lô khác) và cho một khuyến nghị kiểm
được: so serovar (hoặc ST) suy từ bộ gen với serovar ghi trong bản ghi trước khi dùng cặp bộ gen và kháng sinh đồ.

## Tính lại độc lập

Khối `verify_dem41_khoi.py` (đã chèn vào `code/gr1_catalog/verify.py`) tính lại FW bằng khoảng cách đếm nguyên trên bit nén, FX bằng đếm ST riêng, FY
bằng đọc BioSample theo biểu thức chính quy, FZ bằng searchsorted, và chuỗi xoay 13 trên 13 từ danh sách lượt chạy ENA.

## Đính chính sau phép soát độc lập lần bốn (đêm thứ bốn mươi hai)

- "Lượt nào cũng mang bộ gen của chủng ở lượt kế tiếp" nói quá: đúng ra là **bộ gen của mỗi lượt khớp serovar ghi của lượt kế tiếp**; thư viện hay bản ghi
  đã lệch thì dữ liệu công khai không cho biết. Phép xoay 13 lượt là hậu nghiệm; hai dự đoán đã chốt (FW1, FW2) đến từ mô hình trượt theo số hiệu BV-BRC.
- "Lượt chạy thuộc đúng BioSample, serovar BioSample trùng BV-BRC" chỉ đúng cho **tám** lượt và tám BioSample đã kiểm, không phải cả 13.
- Phép kiểm tham chiếu arizonae chỉ chạy trên **hai** bộ gen (590.12643, 590.12896); 590.12897 và 28901.8768 là IIIa theo ST869. Bộ gen 595.133 cũng dưới
  ngưỡng 100.000 k-mer nhưng là một contig 317 kb, chưa định type. Phần phân loài là hậu nghiệm.
- Trong bốn bản ghi mang bộ gen kiểu Typhimurium, **149539.890 kháng AMP, FIS, TET** (ô sai duy nhất là CHL); ba bản ghi kia nhạy với mọi thuốc được thử.
- Trong chín ô sai mà phép xoay giải thích, bảy là báo nhầm, hai là bỏ sót.

