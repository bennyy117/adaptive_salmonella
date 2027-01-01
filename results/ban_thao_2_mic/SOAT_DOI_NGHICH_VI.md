# Soát đối nghịch bản thảo, 14:45 ngày 14/12/2026

Bản thảo lớn thêm khoảng 2.800 chữ trong một buổi (7.306 lên 10.157), nên em tự soát nó, đối chiếu
từng khẳng định với tệp kết quả thay vì với trí nhớ. **Mười ba chỗ sai, hai chỗ nặng.** Tất cả đã sửa và
`verify.py` in **TAT CA KHOP, 1.596 phép kiểm**.

## Hai chỗ nặng

### 1. Lỗi phạm vi: con số đầu bài tính trên ba thuốc ngoài bộ mười thuốc

Bài viết: *phép chấm chỉ tính số đo chính xác xoá **79,5%** số ca kháng; 2.026 ca kháng, 416 có đọc
chính xác; **ampicillin** giữ 2 trên 463.*

Phép tính ấy chạy trên **toàn bộ bảng điểm gãy CLSI**, vốn chứa **ampicillin, ceftriaxone và
tetracycline**, ba thuốc **không nằm trong mười thuốc của bài**. Ceftriaxone gần như không bị kiểm
duyệt (156 trên 157 là đọc chính xác) nên nó kéo tỉ lệ lên.

Trên bảy thuốc của bài có điểm gãy: **631 ca kháng, 173 đọc chính xác, tức 72,6%**.

Khẳng định định tính không đổi (gần ba phần tư số ca kháng bị xoá) nhưng con số đổi, và ví dụ phải đổi
từ ampicillin sang chloramphenicol. Đã sửa ở `KET_QUA_GON_EN.md`, `KET_QUA_EN.md` (kèm ghi chú sửa),
`BAN_LUAN_EN.md`, `KHUNG_VI.md`, `DOC_TRUOC_VI.md` và `verify.py`. Phép kiểm mới giữ **cả hai** trị để
đối chiếu.

Em soát tiếp xem lỗi ấy còn ở đâu: `chay_hp.py` cũng chạy trên cả bảng, nhưng bài chỉ trích số **theo
từng thuốc** từ đợt ấy, đều là thuốc của bài, nên an toàn. Hình 1 an toàn vì nó `dropna` theo một tệp
chỉ chứa thuốc của bài. `chay_hm.py` và `quet_trong_so.py` có giao đúng.

### 2. Quy tắc chọn mười thuốc chưa hề được nói ra

Đoàn hệ có **25** thuốc. Bài phân tích **10**, và Phương pháp không nói chọn thế nào. Bốn thuốc lớn bị
loại mà không giải thích: ampicillin (1.677 bộ gene), tetracycline (1.677), ceftriaxone (1.675),
trimethoprim/sulfamethoxazole (1.615). Một người phản biện sẽ hỏi ngay.

Truy mã ra **hai** bộ lọc, cả hai cố định trước mọi phân tích:

1. `chay_hc.py`: từ **300 bộ gene** và từ **4 nồng độ** khác nhau → 14 thuốc.
2. `chay_hi.py`: từ **100 số đo chính xác**, từ **3 mức chính xác**, và từ **5 serovar** có ít nhất 20
   số đo chính xác → **10 thuốc**.

Bộ lọc thứ hai mới là cái ràng buộc, và lý do nó loại bốn thuốc kia là **nguyên tắc**: ampicillin và
ceftriaxone chỉ có đọc chính xác ở ba và bốn serovar; tetracycline và trimethoprim/sulfamethoxazole có
93 và 68 đọc chính xác, dồn vào **một** serovar. **Thuốc nào có đọc chính xác nằm trong một hai dòng
thì không bỏ-một-dòng được, nên không trả lời được câu hỏi của bài.**

Đã viết vào Phương pháp, và `verify.py` nay tính lại cả hai bộ lọc rồi kiểm rằng chúng **tái lập đúng**
bộ mười thuốc.

## Mười một chỗ nhẹ

3. **Lệch một:** ciprofloxacin ghi 1.343 bản ghi chặn trái, đúng là **1.344**. Hai chỗ.
4. **Lặp ý:** câu "làm giàu đặc trưng hạ đồng thuận 0,9428 xuống 0,9261" xuất hiện hai lần trong cùng
   một đoạn. Đã gộp, và gộp xong gọn hơn.
5. **Sai chiều:** nửa trọng số được tả là "barely widens the sets" trong khi tỉ số 0,9993 là **hẹp
   hơn** nền. Đã đổi thành "does not widen".
6. **Khái quát quá:** câu "phép chữa không nới tập được dự báo tốn 0,027, tức rẻ nhất quan sát được"
   đọc như dự báo chung, trong khi phép quét quan sát **0,128** ở đúng tỉ số ấy trên bộ ô khác. Đã
   thêm câu nói rõ chặn ấy **không chuyển được**.
7. **Hệ quả của lỗi 1:** Mở đầu viết "xoá **bốn phần năm** số ca kháng". Đã đổi thành "gần ba phần
   tư".
8. **Chưa cập nhật:** Mở đầu viết "không đoán trước được từ bộ gene chưa gắn nhãn" mà không nói đợt
   HAC đã cho thấy đại lượng **có** nhãn thì đoán được. Đã thêm.
9. **Cũ:** hướng dẫn đọc còn bảng số chữ của sáng nay và còn câu "xếp theo bề rộng thì xếp đúng theo
   giá", vốn đã được sửa thành "đúng theo độ lớn, không đúng theo xếp hạng". Đã sửa cả hai.

10. **Sửa một chỗ mà quên chỗ kia, loại nguy hiểm nhất.** Đợt HAC đã bác mệnh đề "bề rộng bám độ tản
    **trong** dòng chứ không phải **giữa** dòng", và em đã sửa phần Kết quả. Nhưng **Bàn luận vẫn
    khẳng định nguyên văn mệnh đề ấy**, thành một đoạn riêng có in đậm. Nếu nộp như vậy thì bài tự mâu
    thuẫn giữa hai phần, và người phản biện sẽ thấy ngay. Đã sửa, và đã thêm con trỏ sửa vào vết soát
    ở `KET_QUA_EN.md` để đoạn gốc không bị đọc như còn đúng.

11, 12, 13. **Chính bài học của chỗ số 10 bắt thêm ba chỗ nữa.** Sau khi sửa chỗ 10, em `grep` cả
    thư mục bản thảo cho từng cụm từ đã bị bác, chứ không chỉ sửa chỗ mình nhớ. Ra thêm: con số 79,5%
    vẫn còn nguyên trong **Phương pháp** và trong **thư gửi toà soạn**, và một **tiêu đề mục** trong
    vết soát vẫn viết "xoá bốn phần năm". Tức lỗi phạm vi ở chỗ số 1 mới chỉ được sửa ở ba trên năm
    tệp khi em tưởng đã xong. **Thư gửi toà soạn là chỗ dễ quên nhất, vì nó không phải một phần của
    bài.**

## Chỗ soát mà KHÔNG ra lỗi

Mọi số cấu trúc của Phương pháp khớp chính xác: 2.518 bộ gene trong ma trận, 1.677 có MIC và serovar,
tám serovar cộng lại đúng 1.677, 29.123 bản ghi mg/L với 29.109 vi pha loãng. Đồng thuận 0,9428, đúng
hết 0,604, khoảng chín thuốc 0,907 tới 0,998, bỏ ciprofloxacin thì 0,9615. Hai mẫu số 25 và 80 của đợt
HS đều đúng, chỉ là hai đại lượng khác nhau. 19 trên 74 ô vô dụng ở đợt HAA đúng. Bài **không** trích
con số 2,7% của Nguyễn 2019 ở bất kỳ đâu, chỉ nói "a few percent", nên không vi phạm ghi chú "chưa xác
nhận từ bản gốc".

## Bài học

**Lỗi nặng nhất không phải số sai, mà là số đúng tính trên tập sai.** Và loại nguy hiểm thứ hai là
**sửa một chỗ mà quên chỗ kia**: lỗi số 10 là một khẳng định đã bị chính dự án bác, vẫn còn nguyên và
in đậm ở phần khác của cùng bản thảo. **Khi một đợt bác một khẳng định, phải `grep` cả thư mục bản
thảo cho cụm từ của khẳng định ấy, chứ không chỉ sửa chỗ mình nhớ.**

 Cả hai chỗ nặng đều thuộc loại
ấy: một con số đúng với `H.CLSI` và sai với bài, và một bộ thuốc đúng mà quy tắc chọn không ai viết ra.
Không phép kiểm nào bắt được chúng, vì `verify.py` tính lại **đúng cái mà mã đã làm**. Chỉ có đọc câu
chữ rồi hỏi "tập này là tập nào" mới bắt được.


---

# Phần thêm 16:25 ngày 14/12/2026: ba chỗ nữa, sau khi bản thảo lại lớn thêm

Soát lần đầu lúc 14:45 ra mười ba chỗ. Chiều nay bản thảo thêm đợt HAE, hình 6, HAF và mục ví dụ dùng
thử, nên em soát tiếp và ra thêm ba chỗ.

**14. Một nhóm so sánh gần như chỉ gồm một dòng.** Hình 6 dựa trên 46 ca kháng "thiếu cơ chế", và
Saintpaul đóng **29 trên 46** trong khi chỉ chiếm 17,6 phần trăm ca kháng. Tỉ số chênh 10,5, Fisher p
dưới 10 mũ trừ 12. Nếu không kiểm thì cả hình 6 có thể chỉ là "Saintpaul" đội lốt "thiếu cơ chế". Đã
chạy đợt HAF để phân tầng, và khẳng định sống; nhưng **phải kiểm thành phần của nhóm trước khi tin
một chênh lệch giữa hai nhóm**, chứ không phải sau.

**15. Con số sổ cái cũ ở ba chỗ.** Phương pháp ghi 829 phép thử trong khi sổ cái đã 871, rồi 875.
`verify.py` bắt được chỗ này vì em đã ghim con số vào một phép kiểm; nếu không ghim thì không ai bắt
được. Đã sửa, và đã làm phép kiểm **bền hơn**: ghim tổng số (để biết khi nó đổi) nhưng kiểm **dạng**
(mọi băng độ tin đều có thực tế vượt tuyên bố) thay vì ghim từng trị.

**16. Phần soát độ tin tự chê quá tay.** Phương pháp viết "trong các đợt báo ở đây, thực tế thấp hơn
tuyên bố 15 tới 27 điểm". Đúng cho mười một đợt **đầu** của vòng cung, nhưng mười một đợt **sau** thì
ngược lại: tuyên bố 55,8 thực tế 61,2, và trên mức 55 thì **dương 13,4 điểm**. Đã viết lại cho đủ cả
hai nửa, vì chính chỗ tự sửa ấy mới là lý do giữ sổ cái.

**Tới đây là mười sáu chỗ.** Và bài học của lần soát thứ hai khác lần đầu: lần đầu là *số đúng tính trên
tập sai*; lần này là **nhóm so sánh không đồng nhất** và **con số cũ còn sót sau khi dữ liệu lớn
lên**.

**17. Một câu tuyên quá về chính dữ liệu, và là chỗ nặng thứ ba.** Giới hạn số một của bài viết:
*"đoàn hệ có đúng tám serovar và **không còn serovar nào để thêm**"*. Sai. Em truy
`code/seqgraph_pipeline/external_fetch.py` và thấy kịch bản ấy **ghi cứng danh sách tám serovar** rồi
**chặn mỗi serovar ở 350 bộ gene**. Trước khi lọc, Saintpaul đứng **đúng 350**, Heidelberg **349**,
tức đoàn hệ bị cắt **ngay trong** tám serovar của chính nó, chứ không chỉ bị hạn chế **giữa** các
serovar.

BV-BRC còn nhiều serovar *Salmonella* khác có MIC phòng thí nghiệm. Tám serovar là **lựa chọn thiết
kế của một đợt trước**, làm cho một nghiên cứu khác, chứ không phải dữ liệu đã cạn.

Một người phản biện có tài khoản BV-BRC sẽ bắt được chỗ này trong năm phút, và nó làm hỏng lòng tin
vào mọi câu khác. Đã sửa ở Giới hạn và Phương pháp, nói rõ vì sao không mở rộng: mọi con số trong bài
gắn với đoàn hệ này và với một bộ kiểm chứng tính lại từng con số từ nó.

**Tới đây là mười bảy chỗ.** Ba chỗ nặng, và cả ba đều là **tuyên mạnh hơn bằng chứng về phạm vi của dữ
liệu**: một con số tính trên tập thuốc sai, một quy tắc chọn thuốc không nói ra, và một câu nói dữ
liệu đã cạn trong khi nó chỉ bị cắt theo thiết kế.

**18. Chính công việc hôm nay làm hỏng một câu trong Phương pháp.** Nó viết *"**mọi** phép đánh giá
đều bỏ một serovar"*. Đúng lúc 11:04 sáng nay, sai từ 13:42 chiều, vì các đợt HAC, HAD và HAF bỏ
**hai** serovar. Đã sửa, và viết rõ ba đợt ấy dùng cấu trúc fold thứ hai, kèm số ô của từng đợt và
câu nói fold mới **chồng lấn** fold cũ ở tập huấn luyện.

**Bài học: khi thêm một thiết kế mới, soát lại các câu "mọi", "tất cả", "luôn luôn" trong Phương
pháp.** Chúng là những câu dễ đúng lúc viết và dễ sai sau một ngày.

**19. Cùng loại với chỗ 18.** Phương pháp viết hiệu chuẩn gộp chéo dòng "gộp **cả bảy** bộ điểm".
Đúng khi bỏ một serovar, sai khi bỏ hai, vì lúc ấy chỉ còn **sáu** dòng. Và câu "hai cách hiệu chuẩn
được **so sánh xuyên suốt**" cũng quá mạnh: các đợt hỏi về hàm mục tiêu hay về ca bỏ sót thì **cố
định** hiệu chuẩn và chỉ đổi thứ đang thử. Đã sửa cả hai, và viết rõ đợt nào cố định cái gì.

**20. Chỗ liêm chính.** Phương pháp viết chốt trước là tệp "viết trước khi chạy và **không sửa sau
đó**". Nhưng **bốn** chốt trước trong dự án đã được sửa, trong đó có HAF sửa lúc 15:43 hôm nay. Mỗi
lần đều **trước khi có bất kỳ kết quả nào** và đều ghi lý do cùng dấu thời gian vào chính tệp ấy, nên
việc làm thì đúng; nhưng câu trong Phương pháp thì **mâu thuẫn với chính các tệp chốt trước**, và
người phản biện mở tệp ra là thấy. Đã viết lại: nói rõ bốn lần sửa, sửa cái gì, vì sao, và khẳng định
không lần nào sửa sau khi đã thấy một con số của chính đợt ấy.

**21. Đếm sai số đợt.** Phương pháp viết "mười một đợt tiếp theo" trong khi là **mười hai** (HR, HS,
HT, HU, HV, HY, HZ, HAA, HAB, HAC, HAD, HAF). Số phép thử 67 thì đúng. Đã sửa.

**22. Và em suýt tự tạo một lỗi ngay trong lúc soát.** Sửa chỗ 20 xong, em viết vào Phương pháp
"**bốn** chốt trước đã được sửa", theo trí nhớ. Rồi kiểm: trong vòng cung của **bài này** chỉ có
**một** (HAF). Bốn cái kia nằm ở vòng cung của **bản thảo thứ nhất** (GL, GN, GH, GD), không liên
quan. Ba đợt mà trí nhớ bảo là "đã sửa ngưỡng rỗng" (HU, HY, HZ) thật ra **không có ghi chú sửa nào**
trong tệp chốt trước, vì phép đếm khả thi đã làm xong **trước khi** viết ngưỡng.

**Bài học, và nó là bài học của cả buổi soát:** đừng viết một con số đếm được từ trí nhớ. Đếm nó. Lỗi
này xảy ra **ngay trong lúc đang sửa một lỗi cùng loại**.

**23. Chỗ nặng thứ tư, và là chỗ chính dự án từng ghi là sai lầm lớn nhất của mình.** Bài **chưa hề
so với thực hành chuẩn của ngành**. Mọi phép so trong bài đều là lớp hiệu chuẩn này với lớp hiệu
chuẩn kia. Nhưng thứ quyết định việc này có đáng làm hay không là so với **quy tắc mà báo cáo kháng
sinh theo kiểu gene đang dùng**: không mang gene cơ chế thì báo nhạy.

Đã tính, trên cùng 9.999 ca cham và cùng sáu thuốc:

| | lời gọi chắc | bỏ sót |
|---|---|---|
| quy tắc theo gene | **0,9035** | 0,0729 |
| đường ống, hàm mục tiêu nền | 0,7531 | 0,0475 |
| đường ống, có trọng số lớp | 0,7504 | **0,0222** |

**Quy tắc ấy KHÔNG bị trội.** Nó cho câu trả lời dùng được nhiều hơn hẳn và sai nhiều hơn ba lần rưỡi
khi sai. Quy ra số ca: đổi **1.531** lời gọi chắc lấy **32** ca kháng bắt thêm, tức **48 xét nghiệm
cho mỗi ca**. Đó mới là con số đáng đưa cho phòng thí nghiệm, và bài nay đưa nó thay vì đưa một phán
quyết.

**24. Chỗ nặng thứ năm, và là lỗi của chính các đợt chiều nay chứ không phải của bản thảo cũ.**
Đợt HAE, đợt HAF và nhánh quy tắc gene dùng bản đồ `FAM_DRUG`, mà dự án **đã đính chính từ 08/12** ở
dòng đầu của `gr2_reannot_20261120/SUMMARY_VI.md`. Bản đồ ấy gán `aph` (gene streptomycin) cho
gentamicin và bỏ `ant(2'')-Ia`. Hậu quả: 22 ca gentamicin bị xếp nhầm vào nhóm thiếu cơ chế (21 ca mang
`ant(2'')-Ia`, 17 ca là Saintpaul), cộng một ca amox clav mang `blaFOX-5`, sinh ra cả một kết luận giả ("Saintpaul là tầng yếu nhất"), và làm quy tắc gene trông yếu
hơn hẳn thực tế (48 xét nghiệm thay vì 178). Đã làm lại ở đợt HAJ bằng danh mục allele đúng, và bản
thảo đã sửa ở năm tệp. **Bài học: trước khi dùng một bảng hay một bản đồ của đợt cũ, đọc dòng đầu tóm
tắt của đợt ấy, vì dự án dán đính chính ở đó.**

**Tổng: hai mươi bốn chỗ.**