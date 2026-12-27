# Bắt đầu ở đây (sau đợt HAT và đợt thống nhất toàn diện Bản thảo 2)

## 27/12/2026 — Hoàn tất thống nhất nhãn CLSI (`HAS`), mở rộng đặc trưng mức allele (`HAT`), và soát toàn diện Bản thảo 2

Sau chuỗi chạy `HAG`–`HAR` và pilot `WL` (tối 14/12/2026), kiểm toán phát hiện các hình vẽ (`hinh_1`, `hinh_2`, `hinh_4`, `hinh_5A`) đã cập nhật theo nhãn kháng khoảng CLSI (`HAM`/`HAN`) nhưng toàn bộ văn bản Bản thảo 2 và `bang_1.csv` vẫn giữ số nhãn cũ, đồng thời 3 phân tích cohort (`HAD` quét độ mạnh trọng số, `quet_trong_so`, `HU` Mondrian) chưa chạy lại với nhãn khoảng CLSI và hạn chế về đặc trưng mức allele cho MIC thứ tự vẫn còn mở. Ba việc lớn đã hoàn tất và được kiểm chứng độc lập:

1. **Đợt HAS (`results/mic_nhan_dung_con_lai_20270223/`, chấm 8/8 đạt; `verify_has.py` 2.180/2.180 khớp, gồm cả kiểm chứng độc lập cho pilot `WL`):**
   - Quét độ mạnh trọng số bỏ-hai-serovar (`135` ô sau lọc trên đủ 6 thuốc): `rho = 1,000`, `r = 0,996`, giá tăng đơn điệu `0,146 / 0,182 / 0,945 / 2,488` (gấp `17,0×`), nửa trọng số bỏ sót `0,0357` so với `0,0276` của trọng số đầy đủ (chênh `0,0081`). Quét LOSO 28 ô cùng cho `rho = 1,000` (`0,148 / 0,227 / 0,880 / 2,547`).
   - Mondrian theo nhãn (`HU`): trùng nền tới chữ số cuối trên **cả 6 thuốc**; sulfisoxazole có **0 điểm hiệu chuẩn kháng đo chính xác ở 8/8 fold** (227/227 ca kháng đều `> 256 mg/L`), buộc lùi 100% về ngưỡng biên.
   - Ghi nhận chi tiết kỹ thuật đa nền tảng: trên macOS SciPy 1.18, ngưỡng rời rạc không dung sai (`Pte >= 1 - q2`) lật đồng loạt các bộ gen 0-gene trùng nhau ở mức 1 ULP, nhưng giá gộp trùng tới 4 chữ số thập phân (`lech <= 2e-5`).
2. **Đợt HAT (`results/mic_dac_trung_mo_rong_20270223/`, Cổng G0 = 0 sai khác trên 20.684 dòng, chấm 7/8 đạt; `verify_hat.py` 95/95 khớp):**
   - Kiểm nghiệm trực tiếp 4 nhánh trên 10 serovar mới (`14.683` quan sát, `2.172` R), 3 serovar đối chứng (`6.001` quan sát) và cohort LOSO (`11.563` quan sát, `868` R): `A` (30 họ), `B` (+37 ký hiệu allele NDARO lọc trên tập huấn luyện, 67 cột), `B_w30` (mô hình 67 cột nhưng trọng số mật độ giữ trên 30 họ), và `C` (30 họ + 7 cột danh mục theo thuốc, 37 cột).
   - **Phát hiện chính:** `B` cắt bỏ sót ngoài cohort từ `70 → 43` (gentamicin `23 → 4`), nhưng làm sụp cỡ mẫu hiệu dụng Kish từ `0,162 → 0,075`, nới bề rộng từ `2,83 → 4,04` mức và mất `22,2` điểm lời gọi chắc (`0,683 → 0,460`, Agona tụt còn `0,119`). `B_w30` chứng minh chỉ một nửa lợi ích (`70 → 57`, bắt `15/17` ca `grdA`, LOSO `19` không đổi) là phân biệt thật; phần còn lại (`57 → 43` và `B+qt = 32` làm trượt `HAT6`) là sự quá dè dặt do chiều cao trong ước lượng tỉ số mật độ.
   - Đưa 7 cột danh mục vào mô hình (`C`) tránh được cái bẫy chiều cao: thu hẹp tập (`2,73` mức), tăng gọi chắc (`0,711` ngoài cohort, `0,804` LOSO), bắt trọn cả `armA`/`catA` (0 mẫu huấn luyện) và hạ bỏ sót còn `43` ngoài cohort (`17` LOSO) — nhưng vẫn không an toàn bằng phép ghép cứng tầng quyết định `A + quy tắc` (`41` ngoài cohort, `15` LOSO); `C + quy tắc` đạt `42` bỏ sót ở `0,711` gọi chắc.
3. **Thống nhất toàn bộ Bản thảo 2 (`results/ban_thao_2_mic/`):**
   - Đồng bộ toàn bộ văn bản (`TOM_TAT_BAI_EN.md`, `KET_QUA_GON_EN.md` gồm đủ 13 mục, `BAN_LUAN_EN.md`, `PHUONG_PHAP_EN.md`, `HINH_BANG_EN.md`, `THU_GUI_TOA_SOAN_EN.md`), tái tạo `bang_1.csv` theo nhãn khoảng CLSI, ghép lại `BAN_NOP_GHEP_EN.md`, cập nhật sổ cái tích luỹ (`results/du_doan_tat_ca.csv`: **993 phép thử thật, 682 đạt, 311 sai**, cả 5 băng độ tin đều bảo thủ +3,8 đến +9,5 điểm phần trăm), cập nhật mốc `verify.py`, và chạy sạch bộ kiểm toán tự động `code/gr1_mic/soat_ban_thao_2.py`.

---

## 19:15 ngày 14/12/2026, phiên năm tiếng thứ hai: ba phiên song song, và một sửa sai lớn của chính chiều nay

Anh dặn chạy năm tiếng, nhiều phiên song song. Lúc 18:52 em giữ máy thức và mở **ba phiên**, mỗi phiên
một hướng, ghi riêng thư mục, không đụng tệp chung:

| phiên | đợt | hướng |
|---|---|---|
| `hag-kiem-dinh-ngoai` | HAG | kiểm định ngoài, mù, trên serovar mới lấy từ BV-BRC |
| `hah-rui-ro-vme` | HAH | kiểm soát rủi ro conformal cho lỗi sai nghiêm trọng |
| `hai-gcn-thu-tu` | HAI | GCN trên đồ thị họ gene cho mô hình MIC thứ tự |

**Trong lúc kiểm khả thi, em đọc thấy một đính chính đã nằm trên đĩa từ 08/12**: bản đồ `FAM_DRUG` gán
`aph` (gene streptomycin) cho gentamicin và bỏ `ant(2'')-Ia`. Mà đợt HAE, đợt HAF và nhánh quy tắc gene
chiều nay đều dùng đúng bản đồ ấy. Em làm lại bằng **danh mục allele** của dự án, có chốt trước (đợt HAJ,
**đúng cả sáu**):

- Nhóm thiếu cơ chế là **24** ca, không phải 46: 22 ca gentamicin mang allele gentamicin (17 là Saintpaul)
  và một ca amox clav mang `blaFOX-5` đã bị xếp nhầm.
- **Khẳng định chính sống và mạnh hơn**: bỏ sót 0,333 so với 0,0099, tỉ số **33,7**.
- Câu "Saintpaul là tầng yếu nhất" của HAF **là tạo tác** của bản đồ sai.
- **Quy tắc gene đúng mạnh hơn hẳn**: lời gọi chắc 0,9286, bỏ sót 0,0380. Đường ống một mình mua mỗi ca
  kháng bắt thêm bằng **178** xét nghiệm, không phải 48. Tức **một mình nó không đáng giá**.

**Rồi cái sửa sai đẻ ra một cải tiến thật** (đợt HAK, **đúng cả ba**): quy tắc và đường ống bỏ sót những
ca **khác nhau**, nên chỉ gọi nhạy khi **cả hai** cùng nói nhạy. Bỏ sót **8 trên 631** thay vì 14, mất
**17** lời gọi chắc trên 9.999, tức **3 xét nghiệm mỗi ca bắt thêm**, trội ở **cả sáu thuốc**. Không tham
số, không học gì. Nay đó là **cấu hình khuyến nghị** của bản thảo.

Bản thảo đã sửa ở Kết quả, Bàn luận, Phương pháp, tóm tắt, đoạn tầm quan trọng, thư gửi toà soạn, hình 6
và chú thích. Sổ cái **884 phép thử thật, 293 sai**.


## 16:45 ngày 14/12/2026, soát lần hai và lần ba: hai mươi hai chỗ, và chỗ nặng nhất là về **phạm vi dữ liệu**

Soát lần đầu lúc 14:45 ra mười ba chỗ. Chiều nay soát thêm hai lượt nữa, ra tổng **hai mươi hai**.

**Ba chỗ nặng, và cả ba cùng một loại: tuyên mạnh hơn bằng chứng, về phạm vi của chính dữ liệu.**

1. Con số đầu bài "xoá 79,5% ca kháng" tính trên **ba thuốc ngoài** bộ mười thuốc của bài. Đúng là
   72,6%.
2. **Quy tắc chọn mười thuốc trong hai mươi lăm chưa hề được nói ra.** Truy mã ra hai bộ lọc, và
   chúng tái lập đúng bộ mười.
3. Giới hạn số một viết *"không còn serovar nào để thêm"*. **Sai.** Kịch bản lấy dữ liệu ghi cứng
   tám serovar và chặn mỗi serovar ở 350 bộ gene; trước khi lọc, Saintpaul đứng đúng 350. BV-BRC còn
   serovar khác. Một người phản biện có tài khoản sẽ kiểm trong năm phút.

**Và hai chỗ do chính công việc hôm nay gây ra:** Phương pháp vẫn viết "mọi phép đánh giá đều bỏ
**một** serovar" sau khi ba đợt đã bỏ **hai**, và "gộp cả **bảy** bộ điểm" trong khi bỏ hai thì chỉ
còn sáu. Thêm một chỗ liêm chính: Phương pháp nói chốt trước "không sửa sau đó", mà HAF **đã** sửa
lúc 15:43, trước khi có kết quả và có ghi lý do. Đã viết ra thay vì để người khác tìm thấy.

**Chỗ sai thứ hai mươi hai là của chính em, ngay trong lúc soát.** Sửa chỗ liêm chính xong, em viết
"**bốn** chốt trước đã sửa" theo trí nhớ. Đếm lại: trong vòng cung của bài này chỉ **một**. Bốn cái
kia thuộc bản thảo thứ nhất. Nay `verify.py` **tự đếm** con số ấy bằng cách quét tệp, nên không ai
viết nó từ trí nhớ được nữa.

> **Bài học của cả buổi soát:** `verify.py` bắt được số sai, không bắt được **tập sai**, **quy tắc
> không nói ra**, và **câu nói dữ liệu đã cạn**. Những thứ ấy chỉ bắt được bằng cách đọc câu chữ rồi
> hỏi "tập này là tập nào, và ai quyết định nó".


## 16:06 ngày 14/12/2026, đợt HAF: khẳng định mạnh nhất trong ngày sống qua phân tầng

Lúc 15:38 em kiểm nhóm "thiếu cơ chế" của đợt HAE gồm những ai, và suýt mất cả hình 6:

> **Saintpaul đóng 29 trên 46 ca thiếu cơ chế**, trong khi chỉ chiếm 17,6 phần trăm tổng số ca kháng.
> Tỉ số chênh 10,5, Fisher p dưới 10 mũ trừ 12. Nên hiệu ứng có thể chỉ là "Saintpaul" đội lốt
> "thiếu cơ chế".

Đợt HAF phân tầng, trên fold bỏ hai dòng, **đơn vị phân tích là bộ gene** (mỗi bộ cho một trị duy
nhất là tỉ lệ fold bị bỏ sót, để khỏi đếm một bộ bảy lần).

**Khẳng định sống, và sống ở cả hai tầng:**

| | thiếu cơ chế | mang cơ chế | tỉ số |
|---|---|---|---|
| gộp | 0,2174 | 0,0141 | 15,4 |
| **trong Saintpaul** | **0,0591** | **0,0105** | **5,7** |
| bảy dòng kia | 0,4874 | 0,0147 | 33,1 |

Và **mọi dòng có đủ cả hai nhóm đều cùng chiều**. Thêm một chuyện đáng mừng: Saintpaul vừa là dòng có
hiệu ứng **yếu nhất** vừa là dòng đóng góp nhiều ca thiếu cơ chế nhất, nên nếu có thiên lệch thì nó
làm hiệu ứng trông **nhỏ đi**, không phải to lên.

**Chấm: bốn phép thử, đúng cả bốn, dự báo sai 1,80.** Hai dự đoán về tính không đồng nhất thành
"không phải phép thử" vì chỉ hai dòng có từ ba bộ gene ở **cả hai** nhóm, trong khi ngưỡng đòi bốn.
Nhóm thiếu cơ chế chỉ có một hai bộ ở hầu hết các dòng.

**Và một chỗ về cách làm:** chốt trước viết lúc 15:41 có một lỗ hổng, nó nói dùng Breslow Day mà không
nói nhị phân hoá thế nào từ một trị liên tục. Em bắt được lúc 15:43, khi đợt chạy mới bốn phút và
**chưa có một con số nào tồn tại**, rồi sửa chốt trước ngay kèm lý do và dấu thời gian. Đây là lần thứ
tư trong dự án một chốt trước được sửa trước khi có kết quả, và lần nào cũng ghi vào chính tệp ấy.

Sổ cái: buổi này **67 phép thử, 26 sai, dự báo 29,6**. Toàn dự án **875 phép thử thật, 293 sai**.


## 15:19 ngày 14/12/2026, đợt HAE: quy tắc rỗng bắn, không dòng nào vào sổ cái, và vẫn là đợt đáng nhất trong ngày

Em chốt trước một đợt để thử chính câu em vừa viết vào bản thảo lúc 14:55. **Cả sáu dự đoán thành
"không phải phép thử"**: ngưỡng đòi 20 ca bỏ sót, đường ống khuyến nghị chỉ bỏ sót **14 trên 631**.

**Chỗ em đếm hụt, và đáng ghi:** phép kiểm khả thi đếm **ca kháng** (631, thừa thãi) chứ không đếm
**ca bỏ sót của đúng nhánh sẽ chạy**. Bậc thang ở hình 1 cho thấy bỏ sót tới 100% nên em tưởng dư ca,
nhưng bậc thang ấy đo **nhánh chưa chữa**. Chính phép chữa đã lấy mất mẫu của phép thử.

**Nhưng bảng mô tả cho câu sắc nhất mà bài có:**

| | ca kháng | bỏ sót, nền | bỏ sót, có trọng số |
|---|---|---|---|
| **mang** cơ chế | 585 | 0,0342 | **0,0085** |
| **thiếu** cơ chế | 46 | 0,2174 | **0,1957** |

> **Trọng số lớp cắt ba phần tư số ca bỏ sót ở nhóm mang cơ chế, và gần như không chạm nhóm thiếu.**
> Tỉ số nguy cơ từ 6,4 lần lên **22,9 lần**. Trong 14 ca còn bị bỏ sót, **chín** ca thuộc loại thiếu
> cơ chế.

Nên **phép chữa thống kê chỉ với tới được những ca mà đặc trưng có mang cơ chế**, và phần còn lại
không phải việc của thống kê. Đó là câu trả lời sắc nhất cho "vậy phải làm gì tiếp", và nó khớp với ca
duy nhất trong bảng 2.

**Và nó sửa một câu em vừa viết.** Lúc 14:55 em viết "các **thuốc** bỏ sót nhiều nhất là các thuốc có
cơ chế ngoài ma trận". Sai **cấp độ**: hiệu ứng ở **từng ca**, không ở từng thuốc, vì không thuốc nào
phần lớn kháng bằng đường ngoài ma trận (nhóm thiếu chỉ 46 trên 631, rải bốn thuốc). Đã sửa ở mục 8 và
Bàn luận.

Mọi con số trên là **mô tả**, không phải phép thử, và sổ cái **không nhận dòng nào** từ đợt này. Đó là
kết cục đúng.

`verify.py`: **1.606 phép kiểm, TAT CA KHOP.**


## 15:01 ngày 14/12/2026, tự soát đối nghịch bản thảo, và thêm thứ bài thiếu hẳn

Bản thảo lớn thêm 2.800 chữ trong một buổi nên em tự soát nó, đối chiếu từng khẳng định với **tệp kết
quả** thay vì với trí nhớ. **Mười ba chỗ sai.** Hai chỗ nặng, và cả hai đều cùng một loại:

> **Số đúng tính trên tập sai.** Con số đầu bài "phép chấm xoá **79,5%** số ca kháng" chạy trên toàn
> bộ bảng điểm gãy CLSI, vốn chứa ampicillin, ceftriaxone và tetracycline, **ba thuốc ngoài bộ mười
> thuốc của bài**. Trên bảy thuốc của bài là **72,6%**. Bài còn nêu đích danh ampicillin làm ví dụ.

> **Quy tắc chọn thuốc chưa hề được nói ra.** Đoàn hệ có 25 thuốc, bài phân tích 10, bốn thuốc lớn bị
> loại mà không giải thích. Truy mã ra **hai** bộ lọc, và bộ thứ hai là nguyên tắc: thuốc nào có đọc
> chính xác nằm trong một hai dòng thì **không bỏ-một-dòng được**. Đã viết vào Phương pháp, và
> `verify.py` nay kiểm rằng hai bộ lọc **tái lập đúng** bộ mười thuốc.

`verify.py` không bắt được hai lỗi ấy, vì nó tính lại **đúng cái mà mã đã làm**. Chỉ có đọc câu chữ
rồi hỏi "tập này là tập nào" mới bắt được.

Chỗ thứ ba đáng nhớ: đợt HAC đã bác mệnh đề "bề rộng bám độ tản **trong** dòng chứ không phải **giữa**
dòng", em sửa Kết quả mà **quên Bàn luận**, nơi nó còn nguyên và in đậm. `grep` cả thư mục cho từng
cụm từ đã bị bác thì ra thêm ba chỗ nữa, trong đó có **thư gửi toà soạn**, thứ dễ quên nhất vì nó
không phải một phần của bài.

## Và em thêm thứ bài thiếu hẳn: một ví dụ dùng thử

Bài chưa hề cho người đọc thấy **sản phẩm thật trông ra sao**. Giờ có mục 8 và bảng 2: chạy đúng đường
ống khuyến nghị trên hai dòng giữ lại, in ra từng bộ gene một.

- **chloramphenicol với Newport, 80 ca: không sai ca nào.** 45 lời gọi chắc nhạy đều đúng, 35 ca bị
  gắn cờ đều thật kháng. Mọi ca bị gắn cờ đều mang `floR`; mọi ca được gọi chắc đều không mang gene
  kháng nào.
- **nalidixic acid với Infantis, 128 ca: bỏ sót đúng một ca.** Và ca ấy **nhìn thấy được**: nó không
  mang `gyrA` trong khi **cả chín** ca bị gắn cờ đều mang, và nó còn **hoang dại ở cả bốn vị trí
  QRDR**. MIC đo được trên 64 mg/L.

> Nên **một ca bỏ sót ở đây không phải bằng chứng rằng hiệu chuẩn sai, mà là bằng chứng rằng không
> gian đặc trưng thiếu cơ chế ấy.** Hai thứ có hai cách chữa khác nhau, và chỉ một trong hai là cách
> chữa thống kê.

Khớp với một phát hiện cũ của chính dự án: kháng nalidixic độc lập QRDR ở Infantis quy về `gyrB` hoặc
bơm tống. Và khớp với phép kiểm khả thi 13:58 hôm nay: đột biến QRDR mạnh khủng khiếp mà chỉ 1,06% bộ
gene mang.

`verify.py`: **1.601 phép kiểm, TAT CA KHOP.**


## 14:22 ngày 14/12/2026, đợt HAD: em viết một khuyến nghị vào bản thảo rồi tự thử lại nó, và nó sai một nửa

Lúc 14:06 một phép quét **mô tả** cho kết quả mạnh: nửa trọng số cân bằng cho **đúng cùng** tỉ lệ bỏ
sót với trọng số đầy đủ mà nới tập ít hơn gần mười lần. Em viết thẳng vào bản thảo như **khuyến nghị
triển khai**, rồi chốt trước ngay một đợt thử lại, vì đó là một cực tiểu tìm được **sau khi** nhìn dữ
liệu, trên 22 ô.

Quy tắc đọc viết sẵn ba nhánh, trước khi biết kết quả:

> Nếu HAD3 trượt thì **gỡ khuyến nghị khỏi bản thảo ngay**. Nếu HAD1 trượt mà HAD3 đạt thì **đổi chữ**:
> nửa trọng số **rẻ hơn** nhưng **không** cho cùng tỉ lệ bỏ sót, và con số chênh phải viết ra.

Nhánh thứ hai xảy ra. Trên **107 ô** thay vì 22:

| hệ số | tỉ số bề rộng | bỏ sót | giá mỗi đơn vị |
|---|---|---|---|
| 0,5 | **0,9993** | 0,0401 | **0,128** |
| 1,0 | 1,0657 | **0,0285** | 0,159 |
| 1,5 | 1,2575 | 0,0211 | 0,780 |
| 2,0 | 1,6097 | 0,0218 | 2,067 |

Nửa trọng số **rẻ hơn** và gần như **không nới tập**, nhưng dừng ở bỏ sót 0,0401 chứ không xuống
0,0285. Chênh 0,0116 so với ngưỡng 0,01 đã chốt. **Nó là một điểm khác trên đường đánh đổi, không phải
món lợi không mất gì.** Câu "đúng cùng tỉ lệ" là tạo tác của mẫu nhỏ.

**Và khẳng định thứ hai lặp lại hoàn hảo:** tương quan hạng giữa bề rộng và giá, bên trong một phép
chữa, vẫn **1,000** trên 107 ô. Giá tăng đơn điệu, tỉ lệ đầu cuối **16,1 lần**. Nên câu "quan hệ ấy
sạch hơn khi ở trong một phép chữa" nay đã qua chốt trước.

**Nhất quán:** bỏ sót nền trên fold mới 0,1162 so với 0,1131 trên fold cũ, sát đến mức đáng mừng, và
nằm trong khoảng 0,05 tới 0,25 mà chốt trước đòi **trước khi** đọc bất cứ kết quả nào.

Hai đợt liền trong một giờ nói cùng một chuyện ở hai chỗ khác nhau: **cực trị tìm sau khi nhìn dữ liệu
thì lùi về trung bình.** HAC bác mệnh đề "trong dòng chứ không phải giữa dòng"; HAD bác phần "đúng cùng
tỉ lệ bỏ sót". Lần này mất tám phút chứ không mất một người phản biện.

Sổ cái: buổi này **63 phép thử, 26 sai, dự báo 28,4**. Toàn dự án **871 phép thử thật, 293 sai**.


## 13:52 ngày 14/12/2026, đợt HAC: kết quả âm chính lặp lại được, và nó đổi thành một câu chặt hơn

Đợt chốt trước đầu tiên của vòng cung này **không** đi thêm một phép chữa nào. Nó quay lại thử ba thứ
đã có, trên **fold mới**: bỏ **hai** serovar một lúc thay vì một, 278 ô chạy được, 258 ô sau chặn
nghiệm suy biến, so với 74 ô của đợt HR.

**Sai một trên sáu, dự báo sai 2,45.** Nhưng cái sai mới là cái đáng.

> **HAC4 trượt.** Em chốt trước rằng tỉ lệ mức hiếm, đại lượng **cần nhãn**, cũng sẽ không với tới
> ngưỡng 0,30 như năm đại lượng chưa gắn nhãn. Nó đạt **0,336**, trong khi đại lượng chưa nhãn mạnh
> nhất chỉ **0,282**. Cùng 258 ô, cùng kết cục, cùng ngưỡng. Thứ duy nhất phân biệt hai nhóm là **có
> nhãn hay không**.

Nên câu của bài đổi từ "không đoán trước được chỗ vỡ" thành **"không đoán trước được nếu không có
nhãn"**. Chặt hơn, và nó chỉ đúng một chỗ để giám sát: lấy vài chục nhãn từ dòng mới, đừng ngồi nhìn
thống kê dịch chuyển hiệp biến, vì ở đây thống kê ấy gần như không mang tín hiệu (am 0,024, p 0,70).

**HAC5 đạt, tức kết quả âm chính lặp lại được** trên fold khác hẳn, và trần nhiễu lên 0,969 nên chỗ
trống không phải do thiếu dữ liệu.

**HAC2 đạt trên giấy nhưng em không nâng khẳng định.** Mệnh đề "bề rộng bám độ tản **trong** dòng chứ
không phải **giữa** dòng" hậu nghiệm cách nhau 0,279; trên fold mới cách nhau **0,0107**, bootstrap
cho khoảng trùm số không, chiều giữ được 57,3 phần trăm, hai đại lượng lại tương quan 0,66. Chấm thì
chấm đúng như đã viết, nhưng kết luận đi theo chứng cứ. Cái sống là bề rộng bám độ tản MIC, rho 0,588.

**Và một quy tắc đọc chốt trước lại bắt được lỗi của chính em.** Nó dặn độ phủ trên fold mới phải thấp
hơn hoặc bằng 0,8579 của HR, nếu cao hơn thì nghi cài đặt. Nó in 0,8619. Truy ra: **lỗi ở bộ chấm**,
vì HR gộp **không trọng số trên toàn bộ 74 ô** còn em gộp **có trọng số trên 258 ô đã lọc**. So cho
cùng cách thì HR 0,8579 và HAC 0,8581, chênh 0,0002; và theo đúng cách có trọng số của HR thì HAC
**thấp hơn** (0,8629 so với 0,8686), đúng hướng. Em giữ **nguyên** ngưỡng đã chốt thay vì nới nó, nên
dòng cảnh báo vẫn in và dòng thứ hai giải thích.

Sổ cái: buổi này **57 phép thử, 25 sai, dự báo 26,2**. Toàn dự án **865 phép thử thật, 292 sai**.


## 13:39 ngày 14/12/2026, soát bản thảo hai: ba câu trả lời đã nằm sẵn trên đĩa, và con số tệ nhất hoá ra là một độ lệch

Hôm nay em viết `results/ban_thao_2_mic/PHAN_BIEN_DU_KIEN_VI.md`, mười hai câu phản biện dự kiến. Viết
tới câu số 8, "sao chỉ 30 họ gene, sao không k-mer", em định nhận đó là chỗ yếu thật. Rồi mới đọc
`results/ASSESSMENT_AND_ROADMAP.md`. **Ba thứ đã có sẵn:**

- **K-mer đã so rồi**, và kết quả là một ví dụ độc lập của chính luận điểm bài: k-mer **hơn** khi chia
  ngẫu nhiên (AUC 0,968 so với 0,948) và **kém** khi bỏ một serovar (0,900 so với 0,926). Thứ trông tốt
  hơn ở phép kiểm dễ lại tệ hơn ở phép kiểm đúng. Một chỗ yếu thành một chỗ dựa.
- **Biểu diễn học được cũng đã thử**: GraphSAGE trên đồ thị hai phía, F1 0,519 so với 0,724. Nên giới
  hạn thật hẹp hơn nhiều so với câu phản biện chung chung, và em viết lại cho đúng chỗ hẹp ấy.
- **Bộ lọc của bài tự loại hết đĩa khuếch tán**: 29.109 trên 29.123 bản ghi là vi pha loãng, **không
  một bản ghi đĩa nào**, nên bài đã thoả khuyến nghị của một đợt soát nguồn gốc cũ mà không biết.

**Rồi một phép kiểm khả thi giết một đợt và sinh ra một kết quả.** Em định chốt trước đợt thêm đột
biến điểm QRDR cho nhóm quinolone. Đếm trước: chỉ **16 trên 1.503** bộ gene mang đột biến, 1,06%, cột
gần như hằng số. Đợt chết. Nhưng cùng hai phút ấy giải thích con số tệ nhất dự án:

> **Ciprofloxacin ở 0,003 không phải vì mô hình sụp, mà vì nó lệch đúng một bậc quá tay.** 80,1% bản
> ghi bị chặn trái nên mô hình đoán đáy bảng (0,0078 mg/L, 308 trên 317 bộ gene), còn quan sát đo chính
> xác nằm ở 0,0312 (283 trên 317), tức **đúng hai bậc**. Phép đo cho một. **Nới lên hai bậc: 0,003
> thành 0,8991.** Sai lệch trung vị đúng 2.

Đã sửa ở `KET_QUA_GON_EN.md`, `KET_QUA_EN.md`, `BAN_LUAN_EN.md`, `KHUNG_VI.md`, và ghi chú đợt đo đồng
thuận. Có phép kiểm tính lại trong `verify.py`.

**Và luận điểm trung tâm được đo chính xác hơn.** Bài đang viết "xếp theo bề rộng thì xếp đúng theo giá
gần như y hệt". Đo ra: theo **xếp hạng** thì rho 0,800 p 0,200, **không vững**, có một cặp đảo. Theo
**độ lớn** thì r 0,993 p 0,007, và bỏ bất kỳ điểm nào r vẫn từ 0,942. Đường khớp: giá bằng 0,712 nhân
tỉ số trừ 0,686, nên mỗi 10% bề rộng thêm tốn 0,071, và phép chữa **không nới chút nào** được đoán tốn
0,027, đúng bằng giá rẻ nhất đo được. Nay có **hình 5**, hình đầu tiên cho luận điểm trung tâm.

Bài học: **trước khi viết "bài này không làm X" vào Giới hạn, tìm trong chính dự án xem X đã làm
chưa.** Và **khi một ô tệ hơn hẳn mọi ô khác, in phân bố dự đoán cạnh phân bố quan sát trước khi giải
thích**; thường đó là một độ lệch, không phải một sự sụp, và độ lệch là một phát hiện.


> **Đợt HAB, 13:10 ngày 14/12/2026** — lần thử **thứ ba** tìm mô hình nền mạnh hơn. Cũng không mạnh
> hơn **đều**, nhưng nó **sửa lại tiêu chí trung tâm của cả vòng cung**, nên là đợt đáng giá nhất
> trong ba. Tóm tắt `results/mic_tang_cuong_20270216/SUMMARY_VI.md`, deck `slides/123_thang_gia_vi.pptx`
> (đã dựng lại để mang tiêu chí mới và cả bốn phép chữa).
>
> **Làm gì.** Tăng cường gradient ngay trên hàm hợp lý có kiểm duyệt: giữ nguyên ngưỡng, thay
> `eta = X @ beta` bằng chính nó cộng một tổng cây, mỗi cây khớp vào đạo hàm giải tích của log hợp lý
> theo eta. Đạo hàm **tự viết và đã kiểm bằng sai phân số** trước khi chạy: lệch 2,6 nhân mười mũ âm
> bảy, tương quan 1,000000, đúng cho cả ba kiểu quan sát. Siêu tham số chọn trên **dữ liệu tổng hợp**,
> không dò trên đoàn hệ nghiên cứu. Mô hình `code/gr1_mic/mo_hinh_tang_cuong.py`.
>
> **Kết quả.** Log hợp lý giữ lại chỉ tốt lên ở **4 trên 10** thuốc, nên HAB1 trượt và giới hạn đứng.
> Máy chạy thật: trung bình 170 vòng, 72 trên 74 ô dùng ít nhất một cây.
>
> **Nhưng nó KHÔNG nới tập**, tỉ lệ bề rộng chỉ **1,011** (HAA 1,92, HZ 1,03), và giá mỗi đơn vị chỉ
> **0,053**, đứng nhì sau trọng số cân bằng. Nó hạ bỏ sót **0,108 xuống 0,054** với **0,3 điểm** dám
> quyết.
>
> **Và đó là chỗ nó sửa tiêu chí.** Câu cũ gán sự khác nhau cho chỗ **nằm** của phép chữa, mô hình so
> với lớp hiệu chuẩn. Đợt này bác: bỏ tỉ lệ odds và tăng cường **đều sửa ở mô hình** mà một mua bằng
> dè dặt còn một mua bằng phân biệt. Xếp bốn phép chữa theo **tỉ lệ bề rộng** thì xếp đúng theo giá:
>
> | phép chữa | tỉ lệ bề rộng | giá |
> |---|---|---|
> | tăng cường gradient | 1,011 | 0,053 |
> | trọng số cân bằng lớp | 1,067 | 0,027 |
> | gộp chéo dòng cộng trọng số | 1,247 | 0,237 |
> | bỏ tỉ lệ odds | 1,922 | 0,677 |
>
> **Tiêu chí mới:** *phép chữa nào làm tập rộng ra thì nó mua bằng dè dặt; phép nào không nới tập thì
> nó mua bằng phân biệt.* Và nó kiểm được chỉ bằng cách in thêm một cột bề rộng. Lớp hiệu chuẩn luôn
> rơi về phía dè dặt vì nới tập là cách duy nhất nó có, nên tên bài vẫn đúng.
>
> **Lợi ích tập trung ở đúng chỗ đáng.** Chloramphenicol, thuốc mà đợt HP chỉ ra là có tín hiệu bị bỏ
> phí: log hợp lý am 0,8942 lên am 0,8158, độ phủ 0,8261 lên **0,9124**, bỏ sót 0,5625 xuống
> **0,0469**, trùng **đúng** kết quả của trọng số cân bằng bằng một đường hoàn toàn khác. Và nó hại ở
> gentamicin, nơi không có cấu trúc để tìm.
>
> Sổ cái: **859 phép thử thật, 291 sai**. Buổi này (HR tới HAB) 51 phép thử, 24 sai, dự báo 23,8.
>
> **Câu còn mở đã đóng ngay, 13:17, bằng một phép kiểm hai phút thay cho một đợt ba mươi phút.** Em
> định chốt trước một đợt hỏi "bật tăng cường theo từng thuốc có được không", nhưng chạy phép kiểm
> khả thi trước đã, và nó trả lời luôn: **không**.
>
> - Lợi ích trên tập giữ lại **không tương quan** với lợi ích trên tập huấn luyện (rho am 0,083,
>   p 0,48) cũng không với số vòng đã giữ (am 0,125, p 0,29).
> - Siết ngưỡng theo lợi ích huấn luyện làm **tệ đi**: lợi trung bình 0,0067 xuống 0,0020.
> - Mô phỏng chọn theo thuốc bằng bỏ-một-ô đúng **41 trên 74**, tức 0,554, **thua** quy tắc tầm
>   thường "không bao giờ bật" (0,568).
> - Lợi ích nằm ở **từng ô** chứ không ở thuốc: chloramphenicol có lợi trung bình lớn nhất 0,1153 mà
>   độ tản 0,2514 và một nửa số ô âm.
>
> Câu đúng để viết: **tăng cường cải thiện ở vài chỗ, và không gì nói trước được chỗ nào, kể cả dữ
> liệu huấn luyện đã có nhãn.** Nó là một quan sát, không phải khuyến nghị. Và nó song song với M11:
> ở đó không đoán trước được chỗ vỡ từ dữ liệu **chưa** gắn nhãn, ở đây không đoán trước được chỗ
> giúp từ dữ liệu **đã** gắn nhãn.
>
> Đây là lần **thứ tư** trong buổi việc đếm khả thi trước khi viết chốt trước trả công.

# Bắt đầu ở đây (sau đợt HAA)

> **Đợt HAA, 12:39 ngày 14/12/2026** — lần thử **thứ hai** tìm một mô hình nền mạnh hơn, và cũng
> không tìm được. Nhưng hai lần hỏng cùng một kiểu, và chính chỗ ấy là kết quả.
> Tóm tắt `results/mic_bo_ti_le_odds_20270215/SUMMARY_VI.md`.
>
> **Làm gì.** Bỏ giả định tỉ lệ odds: thay một logit tích luỹ dùng chung vector hệ số bằng **K trừ 1
> bộ phân loại nhị phân riêng**, mỗi bộ cho một ngưỡng tích luỹ, và mỗi bộ chỉ huấn trên những quan
> sát mà chỉ báo "mức nhỏ hơn hoặc bằng j" **xác định được**. Nhờ thế **cả hai kiểu kiểm duyệt đều
> vào đúng chỗ của nó**, chứ không phải bỏ đi hay đoán. Mô hình `code/gr1_mic/mo_hinh_khong_ti_le.py`.
>
> **Kết quả.** Mô hình linh hoạt hơn nhưng **yếu hơn hẳn**: độ đồng thuận thiết yếu gộp theo ca
> **0,9428 xuống 0,7935**. Nó hạ bỏ sót (0,1080 xuống 0,0331) nhưng bằng cách nới tập **gần gấp đôi**
> (2,107 lên 4,050 mức), và 19 trên 74 ô có tập hai phía phủ trọn lưới trên hơn nửa số bộ gen.
>
> **Thang giá, tức mất bao nhiêu tỉ lệ dám quyết cho mỗi điểm bỏ sót giảm được:**
>
> | phép chữa | nằm ở đâu | giá |
> |---|---|---|
> | trọng số cân bằng lớp | hàm mục tiêu | **0,027** |
> | gộp chéo dòng cộng trọng số | lớp hiệu chuẩn | 0,237 |
> | bỏ tỉ lệ odds | mô hình | **0,677** |
>
> Ba con số đo trên ba tập ô khác nhau nên là xếp hạng chỉ báo, nhưng khoảng cách quá lớn để là ngẫu
> nhiên. **Ba thứ rất khác nhau đều mua bằng dè dặt; chỉ một thứ trong cả vòng cung mua bằng phân
> biệt.**
>
> **Câu hỏi của phản biện đóng lại, vào phần Giới hạn.** Hai hướng đã thử (làm giàu đặc trưng, bỏ tỉ
> lệ odds), cả hai cho mô hình yếu hơn. Hướng chưa thử: tăng cường gradient trên chính hàm hợp lý có
> kiểm duyệt, phải tự viết đạo hàm.
>
> **Và quy tắc nhất quán trong lần này sạch ngay từ đầu**, vì em đã mang bài học của đợt HZ vào thẳng
> bộ chấm: đối chiếu trên bản **không lọc**. Lệch 0,0000 trên cả mười thuốc.
>
> Sổ cái: **853 phép thử thật, 289 sai**. Buổi này (HR tới HAA) 45 phép thử, 22 sai, dự báo 21,0, tức
> hiệu chuẩn đang chuẩn.
>
> Thư mục bản thảo thứ hai nay có đủ: khung 20 khẳng định, Tóm tắt 250 chữ, Phương pháp, Kết quả,
> Bàn luận, Bảng 1, bốn hình kèm chú thích tiếng Anh, và **một bản cài đặt tham chiếu**
> `code/gr1_mic/bo_du_doan_mic.py` gom ba mảnh thành một giao diện.

# Bắt đầu ở đây (sau các đợt HV, HY, HZ)

> **Ba đợt, 14/12/2026 trưa** — và cả ba đều sửa lại một câu em tưởng đã chắc.
> Deck `slides/122_tach_roi_vi.pptx`. Khung bản thảo thứ hai: `results/ban_thao_2_mic/KHUNG_VI.md`,
> nay 19 khẳng định, có đủ Tóm tắt, Phương pháp, Kết quả, Bàn luận và ba hình.
>
> **HV, cần bao nhiêu dòng.** Em đi tìm một đường cong độ phủ theo số dòng huấn luyện và **không có
> đường cong nào**: bảo đảm conformal giữ theo cấu trúc ở mọi cỡ hiệu chuẩn. Cái giảm đơn điệu là
> **tỉ lệ tập phủ trọn lưới**, từ **0,375 xuống 0,073**, và bề rộng 4,13 xuống 2,68 mức.
> Streptomycin là ví dụ cực đoan: hai dòng cho độ phủ **0,9922** bằng cách để **88,7%** số tập vô
> dụng. **5 trong 6 dự đoán trượt**, vì em viết chúng như thể độ phủ mới là thứ cải thiện được.
> Khuyến nghị đổi: *bảo đảm giữ ở mọi N; N quyết định bao nhiêu lần bạn nhận được câu trả lời có nghĩa.*
>
> **HY, giai thừa hai nhân hai.** Sự tách rời là **bất đối xứng**. Đổi hàm mục tiêu **không** động
> tới độ phủ (tác động chéo +0,0005 trên nền +0,0754). Nhưng đổi hiệu chuẩn **có** giảm bỏ sót, từ
> 0,331 xuống 0,147, nên câu cũ "hiệu chuẩn không chữa được" **quá mạnh và đã sửa**. Chỗ cứu nó là
> cách: hiệu chuẩn mất 0,0437 dám quyết cho 0,1840 bỏ sót, hàm mục tiêu chỉ mất 0,0080 cho 0,2931,
> tức **rẻ hơn 8,7 lần**. Một bên mua bằng **dè dặt**, bên kia bằng **phân biệt**. Tương tác +0,1746
> nên hai phép chữa **dưới cộng tính**.
>
> **HZ, có phải mô hình nền yếu không.** Ánh xạ đặc trưng giàu hơn **không** cho mô hình mạnh hơn
> (độ đồng thuận gộp theo ca giảm 0,9428 xuống 0,9261), nên theo đúng quy tắc đọc đã chốt, đợt này
> **không trả lời được** câu hỏi và em ghi đúng vậy. Câu hỏi của phản biện vẫn để ngỏ. Nhưng nó cho
> một thứ khác: ánh xạ giàu làm **dự đoán điểm tệ đi mà độ phủ tốt lên** bằng cách nới tập, tức cùng
> mẫu hình với HY. Phát biểu mở rộng: *bất cứ thứ gì làm phân bố dự đoán phẳng hơn đều nâng độ phủ
> mà không chạm vào khả năng phân biệt.*
>
> **Quy tắc nhất quán trong gọi lại ba lần, và đó là chỗ đáng tiền nhất của kỷ luật này.** Một **lỗi
> thật** (HY lần đầu dùng sai dân số test, `n_khang` tụt 132 xuống 49) và hai **báo động giả** (tiêu
> chí nhận ô khác nhau; bộ chấm đối chiếu bản lọc với bản không lọc). Cả ba lần em đều phải dừng mới
> biết là cái nào.
>
> **Phép kiểm sức khoẻ của mô hình nền** (`results/mic_do_dong_thuan_20270212/`): độ đồng thuận
> thiết yếu **0,9428** gộp theo ca, đúng tầm ngành báo. Ciprofloxacin ở 0,0032 không phải mô hình
> hỏng mà là dữ liệu: **1.343 trên 1.677** quan sát bị chặn trái.
>
> **Phân tích hiệu chuẩn độ tin** (`results/hieu_chuan_do_tin_20270214/`): trên cả 829 phép thử em
> hiệu chuẩn tốt và hơi dè dặt, nhưng **đêm nay đảo chiều**, tự tin quá mức 15 tới 27 điểm ở mọi dải
> trên 55. Nguyên nhân đếm được: **10 trong 39 lần sai là trượt vì ngưỡng đếm**, không vì phương pháp.
>
> Sổ cái: **847 phép thử thật, 286 sai**. Đêm nay 92 phép thử, 47 sai, dự báo 38,5.
>
> **Còn mở:** amox clav tụt 0,9706 xuống 0,8059 dưới ánh xạ giàu và chưa biết vì sao. Độ phủ của
> nhánh tốt nhất vẫn dưới 0,90 ở vài thuốc. Và một mô hình nền **thật sự** mạnh hơn mà vẫn giữ phần
> kiểm duyệt thì chưa ai thử.

# Bắt đầu ở đây (sau các đợt HS, HT, HU)

> **Ba đợt, 14/12/2026** — và chúng cắt đôi bài toán. Deck `slides/121_doi_muc_tieu_vi.pptx`.
> Khung bản thảo thứ hai: `results/ban_thao_2_mic/KHUNG_VI.md`.
>
> **Phát biểu trung tâm, dựng được từ ba đợt này:** *lớp hiệu chuẩn phân phối lại mức dè dặt, nó
> không tạo ra khả năng phân biệt.*
>
> **HS, đổi hàm mục tiêu.** Trọng số cân bằng lớp trong hàm hợp lý có kiểm duyệt đưa tỉ lệ bỏ sót từ
> **0,323 xuống 0,039**, hơn hẳn chốt chặn của HQ (0,085), **và rẻ hơn** (dám quyết 0,878 so với
> 0,858). Bốn trong sáu dự đoán trượt, trượt theo hướng **tốt hơn em nghĩ**. Cơ chế đo được: ở
> chloramphenicol ngưỡng **không dịch** (+0,0016) còn hệ số `floR` tăng 4,897 lên **6,206**, tức
> trọng số nới rộng hệ số **dốc** chứ không lệch hệ số **chặn**. Đã gắn đính chính vào tóm tắt HQ vì
> HQ viết "chỉ khi tách phép quyết định" mới dùng được tín hiệu, và câu ấy sai.
>
> **HT, phép chữa chuẩn của ngành.** Conformal **có trọng số** (Tibshirani 2019) nâng độ phủ 0,8644
> lên **0,9158** và số thuốc đạt danh nghĩa từ 0 lên 8 trên 10, tức **hơn** gộp chéo dòng của HK
> (0,9014), ngược hẳn dự đoán. Nhưng đắt gấp hơn hai lần (+0,887 so với +0,371 mức). **Cộng cả hai
> thì trội nhất: 0,9220 và 9 trên 10 thuốc với giá chỉ +0,400.** Đây là khuyến nghị mới của bài.
> Cơ chế của cái giá: cỡ mẫu hiệu dụng Kish dưới 50% ở **10 trên 10** thuốc, trung vị 0,21.
>
> **HU, Mondrian theo nhãn thật.** Phép chữa của công trình gần nhất **không chuyển**: tỉ lệ bỏ sót
> **y hệt nền trên cả năm thuốc**, không sai một chữ số, dù nó làm tụt dám quyết tới 0,29 điểm ở amox
> clav. Mondrian theo từng mức có nhóm suy biến ở **9 trên 10** thuốc. Lý do đo được: ca bỏ sót là ca
> mô hình **tự tin mà sai**, khối xác suất dưới mức thật xấp xỉ 1, nên không phân vị nào kéo lên được.
>
> **Chuyện ngưỡng, đóng lại bằng số.** Hàm ngưỡng của dự án lấy cao hơn công thức chuẩn đúng một bậc
> thống kê thứ tự (`np.quantile` nội suy theo `(n-1)q`). Đo thẳng trên cùng một nhánh: chênh **0,0068**
> độ phủ, khác ở 13 trên 74 ô. Không đổi kết luận nào. Nhưng nó **gấp đôi** cỡ nhóm tối thiểu cho
> hiệu chuẩn theo nhóm, 19 thay vì 9, và đó mới là hệ quả đáng kể.
>
> **Đoàn hệ thứ hai: đã kiểm, không dùng được.** NARMS nội bộ chia theo dòng thì được (6 cụm đạt ở
> K150 và K200) nhưng thang MIC thưa và đứt quãng (tetracycline chỉ 3 mức, ampicillin nhảy 4 lên 32),
> và nhãn lưu là nhị phân. Đây là **giới hạn có lý do đo được**, không còn là việc còn thiếu.
>
> Sổ cái: **829 phép thử thật, 278 sai**. Đêm nay 74 phép thử, 39 sai, dự báo 30,3.
> `verify.py` in **TAT CA KHOP**, 1.515 phép kiểm. Nó bắt được một lỗi chép tay trong tóm tắt HS
> (0,8871 lẽ ra là 0,8852), đã sửa.
>
> **Một đính chính cho các mục cũ hơn trong chính tệp này.** Soát bản thảo tìm ra cặp số "Kentucky ở
> nalidixic acid từ **0,465** lên **0,918**", dùng ở mục sau đợt HK và mục sau đợt HQ, **trộn hai
> đợt**: 0,465 là của đợt HI (fold 3 của `hi_theo_fold.csv`) còn 0,918 là của đợt HK. Trong chính đợt
> HK, nhánh nền cho ô ấy là **0,4816**. Cặp đúng để so trong cùng một đợt là **0,482 lên 0,918**.
> Chênh 0,017, không đổi kết luận nào, nhưng đặt số của hai đợt cạnh nhau là sai. Đã gắn đính chính
> đầy đủ vào đầu `results/mic_cheo_dong_20270130/SUMMARY_VI.md` và đã sửa trong bản thảo tiếng Anh.
> Các mục cũ trong tệp này giữ nguyên theo đúng kỷ luật dự án.
>
> **Còn mở:** nalidixic acid dưới trọng số vẫn bỏ sót 11,1%. Streptomycin gần như vô dụng ở mọi nhánh
> và chưa biết vì sao. Và tám serovar là tất cả những gì đoàn hệ có.

# Bắt đầu ở đây (sau đợt HR)

> **Đợt HR, 14/12/2026** — hỏi liệu có đoán trước được dòng nào sắp vỡ độ phủ hay không, khi chưa có
> nhãn. Trả lời: **không**, và điều đáng giá là biết được **vì sao không**.
> Deck `slides/120_bao_truoc_vi.pptx`, tóm tắt `results/mic_bao_truoc_20270206/SUMMARY_VI.md`.
>
> **Sửa một tiền đề của chính dự án.** Câu còn mở ghi ở đợt HQ là "vì sao độ phủ vỡ ở Kentucky". Câu ấy
> **đặt sai**. Đếm trên bảng: Kentucky có 5 ô dưới 0,85, **đúng bằng Infantis**, và 24 trên 74 ô nằm
> dưới mức ấy. Ô tệ nhất cả bảng không phải của Kentucky mà là **Enteritidis ở streptomycin, 0,037**.
> Chỗ vỡ tản ra theo ô, không tụ vào một dòng. Kentucky nổi ở đợt HI chỉ vì nó là ô tệ nhất của **một**
> thuốc.
>
> **Năm đại lượng chưa gắn nhãn, không cái nào đủ.** Mạnh nhất 0,272 so với ngưỡng 0,30 đã chốt, nên
> HR1 trượt. Cả năm, in đủ để chống bẫy người thắng cuộc: AUC phân biệt miền am 0,099, mô hình tự nghi
> ngờ am 0,272, khoảng cách gene 0,258, họ gene chưa thấy 0,205, lệch tâm am 0,231.
>
> **Phép thử chuẩn của ngành đo sai thứ.** Trung vị AUC phân biệt miền vượt 0,80 ở **10 trên 10** thuốc
> (0,726 tới 0,996), tức các dòng tách rất rõ chỉ với 30 họ gene. Nhưng nó là đại lượng **yếu nhất**
> trong năm. Tách được không nói gì về chuyện có vỡ hay không. Đối chứng rỗng chạy đúng: chia ngẫu nhiên
> chính tập huấn luyện thì AUC về **0,4975**.
>
> **Đại lượng mạnh nhất đạt rỗng.** Mô hình tự nghi ngờ tương quan **0,594 với độ rộng tập**: nghi ngờ
> nhiều thì xác suất phẳng, tập rộng ra, độ phủ tăng. Dấu ngược với cơ chế, nên HR2 đạt mà không có
> nghĩa.
>
> **Và không phải tại thước đo nhiễu.** Thêm sau chốt trước: độ tin cậy của chỗ hụt phủ là **0,947**,
> trần trên của mọi |rho| là **0,973**. Nếu không đo cái này thì đã có thể đổ thất bại cho cỡ mẫu.
>
> **Kể cả thứ cần nhãn mới thấy cũng không đủ.** Tỉ lệ rơi vào mức pha loãng hiếm đạt 0,299, **cũng
> dưới** ngưỡng 0,30. Nó giải thích gọn đúng một ô (Enteritidis ở streptomycin: 26 trên 27 bộ gen ở một
> mức mà bảy serovar huấn luyện gần như không có), chứ không giải thích mẫu hình chung.
>
> **Bộ chọn nổ quy tắc rỗng**, chỉ 4 trên 10 thuốc có cả ô gắn cờ lẫn ô không, vì phương sai giữa các
> thuốc gấp **2,24 lần** trong từng thuốc. Nếu cứ tính thì cũng trượt (0,681 lợi với 0,730 giá).
>
> Chấm: 4 phép thử thật, 2 sai, 2 nổ quy tắc rỗng. `verify.py` in **TAT CA KHOP**, 1.487 phép kiểm, có
> 14 phép kiểm HR mới. Nhất quán trong khớp tuyệt đối: dựng lại nhánh chuẩn và đối chiếu đợt HK trên cả
> 74 ô, lệch lớn nhất **0,0000**.
>
> **Hệ quả triển khai:** vì không biết trước ô nào vỡ, phải trả giá độ rộng cho **mọi** ô, 2,268 lên
> 2,480 mức, để nâng độ phủ 0,858 lên 0,894. Nói rộng có chọn lọc là ý hay mà dữ liệu không đỡ.
>
> **Còn mở:** nalidixic acid vẫn bỏ sót 38,9% ca kháng dưới chốt chặn của HQ. Và chưa biết vì sao
> chloramphenicol ở Kentucky vỡ xuống 0,472 trong khi **mọi** đại lượng, kể cả đại lượng cần nhãn, đều
> không thấy gì bất thường ở ô đó.

# Bắt đầu ở đây (sau đợt HQ)

> **Vòng cung HI tới HQ, 14/12/2026** — chín đợt liền, và kết thúc có kết quả dương dùng được.
> Deck `slides/119_vong_cung_vi.pptx`.
>
> **Bốn đợt đầu dựng công cụ.** HI dựng lớp hiệu chuẩn cho tập dự đoán có bảo đảm, điểm lệch chịu được
> kiểm duyệt: chia ngẫu nhiên đúng danh nghĩa 10 trên 10 thuốc, chia theo dòng tụt ở 9 trên 10. HJ thử
> chữa bằng hiệu chuẩn trên **một** dòng và làm tệ hơn, vì ngưỡng tản gấp **1,73 lần**. HK **gộp bảy
> dòng** thì chữa được: hơn conformal chuẩn ở 8 trên 10, Kentucky ở nalidixic từ 0,465 lên **0,918**.
> HL thử Mondrian và chuẩn hoá, cả hai hỏng vì nhóm suy biến.
>
> **Rồi HM làm nổ quy tắc rỗng, và chỗ nổ là phát hiện lớn nhất.** Phép chấm của cả bốn đợt chỉ tính quan
> sát đo chính xác, mà bộ gen kháng thì MIC hay bị kiểm duyệt trên: **2.026 ca kháng, chỉ 416 ca đo chính
> xác, tức 79,5% biến mất**. Đã gắn cảnh báo vào đầu bốn bản tóm tắt. HN thử tính cả kiểm duyệt thì thước
> đo **gần như rỗng**: 96,8% quan sát chặn trên thoả một cách tầm thường.
>
> **HO đổi hình dạng tập** sang cận trên một phía, nên chuyện vô dụng đếm được: độ phủ 0,9029, vô dụng
> 0,101, và 84,9% bộ gen được gọi chắc nhạy. Lúc ấy con số thật hiện ra: tỉ lệ ca **thật sự kháng** bị gọi
> là nhạy chạy từ 1,4% (amox clav) tới **100%** (nalidixic acid), bám theo độ phổ biến của kháng thuốc.
>
> **HP tách lỗi đặc trưng khỏi lỗi phương pháp, và kết luận dứt khoát.** Chloramphenicol có `floR` tương
> quan **0,968**, hồi quy logistic thường đạt **AUC 1,000** và bắt **100%** ca kháng, trong khi đường ống
> bỏ sót 56,25%. Và `gyrA` **có** trong đặc trưng của nalidixic (0,858), nên giả định về QRDR bị bác lần
> thứ ba. Đây là **lỗi phương pháp**.
>
> **HQ chữa, và chữa ở tầng quyết định.** Một chốt chặn bằng bộ phân loại đưa bỏ sót trung bình từ
> **0,323 xuống 0,085**, chloramphenicol từ 0,5625 xuống **0,000**, nalidixic từ 1,000 xuống 0,389, mà
> giá chỉ **2,9 điểm phần trăm** số ca dám quyết. Đưa điểm ấy vào mô hình như một cột đặc trưng thì
> **không giúp** và còn làm hỏng độ phủ chung, nên vấn đề nằm ở **hàm mục tiêu** của mô hình thứ tự.
>
> **Còn mở:** nalidixic acid vẫn bỏ sót 38,9% ca kháng, và vẫn chưa biết vì sao độ phủ vỡ ở Kentucky.

# Bắt đầu ở đây (sau đợt HK)

> **Các đợt HI, HJ, HK, 14/12/2026** — một vòng cung ba đợt, và là **kết quả dương rõ nhất nhiều đêm**.
> Bài toán: mô hình MIC cần trả về một **tập mức pha loãng có độ phủ bảo đảm**, vì đợt HF đã cho thấy độ
> tin của chính mô hình hỏng.
>
> - **HI** (`results/mic_phu_hop_20270128/`) dựng lớp hiệu chuẩn với điểm lệch **chịu được kiểm duyệt**.
>   Chia ngẫu nhiên thì độ phủ đúng danh nghĩa **10 trên 10** thuốc; chia theo dòng thì tụt ở 9 trên 10,
>   chỗ vỡ nặng nhất là Kentucky ở nalidixic acid, **0,465**. Ba đạt ba trượt. **Đã đính chính**: ba cách
>   đọc nguyên nhân đều không đứng, không được trích con số 0,434.
> - **HJ** (`results/mic_hieu_chuan_dong_20270129/`) thử chữa bằng hiệu chuẩn trên **một** dòng giữ lại,
>   và **làm tệ hơn**: 4 trên 10 thuốc đúng danh nghĩa so với 8 của đối chứng trộn cùng cỡ. Lý do đo được
>   ở **10 trên 10** thuốc: ngưỡng tản hơn **1,73 lần**. Một đạt năm trượt, đợt tự tin quá mức nhất.
> - **HK** (`results/mic_cheo_dong_20270130/`) **gộp điểm lệch từ bảy dòng** rồi mới lấy phân vị, mô hình
>   dự đoán khớp trên toàn bộ. Hơn conformal chuẩn ở **8 trên 10** thuốc, số thuốc đúng danh nghĩa từ
>   **6 lên 8**, nalidixic acid từ 0,801 lên **0,915**, và Kentucky từ 0,465 lên **0,918**, tức chữa được
>   chỗ vỡ nặng nhất. Giá phải trả: tập rộng thêm **0,28** mức. Năm đạt một trượt, câu trượt trượt theo
>   chiều tốt. Hai thuốc không cải thiện là ciprofloxacin và ceftiofur.
>
> Lần chạy đầu của HK tưởng là "độ phủ lên mà bề rộng giảm"; **quy tắc đọc chốt trước bắt được** đó là
> lỗi cài đặt của nhánh nền, đã sửa và chạy lại. Deck `slides/118_cheo_dong_vi.pptx`.

# Bắt đầu ở đây (sau đợt HI)

> **Đợt HI, 14/12/2026** (`results/mic_phu_hop_20270128/SUMMARY_VI.md`): thêm một **lớp hiệu chuẩn bọc
> ngoài** mô hình thứ tự, trả về **tập mức pha loãng có độ phủ bảo đảm** thay vì một con số tin cậy tự mô
> hình nghĩ ra, vì đợt HF đã cho thấy độ tin ấy hỏng. Điểm lệch chịu được kiểm duyệt. **Sáu dự đoán: ba
> đạt, ba trượt**, và đây là **đợt có kết quả dương** đầu tiên sau ba đêm. Chia ngẫu nhiên thì độ phủ
> **đúng danh nghĩa ở 10 trên 10 thuốc**, tức cài đặt chạy đúng. Chia theo dòng thì tụt ở **9 trên 10**
> thuốc, nhưng chỉ **2** thuốc rơi dưới 0,87 và mức tụt trung bình chỉ **âm 0,033**, nên bảo đảm **cong
> chứ không gãy** — em đã đoán nó vỡ rộng và nó không vỡ. Tập phù hợp lại **gọn hơn** tập 0,90 của chính
> mô hình ở **8 trên 10** thuốc, nên hiệu chuẩn tốt hơn mà không phải đánh đổi bề rộng. **Cơ chế em chốt
> trước bị bác**: hồ sơ gene chưa thấy không giải thích gì (3 trên 10; tương quan cộng 0,019), nên luật
> ấy giải thích được chuyện từ chối trả lời ở HF nhưng không giải thích chuyện mất độ phủ. Cách đọc **hậu
> **ĐÃ ĐÍNH CHÍNH 04:46 cùng ngày**: cách đọc hậu nghiệm ban đầu SAI. Trong đoàn hệ có MIC phòng thí
> nghiệm chỉ **1,4% bộ gen kháng nalidixic** và chỉ **17 bộ gen** mang thay thế QRDR kinh điển, nên
> chuyện thiếu cơ chế kháng không giải thích được gì; chỗ thật sự xảy ra là Kentucky có **nền nhạy cảm
> thấp hơn một bậc** (lệch âm 0,544). Và cả ba cách đọc đều không đứng khi kiểm trên mười thuốc (gene
> giải thích cộng 0,434, lệch nền cộng 0,013, tỉ số âm 0,103), nên **không được trích 0,434 như một phát
> hiện**: nó chỉ là cái hợp nhất trong ba lần thử. Phần được chấm HI1 tới HI6 không đổi. Giữ lại Kentucky
> thì độ phủ còn 0,465 với bề rộng 1,16, tức **hẹp và sai**, còn **vì sao thì chưa biết**.
> Deck `slides/117_bao_dam_vi.pptx`.
>
> **Đợt HH đã dừng** (`results/mic_bon_loai_20270127/`): định mở phép so mô hình sang ba loài khác, dừng
> giữa chừng vì **bài là nghiên cứu trên Salmonella**, các loài kia chỉ để tham khảo và đợt HE đã làm
> xong vai trò ấy. Không có kết quả nào, sáu dự đoán chưa từng được chấm.

# Bắt đầu ở đây (sau đợt HG)

> **Đợt HG, 14/12/2026** (`results/mic_da_thuoc_20270126/SUMMARY_VI.md`): thay đổi kiến trúc nhỏ, bắt
> mười bốn thuốc **chia nhau một không gian cơ chế** bằng hệ số hạng thấp thay vì khớp riêng từng thuốc.
> **Sáu dự đoán: ba đạt, hai trượt, một không phải phép thử.** Kết quả âm và âm mạnh: học chung **thua
> khớp riêng ở 12 trên 14 thuốc** trên log hợp lý, và thua **nặng nhất đúng ở khối beta lactam** (âm
> 0,205 so với ngoài khối âm 0,105), tức **ngược hẳn** cơ chế đề xuất. Cách đọc hậu nghiệm: khối ấy là nơi
> có nhiều cấu trúc riêng để học nhất, nên ép qua nút cổ chai ba chiều thì phá đúng cái đáng giá; tương
> quan giữa các đích **không** bảo đảm một biểu diễn dùng chung sẽ giúp. **HG5, câu có nội dung nhất, rơi
> vào quy tắc rỗng**: cần từ 20 bộ gen mang họ gene hiếm trong tập giữ lại, fold nhiều nhất chỉ có 15, nên
> 0 trên 112 fold đủ (mô tả hậu nghiệm gộp 447 bộ gen thì học chung vẫn tệ hơn 0,095). HG4 đạt, hạng dùng
> chung mà mô hình tự chọn là 1 tới 3, nên cấu trúc chung **có tồn tại** và đủ thấp chiều, nó chỉ không
> đáng đánh đổi lấy hệ số riêng. Deck `slides/116_hoc_chung_vi.pptx`.

# Bắt đầu ở đây (sau đợt HF)

> **Đợt HF, 14/12/2026** (`results/mic_tu_choi_20270125/SUMMARY_VI.md`): mô hình MIC có biết lúc nào nó
> không biết không? **Phần lớn là không.** Bảy dự đoán, bốn đạt ba trượt, và **dự đoán chính trượt**: độ
> tin đọc từ hậu nghiệm của mô hình thứ tự chỉ hơn phép từ chối ngẫu nhiên ở **4 trên 9** thuốc (cần 7),
> và ở năm thuốc còn lại nó **tệ hơn ngẫu nhiên**. Mức cắt được lại tương quan **âm 0,530** với tỉ lệ sai
> ban đầu, tức nó chỉ chỉ được lỗi ở nơi lỗi vốn đã hiếm, còn ở streptomycin và ciprofloxacin thì mù.
> Phần dương nằm **ngoài** mô hình: quy tắc "hồ sơ họ gene chưa từng có trong tập huấn luyện" đạt **7 trên
> 9**, và ô bị từ chối giàu hồ sơ chưa thấy gấp **2,46** lần, lặp lại kết luận đêm 31 bằng một đường khác.
> Đợt này cũng **trả hai món nợ** của đêm trước: **HC6 chấm được và TRƯỢT** (đúng 8 trên 14, cần 14), và
> **biên độ qua tám lần bỏ serovar** nay có (trung bình 0,103 tới 0,394 tuỳ nhánh, lớn nhất 0,955). Biên
> độ ấy **siết kết luận đêm trước**: hiệu giữa hai nhánh đổi dấu giữa các fold ở 8 trên 14 thuốc, chỉ 5
> thuốc giữ cùng dấu ở cả tám fold và bốn trong năm là thuốc kiểm duyệt nặng nhất. Deck
> `slides/115_khi_nao_khong_biet_vi.pptx`.

# Bắt đầu ở đây (sau đợt HC và HD)

> **Đợt HC và HD, 14/12/2026** (`results/mic_kiem_duyet_20270124/SUMMARY_VI.md`): hướng mới, **dự đoán MIC
> khi phần lớn số đo bị kiểm duyệt**. Mười ba dự đoán, **chín đạt bốn trượt**, hiệu chuẩn sát nhất từ lâu
> (dự báo 4,4 lần trượt, trượt 4). Năm điều. **(1)** Trên 14 thuốc, tỉ lệ số đo bị kiểm duyệt chạy từ 0,3
> tới **95,8 phần trăm**, nên `<= 1` không phải số 1. **(2)** Chỉ đổi quy ước xử lý kiểm duyệt đã đổi
> essential agreement tới **0,910** trên cùng một bộ dự đoán, và đúng **0,000** ở thuốc không kiểm duyệt
> (r = 0,827). **(3)** Trên dữ liệu sinh ra từ sự thật đã biết, EA chặt xếp mô hình **sai** lên trên mô
> hình **đúng** ở **4 trên 4** mức. **(4)** Ở ampicillin trên 463 ca kháng, EA và VME **xếp ngược nhau**
> (nhánh ngây thơ bỏ sót 82 phần trăm ca kháng, nhánh có kiểm duyệt bỏ sót 4). **(5)** Nhưng luận điểm
> cũng tự hỏng một nửa và em tìm ra: Gauss có kiểm duyệt **mất định danh** khi phân bố có hai đỉnh (chỉ
> **2 phần trăm** khối lượng ở đỉnh thứ hai là đủ), mà MIC thì gần như luôn hai đỉnh. Phép chữa chạy được
> là đổi **họ phân bố**: mô hình thứ tự có kiểm duyệt, đọc theo **bậc có xác suất lớn nhất**, đạt đồng
> thời EA 0,977, trúng khoảng 0,944 và hợp lý tốt nhất ở thuốc khó nhất. Deck `slides/114_censored_mic_vi.pptx`.

# Bắt đầu ở đây (sau đợt HA)

> **Đợt HA, 14/12/2026** (`results/esm_qrdr_20270123/SUMMARY_HA_VI.md`): **đọc trước đợt GZ.** Hai kết
> quả. **(1)** Beta lactamase không chạy được: cả hai cohort chỉ có **19** allele beta lactamase riêng
> biệt và mỗi họ bị một allele chiếm gần hết (`blaTEM-1` 384 trên 403), trong khi CSDL tham chiếu NCBI có
> 234 allele blaTEM. Em đã đề xuất hướng này mà **không đếm trước**, đúng lỗi sổ phương pháp đã ghi.
> **(2)** Nặng hơn: **đích MIC của đợt GZ bị nhiễm dự đoán của mô hình.** Bảng `genome_amr` của BV-BRC
> trộn `Laboratory Method` với `Computational Method` (`MIC XGBoost Model`), tệp cache `raw_ast.json`
> không có cột `evidence`, nên GZ lấy trung vị cả hai. Với MIC **đo thật** chỉ còn **16** bộ gen mang đột
> biến QRDR, và MIC ciprofloxacin đo thật cao nhất của cả cohort là **1,0 mg/L** (mọi giá trị 8 tới 32 là
> đầu ra của mô hình). **Năm dự đoán của GZ bị rút**; phần đứng là lỗi neo QRDR, GZ5, GZ6 và kết quả dòng
> vô tính Infantis. Nhãn của chính dự án **không dính lỗi này** (`part_d.py` lọc đúng `evidence`).

> **Đêm thứ sáu mươi sáu, đợt GZ** (`results/esm_qrdr_20270123/SUMMARY_VI.md`): thử ý tưởng của thầy,
> mã hoá mỗi SNP bằng vector ESM-2 của protein đột biến dựng từ chủng gốc, tăng cường tại vị trí đột
> biến bằng cửa sổ chuỗi, bằng attention, hoặc bằng lân cận 3D từ AlphaFold. **Bảy dự đoán, bốn trượt.**
> Dưới CV lồng nhau, ESM-2 320 chiều cho RMSE **1,942** bậc log2 MIC ciprofloxacin, thua **luật đếm một
> biến 1,856**; chỗ nó có vẻ thắng ở phép bỏ một serovar truy về **dấu vân tay của dòng** (`gyrA` A873V ở
> 231 bộ Kentucky, cách túi gắn thuốc 109 Å). Hai kết quả đứng độc lập với mô hình: **(1)** bộ trích QRDR
> cũ mất vị trí thứ hai bất cứ khi nào vị trí thứ nhất đột biến (119 trên 119, và 73 trên 73), nên đợt AS
> **đếm thiếu 80 bộ gen mang hai đột biến `gyrA`** — đã prepend đính chính vào `gr1_catalog_20261208`;
> **(2)** 874 trên 2.675 bộ gen có hai bản ghi MIC ciprofloxacin **lệch nhau đúng một bậc** pha loãng.

# Bắt đầu ở đây (22/01/2027, sau đêm thứ sáu mươi tư)

> **Đọc tệp này trước tiên:** `results/tinh_moi_20261221/DANH_GIA_TINH_MOI_VI.md` (21/12/2026). Kiểm tính mới cho thấy phép hậu
> kiểm sinh đôi bị thực hành chuẩn của NARMS áp đảo, nên các deck 85, 87, 90 gọi nó là "bản giao" phải đọc kèm hiệu chỉnh ấy. Phần
> có thể mới của dự án là giải phẫu chỗ lệch còn lại, không phải công cụ.

Sáu mươi tư đêm nghiên cứu tự chọn để lại nhiều tệp. Đọc theo thứ tự này:

00. **`ban_thao_q1/TOM_TAT_KHUNG_VI.md`**: đánh giá khả năng nộp Q1 và việc chỉ người làm chủ dự án làm được; bản thảo gọn để nộp
   `ban_thao_q1/BAN_THAO_GON_EN.md`; thư gửi tòa soạn `THU_GUI_TOA_SOAN_EN.md`; thư hỏi FDA (chưa gửi) `THU_HOI_FDA_EN.md`.
0i. **`slides/112_what_we_found_vi.pptx`** (và bản tiếng Anh): **tổng kết toàn dự án, đọc deck này trước.** Mười bảy slide, chữ đen nền
   trắng. Mười ba phát hiện đã đứng được hoặc còn hứa hẹn, mỗi cái một slide viết hẳn ra; mọi hướng đã trượt dồn vào slide 15.
0h. **`slides/111_the_wrong_null.pptx`** (và `_vi`): đêm 60, bảy slide. **Hai dự đoán tiền đăng ký trượt, và chỗ trượt là lỗi hiệu chuẩn của
   em.** Phép đọc thô mức protein (dịch sáu khung, 7-mer axit amin) chạy 92 lượt. GU1 và GU4 đạt (91 trên 92 đạt neo; 19 trên 19 đối chứng
   kháng có tín hiệu, hậu nghiệm 18 trên 19 thấy đủ mọi họ bản lắp ráp gọi). GU2 và GU3 **trượt**: chỉ 24 trên 73 ô sạch, 49 ô có tín hiệu.
   Nguyên nhân: **0 trên 32** đối chứng âm trống gene là sạch, vì bốn họ (`blaCSR`, `tetA`, `tmexD`, `floR`) kêu ở gần như mọi bộ gen — em
   khoá ngưỡng dựa trên **đọc ngẫu nhiên**, mà chuỗi ngẫu nhiên không mang họ hàng nội tại. Trừ nền đúng cách thì chỉ **5 trên 73** ô vượt,
   và vượt 1,06 tới 1,20 lần. Luận điểm của bài vẫn đứng, nhưng **qua con số hậu nghiệm**, và em không áp quy tắc đọc đã chốt cho GU3.
0g. **`slides/110_mostly_one_lineage.pptx`** (và `_vi`): đêm 64, bảy slide. **Kết quả làm yếu chính bài, và phải đọc.** Mười sáu bộ gen giữ
   cả lập luận nội bộ hóa ra **11 trên 16 cùng một cụm dòng** (p hoán vị 0,001 so với nền khớp thời kỳ và nhãn kháng). Và chênh lệch theo
   **dòng** (10 trên 23 so với 5 trên 97, p 0,000017) chắc hơn hẳn chênh lệch theo **thời kỳ** bên trong dòng ấy (p 0,066, không đạt). Mở ra
   cách đọc "một nhánh mang cơ chế ngoài danh mục" mà bài chưa thử; chống lại nó là chuyện cụm ấy nghèo nhãn kháng gấp bốn (8,0 so với 28,4
   phần trăm) và đọc thô không có gene nào. Hệ quả: C15 và kết quả này **là một sự thật nhìn hai lần**, thôi đếm riêng. Khai rõ: nhãn cụm đã
   in từ đêm 8 nên không có gì mù.
0f. **`slides/109_the_interval_contains_zero.pptx`** (và `_vi`): đêm 63, bảy slide. Con số "khoảng 2 tới 3 phần trăm" — câu giữ cho bài khỏi
   nói quá — nay có khoảng tin. Lấy lại mẫu theo bản ghi: 0,6 tới 3,8 phần trăm, biên trên dưới ngưỡng 0,06 em đặt trước. Lấy lại mẫu theo
   **cả dự án** (vì đêm 61 chứng minh bản ghi trong cùng dự án không độc lập): **âm 0,2 tới 5,4 phần trăm, chứa cả không**. Bốn trên bốn đạt,
   và quy tắc đọc chốt trước buộc bài báo khoảng ấy cạnh con số điểm, nên bài **yếu đi mà đúng hơn**. Kèm kiểm toán lần mười hai
   (`ban_thao_q1/SOAT_LAN_12_VI.md`): mười bốn vấn đề nữa, mười một do chính lần sửa của đêm trước sinh ra.
0e. **`slides/108_inside_the_groups.pptx`** (và `_vi`): đêm 61 và 62, bảy slide. Cùng một phép phân tầng Mantel Haenszel làm hai lần, và hai
   câu trả lời khác nhau. Ở dữ liệu công khai liên hệ còn bên trong dự án (1,75, p 0,009) nhưng độ lớn **không** đồng nhất (Breslow Day p 0,002,
   từ 0 tới 23), nên là vài sự cố chứ không phải tỉ lệ nền. Ở cohort nội bộ hiệu ứng thời kỳ còn bên trong vùng gửi mẫu (3,41, p 0,001) **và**
   độ lớn đồng nhất (p 0,077), ô bỏ sót sớm nằm ở sáu vùng khác nhau, nên **một phòng thí nghiệm duy nhất không giải thích hết** — nhưng vùng
   gom nhiều phòng, nên sai sót phòng thí nghiệm chưa bị loại. Kèm kiểm toán độc lập **toàn** bản thảo lần đầu (`ban_thao_q1/SOAT_LAN_11_VI.md`,
   mười sáu vấn đề, đã sửa hết; nặng nhất là một câu "tìm lại được mà không ai bảo" vốn sai).
0d. **`slides/107_two_reviewer_questions.pptx`** (và `_vi`): đêm 58 và 59, bảy slide. Hai câu người phản biện chắc chắn sẽ hỏi. Có cơ chế nào ngoài
   danh mục không: một chú giải rộng hơn nhiều (CARD của BV-BRC, 164 yếu tố) không chỉ ra ứng viên nào trong 289 cặp, nhưng điều ấy không loại trừ
   cơ chế chưa được mô tả. Cờ serovar có phải chỉ đếm gene: không, hiệu chỉnh theo gene thì liên hệ còn mạnh hơn (2,17), và trong bộ gen trống gene
   bản ghi trái ghi kháng gấp bốn lần đối chứng. Tám dự đoán, không cái nào sai.
0c. **`slides/106_how_weak_the_test_is.pptx`** (và `_vi`): đêm 56 và 57, tám slide. Lỗi bản ghi nằm **trước cả hai cơ sở dữ liệu** (BioSample
   của nơi gửi mẫu đứng về phía bản ghi, không đứng về phía bộ gen). Và phép thử ứng viên của em yếu hơn tưởng: bảy trong chín ứng viên có bộ
   gen trống gene, mà bộ gen trống gene thì hợp bất kỳ bản ghi nhạy nào; siết lại còn 2 trên 112 so với 2 trên 550. Liên hệ lặp lại ở một dự
   án chưa mở, cách giải thích thì không.
0b. **`slides/105_two_kinds_of_error.pptx`** (và `_vi`): đêm 54 và 55, chín slide. Phép thử trung tâm chạy ở quy mô cơ sở dữ liệu cho kết quả
   ngược chiều em đoán: bộ gen của bản ghi trái serovar hợp kiểu hình của chính nó 478 lần, hợp hàng xóm 97 lần, nên phần lớn là nhãn sai vô hại;
   phần bị đặt nhầm bộ gen vẫn dày gấp 4,48 lần đối chứng. Dự án PRJNA183848 không phải phép xoay (bốn dự đoán, bốn sai) nhưng hậu nghiệm vẫn là ổ
   thứ tư kiểu xáo.
0a. **`slides/104_how_far_it_goes.pptx`** (và `_vi`): đêm 51 tới 53, mười một slide. Phép kiểm bản ghi đi được ra ngoài cả hai cohort
   (1,92 lần, dưới ngưỡng gấp đôi em đã đặt nên GL1 trượt; báo nhầm gấp 4,28 lần); chuyện vẫn đang xảy ra tới 2022 và chênh hàng chục lần
   giữa các dự án; phép tìm gene của bài khớp chú giải của BV-BRC ở 3.666 trên 3.668 ô lớp. Một câu bắt buộc: cơ chế này chỉ chiếm khoảng
   2 phần trăm số bản ghi công khai có ô sai. Tổng kết ba đêm: `TONG_KET_DEM_51_59_VI.md`. Tổng kết đêm 60 tới 63: `TONG_KET_DEM_60_64_VI.md`.
0. **`slides/103_database_scan.pptx`** (và `_vi`): đêm 46 tới 50, mười slide. Quét 24.002 bộ gen có kháng sinh đồ trên BV-BRC; hai lệch bộ gen
   mới có thể giải thích hai ô bỏ sót và hai ô báo nhầm của cohort; cặp ứng viên ở một dự án thứ ba nghiêng về đổi bộ gen; các ô bỏ sót còn lại
   không có bên kia gần; ô bỏ sót nội bộ không có cặp bù trong cohort.
0g. **`slides/102_label_swaps.pptx`** (và `_vi`): đêm 43 tới 45, tám slide. Quét cả dự án FDA tìm lại phép xoay; sáu cặp gần nhau chỉ
   tráo nhãn serovar (gene vẫn khớp kháng sinh đồ của chính bản ghi), nên có hai kiểu lỗi bản ghi và chỉ một kiểu sinh ô sai.
0f. **`slides/101_rotation_confirmed.pptx`** (và `_vi`): đêm thứ bốn mươi hai, bảy slide. Phép xoay được xác nhận ở đọc thô và kháng sinh đồ,
   nhưng là một sự cố riêng: bản ghi lệch khác không khớp lượt chạy liền kề hơn cơ hội.
0e. **`slides/100_rotated_runs.pptx`** (và `_vi`): đêm thứ bốn mươi mốt, tám slide. Mười ba lượt giải trình tự của một lô FDA năm 2012 bị xoay
   một vị trí, đoán đúng trước bộ gen của hai bản ghi chưa mở; MLST đồng ý với phép gọi k-mer; bộ gen "không phải Salmonella" là phân loài IIIa.
0d. **`slides/99_wrong_serovar_records.pptx`** (và `_vi`): đêm thứ bốn mươi, bảy slide. Bản ghi lệch serovar và một cặp bản ghi tráo bộ gen.
0c. **`slides/98_storage_and_lineage.pptx`** (và `_vi`): đêm 38 và 39, sáu slide. Lưu trữ không làm rơi plasmid; dòng của cohort ngoài
   trên nhiễm sắc thể.
0b. **`slides/97_background_and_foreign_reads.pptx`** (và `_vi`): đêm thứ ba mươi bảy, năm slide. Tỉ lệ nền của gene dưới một bản sao, và phép tìm DNA lạ.
0a. **`slides/96_every_wrong_cell.pptx`** (và `_vi`): đêm thứ ba mươi sáu, bảy slide. Đọc thô của mọi ô sai; phép soát độc lập bản thảo. Thư mục bản
   thảo Q1 đọc theo `results/ban_thao_q1/DOC_TRUOC_VI.md`.
0a. **`slides/95_other_strains.pptx`** (và `_vi`): đêm thứ ba mươi lăm, sáu slide. Bằng chứng cơ chế gom lên một bảng; dòng chủng nhạy lặp lại mỏng ở
   cohort ngoài, chuyện lô thì không. Bản nháp bài Q1 (Kết quả, Bàn luận, hình, Bảng 2) ở `results/ban_thao_q1/`.
1. **`slides/94_missing_from_reads.pptx`** (và `_vi`): đêm thứ ba mươi tư, chín slide. Gene của ô bỏ sót vắng trong chính DNA đã giải trình tự ở cả hai
   cohort; đây là bằng chứng chính cho bài Q1. Khung bản thảo ở `results/ban_thao_q1/`.
1a. **`slides/93_how_many_labels.pptx`** (và `_vi`): đêm thứ ba mươi ba, bảy slide. Câu "cần bao nhiêu nhãn của chính quần thể mình" không có con số
   chung: nó bằng độ hiếm của họ gene, và cách lấy mẫu đổi nó gấp sáu lần.
1a. **`slides/92_narrowing.pptx`** (và `_vi`): đêm thứ ba mươi hai, sáu slide. Thu hẹp danh mục có lãi ở nơi đo được nó nhưng không chuyển được giữa hai
   quần thể, nên câu cho bản giao là soát danh mục trên chính quần thể sẽ áp dụng, nếu có nhãn của nó.
1a. **`slides/91_false_alarms.pptx`** (và `_vi`): đêm thứ ba mươi mốt, sáu slide. Không thứ gì bắt được ô báo nhầm, và lý do là 84,5 phần trăm trong số
   đó nằm trên kiểu gen chưa từng có trong kho, nên mọi công cụ của dự án đều mù ở đúng chỗ ấy.
1a. **`slides/90_eight_serovars.pptx`** (và `_vi`): đêm thứ ba mươi, bảy slide, và là deck **bản giao thật**: quy trình chạy trên tám serovar cắt 21
   phần trăm số ô sai chứ không phải 40, vì nó là phép kiểm cho ô bỏ sót còn cohort ngoài thì đa số lỗi là báo nhầm.
1a. **`slides/89_intermediate_band.pptx`** (và `_vi`): đêm thứ hai mươi chín, bảy slide. Nhiễu một bậc ở sát vạch có thật và nằm đúng ở dải trung gian mà
   dự án vứt đi; luật tra gene không gọi được dải ấy, nên chỗ vênh chính sách giữa hai cohort làm luật sai gấp gần ba lần.
1a. **`slides/88_mic_ladder.pptx`** (và `_vi`): đêm thứ hai mươi tám, tám slide. Sinh đôi lệch nhãn cách nhau ba bậc trên thang MIC chứ không phải một,
   nên lệch nhãn không phải nhiễu đo ở sát vạch; và nhãn dự án đúng bằng một ngưỡng đặt trên MIC, lệch đúng hai ô.
1a. **`slides/87_year_by_year.pptx`** (và `_vi`): đêm thứ hai mươi bảy, bảy slide. Quy trình đã chạy thử theo đúng thứ tự thời gian: bảy năm, 23 lần đo lại
   trên 1.379 ô, ô sai từ 15 xuống 9, và danh mục không cần cập nhật hằng năm.
1b. **`slides/86_missing_dna.pptx`** (và `_vi`): đêm thứ hai mươi sáu, sáu slide. Ca luật bỏ sót ngắn hơn chính sinh đôi của nó 10 kb, nên bậc đầu
   vào kế tiếp là bản lắp ráp chứ không phải một từ vựng mịn hơn.
1c. **`slides/85_what_to_hand_over.pptx`** (và `_vi`): đêm thứ hai mươi lăm, bảy slide, deck **giao việc**: dùng bảng tra, trích sai số từ bảng đã lọc,
   chạy phép kiểm sinh đôi trên bộ gen có mang gene với giá chừng 19 lần đo mỗi ô sai.
1b. **`slides/84_same_genome_other_label.pptx`** (và `_vi`): đêm thứ hai mươi tư, chín slide. Phần sai còn lại của bảng tra phần lớn là **nhãn không lặp lại
   được**: bỏ những ô mà một bộ gen giống hệt mang nhãn ngược lại thì luật đi từ 38 ca bỏ sót nội bộ xuống 2 trên 859.
1b. **`slides/83_the_ceiling.pptx`** (và `_vi`): đêm thứ hai mươi ba, chín slide. Hai kết luận: **bảng tra là trần** của cách tiếp cận 30 họ gene (ở nhóm nó
   bỏ sót, một mô hình bắt được 0 trên 41), và danh mục **không nhúc nhích** khi rút lại cohort một nghìn lần.
1b. **`slides/82_same_genomes.pptx`** (và `_vi`): đêm thứ hai mươi hai, mười bảy slide. Kết luận lớn nhất của đêm: mô hình GCN có họ gene **gọi đúng những bộ gen
   mà bảng tra gọi**, từng bộ gen một, nên nó không phải một đường thứ hai đi tới đáp án.
2. **`slides/81_twenty_nights.pptx`** (và `_vi`): một deck gom mọi đêm, mười bốn slide, đã cập nhật số của đêm thứ hai mươi hai. Đủ để biết điều gì đứng, điều gì đã rút.
3. **`results/SO_CAI_KET_LUAN_VI.md`**: sổ cái kết luận, mỗi kết luận kèm đợt làm chứng; mục E là độ tin của chính em.
4. **`results/HUONG_DAN_GCN_BAO_CAO_GR1_VI.md`**: viết phần GCN của báo cáo GR1 thế nào cho đúng. Mục 9 tới 13 là phần bổ sung của đêm thứ hai mươi hai và
   nó **thay hoặc siết** vài mục cũ; mục 14 tới 17 là của đêm thứ hai mươi ba, mục 18 tới 20 của đêm thứ hai mươi tư, mục 21 tới 23 của đêm thứ hai mươi lăm, mục 24 tới 26 của hai đêm sau, mục 27 tới 31 của đêm thứ hai mươi tám, mục 32 tới 36 của đêm thứ hai mươi chín, mục 37 tới 41 của đêm thứ ba mươi, mục 42 tới 45 của đêm thứ ba mươi mốt, mục 46 tới 49 của đêm thứ ba mươi hai, mục 50 tới 53 của đêm thứ ba mươi ba.
5. **`results/DEM_20261208_VI.md`**: nhật ký từng đêm, các khối đính chính ở đầu, việc còn treo ở cuối (nay có điều 23 tới 40; điều 26, 35, 37 và 38 đã đóng).
6. Số liệu đầy đủ: `results/lech_ban_ghi_20261228/SUMMARY_VI.md` (đêm 40), `results/dong_20261227/SUMMARY_VI.md` (đêm 39), `results/doc_tho_20261226/SUMMARY_VI.md` (đêm 38),
   `results/doc_tho_20261225/SUMMARY_VI.md` (đêm 37), `results/doc_tho_20261224/SUMMARY_VI.md`, `results/gr1_era_20261223/SUMMARY_VI.md`, `results/doc_tho_20261222/SUMMARY_VI.md`, `results/gr1_era_20261220/SUMMARY_VI.md`, `results/gr1_era_20261219/SUMMARY_VI.md`, `results/gr1_era_20261218/SUMMARY_VI.md`, `results/gr1_era_20261217/SUMMARY_VI.md`, `results/gr1_era_20261216/SUMMARY_VI.md`, `results/gr1_era_20261215/SUMMARY_VI.md`, `results/gr1_era_20261214/SUMMARY_VI.md`, `results/gr1_era_20261213/SUMMARY_VI.md`,
   `results/gr1_era_20261212/SUMMARY_VI.md`, `results/gr1_era_20261211/SUMMARY_VI.md`, `results/gr1_era_20261210/SUMMARY_VI.md`, `results/gr1_era_20261209/SUMMARY_VI.md`, `results/gr1_era_20261208/SUMMARY_VI.md`,
   `results/gr1_catalog_20261208/SUMMARY_VI.md`; mỗi đợt có tệp chốt trước `PREREGISTRATION_<đợt>.md`, script `code/gr1_era/part_<đợt>.py` và console.
7. Bảng mọi dự đoán của bốn mươi đêm: `results/du_doan_tat_ca.csv`; hiệu chỉnh: `results/gr1_audit_20261208/hieu_chinh_console.txt`.
8. Phép tính lại độc lập: `code/gr1_catalog/verify.py` phải in `TAT CA KHOP`; sau đêm thứ ba mươi sáu nó chạy **1.099 phép kiểm**.

## Ba điều đổi nhiều nhất trong đêm thứ ba mươi ba

- **Không có con số cỡ mẫu chung**: cỡ cần bằng độ hiếm của họ gene, và đường đo bám đường siêu bội trong vòng 0,072 (đợt FC).
- **Cách lấy mẫu đổi gấp sáu lần**: mẫu tích từ cũ tới mới cỡ 800 ăn mọi lần, mẫu ngẫu nhiên cùng cỡ ăn 0,150 (đợt FE).
- **Chín trên hai mươi cặp không soát được ở bất kỳ cỡ mẫu nào**, nên với chúng thì từ đúng là không biết (đợt FF).

## Ba điều đổi nhiều nhất trong đêm thứ ba mươi hai

- **Thu hẹp danh mục có lãi nhưng không chuyển được**: bỏ (AXO, blaHERA) đáng 23 ô ở cohort ngoài mà không tốn ô bỏ sót nào, nhưng cohort nội bộ muốn bỏ
  một cặp khác và đem nhầm sang thì hại 17 ô (đợt EY, FA).
- **Câu cuối cho bản giao**: soát danh mục trên chính quần thể sẽ áp dụng nếu có nhãn của nó, vì làm thế đưa quy trình từ 79 xuống 56 ô sai còn lại
  (đợt FB).
- **Danh mục hiện tại không thừa**: trong hai mươi cặp, chỉ một cặp bỏ đi là có lãi (đợt EY).

## Ba điều đổi nhiều nhất trong đêm thứ ba mươi mốt

- **Không có gì bắt được ô báo nhầm, và lý do là dữ liệu chứ không phải thiết kế**: 84,5 phần trăm trong số đó nằm trên kiểu gen chưa từng có trong kho
  (đợt EV).
- **Ô báo nhầm tập trung vào vài họ gene**: ba cặp chiếm 63,4 phần trăm, đứng đầu là (AXO, blaHERA) với 23 ô (đợt EU).
- **Hai cách sửa đã thử và đều hỏng**: danh mục riêng theo serovar đưa 100 xuống 98, cờ gene yếu nổ hai lần trên 7.742 ô (đợt EW, EX).

## Ba điều đổi nhiều nhất trong đêm thứ ba mươi

- **Quy trình chạy được ở cohort tám serovar, nhưng yếu hơn một nửa**: cắt 21 phần trăm số ô sai với giá 12,6 lần đo lại, so với 40 phần trăm và 3,8 ở
  cohort nội bộ (đợt EQ, ER).
- **Vì nó là phép kiểm cho ô bỏ sót**: bắt 0,586 ô bỏ sót và 0,056 ô báo nhầm, mà ở cohort ngoài báo nhầm chiếm 71 trên 100 ô sai (đợt ER).
- **Khi chấm ở một cohort thì danh mục phải soát ở cohort kia**: làm cho đúng tốn 100 ô sai thay vì 77 của bản trong mẫu (đợt EQ).

## Ba điều đổi nhiều nhất trong đêm thứ hai mươi chín

- **Nhiễu ở sát vạch có thật, và nằm đúng ở dải bị vứt**: cặp lệch có một bên trung gian kề nhau 61,5 phần trăm, so với 0,14 phần trăm của cặp đã có
  nhãn (phần làm sau của đợt EO).
- **Chỗ vênh chính sách giữa hai cohort có giá**: gộp trung gian vào kháng làm luật sai 1,65 phần trăm thay vì 0,61, vì 86 trên 91 ô bị gọi nhầm (đợt
  EN2).
- **Dải trung gian là dải nhạy về kiểu gen**: luật gọi kháng 5 trên 91 ô, và 0 trên 68 ô AUG (đợt EM).

## Ba điều đổi nhiều nhất trong đêm thứ hai mươi tám

- **Lệch nhãn không phải nhiễu ở sát vạch**: sinh đôi lệch nhãn cách nhau ba bậc lưới MIC ở cả hai cohort, chỉ 3,62 và 0,40 phần trăm số cặp kề nhau
  (đợt EI, EL).
- **Nhãn là một ngưỡng đặt trên MIC, lệch đúng hai ô**: trong 32 giá trị MIC, chỉ FIS ở 256 mang cả hai nhãn, 207 kháng so với 2 không kháng (phần làm
  sau của đợt EI).
- **Ô bỏ sót là ô kháng mạnh**: ở hai thuốc mà thang còn phân giải, 0 trên 10 ô nằm ở vạch và 9 trên 10 nằm ở đỉnh thang (đợt EK).

## Ba điều đổi nhiều nhất trong hai đêm hai mươi sáu và hai mươi bảy

- **Điều treo số 26 đóng**: ca luật bỏ sót ngắn hơn chính sinh đôi cùng kiểu gen của nó 10.230 bp và ít hơn 12 contig, nên bậc đầu vào kế tiếp là bản lắp
  ráp, không phải từ vựng mịn hơn (đợt EA).
- **Quy trình đã chạy thử theo thời gian thật**: cờ chuyển tiếp bắt 14 trên 16 ca bỏ sót, bằng đúng bản hồi cứu mà rẻ hơn; bảy năm cắt ô sai từ 15 xuống 9
  với 23 lần đo lại (đợt EE, EF, EG).
- **Danh mục không cần cập nhật hằng năm**: soát lại bằng kho cho 17 ô sai so với 16 của bản cố định (đợt EH).

## Ba điều đổi nhiều nhất trong đêm thứ hai mươi lăm

- **Danh mục không phụ thuộc ngưỡng**: 81 tổ hợp của bốn ngưỡng soát đều cho luật đúng 38 ô bỏ sót và 11 ô báo nhầm (đợt DU).
- **Phép hậu kiểm đã có giá**: chừng 19 lần đo lại cho mỗi ô sai ở cohort ngoài, 5 ở cohort nội bộ, khi chạy bản hạn chế (đợt DW). Và cách xếp hạng em nghĩ
  ra thì tệ hơn ngẫu nhiên, nên bỏ.
- **Bảng điểm vận hành đã xong**: sau khi lọc, không thuốc nào ở cohort nội bộ còn khoảng tỉ lệ bỏ sót không chứa 0 (đợt DX).

## Ba điều đổi nhiều nhất trong đêm thứ hai mươi tư

- **Phần sai còn lại của luật phần lớn là nhãn**: hai bộ gen cùng serovar và cùng đúng tập allele lệch nhãn 0,0099 số cặp, và 81,5 phần trăm ca luật bỏ
  sót có một bộ gen giống hệt mang nhãn khác (đợt DO, DP). Bỏ những ô ấy ra thì luật còn 2 ca bỏ sót trên 859 ca kháng nội bộ (đợt DT).
- **Mức allele không phá được trần**: 42 cột allele cho 0,455 ở nhóm luật gọi nhạy, còn kém 30 cột họ, và GCN nút allele kém vững hơn năm mươi lần qua hạt
  (đợt DQ, DR).
- **Có một thứ giao được, và nó là phép kiểm chứ không phải mô hình**: cờ hậu kiểm của đợt DS, bắt 81,5 phần trăm ca luật bỏ sót với độ chính xác 0,0199.

## Ba điều đổi nhiều nhất trong đêm thứ hai mươi ba

- **Bảng tra là trần, không chỉ là mốc mạnh** (đợt DM): ở nhóm luật gọi âm, mô hình huấn luyện trên cohort này và kiểm trên cohort kia cho diện tích ROC
  0,481 và bắt được 0 trên 41 ca kháng.
- **Danh mục vững**: rút lại cohort ngoài 1.000 lần, luật trên cohort nội bộ bỏ sót 38 và báo nhầm 11 ở mọi lần, biên độ bằng không (đợt DJ).
- **Em tự đính chính đêm trước**: chỗ hỏng CHL ở Infantis không phải "băng gene" mà là tương tác `tet` cộng `aac` triệt tiêu `floR` (đợt DK); bỏ ngẫu nhiên
  họ gene khi huấn luyện chữa được nó mà làm AMP tệ đi (đợt DL).

## Năm điều đổi nhiều nhất trong đêm thứ hai mươi hai

- **Mô hình họ gene không phải một đường độc lập.** Ở ngân sách gọi kháng của luật nó gọi đúng cùng 98 trên 98 bộ gen và bỏ sót đúng cùng 5 ca; ở cả mười ô
  mô hình nhân thuốc, điểm nhỏ nhất của nhóm mang gene cao hơn điểm lớn nhất của nhóm không mang. Qua tám tổ hợp
  mô hình nhân hạt, chồng nằm trong khoảng 96 tới 98 trên 98 (đợt CY).
- **Biên độ phải báo là biên độ phép chia.** Năm phép chia mới cùng cỡ cho biên độ 0,0486 trong khi ba hạt chỉ cho 0,0005 (đợt DC). Chỗ hơn 0,008 của toàn
  bộ 810 nút protein (đợt CX) nhỏ hơn biên độ ấy, và đợt DF cho thấy nó **đổi dấu** khi đổi phép chia.
- **Ngoài cohort, mô hình hỏng ở gene cơ chế hiếm:** `blaHERA` (1 bộ gen huấn luyện) và `blaCTX M` (2) giải thích 43 trên 44 ca kháng AMP mang gene mà mô
  hình cho điểm dưới 0,5 (đợt DE, phần làm sau). Một cách giải thích khác em viết rồi tự rút trong cùng đêm: phép gộp trung bình pha loãng, bị chính phép đo
  bộ gen tổng hợp bác.
- **Điều treo số 20 không kiểm được bằng nhãn S/R:** `blaCARB` sống trong dải trung gian của AUG, mà nhãn cohort ngoài bỏ trung gian (đợt DB).
- **Lỗi nằm ở cohort huấn luyện, không ở kiến trúc:** huấn luyện trên bảy serovar của chính cohort ngoài đưa AMP về 12,0 ca bỏ sót so với 11 của luật
  (đợt DI).

## Tình trạng khi kết thúc

- Bốn đợt của đêm thứ ba mươi ba (FC tới FF): 16 dự đoán, 12 phép thử thật, 3 sai, 4 không phải phép thử.
- Bốn đợt của đêm thứ ba mươi hai (EY, EZ, FA, FB): 16 dự đoán, 16 phép thử thật, 8 sai.
- Bốn đợt của đêm thứ ba mươi mốt (EU tới EX): 16 dự đoán, 15 phép thử thật, 8 sai.
- Bốn đợt của đêm thứ ba mươi (EQ tới ET): 16 dự đoán, 15 phép thử thật, 4 sai.
- Bốn đợt của đêm thứ hai mươi chín (EM, EN2, EO, EP): 16 dự đoán, 14 phép thử thật, 3 sai.
- Bốn đợt của đêm thứ hai mươi tám (EI tới EL): 16 dự đoán, 15 phép thử thật, 5 sai.
- Bốn đợt của đêm thứ hai mươi bảy (EE tới EH): 16 dự đoán, 5 sai. Bốn đợt của đêm thứ hai mươi sáu (EA tới ED): 16 dự đoán, 2 sai.
- Bốn đợt chốt trước của đêm thứ hai mươi lăm (DU tới DX) đã chấm hết: 16 dự đoán, 16 phép thử thật, 2 sai.
- Sáu đợt chốt trước của đêm thứ hai mươi tư (DO tới DT) đã chấm hết: 24 dự đoán, 24 phép thử thật, 8 sai; đêm hiệu chỉnh sát nhất (dự báo 8,2 lần
  trượt, trượt 8).
- Năm đợt chốt trước của đêm thứ hai mươi ba (DJ tới DN) đã chấm hết: 20 dự đoán, 20 phép thử thật, 11 sai; đêm đầu tiên em tự tin quá tay.
- Mười hai đợt chốt trước của đêm thứ hai mươi hai (CX tới DI) đã chấm hết: 54 dự đoán, 52 phép thử thật, 17 sai. Mọi dự đoán trong `du_doan_tat_ca.csv` đều có kết quả, không còn dòng "chưa chấm".
- Việc cần người khác làm: **đo MIC của AUG trên 46 bộ gen `blaCARB` của cohort ngoài** (43 Newport). Đó là cách duy nhất đóng được điều treo số 20.
- **Đợt DI đã thử cách chữa ngay trong đêm:** huấn luyện trên bảy serovar của chính cohort ngoài thì AMP về 12,0 ca bỏ sót so với 11 của luật, còn CHL đi
  ngược vì mô hình học cả băng gene. Việc tiếp theo: vì sao CHL không theo AMP (điều treo số 23).

Chưa commit gì vào git; mọi thay đổi nằm trong thư mục làm việc.
