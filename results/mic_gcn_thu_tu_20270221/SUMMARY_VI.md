# Đợt HAI: GCN trên đồ thị họ gene không cho mô hình nền mạnh hơn, và chính đồ thị là thứ làm hại

Viết 20:10 ngày 14/12/2026, đêm 91. Chốt trước ở `PREREGISTRATION_HAI.md`, viết 19:24, trước khi chạm
mười thuốc của bài; không sửa sau khi chạy. Mọi con số dưới đây được `verify_hai.py` tính lại độc lập
từ dự đoán từng bộ gen đã lưu (xem mục Kiểm chứng ở cuối).

**Tự soát 20:39.** Bản đầu có bốn chỗ sai, đã sửa: (1) bảng hiệu ứng theo họ chỉ có bốn thuốc mà hiệu
ứng bị san, tức **chọn lọc**; nay đủ mười thuốc, và nó cho thấy chuyện san chỉ xảy ra ở họ nhiều láng
giềng; (2) danh sách thuốc GCN thua nặng sót sulfisoxazole; (3) một lời giải thích cho ciprofloxacin
chưa kiểm; (4) "gần như toàn bộ" lợi bỏ sót của don ở chloramphenicol, thật ra là phần lớn. Phép kiểm số
bằng cách dò sự có mặt cũng **không bắt được** một chữ số cài sai (vì trùng một số khác), nên
`verify_hai.py` giờ dựng lại từng dòng bảng và từng câu chứa số rồi đòi khớp nguyên văn; cài lại hai
lỗi thì nó bắt cả hai.

**Kết quả đầu dòng.** GCN trên đồ thị đồng xuất hiện của 30 họ gene, cùng hàm hợp lý có kiểm duyệt của
bài, **không** mạnh hơn mô hình tuyến tính: log hợp lý trên serovar giữ lại tốt lên ở **4 trên 10**
thuốc, đúng bằng tăng cường gradient, trung bình theo thuốc tụt từ −1,0003 xuống **−1,0786**, độ đồng
thuận thiết yếu gộp từ 0,9428 xuống 0,9359, và tỉ lệ bỏ sót ca kháng **tăng** từ 0,1080 lên 0,1341.
Hai đối chứng cho thấy vì sao: **cùng mạng ấy mà bỏ đồ thị đi thì hơn GCN trên 7 trên 10 thuốc**, còn
đồ thị thật **không hơn** đồ thị xáo giữ bậc (5 trên 10). Lan truyền trên đồ thị đồng xuất hiện san
hiệu ứng của những họ cơ chế nhiều láng giềng nhất sang các họ đi cùng chúng: hiệu ứng đơn của `floR`
lên chloramphenicol là 5,70 khi không có đồ thị và **0,24** khi có, nên GCN gọi nhạy gần như mọi ca
chloramphenicol kháng. Đồng xuất hiện không phải là cùng chức năng.

**Một điều không đoán trước.** Biến thể không đồ thị (nhánh `don`, vốn là đối chứng) lại **đạt** quy
tắc "biểu diễn học giúp" đã chốt: 7 trên 10 thuốc, trung bình −0,9844 so với −1,0003, độ đồng thuận
không đổi (0,9429). Em đọc nó là **manh mối cần một đợt xác nhận riêng**, không phải kết quả: nó là một
trong bốn nhánh học được, biên nhỏ, và lợi về bỏ sót của nó **đảo chiều** khi tính bằng nhãn kháng đúng
theo CLSI (mục Phân tích phụ).

## Trả lời câu hỏi của đợt, bốn dòng

1. **Biểu diễn đồ thị có giúp không?** Không. GCN thua tuyến tính trên 6 trên 10 thuốc và làm bỏ sót
   tăng dưới cả hai cách hiệu chuẩn (P1: 0,1080 lên 0,1341; P2, cách bài khuyến nghị: 0,0348 lên 0,0540).
2. **Cấu trúc đồ thị có phải thứ quan trọng không?** Có, nhưng theo chiều ngược: có đồ thị thì tệ hơn
   không có (7 trên 10 thuốc, trung bình kém 0,0942 mỗi thuốc), còn đồ thị thật hay xáo thì như nhau
   (GCN hơn đồ thị xáo trên 5 trên 10, trung bình kém 0,0258).
3. **Phi tuyến tự nó có giúp không?** Một phần. MLP nâng log hợp lý trên 6 trên 10 thuốc nhưng trung
   bình theo thuốc thấp hơn tuyến tính (−1,0040), nên không đạt quy tắc; mặt khác nó **giảm một nửa**
   tỉ lệ bỏ sót (0,1080 xuống 0,0505) trong khi **tăng** tỉ lệ dám gọi chắc nhạy (0,8577 lên 0,8650),
   và lợi ấy giữ nguyên khi sửa nhãn kháng.
4. **Hiệu chuẩn khuyến nghị có đứng vững khi đổi mô hình không?** Có. Độ phủ P2 của GCN cách tuyến
   tính không quá 0,03 trên 8 trên 10 thuốc; gộp lại 0,9375 so với 0,9419.

## Đã làm gì

Năm nhánh, **cùng một đầu ra** là logit tích luỹ có kiểm duyệt của bài, chỉ khác phần eta(x):

| nhánh | eta(x) |
|---|---|
| lin | mô hình tuyến tính của bài, `mo_hinh_thu_tu.fit` λ 1, tức nhánh A của HAB |
| mlp | một lớp ẩn tanh 16 đơn vị trên 30 họ gene |
| gcn | nhúng học được của 30 họ qua hai lớp tích chập đồ thị; bộ gen là tổng các họ nó mang, qua tanh |
| xao | như gcn, đồ thị bị xáo giữ bậc |
| don | như gcn, đồ thị rỗng, không lan truyền gì |

Hai họ nối nhau khi NPMI trên 0,30 và ít nhất 5 bộ gen mang cả hai, **tính lại trên tập huấn luyện của
từng lần khớp**. MLP chính là GCN với ma trận trọng số lớp đầu để tự do, nên hai mô hình lồng nhau và
khác nhau đúng ở chỗ đồ thị ràng buộc ma trận ấy.

Hàm hợp lý viết lại bằng torch khớp `mo_hinh_thu_tu.loglik` tới dưới 1e-15 (yêu cầu 1e-6), và bộ tối ưu
torch trên mô hình tuyến tính đạt đúng mục tiêu phạt của scipy (`kiem_hop_ly.txt`).

Độ phạt λ của bốn nhánh học được chọn trên **bốn thuốc ngoài nghiên cứu** (ampicillin, tetracycline,
ceftriaxone, trimethoprim/sulfamethoxazole), bỏ một serovar, tiêu chí log hợp lý giữ lại; mười thuốc
của bài không bị chạm cho tới khi chốt trước xong. Kết quả: mlp 3, gcn 1, xao 1, don 3. Ngay trên bốn
thuốc ấy GCN đã thua tuyến tính (−0,3751 so với −0,3405) và chốt trước ghi rõ điều đó trước khi chạy.

Ô, hạt giống và chia 75/25 giữ nguyên như HAB (74 ô, 10 thuốc, 8 serovar). Hai cách hiệu chuẩn:
**P1** giống HAB, để đặt cạnh điểm tăng cường trên Hình 5; **P2** là cách bài khuyến nghị, gộp điểm
lệch chéo dòng cộng conformal có trọng số, như `bo_du_doan_mic.py`.

## Cổng G0: cài đặt đúng

Nhánh lin lặp lại cột A của HAB trên **cả 74 ô**: log hợp lý lệch lớn nhất dưới 1e-14, mọi
cột khác (độ đồng thuận, độ phủ, số mức, bỏ sót, dám quyết, tỉ lệ vô dụng) trùng hẳn. Nên mọi chênh lệch
giữa các nhánh là của mô hình, không phải của cách chia hay cách chấm.

## Log hợp lý trên serovar giữ lại, theo thuốc

Gộp theo số quan sát giữ lại, bản không lọc (bản lọc ô suy biến theo cặp cho cùng số đếm):

| thuốc | lin | mlp | gcn | xao | don |
|---|---|---|---|---|---|
| nalidixic acid | −0,9714 | −0,9414 | −0,8790 | −0,8864 | −0,8989 |
| azithromycin | −0,9469 | −0,9868 | −0,9406 | −1,0479 | −1,0118 |
| streptomycin | −1,5413 | −1,5784 | −1,5058 | −1,3984 | −1,4545 |
| amoxicillin/clavulanic | −0,6926 | −0,6137 | −0,9105 | −0,6618 | −0,6090 |
| chloramphenicol | −0,8942 | −0,9022 | −0,9729 | −1,0434 | −0,8713 |
| ciprofloxacin | −0,6901 | −0,6669 | −0,6687 | −0,6683 | −0,6333 |
| gentamicin | −1,0320 | −1,0630 | −1,3091 | −1,2837 | −1,0822 |
| ceftiofur | −0,7488 | −0,7351 | −0,8818 | −0,8616 | −0,7301 |
| cefoxitin | −1,0827 | −1,0598 | −1,2448 | −1,1038 | −1,0407 |
| sulfisoxazole | −1,0640 | −1,0640 | −1,1893 | −1,3046 | −1,1622 |
| **số thuốc hơn lin** | | 6 | **4** | 4 | **7** |
| **trung bình theo thuốc** | −1,0003 | −1,0040 | **−1,0786** | −1,0528 | **−0,9844** |
| gộp mọi quan sát | −0,9512 | −0,9440 | −1,0438 | −1,0221 | −0,9357 |
| độ đồng thuận gộp | 0,9428 | 0,9454 | 0,9359 | 0,9330 | 0,9429 |

GCN hơn tuyến tính ở nalidixic acid, azithromycin, streptomycin và ciprofloxacin; thua nặng ở
gentamicin, amoxicillin/clavulanic, cefoxitin, ceftiofur và sulfisoxazole, thua nhẹ hơn ở
chloramphenicol. Độ đồng thuận của ciprofloxacin gần 0 ở **cả năm** nhánh, giống hệt nền và giống Bảng 1
của bản thảo: 80% số đo của thuốc này bị kiểm duyệt ở đáy lưới, nên đó là tính chất của dữ liệu chứ
không phải của mô hình.

Khoảng cách log hợp lý huấn luyện trừ giữ lại, trung bình theo ô: lin 0,2439, mlp 0,2915, don 0,2848,
xao 0,3619, **gcn 0,3865**. GCN khớp quá nhiều nhất.

## Vì sao đồ thị làm hại: hiệu ứng của cơ chế bị loang

Mô tả, viết sau chốt trước, không chấm (`hieu_ung_hai.txt`, `code/gr1_mic/hai_hieu_ung.py`). Khớp mỗi
nhánh trên toàn bộ bộ gen của một thuốc rồi đo hiệu ứng đơn của họ có hệ số tuyến tính lớn nhất, tức
eta khi bộ gen chỉ mang họ ấy trừ eta khi không mang gì. Xếp theo số láng giềng của họ ấy trên đồ thị
thật:

| thuốc | họ | láng giềng | lin | mlp | don | gcn | xao |
|---|---|---|---|---|---|---|---|
| sulfisoxazole | `sul` | 10 | 6,17 | 6,24 | 6,51 | **1,28** | 1,61 |
| chloramphenicol | `floR` | 6 | 6,27 | 5,84 | 5,70 | **0,24** | 2,29 |
| nalidixic acid | `gyrA` | 5 | 4,49 | 6,08 | 9,30 | **3,45** | 6,91 |
| ciprofloxacin | `gyrA` | 5 | 4,17 | 5,21 | 6,87 | **3,50** | 3,71 |
| gentamicin | `aac` | 4 | 5,10 | 5,60 | 5,88 | 3,81 | 4,54 |
| cefoxitin | `blaCMY` | 4 | 6,67 | 7,13 | 7,58 | 7,66 | 7,38 |
| ceftiofur | `blaCMY` | 4 | 6,64 | 7,23 | 7,91 | 7,63 | 7,56 |
| amoxicillin/clavulanic | `blaCMY` | 4 | 8,83 | 12,34 | 13,46 | 13,10 | 14,29 |
| streptomycin | `aph` | 3 | 4,66 | 7,56 | 8,73 | 9,81 | 9,49 |
| azithromycin | `fosA` | 2 | 1,22 | 1,15 | 0,89 | 0,96 | 1,09 |

Mẫu hình đi theo số láng giềng: ba họ có từ 5 láng giềng trở lên (`sul`, `floR`, `gyrA`) mất phần lớn
hiệu ứng dưới GCN so với cùng mạng không đồ thị; họ có 4 láng giềng thì lẫn lộn (`aac` mất, `blaCMY`
không); họ có 3 láng giềng trở xuống thì không mất. Với chloramphenicol đó chính là chỗ GCN bỏ sót:
`floR` gần như mất hết hiệu ứng, nên GCN giữ tỉ lệ bỏ sót 0,5938. Nhưng đây **không** phải lời giải
thích trọn cho log hợp lý theo thuốc: ở nalidixic acid và ciprofloxacin `gyrA` cũng bị san mạnh so với
don, vậy mà hiệu ứng còn lại vẫn ngang tuyến tính (3,45 so với 4,49; 3,50 so với 4,17) và GCN lại hơn
tuyến tính ở hai thuốc ấy.

Phần bị san đi đâu: ở nalidixic acid, các láng giềng của `gyrA` nhận trung bình 1,82 dưới GCN so với
0,26 khi không có đồ thị. Đồ thị xáo **giữ bậc**, nên họ trung tâm vẫn là trung tâm và phần lớn vẫn bị
san (`sul` 1,61, `floR` 2,29), chỉ là sang họ khác: đó là lý do đồ thị thật và đồ thị xáo hoà nhau.
Thứ làm hại là chính phép làm trơn trên những họ nhiều láng giềng, không phải cạnh cụ thể nào.

Phép xáo giữ lại trung bình 0,523 số cạnh gốc (đồ thị nhỏ và đặc, khoảng 30 cạnh trên 14 họ), nên đối
chứng xáo yếu; vì thế mới thêm đồ thị rỗng, và đồ thị rỗng là đối chứng cho câu trả lời rõ.

**Nhiễu khởi tạo không che được điều này**: trung vị theo ô của |GCN trừ GCN hạt giống thứ hai| là
0,0151, nhỏ hơn trung vị |GCN trừ đồ thị xáo| là 0,0402, nên theo quy tắc đã chốt, phép so đồ thị đọc
được.

## Bỏ sót, dám quyết, và chỗ đứng trên Hình 5

Bản không lọc, như HAB. Bỏ sót chỉ xác định trên 23 ô ở năm thuốc (574 ca kháng theo quy ước):

| | lin | mlp | gcn | xao | don | tăng cường (HAB) |
|---|---|---|---|---|---|---|
| bỏ sót P1 | 0,1080 | **0,0505** | 0,1341 | 0,2247 | **0,0418** | 0,0540 |
| dám quyết P1 | 0,8577 | 0,8650 | 0,8713 | 0,8936 | 0,8928 | 0,8549 |
| tỉ số bề rộng P1 | 1 | 0,952 | 0,948 | 0,984 | 0,966 | 1,011 |
| bỏ sót P2 | 0,0348 | 0,0279 | 0,0540 | 0,1080 | 0,0209 | |
| dám quyết P2 | 0,7739 | 0,7846 | 0,7901 | 0,7835 | 0,8120 | |
| độ phủ P2 gộp | 0,9419 | 0,9381 | 0,9375 | 0,9337 | 0,9379 | |

Phần lớn lợi về bỏ sót của mlp và don nằm ở **chloramphenicol**: 0,5625 xuống 0,0469 (mlp) và
0,0625 (don), trong khi GCN giữ 0,5938; phần còn lại của don đến từ nalidixic acid (1 xuống 0,5556). Con số 0,0469 trùng đúng với chỗ tăng cường và trọng số lớp từng
đạt, tức ba con đường khác nhau cùng tìm ra tín hiệu `floR` mà mô hình tuyến tính bỏ phí. GCN là con
đường duy nhất **không** tìm ra, và bảng hiệu ứng ở trên nói vì sao.

**Hình 5.** GCN **không vào được** Hình 5 như một phép chữa: nó làm bỏ sót tăng, nên giá mỗi đơn vị
bỏ sót tránh được không xác định (HAI8 không phải phép thử). Công thức của HAB lấy trị tuyệt đối nên sẽ in
0,520 cho GCN; con số ấy vô nghĩa ở đây và em không dùng. MLP và don thì **thu hẹp** tập (tỉ số 0,952 và
0,966) mà vừa giảm bỏ sót vừa tăng dám quyết, nên "giá" của chúng **âm** (−0,126 và −0,530): chúng mua
bỏ sót bằng phân biệt thuần, không tốn gì. Đường giữa bốn phép chữa dự báo khoảng 0 ở hai tỉ số ấy
(−0,008 và 0,002). Chiều đúng như tiêu chí đã sửa của bài ("không nới tập thì mua bằng phân biệt"),
nhưng hai điểm này nằm ngoài miền của Hình 5 và không phải phép chữa được thiết kế, nên em đề nghị
**nhắc trong lời văn, không vẽ thêm điểm**.

## So với tăng cường gradient (HAB)

GCN hơn tăng cường ở 4 trên 10 thuốc, mlp ở 6, don ở 5. Lợi theo ô của GCN so với tuyến tính **không**
tương quan có ý nghĩa với lợi theo ô của tăng cường (rho 0,161, p 0,170), trong khi lợi của don có
(rho 0,392, p 0,0006) và của mlp cũng có (0,272): biến thể không đồ thị và tăng cường tìm ra cùng những
chỗ phi tuyến, còn GCN đi chỗ khác.

## Chấm dự đoán

| mã | tin | dự đoán | kết quả | số |
|---|---|---|---|---|
| HAI1 | 90 | gcn KHÔNG nâng log hợp lý trên từ 6 thuốc | **đạt** | 4 trên 10 |
| HAI2 | 75 | mlp KHÔNG nâng log hợp lý trên từ 6 thuốc | **trượt** | 6 trên 10 |
| HAI3 | 80 | gcn KHÔNG hơn đồ thị xáo trên từ 7 thuốc | **đạt** | 5 trên 10 |
| HAI4 | 75 | đồ thị rỗng hơn gcn trên từ 6 thuốc | **đạt** | 7 trên 10 |
| HAI5 | 60 | độ đồng thuận gộp của gcn cách lin không quá 0,01 | **đạt** | 0,9359 so với 0,9428 |
| HAI6 | 55 | tỉ số bề rộng P1 của gcn trong [0,95; 1,10] | **trượt** | 0,948, hẹp hơn dự đoán |
| HAI7 | 55 | độ phủ P2 của gcn cách lin không quá 0,03 trên từ 8 thuốc | **đạt** | 8 trên 10 |
| HAI8 | 45 | nếu gcn giảm bỏ sót, giá nằm gần đường Hình 5 | **không phải phép thử** | bỏ sót tăng |
| HAI9 | 35 | gcn hạ bỏ sót P1 dưới lin | **trượt** | 0,1080 lên 0,1341 |
| HAI10 | 50 | lợi theo ô của gcn tương quan với tăng cường, rho trên 0,20 | **trượt** | 0,161 |

Năm đạt, bốn trượt, một không phải phép thử. Dự báo tổng số sai là 3,80 trên 10; trên chín phép thử
thật số sai kỳ vọng là 3,25 và thực tế sai 4, tức hơi tự tin quá nhưng trong tầm ngẫu nhiên. Cái trượt
đáng kể nhất là HAI2: em đánh giá thấp MLP, vì trên bốn thuốc chọn độ phạt nó chỉ hơn tuyến tính một
lần.

**Theo quy tắc đọc đã chốt**: gcn KHÔNG giúp, mlp KHÔNG giúp (đạt 6 thuốc nhưng trung bình thấp hơn),
xao KHÔNG giúp, **don GIÚP**; cấu trúc đồ thị KHÔNG cho thấy quan trọng theo chiều có lợi.

## Phân tích phụ, mô tả, không chấm

**Nhãn kháng đúng theo CLSI** (`nhan_dung_hai.txt`). Phiên HAH chỉ ra quy ước `t >= log2(R)` bỏ sót ca
"> v" khi 2v bằng R. Sửa lại thì số ca kháng trên các ô có điểm gãy là 826 thay vì 589, gần hết thêm từ
sulfisoxazole (227 ca). Tỉ lệ bỏ sót gộp tính lại:

| | lin | mlp | gcn | xao | don |
|---|---|---|---|---|---|
| P1, nhãn đúng | 0,0808 | **0,0398** | 0,1505 | 0,1928 | 0,1007 |
| P2, nhãn đúng | 0,0274 | **0,0224** | 0,0684 | 0,0933 | 0,0348 |

Lợi của **mlp đứng vững**; lợi của **don đảo chiều**, vì sulfisoxazole, nơi don kém tuyến tính, giờ có
ca kháng trong mẫu số. GCN tệ hơn tuyến tính dưới cả hai nhãn.

**Trần số bước** (`hoi_tu_hai.txt`). Cả 74 lần khớp chính của GCN đều chạm trần 1.500 bước. Trên thuốc
ngoài nghiên cứu, cho chạy thêm làm log hợp lý giữ lại **tệ đi** chứ không tốt lên: trung bình −0,3513
ở 1.500 bước, −0,3601 ở 3.000, −0,3636 ở 6.000. Trần không giấu một GCN tốt hơn.

## Nghĩa là gì cho bản thảo

Đoạn Giới hạn "No learned representation was tried for the ordinal MIC problem itself" giờ sai và phải
thay. Câu cũ "we tried three times" thành bốn lần với GCN. Đoạn đề xuất, tiếng Anh, để phiên điều phối
dán:

> **A learned graph representation was tried for the ordinal problem itself, and the graph made the
> model worse.** On the same censored cumulative-logit likelihood we trained a graph convolutional
> network whose nodes are the thirty families, with edges from co-occurrence recomputed inside every
> training fold, together with a one-hidden-layer network on the same indicators and two controls: the
> graph network on a degree-preserving shuffle of its graph and on an empty graph. Penalties were chosen
> on four drugs outside the study set. Under leave-one-serovar-out the graph network improved held-out
> log-likelihood on four of ten drugs, as boosting did, lowered pooled essential agreement from 0.9428
> to 0.9359 and raised the missed-resistant rate from 0.108 to 0.134. The real graph was no better than
> its shuffle, on five of ten drugs, and worse than no graph at all, on seven. Part of the cause is
> visible in what the model learns: propagation over co-occurrence spreads the effect of the most
> connected mechanism families onto the families that travel with them, so the single-family effect of
> floR on chloramphenicol falls from 5.70 without the graph to 0.24 with it and that of sul on
> sulfisoxazole from 6.51 to 1.28, while families with three or fewer neighbours keep theirs.
> Co-occurrence is not shared function. The graph-free
> variant was the only learned model to meet our preregistered rule for a stronger model, on seven of
> ten drugs, but it was one of four learned arms, its margin is small, and its reduction in missed
> resistance reverses when right-censored readings at half the breakpoint are counted as resistant. We
> report it as a lead for a confirmatory round rather than as a stronger model.

Hai việc nhỏ nữa cho phiên điều phối: (1) bảng Hình 5 không đổi, chỉ thêm một câu trong lời văn về hai
biểu diễn học không đồ thị có "giá" âm ở tỉ số bề rộng dưới 1; (2) câu về tăng cường "the same value
class weighting reaches" ở chloramphenicol nay có thêm MLP cùng đạt 0,0469.

## Giới hạn của chính đợt này

- **Bốn nhánh học, một quy tắc**: don đạt quy tắc nhưng nó là đối chứng; với bốn nhánh thì một nhánh
  qua quy tắc không hiếm. Cần một đợt chốt trước riêng chỉ cho don, trên ô mới (ví dụ bỏ hai serovar).
- **Độ phạt chọn trên bốn thuốc rất kiểm duyệt** (87% tới 96% số đo bị kiểm duyệt), khác mười thuốc của
  bài. Chọn trên chính tập huấn luyện của từng ô có thể cho kết quả khác, nhất là cho MLP.
- **Một kiến trúc GCN**: hai lớp, nhúng 16 chiều, ngưỡng NPMI cố định, cộng gộp. Đồ thị có trọng số, ngưỡng
  khác, hay chú ý theo cạnh chưa thử; nhưng phép xáo cho thấy thứ làm hại là phép làm trơn, không phải
  cạnh cụ thể, nên em không kỳ vọng những biến thể ấy đổi chiều kết quả.
- **Nhãn kháng** dùng quy ước cũ cho mọi phép chấm, để so được với HAB; bản nhãn đúng ở trên là mô tả.

## Tệp

- `PREREGISTRATION_HAI.md` chốt trước; `kiem_hop_ly.txt` kiểm hàm hợp lý torch; `chon_lam.txt`,
  `hai_lam_chot.json`, `hai_chinh_phan*.csv`, `hai_chinh_tong.csv` chọn độ phạt trên thuốc ngoài nghiên cứu.
- `hai_theo_o.csv` theo ô (74 dòng, năm nhánh, cả P1 lẫn P2); `hai_theo_thuoc.csv` theo thuốc;
  `hai_du_doan_phan*.npz` theta và eta của **mọi** lần khớp, đủ để tính lại mọi con số.
- `cham_hai.txt` chấm theo chốt trước; `hai_so_bao_cao.json` mọi con số báo cáo; `ledger_rows.csv` sổ cái.
- Phân tích phụ: `nhan_dung_hai.txt` và `hai_nhan_dung_theo_o.csv`; `hieu_ung_hai.txt` và
  `hai_hieu_ung.csv`; `hoi_tu_hai.txt` và `hai_hoi_tu.csv`.
- Mã: `code/gr1_mic/hai_mo_hinh.py` (hàm hợp lý torch, đồ thị, xáo giữ bậc, ba mô hình),
  `hai_kiem.py`, `hai_chinh.py`, `hai_chot_lam.py`, `hai_chay.py`, `cham_hai.py`, `hai_so_cai.py`,
  `hai_nhan_dung.py`, `hai_hieu_ung.py`, `hai_hoi_tu.py`.

## Kiểm chứng

`verify_hai.py` không gọi mô hình hay mã chấm nào của dự án: nó viết lại hàm hợp lý, ma trận xác suất,
điểm lệch, phân vị conformal thường và có trọng số, cận trên, tỉ số mật độ và mọi phép gộp, rồi tính
lại **từng cột của từng ô** từ theta và eta đã lưu, mọi con số trong `hai_so_bao_cao.json`, kết quả chấm,
sổ cái, độ phạt đã chọn, và mọi con số thập phân trong tệp này. Hai bảng mô tả cần khớp lại mạng
(hiệu ứng theo họ, trần số bước) thì nó **chạy lại** rồi so, vì không thể viết lại phép khớp một cách độc
lập. Kết quả ở `verify_hai.txt`.
