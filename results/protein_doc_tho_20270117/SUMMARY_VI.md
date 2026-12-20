# Đêm thứ sáu mươi: nhìn lại 74 ô bỏ sót ở mức protein

Tiền đăng ký: `PREREGISTRATION_GU.md` (12:29 giờ máy), kèm console hiệu chuẩn chạy **trước khi** khoá ngưỡng và trước khi chạm vào lượt chạy nào của
cohort. Chấm: `part_gu_console.txt`.

## Vì sao đêm này là phép thử mạnh nhất còn lại

Câu trung tâm của bài là ở 74 trên 86 ô bỏ sót soi được, gene của lớp thuốc **vắng trong chính ADN đã giải trình tự**. Phép đo ấy dùng k-mer 31 trên
nucleotide, nên một biến thể xa của gene đã biết gần như vô hình với nó. Đêm 58 hỏi câu này trên **bản lắp ráp** bằng chú giải CARD, nhưng bản lắp ráp
cũng do một đường ống dựa trên tham chiếu sinh ra. Đọc thô ở mức protein thì không vòng quanh như vậy.

## Phép đo mới và hiệu chuẩn của nó

`code/gr1_era/doc_tho_protein.py`: dịch sáu khung đọc của mỗi đọc 100 base, đếm số 7-mer axit amin rơi vào từng họ gene của bốn lớp. Một đọc ủng hộ một
họ khi có từ **bốn** lần khớp trở lên trong một khung.

**Nền.** Trên 600.000 đọc ngẫu nhiên hoàn toàn: ngưỡng 3 cho 107 đọc ủng hộ bất kỳ họ nào, ngưỡng 4 cho **5 đọc**, ngưỡng 5 cho 0. Em khoá ngưỡng 4 trong
tiền đăng ký và không đổi.

**Độ nhạy theo mức phân kỳ** (`gu_do_nhay_console.txt`, đọc giả lập độ phủ 30, năm lần lặp mỗi mức, ngưỡng gọi "có" là 15 đọc cho cả hai phép):

| Phân kỳ axit amin | Đọc ủng hộ, phép protein | Đọc ủng hộ, phép nucleotide |
|---|---|---|
| 0 phần trăm | 252 tới 364 | 252 tới 364 |
| 10 phần trăm | 242 tới 345 | 185 tới 230 |
| 20 phần trăm | 150 tới 226 | 17 tới 68 |
| 30 phần trăm | **47 tới 103** | **0 tới 16** |

Ở 70 phần trăm đồng nhất axit amin, phép nucleotide của bài rơi xuống quanh hoặc dưới ngưỡng gọi, còn phép protein vẫn thừa. Đó đúng là khoảng mà bài cần
che.

## Kết quả: hai dự đoán trượt, và chỗ trượt nói nhiều hơn chỗ đạt

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GU1 | Từ 85 phần trăm lượt chạy đạt neo mdsAB 50 đọc | 80 | ĐẠT | **91 trên 92** (98,9 phần trăm) |
| GU2 | Từ 85 phần trăm trong 74 ô **không** có tín hiệu protein của lớp thuốc | 65 | **TRƯỢT** | chỉ **24 trên 73** (32,9 phần trăm) |
| GU3 | Nhiều nhất 7 ô có tín hiệu protein mà phép nucleotide bỏ sót | 55 | **TRƯỢT** | **49 ô** |
| GU4 | Từ 85 phần trăm bộ gen `dung_khang` có tín hiệu của lớp thuốc | 75 | ĐẠT | **19 trên 19** |

## Vì sao GU2 và GU3 trượt, và vì sao cách đọc đã chốt trước **không** áp được

Quy tắc đọc em viết trước nói: "GU3 trượt thì một phần các ô bỏ sót là **biến thể xa của gene đã biết**, bài phải báo con số ấy và hạ luận
điểm xuống đúng mức."

**Cách đọc ấy sai, và chính đối chứng âm chứng minh nó sai.** Dòng mô tả cuối console chấm: trong **32 bộ gen sinh đôi không kháng** — tức bộ
gen trống gene, nhãn nhạy, chọn làm đối chứng âm — số bộ **không** có họ kháng thuốc nào là **0 trên 32**. Mọi đối chứng âm đều "có tín hiệu".

Hậu nghiệm (`part_gu_hau_nghiem_console.txt`) chỉ ra thủ phạm. Bốn họ chạy ở gần như mọi bộ gen, bất kể nhóm:

| Họ | Bỏ sót | Đối chứng dương | **Sinh đôi không kháng** |
|---|---|---|---|
| `blaCSR` | 27 trên 28 | 19 trên 19 | **31 trên 32** |
| `tetA` | 26 trên 28 | 16 trên 19 | **31 trên 32** |
| `tmexD` | 27 trên 28 | 18 trên 19 | **29 trên 32** |
| `floR` | 18 trên 28 | 11 trên 19 | **13 trên 32** |

Đó là nền của phép đo, không phải sinh học: `blaCSR` và `tmexD` là họ nội tại của nhiễm sắc thể Salmonella, còn `tetA` bắt chéo 7-mer với
chúng. **Toàn bộ 49 ô của GU3 đều do bốn họ này.**

**Gốc của lỗi nằm ở hiệu chuẩn.** Em khoá ngưỡng dựa trên **600.000 đọc ngẫu nhiên** (ngưỡng 4 cho 5 đọc ủng hộ). Nhưng Salmonella thật không
phải chuỗi ngẫu nhiên: nó mang sẵn họ hàng nội tại của chính các họ ấy. Nền đúng để hiệu chuẩn là **bộ gen thật đã biết là trống gene**, chứ
không phải chuỗi xáo. Tiền đăng ký cũng thiếu một luật cho tình huống "đối chứng âm cũng kêu".

## Phép đo đúng: trừ nền của chính từng họ

Mỗi họ so với **cao nhất của chính nó trong 32 đối chứng âm**:

**5 trên 73 ô** vượt nền, và vượt rất mỏng: 1,06 tới 1,20 lần. Đó là nhiễu, không phải tín hiệu.

Trung vị số đọc ủng hộ cũng nói đúng thế: nhóm bỏ sót và nhóm sinh đôi không kháng **trùng nhau** ở bốn họ nền, trong khi nhóm `dung_khang`
hiện rõ các họ **mắc phải** mà hai nhóm kia không có (`blaCMY`, `blaTEM`, `sul1`, `sul2`, `tet(A)`).

## Và phép đo **có** nhạy thật

Phần 7 của hậu nghiệm: với 19 bộ gen `dung_khang`, phép protein thấy **đủ mọi họ trong phạm vi bốn lớp mà bản lắp ráp đã gọi, ở 18 trên 19 bộ**
(bộ còn lại thiếu đúng một họ `cat`). Họ ngoài phạm vi (`aac`, `aadA`, `aph`, `gyrA`...) không nằm trong cơ sở dữ liệu bốn lớp nên không tính.

Hiệu chuẩn độ nhạy theo phân kỳ (chạy trước khi khoá ngưỡng) vẫn đứng: ở 30 phần trăm phân kỳ axit amin, phép protein thấy 47 tới 103 đọc nơi
phép nucleotide thấy 0 tới 16.

## Bài được nói gì

**Được:** ở mức protein, sau khi trừ nền của từng họ, các ô bỏ sót **không khác** đối chứng âm trống gene, trong khi phép đo chứng minh được
là nó tìm thấy gene mắc phải thật ở 18 trên 19 bộ gen kháng. Nên câu "gene của lớp thuốc vắng trong ADN đã giải trình tự" **đứng vững thêm một
bậc**: nó không phải hệ quả của việc phép k-mer nucleotide chỉ thấy gene gần giống tham chiếu.

**Phải nói kèm, không được bỏ:** hai dự đoán tiền đăng ký **trượt**; phép đo như đã đăng ký **không đủ đặc hiệu** để trả lời câu hỏi; con số
cứu được nó là **hậu nghiệm**; và cách đọc đã chốt trước cho GU3 em **không** áp, vì đối chứng âm bác nó.

**Không được nói:** rằng đêm này loại trừ "cơ chế chưa ai mô tả". Phép protein chỉ thấy họ hàng của gene **đã có trong AMRFinderPlus**.

