# Tiền đăng ký đợt GX, đêm thứ sáu mươi hai: chỗ bỏ sót dồn vào 2015 và 2016 là của thời kỳ hay của một phòng gửi mẫu

Viết **12:21 giờ máy ngày 20/01/2027** (giờ dự án; đồng hồ thật 22:21 ngày 12/12/2026), **trước khi** chạy bất kỳ phép phân tầng theo vùng nào.
Không tải gì thêm: mọi thứ dùng ở đây đã nằm trên đĩa từ trước.

## Vì sao đêm này

Kiểm toán độc lập toàn bài (`SOAT_LAN_11_VI.md`, phần C) chỉ đúng chỗ yếu nhất còn lại của bài: toàn bộ lập luận "chủng đem giải trình tự là
chủng khác" ở cohort nội bộ đứng trên **16 bộ gen**, mà **15** trong số ấy thuộc một lô hồi cứu 2015 tới 2016, và con số giám sát mở đầu bài
(29 trên 413 ô kháng ở 2015 và 2016, so với 9 trên 508 ở 2017 tới 2022) cũng chính là lô ấy. Nên **một** sự cố duy nhất ở **một** phòng thí
nghiệm gửi mẫu, trong **một** mùa gửi, có thể sinh ra tất cả cùng lúc. Bài thừa nhận "lô, thời kỳ và phòng thí nghiệm trùng nhau" nhưng chưa
có phép nào tách chúng.

Trường `Region Name` của `data/gr1_gcn/source_samples.csv` là cái gần nhất với "phòng gửi mẫu" mà dữ liệu công khai cho: NARMS gom các phòng
y tế công của bang thành mười vùng. Nếu hiệu ứng thời kỳ còn đứng **bên trong** từng vùng thì nó không phải chuyện của một phòng.

## Em đã thấy gì rồi, phải khai trước

Đây là chỗ đêm 57 đã dạy em (xem đính chính của GR1): phải khai những gì đã mở, trước khi đặt dự đoán.

- Đợt **AO** (đêm thứ chín, `results/gr1_catalog_20261208/part_ao_console.txt`, bảng 2) **đã in** số bộ gen theo vùng, gồm cả cột `Z16`:
  vùng 2 có 2, vùng 3 có 2, vùng 4 có 5, vùng 5 có 2, vùng 6 có 3, vùng 10 có 2; bốn vùng còn lại 0. Tức **16 bộ gen trải trên sáu vùng**.
  Em đã đọc bảng ấy hôm nay. **Vì vậy mọi dự đoán về việc Z16 trải mấy vùng KHÔNG phải phép thử** và em không đặt dự đoán nào như thế.
- Đợt AO cũng đã in: cặp số mẫu liền nhau thì **cùng vùng** (161 trên 161 cặp ở 2015, 179 trên 182 ở 2016, so với 0,145 nếu ngẫu nhiên). Nên
  "liền số mẫu" và "cùng vùng" gần như là một chuyện; em sẽ không coi chúng là hai bằng chứng độc lập.
- Em đã thấy cỡ của mười vùng và số bộ gen 2015 tới 2016 của từng vùng (bảng trên).

**Em chưa tính và chưa thấy:** tỉ lệ ô bỏ sót (hay tỉ lệ bộ gen có ô bỏ sót) **theo thời kỳ bên trong từng vùng**, hay bất kỳ phép phân tầng
theo vùng nào. Đó là phần đêm nay thử.

## Định nghĩa, chốt trước

- **Thời kỳ:** `som` = `Data Year` 2015 hoặc 2016; `muon` = 2017 tới 2022. (Cột có dấu hoa thị cho năm từ 2019; em bỏ dấu khi đọc số.)
- **Vùng:** `Region Name`, mười mức, lấy nguyên.
- **Ô bỏ sót:** như cả bài vẫn dùng, qua `cat.load_internal()` và bảng tra 30 họ của `cat.CN`: ô (bộ gen, thuốc) mà nhãn là kháng (trung gian
  gộp vào kháng) và luật gene gọi nhạy. Bảy thuốc AMP AUG AXO CHL FIS FOX TET.
- **Đơn vị chính:** **ô**. Mẫu số của một tầng là số ô kháng của tầng ấy. Đơn vị phụ, báo kèm: **bộ gen** có ít nhất một ô bỏ sót, mẫu số là
  số bộ gen có ít nhất một ô kháng.
- **Tầng dùng được:** một vùng dùng được nếu có ít nhất một ô kháng ở **cả hai** thời kỳ và có ít nhất một ô bỏ sót trong cả vùng.
- **Mantel Haenszel:** như đợt GV, cùng mã, khoảng tin Robins Breslow Greenland, phép kiểm có hiệu chỉnh liên tục, một phía.
- **Breslow Day:** như đợt GV.

## Dự đoán, chốt trước khi chạy

| Mã | Dự đoán | Độ tin |
|---|---|---|
| GX1 | Tỉ số chênh Mantel Haenszel của thời kỳ sớm so với muộn, phân tầng theo vùng, **trên 1** và p một phía **dưới 0,05** | 75 |
| GX2 | Ước lượng Mantel Haenszel **nhỏ hơn** tỉ số chênh thô không phân tầng | 55 |
| GX3 | Breslow Day **không** bác đồng nhất (p từ 0,05 trở lên), tức độ lớn của hiệu ứng thời kỳ giống nhau giữa các vùng | 55 |
| GX4 | Trong **từ sáu vùng dùng được trở lên**, tỉ lệ ô bỏ sót thời kỳ sớm **không nhỏ hơn** tỉ lệ thời kỳ muộn | 60 |

**Luật rỗng:** nếu dưới **năm** tầng dùng được thì GX1, GX2, GX3 không phải phép thử. Nếu dưới năm tầng dùng được thì GX4 cũng không phải
phép thử.

## Cách đọc, chốt trước

- **GX1 đạt** nghĩa là hiệu ứng thời kỳ còn đứng bên trong từng vùng, nên nó **không** phải chuyện của một phòng gửi mẫu duy nhất, và bài
  được phép nói vậy.
- **GX1 trượt** nghĩa là hiệu ứng thời kỳ biến mất khi so trong cùng vùng. Khi ấy lời đọc "một sự cố ở một phòng" mạnh lên rất nhiều, và bài
  **phải** hạ câu về lô 2015 tới 2016 xuống thành "quan sát trong một vùng, chưa tách được khỏi phòng gửi mẫu".
- **GX3 trượt** (bác đồng nhất) nghĩa là độ lớn khác nhau giữa các vùng, và khi ấy — đúng như luật của GV — **không được** báo một con số
  gộp duy nhất; phải báo dải và nói rằng đây là vài sự cố, không phải một thay đổi đồng loạt của cả chương trình.
- GX1 đạt mà GX3 cũng trượt thì cách đọc đúng là: thời kỳ có hiệu ứng thật bên trong vùng, nhưng dồn vào vài vùng, nên bài nói "vài lô ở vài
  vùng" chứ không nói "cả chương trình đổi".
- Dù kết quả nào, **không** được viết rằng phép này loại trừ sai sót phòng thí nghiệm: vùng là nhóm nhiều phòng, nên nó chỉ loại trừ được
  **một phòng duy nhất giải thích hết**, không loại trừ được một sự cố riêng trong mỗi vùng.

## Không được nói, kể cả nếu số liệu đẹp

- Không gọi vùng là "phòng thí nghiệm". Nó là nhóm vùng của NARMS, gồm nhiều phòng.
- Không nói phép này chứng minh cơ chế sinh học nào.
- Không dùng chữ "chứng minh", "cho thấy rằng" cho một liên hệ; dùng "hợp với", "không loại trừ được".
- Không gộp GX với đợt AO thành hai bằng chứng độc lập: cùng một bảng vùng.

## Khai thêm

- Mọi phép tính trên dữ liệu đã có trên đĩa; không tải gì.
- Mã: `code/gr1_era/part_gx.py`, dùng lại nguyên hàm Mantel Haenszel và Breslow Day của `part_gv.py`.
- Đường kiểm thứ hai sẽ thêm vào `code/gr1_catalog/verify.py` sau khi chấm.
