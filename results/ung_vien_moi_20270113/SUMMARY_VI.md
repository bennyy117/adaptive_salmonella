# Đêm thứ năm mươi sáu: chín ứng viên của đêm 54, lỗi nằm ở đâu và đọc thô nói gì

Tiền đăng ký: `PREREGISTRATION_GQ.md` (00:25 giờ máy), viết trước khi lấy BioSample hay đọc thô của lượt chạy nào. Chấm: `part_gq_console.txt`.

## Cách làm

Chín bản ghi "hợp hàng xóm ở mọi ô phân biệt" của đêm 54 được tra hai đường độc lập nhau. **Một**, bản ghi BioSample của NCBI, do nơi gửi mẫu nhập và
không đi qua BV-BRC: nếu serovar ở đó trùng serovar của bản ghi BV-BRC thì cái sai nằm trước cả hai cơ sở dữ liệu, như lô FDA 2012 ở đêm 41; nếu nó
trùng **bộ gen**, thì khâu nhập của BV-BRC sai. **Hai**, đọc thô của hai ứng viên mạnh nhất (nhiều ô phân biệt nhất): nếu gene mà bản lắp ráp gọi cũng
có trong đọc thô ở độ sâu bình thường, thì bộ gen ấy thật sự là ADN đã được giải trình tự, không phải tạp nhiễm thiểu số hay lỗi lắp ráp.

## KET QUA DANG CHO

## Bốn dự đoán, hai sai

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GQ1 | Ít nhất 7 trên 9 BioSample đọc được serovar | 70 | ĐẠT | 9 trên 9 |
| GQ2 | Trùng serovar bản ghi BV-BRC ít nhất 80 phần trăm | 65 | **TRƯỢT** | 7 trên 9, tức 77,8 phần trăm |
| GQ3 | Có ít nhất một ca BioSample trùng bộ gen | 30 | **TRƯỢT** | 0 ca |
| GQ4 | Mọi họ gene bản lắp ráp gọi đều có trong đọc thô ở độ sâu bình thường | 75 | ĐẠT theo chữ, **không mang thông tin** | cả hai bản lắp ráp không gọi họ nào |

## Đọc kết quả

**Lỗi nằm trước cả hai cơ sở dữ liệu.** Không ca nào trong chín ca có BioSample trùng bộ gen (GQ3 trượt, và trượt theo chiều tốt cho cách đọc): serovar
mà nơi gửi mẫu nhập vào NCBI trùng với serovar của bản ghi BV-BRC, chứ không trùng với bộ gen nằm dưới bản ghi ấy. Giống hệt lô FDA 2012 ở đêm 41, nơi
8 trên 8 BioSample còn nguyên. Vậy khâu nhập của BV-BRC không phải nguồn lỗi.

**GQ2 trượt vì chuẩn hoá tên của em, không phải vì dữ liệu bất đồng.** Hai ca "lệch" là `4,5,12:r:-` ở BioSample so với `i 4,5,12:r:-` ở bản ghi: cùng
một công thức kháng nguyên, chỉ khác tiền tố phân loài. Tiền đăng ký có nói chuẩn hoá phải xử lý công thức kháng nguyên, nên đây là chỗ mã của em chưa
làm đúng điều đã viết. Em ghi GQ2 là **trượt** đúng như đã chấm, và nói thêm ở đây rằng theo đúng luật đã đăng ký thì cả chín ca đều trùng.

**GQ4 đạt theo chữ nhưng rỗng.** Cả hai bản lắp ráp của hai ứng viên mạnh nhất **không mang họ gene kháng nào**, nên "mọi họ gene đều có trong đọc thô"
đúng một cách trống rỗng. Phần có ích nằm ở chiều ngược lại: đọc thô của cả hai lượt chạy cũng **không thấy họ gene kháng nào** từ 15 đọc trở lên, trong
khi neo một bản sao mdsAB rất chắc (380 và 341 đọc). Nghĩa là bộ gen trống gene thật, không phải lỗi lắp ráp.

## Mô tả hậu nghiệm quan trọng nhất của đêm: tiêu chí "hợp hàng xóm" yếu hơn em tưởng

`part_gq_hau_nghiem_console.txt` và `part_hop_gan_chat_luong_console.txt`.

Một bộ gen **không mang gene nào** sẽ hợp **bất kỳ** bản ghi nhạy nào. Trong chín ứng viên của đêm 54, **bảy ca có bộ gen trống gene**, và cả 52 ô "hợp
hàng xóm" của bảy ca ấy đều là ô mà hàng xóm **nhạy**. Chỉ **hai ca** (590.16236 và 590.17313) có bộ gen mang gene khớp một hàng xóm **kháng**, tức có
bằng chứng riêng cho bộ gen ấy. Ở PRJNA183848 là 3 trên 8, ở PRJNA183847 là 0 trên 2.

Siết tiêu chí lại (bộ gen phải mang gene, và hàng xóm phải kháng ở ít nhất một ô phân biệt) thì nhóm trái còn **2 trên 112** và đối chứng còn **2 trên
550**: tỉ số chênh 4,98 nhưng p bằng 0,13, **không phân biệt được**. Với tiêu chí lỏng tính theo từng cặp thì 12 trên 112 so với 4 trên 550 (tỉ số chênh
16,4, p dưới 0,0001).

Kết luận phải viết vào bài: dữ liệu công khai đủ để chỉ ra **từng ca** bộ gen bị đặt nhầm (hai ca đã kiểm bằng kháng sinh đồ ở đêm 47), nhưng **không**
đủ để nói có một lượng dư ở mức quần thể khi đòi bằng chứng dương. Phần dư mà tiêu chí lỏng thấy được là do bộ gen trống gene khớp hàng xóm nhạy.

Em cũng phát hiện mình đã mô tả sai con số 9 và 6 trong bản thảo: chúng là "mọi ô phân biệt của bản ghi, với mọi hàng xóm", chứ không phải "mọi ô phân
biệt đối với một hàng xóm" (12 và 4). Đã sửa cả con số lẫn cách gọi.
