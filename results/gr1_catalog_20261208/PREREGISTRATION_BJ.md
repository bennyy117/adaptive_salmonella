# Chốt trước, đợt BJ: lắp ráp vụn và phiên bản chú giải có giải thích được sai số không (08/12/2026, đêm thứ mười một)

## Chuyện gì đang treo

Dự án đã có hai lời giải thích cho sai số còn lại của luật: **nhầm mẫu** (đợt BA, BC, AR) và **độ phân
giải của phép đo** (đợt BF, BH). Có một lời giải thích thứ ba chưa ai thử, và nó tầm thường nhất nên
phải loại trước khi nói hai cái kia: **bản lắp ráp vụn hoặc chú giải khác phiên bản**. Nếu gene kháng
nằm vắt qua ranh giới contig thì AMRFinderPlus gọi nó là `PARTIAL_END_OF_CONTIG`, và nếu assembly tệ
hơn nữa thì gene mất hẳn, tạo ra đúng hình của một bộ gen trống allele mà kiểu hình kháng.

Dữ liệu có sẵn hai chỗ để đo: hậu tố của lời gọi, và cột phiên bản.

## Những gì em đã biết trước khi chạy

- 395 trên 3.685 bộ gen có ít nhất một lời gọi mang hậu tố `PARTIAL` (316 ở cohort ngoài, 79 ở nội bộ).
- Hậu tố trên toàn bộ dữ liệu: `PARTIAL_END_OF_CONTIG` 227, `MISTRANSLATION` 224, `PARTIAL` 211,
  `POINT` 176, `HMM` 6 (đợt AV).
- Phiên bản AMRFinderPlus: 3.413 bộ gen ở 4.2.5 và 272 ở 4.2.7. Cơ sở dữ liệu refgene: 3.413 ở
  `2025-12-03.1`, 251 ở `2026-08-07.1`, và ba phiên bản lẻ.
- Kiểu phân tích: 3.675 `COMBINED` và 10 `NUCLEOTIDE`.
- Em **chưa** đối chiếu hậu tố hay phiên bản với một ô sai nào.

## Định nghĩa, chốt trước khi chạy

**Vụn.** Bộ gen có ít nhất một lời gọi mang hậu tố bắt đầu bằng `PARTIAL`. Chỉ định nghĩa được cho bộ
gen **có lời gọi**.

**`mdsA` và `mdsB`** là hai bơm đẩy nhiễm sắc thể mà **mọi** Salmonella mang. Nếu một bản lắp ráp đủ tệ
để đánh mất gene kháng trên plasmid thì nó cũng có xác suất cao hơn gọi hai gene này là `PARTIAL`, hoặc
mất hẳn chúng. Đây là thước đo chất lượng lắp ráp **không phụ thuộc** vào việc bộ gen có gene kháng hay
không, nên nó dùng được cho cả nhóm trống allele.

**Ô sai**: danh mục máy của đợt AV trên mười sáu thuốc của đợt BA, cohort ngoài.

## Dự đoán, viết trước khi chạy

**BJ1.** Trong các bộ gen **mang allele** của cohort ngoài, bộ có lời gọi `PARTIAL` có tỉ lệ "có ít
nhất một ô bỏ sót" cao hơn, với p Fisher dưới 0,05. Tin chừng 55 phần trăm.

**BJ2, phép tách lời giải thích.** Trong các bộ gen **trống allele**, bộ **có nhãn kháng** **không**
khác bộ không có nhãn kháng về tỉ lệ `mdsA` hay `mdsB` bị gọi `PARTIAL` (p Fisher từ 0,05 trở lên).
Nếu đạt thì lời giải thích "assembly đánh mất gene" bị loại. Tin chừng 60 phần trăm.

**BJ3.** Trong các bộ gen trống allele, bộ có nhãn kháng **không** khác về tỉ lệ thiếu hẳn `mdsA` hoặc
`mdsB` (p từ 0,05). Tin chừng 65 phần trăm.

**BJ4.** Tỉ lệ ô sai **không** khác nhau giữa hai phiên bản AMRFinderPlus (p từ 0,05). Tin chừng 55
phần trăm.

**BJ5.** Số allele trung bình mỗi bộ gen **không** khác nhau quá 1,0 giữa hai phiên bản cơ sở dữ liệu
refgene chính. Tin chừng 55 phần trăm.

**BJ6.** Trong các bộ gen mang allele, số lời gọi `PARTIAL` **không** dự đoán được số ô **báo nhầm**
(p từ 0,05), vì báo nhầm cần gene **có mặt**, không cần gene đầy đủ. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- BJ2 và BJ3 đạt: lời giải thích "lắp ráp đánh mất gene" bị loại cho nhóm trống allele, và hai lời giải
  thích kia đứng vững hơn.
- BJ2 hoặc BJ3 trượt: một phần nhóm trống allele là lỗi kỹ thuật, và danh sách gửi phòng thí nghiệm
  phải bỏ các bộ gen ấy ra, thay bằng một yêu cầu lắp ráp lại.
- BJ4 trượt: mọi con số của dự án trộn hai phiên bản chú giải, và phải chạy lại cho đồng nhất.

## Phải báo dù kết quả thế nào

- Bảng chéo cho từng dự đoán, kèm số bộ gen trong mỗi ô.
- Phân bố hậu tố theo cohort và theo nhóm (trống allele hay không).
- Số bộ gen thiếu `mdsA`, thiếu `mdsB`, thiếu cả hai, theo nhóm.

## Không được nói

- Hậu tố `PARTIAL` chỉ đo được ở bộ gen có lời gọi; nó không đo trực tiếp chất lượng lắp ráp, và dự án
  không có N50 hay số contig.
- Phiên bản chú giải gắn với nguồn dữ liệu (các lô nộp khác nhau), nên một khác biệt theo phiên bản
  cũng có thể là khác biệt theo lô.
