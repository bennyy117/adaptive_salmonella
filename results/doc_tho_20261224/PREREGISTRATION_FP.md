# Chốt trước đợt FP (đêm thứ ba mươi sáu, 24/12/2026): ô bỏ sót ngoài ở bộ gen có mang gene khác

Viết sau khi chọn ô (`danh_sach_fp.csv`, `ena_run_fp.tsv`) và **trước** khi tải bất kỳ đọc thô nào của các bộ gen này. Mã chấm
`code/gr1_era/part_fp.py` viết sau tệp này.

## Vì sao hỏi

Đêm 34 chỉ soi các ô bỏ sót ngoài ở bộ gen **trống allele**. Còn 29 ô bỏ sót ngoài, trên 20 bộ gen có mang allele kháng nào đó, chưa được soi:
đó là phần cuối cùng của phần dư mà đọc thô chưa chạm tới (cùng với các ô báo nhầm của đợt FO).

## Điều em đã biết trước khi viết

Bước chọn cho thấy **không ô nào trong 29 ô** thuộc bộ gen mang một họ của danh mục **gốc** cho chính thuốc ấy. Tức không ô nào là do danh mục soát
đã bỏ một họ đi; em đã định đặt một dự đoán về chuyện đó và phải bỏ, vì câu trả lời đã biết. 19 trên 20 bộ gen có lượt đọc Illumina.

## Định nghĩa

- Cách đếm đọc và luật loại bộ gen như đêm 34 và đợt FO.
- **Trạng thái ô** như đêm 34: **có mặt** nếu một họ của lớp thuốc có độ phủ từ 0,2 với từ 10 đọc; **vết** nếu 0,01 tới dưới 0,2 với từ 3 đọc;
  **vắng** nếu không.
- Ô có mặt chia hai: **đánh rơi** nếu họ tìm thấy (đổi tên như đêm 34) nằm trong danh mục gốc cho thuốc ấy, tức bản lắp ráp hay chú giải đã
  không gọi nó; **lỗ hổng danh mục** nếu họ ấy không nằm trong danh mục gốc cho thuốc ấy.

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FP1 | từ một nửa số ô phân tích được ở trạng thái **có mặt** | 50 |
| FP2 | không ô nào là **đánh rơi** | 65 |
| FP3 | không ô nào chỉ có **vết** | 60 |

**Luật rỗng:** không phải phép thử nếu có dưới 15 ô phân tích được.

**Cách đọc:** FP1 trượt và FP3 đạt thì phần lớn ô bỏ sót ở bộ gen có mang gene khác cũng là gene vắng trong DNA, như ở bộ gen trống allele. FP1 đạt
và FP2 đạt thì phần ấy chủ yếu là lỗ hổng danh mục. FP2 trượt thì có đánh rơi thật ở bước lắp ráp hay chú giải, điều đêm 34 chưa thấy ở đâu.

## Điều không được nói

- Không được gộp FP với đợt FG, FL thành một tỉ lệ chung mà không ghi rõ các ô này là bộ gen có mang gene khác.
- Không được đổi ngưỡng hay cách đổi tên họ sau khi thấy kết quả.
