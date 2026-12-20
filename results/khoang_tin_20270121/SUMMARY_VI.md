# Đêm thứ sáu mươi ba: khoảng tin cậy cho con số giới hạn quy mô của cả bài

Tiền đăng ký: `PREREGISTRATION_GY.md` (12:54 giờ máy), viết trước khi chạy phép bootstrap nào. Chấm: `part_gy_console.txt`. Không tải gì thêm.

## Vì sao đêm này

"Khoảng 2 tới 3 phần trăm số bản ghi công khai có ô sai" là câu bài dùng để **tự giới hạn**: cơ chế này là một phần của phần dư, không phải
phần dư. Nhưng nó đang đi kèm chữ "no interval", và kiểm toán toàn bài xếp đây là một trong năm thứ người phản biện gần như chắc sẽ đòi. Một
con số không có khoảng thì người đọc không biết nó là "2 tới 3" hay "0 tới 8".

## Bốn dự đoán, không trượt cái nào — và cái đạt quan trọng nhất làm bài yếu đi

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GY1 | Cả ba khoảng (bootstrap theo bản ghi) không chứa 0 | 70 | ĐẠT | thấp nhất 0,0058 |
| GY2 | Biên trên với p 0,0285 không vượt 0,06 | 65 | ĐẠT | **0,0375** |
| GY3 | Khoảng theo dự án rộng hơn khoảng theo bản ghi | 75 | ĐẠT | 0,0552 so với 0,0316 |
| GY4 | Khoảng theo dự án với p 0,0285 **chứa 0** | 55 | **ĐẠT** | **âm 0,0018 tới 0,0535** |

Tỉ số tỉ lệ 1,714 (40 trên 180 so với 98 trên 756). Bootstrap 20.000 lần, hạt giống 20270121.

| Tỉ lệ bản ghi trái trong quần thể | Điểm | Khoảng theo **bản ghi** | Khoảng theo **dự án** |
|---|---|---|---|
| 0,0311 (ngoài cohort, phân giải được) | 0,0217 | 0,0064 tới 0,0407 | **âm 0,0019** tới 0,0580 |
| 0,0285 (cả cơ sở dữ liệu) | 0,0200 | 0,0058 tới 0,0375 | **âm 0,0018** tới 0,0535 |
| 0,0431 (có trọng số theo khả năng có bảng thuốc) | 0,0299 | 0,0088 tới 0,0556 | **âm 0,0027** tới 0,0787 |

## Đọc kết quả theo đúng quy tắc đã viết

Quy tắc em chốt trước nói: **GY4 đạt thì bài phải báo nó cạnh con số điểm**, vì nó có nghĩa là khi tính tới chuyện hiệu ứng dồn vào vài dự án
(đêm 61 đã chứng minh: Breslow Day p 0,0021), dữ liệu công khai **không** loại trừ được phần đóng góp bằng không.

Nên câu đúng của bài bây giờ là: phần đóng góp ước lượng **2 tới 3 phần trăm, khoảng tin theo bản ghi từ 0,6 tới 3,8 phần trăm, nhưng một
khoảng tôn trọng cấu trúc dự án chạy từ âm 0,2 tới 5,4 phần trăm, tức chứa cả không.**

Đó là một câu yếu hơn câu cũ. Em viết nó vào bài vì nó đúng hơn, và vì chính quy tắc đọc của đêm nay buộc thế. Lợi của nó: biên **trên** cũng
có rồi, nên bài chặn được cả hai đầu — không ai đọc được bài này thành "cơ chế xuất xứ giải thích phần lớn phần dư".

`p` được giữ **cố định**, không bootstrap, vì nó là phép đếm trên cả cơ sở dữ liệu chứ không từ mẫu 936 bản ghi này; bài phải nói câu ấy.

## Điều không đổi

Vẫn phải giữ chữ "ước lượng thô", và vẫn phải giữ câu rằng con số này tính từ luật gene mức lớp thuốc của đợt GL, thô hơn danh mục dùng cho
tỉ lệ sai của chính bài.
