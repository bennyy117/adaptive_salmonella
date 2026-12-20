# Chốt trước đợt FS (đêm thứ ba mươi tám, 26/12/2026): chủng giải trình tự hồi cứu có hay mang plasmid dưới mức một bản sao hơn không

Viết sau khi chọn bộ gen (`danh_sach_fs.csv`, `ena_run_fs.tsv`) và **trước** khi tải đọc thô của 80 bộ gen này. Mã chấm `code/gr1_era/part_fs.py`
viết sau tệp này.

## Vì sao hỏi

Phép soát độc lập chỉ ra rằng câu "chủng 2015 tới 2016 được hồi sinh từ tủ đông để giải trình tự" chưa được kiểm. Nếu lưu trữ lâu và hồi sinh làm chủng
rơi plasmid, thì ngay ở các bộ gen gọi kháng **đúng** của lô hồi cứu, gene trên plasmid cũng phải hay nằm dưới mức một bản sao hơn ở bộ gen giải trình tự
ngay (tức canh cấy đem giải trình tự đang mất dần plasmid). Nếu không khác, thì bộ gen trống gene của lô ấy khó là chuyện mất plasmid khi lưu trữ, và cách
đọc "nhầm chủng" (hợp với phép thử dòng và mẫu đứng cạnh) đứng vững hơn.

## Điều em đã biết trước khi viết

- Đợt FQ (đêm 37): trong 40 bộ gen nội bộ gọi đúng bốc ngẫu nhiên, 3 bộ có gene của luật dưới mức một bản sao, đều ở mức một phần (0,37 tới 0,48);
  em **chưa** tách chúng theo hồi cứu hay giải trình tự ngay. Trong 40 bộ ấy có 19 bộ hồi cứu và 21 bộ giải trình tự ngay.
- Hai trong ba bộ gen báo nhầm ở mức vết (đêm 36) thuộc lô hồi cứu 2016.
- Hồi cứu gần như trùng với năm 2015 tới 2016 (95 trên 96 bộ gen hồi cứu thuộc hai năm ấy), nên phép so lẫn với thời kỳ.

## Đơn vị có tồn tại không

80 bộ gen mới (40 hồi cứu, 40 giải trình tự ngay; 293 ô gọi kháng đúng), cộng 40 bộ gen nội bộ của đợt FQ, tổng 59 hồi cứu và 61 giải trình tự ngay.
Cả 80 bộ gen mới có lượt đọc Illumina.

## Định nghĩa

- Đếm đọc, độ phủ của ô và các mức **đủ**, **một phần**, **vết**, **vắng** giữ y như đợt FO và FQ; danh mục soát trên cohort ngoài.
- **Bộ gen có plasmid dưới mức một bản sao**: có ít nhất một ô gọi đúng với độ phủ họ của luật dưới 0,5.
- Phép so gộp bộ gen nội bộ của FQ với 80 bộ gen mới; hồi cứu là độ trễ (năm đăng ký BioSample trừ năm thu mẫu) từ 2.

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FS1 | bộ gen hồi cứu có plasmid dưới mức một bản sao thường hơn bộ gen giải trình tự ngay: Fisher một phía p dưới 0,05 | 30 |
| FS2 | ở mức ô, độ phủ họ của luật ở bộ gen hồi cứu thấp hơn: Mann Whitney một phía p dưới 0,05 | 35 |
| FS3 | không ô gọi đúng nào trong 80 bộ gen mới ở mức **vết** hoặc **vắng** | 70 |
| FS4 | tỉ lệ bộ gen có plasmid dưới mức một bản sao trên cả 120 bộ gen nằm trong khoảng 3 tới 15 phần trăm | 60 |

**Luật rỗng:** FS1, FS2, FS4 không phải phép thử nếu một trong hai nhóm có dưới 30 bộ gen phân tích được; FS3 nếu dưới 60 bộ gen mới phân tích được.

**Cách đọc:** FS1 đạt thì lưu trữ và hồi sinh đi cùng mất plasmid, và mất plasmid là một phần có thể của lô hồi cứu. FS1 trượt thì không có dấu mất plasmid
dần ở canh cấy hồi cứu, và nhầm chủng là cách đọc đứng đầu cho bộ gen trống gene của lô ấy. Vì hồi cứu trùng với thời kỳ, kết quả nào cũng chỉ được viết là
"đi cùng", không phải "do".

## Điều không được nói

- Không được nói FS chứng minh hay loại trừ mất plasmid ở từng bộ gen nhóm A: FS đo ở bộ gen gọi đúng, không ở chính các bộ gen trống gene.
- Không được đổi ngưỡng 0,5, định nghĩa hồi cứu, hay cách gộp sau khi thấy kết quả.
