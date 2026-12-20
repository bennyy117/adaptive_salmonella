# Chốt trước đợt Y, viết sau W, trước khi đo Y

## Vì sao, và một chỗ em làm hỏng phép kiểm P5

Nhìn lại bảng của đợt P, phần bất đối xứng có một mặt nữa mà em đã không đọc:

| | bỏ sót | báo nhầm |
|---|---|---|
| huấn luyện thời kỳ mới, kiểm thời kỳ cũ | 109 ô | **19 ô** |
| huấn luyện thời kỳ cũ, kiểm thời kỳ mới | 84 ô | **87 ô** |

Bỏ sót nhiều thì báo nhầm ít, và ngược lại. Đó là dấu hiệu của **ngưỡng lệch**, không phải của mô
hình không biết gì. Tỉ lệ kháng ở thời kỳ cũ là 0,21 tới 0,22 cho AMP, FIS, TET và ở thời kỳ mới là
0,14 tới 0,15. Mô hình huấn luyện ở nền thấp rồi đem sang nền cao thì ngưỡng 0,5 đặt quá cao, nên
bỏ sót; chiều ngược lại thì báo nhầm.

Và đây là chỗ em làm hỏng phép kiểm: **P5 đếm số thuốc**, ra 3 trên 7 nên em ghi trượt và loại giả
thuyết mức nền. Nhưng ba thuốc đó là AMP, FIS, TET, chiếm **290 trên 413** ô kháng của thời kỳ cũ,
tức **70 phần trăm**. Đếm thuốc là thống kê sai cho câu hỏi này. Em ghi lại lỗi chọn thống kê đó.

## Đã biết trước khi viết

- Các con số bỏ sót và báo nhầm ở trên, từ `p_by_drug.csv`.
- Tỉ lệ kháng theo thời kỳ, từ `p5_prevalence_by_era.csv`.
- CHƯA tính AUC hay AP của nhánh vượt thời kỳ, chưa đổi ngưỡng bao giờ.

## Dự đoán

- **Y1.** AP của mô hình accessory trên thời kỳ cũ tụt **dưới 0,05** khi đổi từ chia ngẫu nhiên sang
  huấn luyện ở thời kỳ kia, trong khi tỉ lệ bỏ sót tụt 0,115. Tức phần lớn thiệt hại nằm ở **ngưỡng**
  chứ không ở thứ tự xếp hạng.
- **Y2.** Với ngưỡng thần (chọn trên chính tập kiểm để F1 lớn nhất, nên đây là **chặn trên**, không
  phải cách dùng được), khoảng cách bỏ sót ở thời kỳ cũ còn **dưới 0,05**.
- **Y3.** Tỉ lệ dự đoán dương của mô hình vượt thời kỳ trên thời kỳ cũ **thấp hơn** tỉ lệ kháng thật
  của thời kỳ cũ, và trên thời kỳ mới thì **cao hơn** tỉ lệ kháng thật. Đây là phát biểu trực tiếp
  của giả thuyết ngưỡng.

Nếu Y1 và Y3 cùng đạt thì lời đáp cho tính bất đối xứng là: **nền kháng đổi giữa hai thời kỳ, và
mô hình mang theo ngưỡng của nền cũ.** Luật tra gene miễn nhiễm vì nó không có ngưỡng học được.

## Không được nói

- Ngưỡng thần là chặn trên, không phải một cách chữa. Muốn chữa thật thì phải chọn ngưỡng mà không
  nhìn nhãn của tập kiểm, và đợt này **không** làm việc đó.
- Nếu Y1 đạt thì phần "mô hình học sai thứ gì đó" phải rút lại tương ứng. Deck 58 và 59 nói mô hình
  "học một thứ có hình dáng thời kỳ"; nếu AP gần như không đổi thì câu đó quá mạnh.
