# Chốt trước đợt AB, viết sau Y và AA, trước khi đo AB

## Vì sao, và vì sao đợt này nguy hiểm cho kết luận của chính dự án

Y và AA cho thấy phần lớn chỗ mô hình học thua không phải vì nó dốt mà vì **ngưỡng 0,5**. Nhưng mọi
phép so "mô hình học với luật tra gene" của dự án, gồm cả deck 57 đêm nay, đều chấm mô hình ở ngưỡng
0,5 rồi kết luận luật bỏ sót ít hơn. Nếu phần thua đó cũng là chuyện ngưỡng thì **kết luận trung tâm
của dự án phải sửa**.

Có một cách so công bằng mà **không cần nhãn nào**: luật là nhị phân, nó gọi kháng đúng một số ô.
Đặt ngưỡng của mô hình sao cho nó gọi kháng **đúng bằng số ô ấy**. Khi hai bên gọi kháng cùng số
lượng thì ai bỏ sót ít hơn là thắng thẳng, không còn chỗ cho chuyện hiệu chỉnh.

## Đã biết trước khi viết

- Deck 57: trên 41 ô LOSO của cohort ngoài, bỏ sót gộp của mô hình 0,0536 so với 0,0306 của luật
  sửa; báo nhầm 70 ô so với 71 ô.
- Deck 58: trên cohort nội bộ, luật bỏ sót 0,0702 ở thời kỳ cũ và 0,0177 ở thời kỳ mới.
- AP của mô hình trừ AP của luật sửa: +0,0097, khoảng chứa 0. AP là thước đo không ngưỡng, nên phần
  này **không** bị ảnh hưởng bởi đợt AB.
- CHƯA đặt ngưỡng theo số ô của luật bao giờ.

## Dự đoán

- **AB1.** Trên 41 ô LOSO của cohort ngoài, ở ngưỡng khớp số ô của luật, mô hình **vẫn** bỏ sót
  nhiều hơn luật. Tin thấp: AP gần bằng nhau nên hai bên có thể hoà.
- **AB2.** Trên cohort nội bộ, chia theo thời kỳ, ở ngưỡng khớp số ô của luật, mô hình **vẫn** bỏ
  sót nhiều hơn luật ở cả hai thời kỳ. Tin vừa.
- **AB3.** Khoảng cách thu hẹp đáng kể ở cả hai: ít nhất một nửa chỗ mô hình thua ở ngưỡng 0,5 biến
  mất khi khớp số ô. Tin cao.

Nếu AB1 trượt thì câu "luật tra gene bỏ sót ít hơn mô hình học" phải đổi thành "ở ngưỡng 0,5 thì
có, ở ngưỡng công bằng thì không", và điều đó phải vào mọi deck nói câu ấy.

## Không được nói

- Khớp số ô là một cách đặt ngưỡng, không phải cách duy nhất công bằng. Nó cho hai bên cùng một
  "ngân sách gọi kháng", nhưng ngân sách đó do luật định, nên nếu luật gọi quá ít thì mô hình bị
  ép theo.
- Dù AB1 trượt, luật vẫn hơn ở những chỗ khác: nó không cần huấn luyện, nó giải thích được từng ca,
  và nó không có ngưỡng để đặt sai.
