# Chốt trước, đợt AG: lời giải thích về chỗ cắt có đúng ngoài cohort nội bộ không (08/12/2026)

## Chuyện gì đang treo

Mọi đợt về thời kỳ đêm nay chạy trên **một** cohort: 1.167 bộ gen Typhimurium nội bộ. Kết luận
chính, rằng 75 phần trăm mức phạt thời kỳ là chỗ đặt ngưỡng và mô hình chỉ mang theo tỉ lệ kháng
nó được huấn luyện, có thể là tật của một cohort, một serovar, một phòng thí nghiệm.

Hôm nay mới soi ra là `results/seqgraph_data/external_meta.csv` **có cột năm**: 2.463 trên 2.518
bộ gen ngoài có năm thu mẫu, trải từ 1949 tới 2024, khối chính ở 2002 tới 2016. Vậy phép thay thế
ngoài cohort làm được.

**Chỗ phải cẩn thận, ghi trước:** chia theo mốc 2016 cố định thì thời kỳ gần như trùng với serovar
(Anatum 343 bộ gen cũ so với 6 bộ gen mới, Heidelberg 337 so với 6, Saintpaul 328 so với 10). Một
phép chia như thế đo serovar chứ không đo thời kỳ. Nên đợt này chia **trong từng serovar**, ở
trung vị năm của chính serovar ấy, để hai nửa cân nhau và serovar không trộn vào.

## Định nghĩa, chốt trước khi chạy

- **Đặc trưng** = 30 cột họ gene của cohort ngoài. Đây là ma trận duy nhất có cho cohort ngoài;
  không có ma trận accessory 4.073 cột ở đây, nên đợt này đo được mô hình **họ gene**, tức thứ mà
  nội bộ chỉ mất dưới 0,024 khi vượt thời kỳ, chứ không phải mô hình nhiều cột đã mất 0,116.
- **Ô** = một cặp (serovar, chiều). Serovar được nhận nếu ở trung vị năm của nó, mỗi nửa có từ 80
  bộ gen. **Chiều** là huấn luyện nửa muộn kiểm nửa sớm, và ngược lại.
- **Thuốc** = bảy thuốc chính, và một cặp (serovar, chiều, thuốc) chỉ được tính nếu tập kiểm có từ
  10 ca kháng và từ 10 ca nhạy, giống ngưỡng của đợt V và AB.
- **Nhánh ngẫu nhiên** = 5 lớp trong chính serovar ấy, không nhìn năm.
- **Nhánh vượt thời kỳ** = huấn luyện trọn một nửa, kiểm trọn nửa kia, trong cùng serovar.
- **Luật** = danh mục sửa 08/12, không huấn luyện.
- **Mô hình** = hồi quy logistic L2 C bằng 1, `random_state=0`, và L1 C bằng 1 làm nhánh phụ.
- **Ngưỡng thần**, **khớp ngân sách**, **cắt ở phân vị** định nghĩa đúng như đợt Y, AB và AF.
- **Gộp** = cộng ô trên mọi (serovar, thuốc) rồi chia.
- Mốc 2016 cố định chạy thêm làm nhánh phụ, có ghi rõ là bị serovar trộn vào, chỉ để so với đợt P.

## Dự đoán, viết trước khi chạy

**AG1.** Dấu hiệu của đợt Y thay thế được: trong hơn một nửa số ô, tỉ lệ ô mô hình gọi kháng trên
tập kiểm gần tỉ lệ kháng của **thời kỳ huấn luyện** hơn là gần tỉ lệ kháng của **thời kỳ kiểm**.
Tin chừng 70 phần trăm. *Đây là dự đoán chính: cơ chế, không phải con số.*

**AG2.** Gộp lại, nhánh vượt thời kỳ bỏ sót nhiều hơn nhánh ngẫu nhiên ở ngưỡng 0,5, và ngưỡng
thần xóa được từ một nửa khoảng cách ấy. Tin chừng 65 phần trăm.

**AG3.** Khoảng cách gộp ở ngưỡng 0,5 dưới 0,05, tức mô hình 30 cột họ gene chịu mức phạt nhỏ, y
như nội bộ (nội bộ: dưới 0,024 cho mô hình họ gene, 0,116 cho mô hình 4.073 cột).
Tin chừng 70 phần trăm.

**AG4.** Luật tra gene bỏ sót ít hơn mô hình khớp ngân sách, gộp, ở cả hai chiều.
Tin chừng 85 phần trăm.

**AG5.** Serovar nào có khoảng cách lớn nhất thì cũng là serovar có tỉ lệ kháng chênh nhiều nhất
giữa hai nửa. Tin chừng 55 phần trăm. *Nối thẳng với chỗ tôi đã chấm sai ở P5: mức nền là đại
lượng phải đo bằng ô, không phải bằng số thuốc.*

## Cái gì làm tôi sai

- Nếu AG1 trượt thì cơ chế "mang theo tỉ lệ được huấn luyện" là chuyện riêng của cohort nội bộ,
  và deck 60 phải nói hẹp lại thành "trên cohort Typhimurium của chúng ta".
- Nếu AG3 trượt, tức mô hình họ gene ngoài cohort chịu mức phạt lớn, thì chuyện này không phải
  do số cột, và lời giải thích về chỗ cắt phải đo lại từ đầu trên cohort ngoài.
- Nếu AG4 trượt thì có một chỗ mô hình thắng luật ngoài cohort; phải kiểm lại từng serovar và
  từng thuốc trước khi viết, vì đó là khẳng định nặng nhất.
- Số bộ gen mỗi serovar chỉ vài trăm, nên mọi khoảng sẽ rộng. Nếu khoảng chứa số không thì phải
  viết là "không đo được", không phải "bằng không".
