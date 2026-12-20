# Mười sáu bộ gen ấy phần lớn là **một dòng**, và điều đó làm câu chuyện "lô" của bài phải viết lại

**MÔ TẢ HẬU NGHIỆM, KHÔNG PHẢI PHÉP THỬ.** Chấm: `part_ha_hau_nghiem_console.txt`. Không tải gì; mọi thứ đã trên đĩa.

## Khai trước: vì sao đây không phải phép thử

Console của đợt **AH2 (đêm thứ tám)**, `results/gr1_catalog_20261208/part_ah2_console.txt`, **đã in** nhãn cụm `k150` và `k300` của từng bộ
gen trong S20. Em đọc bảng ấy hôm nay, **trước khi** viết mã của tệp này, và nhìn là thấy ngay phần lớn chúng mang cùng một nhãn. Nên mọi dự
đoán kiểu "chúng có cùng dòng không" đều đã nửa mù, và em **không đặt dự đoán nào**.

Cái chưa ai tính — và là cái tệp này tính — là **mẫu số**: cụm ấy to bao nhiêu trong cohort, và 11 trên 16 có hơn cơ hội không.

## Kết quả thứ nhất: chúng dồn vào một dòng, hơn cơ hội rõ rệt

| Mức | Cụm lớn nhất trong Z16 | Cụm ấy chiếm bao nhiêu nền | p hoán vị (200.000 lần) |
|---|---|---|---|
| `k150` | **11 trên 16** (cụm 90) | 35,2 phần trăm cả cohort | 0,0066 |
| `k150` | 11 trên 16 | 40,5 phần trăm bộ gen 2015 và 2016 | 0,0194 |
| `k150` | 11 trên 16 | **19,2 phần trăm** bộ gen 2015 và 2016 **có nhãn kháng** | **0,00099** |
| `k300` | **9 trên 16** (cụm 174) | 12,5 phần trăm bộ gen 2015 và 2016 có nhãn kháng | **0,0053** |

Nền đúng nhất là hàng thứ ba: so với chính những bộ gen cùng thời kỳ và cùng mang nhãn kháng. Ở nền ấy, cụm 90 chỉ chiếm 19,2 phần trăm, mà
11 trên 16 bộ gen bỏ sót nằm trong đó.

## Kết quả thứ hai, và đây mới là chỗ bài phải sửa

Nếu cụm 90 mang **một cơ chế chưa biết**, tỉ lệ "có nhãn kháng mà không mang gene nào" của nó phải cao ở **cả hai** thời kỳ. Nếu chỉ là chuyện
**lô**, tỉ lệ ấy phải cao riêng ở 2015 và 2016.

| | 2015 và 2016 | 2017 tới 2022 |
|---|---|---|
| **Trong cụm 90** | **10 trên 23 (43,5 phần trăm)** | 1 trên 10 (10,0 phần trăm) |
| Ngoài cụm 90 | 5 trên 97 (5,2 phần trăm) | 0 trên 118 (0 phần trăm) |

Hai phép Fisher một phía:

- **Hiệu ứng dòng**, chỉ trong 2015 và 2016: 10 trên 23 so với 5 trên 97. **p = 0,000017.**
- **Hiệu ứng thời kỳ**, chỉ trong cụm 90: 10 trên 23 so với 1 trên 10. **p = 0,066** — *không* đạt ngưỡng.

Nói thẳng: **cấu trúc mạnh và chắc chắn ở đây là DÒNG, không phải THỜI KỲ.** Khi đã đứng trong cùng một dòng, chênh lệch giữa hai thời kỳ
không còn đạt ý nghĩa trên số liệu hiện có (thời kỳ muộn chỉ có 10 bộ gen trong cụm, nên phép thử yếu, nhưng em không được dùng cái yếu ấy để
nói ngược lại).

## Điều này làm gì với bài

Bài đang kể câu chuyện **lô hồi cứu 2015 tới 2016** làm trục chính của phần cohort nội bộ. Kết quả này buộc thêm một câu: các bộ gen ấy cũng
**dồn vào một dòng**, chặt hơn và chắc hơn là dồn vào một thời kỳ.

Ba điều phải viết, không được bỏ:

1. **Đây là cách đọc đối thủ mà bài chưa hề nêu**: một **nhánh** mang cơ chế chưa được mô tả sẽ sinh ra đúng hình ảnh này. Đêm 58 (CARD) và
   đêm 60 (protein) thu hẹp cách đọc "cơ chế chưa biết" nhưng không đóng nó, và cả hai đều không nhìn theo dòng.
2. **Nhưng cụm 90 là dòng tương đối NHẠY**: nó chiếm 35,2 phần trăm cả cohort mà chỉ 19,2 phần trăm số bộ gen có nhãn kháng cùng thời kỳ. Một
   nhánh mang cơ chế kháng ẩn thì phải **giàu** nhãn kháng, không phải nghèo. Đó là lý lẽ ngược lại cách đọc thứ nhất, và nó hợp với khẳng
   định C15 của bài (bộ gen bỏ sót nằm giữa chủng nhạy).
3. **Và vì thế C15 với kết quả đêm nay KHÔNG phải hai bằng chứng độc lập.** "Hàng xóm gần nhất hầu như không mang gene kháng" và "chúng cùng
   một cụm dòng" rất có thể là **một sự thật nhìn hai lần**. Bài đang trình bày C15 như một đường bằng chứng riêng; phải thôi.

## Giới hạn

Cụm `k150` và `k300` là cụm dòng dựng từ dữ liệu nhiễm sắc thể của chính dự án (`results/gr1_gcn/lineage_20261116/folds.csv`), không phải
cụm SNP chuẩn của NCBI. Mọi con số trên là hậu nghiệm. Thời kỳ muộn trong cụm 90 chỉ có 10 bộ gen có nhãn kháng, nên phép so thời kỳ trong
dòng yếu; không được đọc p = 0,066 thành "không có hiệu ứng thời kỳ".

## Đối chiếu ở cohort ngoài: ngược hẳn, và đó là tin tốt cho bài

Cohort nội bộ chỉ một serovar nên "một dòng" dễ thấy. Cohort ngoài có tám serovar, nên câu hỏi đúng phải là: **trong chính serovar của nó**,
bộ gen ấy có nằm ở dòng mà kháng thuốc hay nằm không.

13 bộ gen ngoài kháng mà không mang gene nào, 12 bộ có ST. Chúng trải trên **sáu serovar và bảy ST** — **không** phải một dòng.

| Bộ gen | Serovar | ST | Bộ gen cùng ST và có nhãn kháng | Trên tổng kháng cùng serovar |
|---|---|---|---|---|
| 590.12900 | Saintpaul | 1973 | 1 | 282 |
| 590.13676 | Saintpaul | 65 | 1 | 282 |
| 590.12643 | Heidelberg | 869 | 1 | 210 |
| 108619.181 | Newport | 118 | 5 | 72 |
| 108619.182 | Newport | 118 | 5 | 72 |
| 590.15276, .16068, .14838, 149539.886 | Enteritidis | 11 | 44 | 54 |
| 590.15818, 58712.80 | Anatum | 64 | 137 | 149 |
| 590.12350 | Infantis | 32 | 83 | 86 |

Hình ảnh **lưỡng cực**: **5 trên 12** nằm ở ST chiếm **dưới 10 phần trăm** số bộ gen kháng cùng serovar (ba ca ở ST chỉ có **một** bộ gen
kháng trong 210 tới 282), còn 7 bộ còn lại nằm đúng ST kháng phổ biến nhất của serovar mình nên không nói lên gì. Phép hoán vị rút bộ gen
kháng cùng serovar cho trung vị tỉ lệ thấp bằng hoặc hơn với **p 0,011**.

**Vì sao điều này quan trọng sau đêm 64.** Cách đọc "một nhánh mang cơ chế ẩn" đòi các bộ gen bỏ sót phải nằm ở **một dòng nhất định**. Ở
cohort ngoài thì không: chúng rải sáu serovar, và gần một nửa nằm ở ST **hiếm** trong nhóm kháng của chính serovar ấy — tức ngược hẳn dấu hiệu
của một nhánh kháng. Đó hợp với cách đọc của bài: bộ gen ấy không thuộc quần thể kháng của serovar nó mang nhãn.

Nên hai cohort nói hai điều khác nhau, và bài phải nói cả hai: nội bộ **dồn một dòng** (mở ra cách đọc nhánh), ngoài **không dồn** và còn
nghiêng về dòng hiếm (khép cách đọc ấy lại một phần). Sự khác nhau ấy chính nó cũng hợp với chuyện cohort nội bộ là **một** chương trình, một
serovar, một lô — nơi một sự cố xử lý sẽ lấy chủng từ đúng cái dòng phổ biến nhất quanh đó.

## Đính chính nhỏ, ghi 16:50 ngày 13/12/2026 (giờ thật)

Deck 110 gửi lúc chừng 00:25 ghi "1294 phép kiểm". Con số ấy **đúng vào lúc gửi**. Sau đó cùng ngày em thêm khối đối chiếu cohort ngoài
(1.299) rồi khối của đêm 60 (1.315), nên con số hiện tại là **1.315**.

Em **không sửa** slide đã gửi. Dãy số đầy đủ của khoảng này: 1.242 (sau đêm 61) → 1.258 → 1.263 → 1.277 (sau GY) → 1.290 → 1.294 (lúc gửi
deck 110) → 1.299 (thêm đối chiếu ngoài) → 1.315 (thêm đêm 60). Phép soát số của chính em bắt chỗ lệch này, đúng việc nó phải làm.
