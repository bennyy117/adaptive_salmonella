# Ghi chú kỹ thuật, viết 10:38 ngày 14/12/2026

Hàm ngưỡng dùng chung cho mọi đợt conformal (HI, HJ, HK, HL, HN, HO, HQ, HR, HS) là

    np.quantile(s, ceil((n+1)*(1-alpha))/n, method="higher")

Phát hiện khi dựng đối chứng cho đợt sau: hàm này lấy bậc thống kê thứ tự **cao hơn đúng một bậc** so
với công thức chuẩn của conformal, vốn lấy bậc thứ `ceil((n+1)*(1-alpha))` đếm từ 1. Lý do là
`np.quantile` nội suy theo `(n-1)*q` chứ không theo `n*q`.

Hệ quả là lớp hiệu chuẩn **bảo thủ hơn** mức danh nghĩa, và bảo thủ nhiều hơn khi tập hiệu chuẩn nhỏ:

| cỡ tập hiệu chuẩn | mức danh nghĩa thực tế |
|---|---|
| 46 | 0,9362 |
| 240 | 0,9046 |
| 394 | 0,9030 |
| 961 | 0,9012 |
| 1578 | 0,9008 |

Đo trên dữ liệu thật của đợt HR: nhánh **hẹp** hiệu chuẩn trên 46 tới 394 điểm (trung vị 240), nhánh
**rộng** trên 180 tới 1.578 điểm (trung vị 961). Nên nhánh hẹp **bảo thủ hơn** nhánh rộng, 0,9046 so
với 0,9012 tại trung vị.

**Điều này không lật kết quả nào, và nó làm mọi kết quả âm MẠNH HƠN chứ không yếu đi.** Nhánh hẹp
được ưu ái bởi chính cái lỗi này mà vẫn phủ kém hơn nhánh rộng, nên khoảng cách thật giữa hai nhánh
lớn hơn con số đã báo. Tương tự, đợt HJ hiệu chuẩn trên **một** dòng nên tập nhỏ hơn và bảo thủ hơn,
mà vẫn tệ hơn đối chứng trộn.

**Chưa sửa, và đây là lý do.** Sửa sẽ đổi ngưỡng của chín đợt và làm hỏng chừng một trăm phép kiểm
trong `verify.py`, để đổi lấy một hiệu ứng 0,3 điểm phần trăm ở cỡ tập thực tế. Thay vào đó: mọi so
sánh **trong cùng một lượt chạy** đều dùng chung một hàm ngưỡng nên không bị nhiễu, và đợt tiếp theo
sẽ chạy **cả hai** công thức trên cùng một nhánh để đo thẳng chênh lệch. Bản thảo phải ghi rõ bậc
thống kê thứ tự đã dùng.

---

> # GIỚI HẠN CHUNG CỦA CẢ VÒNG CUNG, tìm ra 05:55 ngày 14/12/2026
>
> Mọi phép chấm độ phủ của các đợt HI, HJ, HK, HL, HM đều chỉ tính trên quan sát **đo chính xác**, vì ở
> đó mới biết chắc mức thật. Nhưng bộ gen **kháng** thì MIC hay bị **kiểm duyệt trên**, nên phép chấm ấy
> loại mất đúng nhóm quan trọng nhất về lâm sàng.
>
> Đo được: trong mười thuốc có ngưỡng CLSI, có **2.026** ca kháng, mà chỉ **416** ca đo chính xác, tức
> **79,5% ca kháng biến mất** khỏi mọi con số độ phủ của vòng cung này. Ampicillin 463 ca kháng chỉ còn
> **2**; chloramphenicol 66 còn 2; tetracycline 775 còn 85; sulfisoxazole 0 trên 0.
>
> **Điều này không làm sai các phép so giữa các nhánh**, vì mọi nhánh đều chấm trên cùng tập ấy. Nhưng nó
> thu hẹp tầm của kết luận rất nhiều: các con số độ phủ nói về bộ gen **phần lớn là nhạy**, và chưa nói
> được gì về bộ gen kháng. Phải viết câu này vào bất kỳ chỗ nào trích kết quả của vòng cung.

# Đợt HJ: hiệu chuẩn trên một dòng giữ lại, và nó làm mọi thứ tệ đi

Tiền đăng ký `PREREGISTRATION_HJ.md` (04:47 ngày 14/12/2026, bổ sung đối chứng 04:48, giờ thật đã chạy
`date`). Chấm xong 05:02 cùng ngày. **Sáu dự đoán: một đạt, năm trượt.**

## Câu một dòng

Hiệu chuẩn trên **một** serovar bị giữ lại cho ngưỡng **tản hơn 1,73 lần** so với hiệu chuẩn trên tập
trộn cùng kích thước, và vì thế độ phủ **tệ hơn**, 4 trên 10 thuốc đúng danh nghĩa so với 8 trên 10.

## 1. Ý tưởng, và vì sao nó hợp lý trước khi chạy

Conformal chuẩn hiệu chuẩn trên một lát cắt ngẫu nhiên của tập huấn luyện. Lát ấy chứa đúng những dòng
đã có trong tập huấn luyện, nên điểm lệch của nó chỉ mang biến thiên **trong dòng**; gặp một dòng mới thì
ngưỡng ấy lạc quan. Đợt HI đo được chuyện đó: độ phủ tụt ở 9 trên 10 thuốc khi chia theo dòng.

Nên đổi một chỗ: khớp trên sáu serovar, **hiệu chuẩn trên serovar thứ bảy**, chấm trên serovar thứ tám.
Điểm lệch khi ấy đã mang sẵn biến thiên **giữa các dòng**.

**Đối chứng cùng cỡ** (chốt trước khi chạy): tập hiệu chuẩn cùng kích thước nhưng rút ngẫu nhiên từ mọi
serovar không được chấm. Trung vị 149 quan sát hiệu chuẩn và khoảng 1.200 quan sát huấn luyện ở **cả
hai** nhánh, 444 ô mỗi nhánh. Nên hiệu giữa hai nhánh chỉ do **cách hiệu chuẩn**.

## 2. Kết quả

| thuốc | độ phủ, hiệu chuẩn theo dòng | độ phủ, trộn | hiệu | bề rộng theo dòng | bề rộng trộn |
|---|---:|---:|---:|---:|---:|
| azithromycin | 0,899 | 0,877 | **+0,022** | 2,16 | 1,91 |
| nalidixic acid | 0,845 | 0,827 | +0,018 | 1,72 | 1,70 |
| ceftiofur | 0,868 | 0,857 | +0,011 | 1,58 | 1,59 |
| chloramphenicol | 0,885 | 0,887 | âm 0,002 | 1,64 | 1,59 |
| streptomycin | 0,877 | 0,898 | âm 0,022 | 4,45 | 4,25 |
| cefoxitin | 0,865 | 0,891 | âm 0,026 | 2,13 | 2,09 |
| amoxicillin/clavulanic acid | 0,874 | 0,907 | âm 0,033 | 5,22 | 5,34 |
| gentamicin | 0,841 | 0,890 | âm 0,050 | 2,45 | 2,42 |
| sulfisoxazole | 0,851 | 0,910 | âm 0,059 | 1,84 | 2,15 |
| ciprofloxacin | **0,790** | 0,875 | **âm 0,085** | **3,64** | 2,04 |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HJ1** | hiệu chuẩn theo dòng nâng độ phủ, từ 8 trên 10 | 75 | **TRƯỢT** | **3 trên 10**, trung bình âm 0,022 |
| **HJ2** | nalidixic acid lên từ 0,87 | 60 | **TRƯỢT** | 0,845 |
| **HJ3** | từ 7 trên 10 thuốc đúng danh nghĩa | 55 | **TRƯỢT** | **4 trên 10**, nhánh trộn được 8 |
| **HJ4** | bề rộng tăng, từ 8 trên 10 | 80 | **TRƯỢT** | 7 trên 10 |
| **HJ5** | nâng độ phủ nhiều thì phình bề rộng nhiều, hạng từ 0,5 | 55 | **TRƯỢT** | cộng 0,115 |
| **HJ6** | fold Kentucky của nalidixic vẫn dưới 0,87 | 50 | **ĐẠT** | 0,668 |

Sáu phép thử thật, tin đặt trước dự báo 2,25 lần trượt, **trượt 5**. Đây là đợt em **tự tin quá mức**
rõ nhất trong nhiều đêm, và phải ghi lại như thế.

## 4. Vì sao nó tệ hơn

Đây là **đo trực tiếp**, không phải tương quan uốn cho vừa số, và nó đúng ở **10 trên 10** thuốc:

Độ tản của ngưỡng `q` giữa các ô, nhánh theo dòng chia cho nhánh trộn: ciprofloxacin **5,39** lần,
gentamicin 3,60, azithromycin 2,37, nalidixic 2,27, cefoxitin 2,02, và trung vị **1,73**.

Hiệu chuẩn trên **một** dòng không cho ta "biến thiên giữa các dòng"; nó cho ta **đặc thù của đúng dòng
ấy**. Dòng dùng để hiệu chuẩn có thể dễ hơn hoặc khó hơn dòng đem chấm, và sai số ấy đi thẳng vào ngưỡng.
Tập trộn cùng kích thước thì trung bình hoá qua nhiều dòng, nên ngưỡng ổn định hơn.

Ciprofloxacin là ca rõ nhất: ngưỡng tản gấp 5,4 lần, bề rộng phình từ 2,04 lên 3,64 mà độ phủ vẫn **tụt**
xuống 0,790. Vừa rộng hơn vừa sai hơn.

## 5. HJ6 đạt, và nó vẫn đứng

Fold Kentucky của nalidixic acid vẫn 0,668, dưới 0,87. Em đoán trước rằng không phép hiệu chuẩn nào thấy
trước được một lệch nền, và điều đó đúng. Có nhích lên từ 0,465 của đợt HI, nhưng vẫn hỏng.

## 6. Không được viết

- Không được đề xuất hiệu chuẩn theo một dòng giữ lại: nó **tệ hơn** cách trộn, 4 trên 10 so với 8
  trên 10. Theo quy tắc đọc đã chốt, HJ1 trượt nghĩa là chỗ vỡ **không nằm ở cách hiệu chuẩn**.
- Không được nói đợt này chữa được gì. Nó loại trừ một cách chữa.
- Mục 4 là **hậu nghiệm**, nhưng là một phép **đo** đúng ở 10 trên 10 thuốc với cỡ mẫu khớp, không phải
  một tương quan trên mười điểm. Khi trích phải nói rõ sự khác biệt ấy.
- Vẫn **chưa biết vì sao** độ phủ vỡ ở nalidixic acid và Kentucky.
