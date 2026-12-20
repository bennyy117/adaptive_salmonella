# Đính chính một cặp số, viết 11:33 ngày 14/12/2026

Bản dưới viết "Kentucky ở nalidixic acid từ **0,465 lên 0,918**". Cặp ấy **trộn hai đợt**.

- **0,465** là của đợt **HI**, fold 3 trong `results/mic_phu_hop_20270128/hi_theo_fold.csv`, tức chia
  theo serovar với lớp hiệu chuẩn của **riêng HI**.
- **0,918** là của đợt **HK**, nhánh gộp chéo dòng.

Trong chính đợt HK, nhánh nền (chia ngẫu nhiên cùng cỡ) cho Kentucky ở nalidixic acid là **0,4816**,
không phải 0,465. Nên cặp số đúng để so **trong cùng một đợt** là **0,482 lên 0,918**.

Chênh lệch nhỏ (0,017) và **không đổi kết luận nào**: cả hai cách đọc đều cho thấy gộp chéo dòng gần
như gấp đôi độ phủ ở ô tệ nhất. Nhưng đặt hai con số của hai đợt cạnh nhau là sai, và bản thảo đã
sửa về 0,482.

Con số toàn thuốc thì không bị ảnh hưởng: nalidixic acid 0,801 lên 0,915, đúng như bản dưới ghi.

Lỗi này còn nằm trong hai bộ slide, và cả hai đã dựng lại: deck 118 có một hàng gắn nhãn "HI" mà
thật ra là **nhánh đối chứng của chính đợt HK** (cả "6 trên 10" lẫn 0,801 đều là của HK), chỉ riêng
con 0,465 là mượn của HI; đã đổi nhãn thành "nền" và số thành 0,482. Deck 119 đã đổi "0,465 lên
0,918" thành "0,482 lên 0,918".

---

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

## Bổ sung 11:02 ngày 14/12/2026: hệ quả cho nhóm nhỏ

Chênh lệch một bậc nói trên có một hệ quả thực dụng lớn hơn con số 0,3 điểm phần trăm, và nó chỉ lộ
ra khi hiệu chuẩn theo **nhóm**.

Ngưỡng chỉ không vô dụng khi phân vị yêu cầu xuống dưới 1. Với công thức của dự án, điều đó cần nhóm
có **từ 19 điểm**; với công thức chuẩn, chỉ cần **9**. Dưới mức ấy, ngưỡng bằng đúng điểm lệch lớn
nhất, tức mức ấy luôn vào tập và nhóm thành vô dụng.

| cỡ nhóm | công thức dự án | công thức chuẩn |
|---|---|---|
| 8 | vô dụng | vô dụng |
| 9 tới 18 | **vô dụng** | dùng được |
| từ 19 | dùng được | dùng được |

Nên với Mondrian hay bất cứ cách hiệu chuẩn theo nhóm nào, công thức của dự án **gấp đôi** cỡ nhóm
tối thiểu. Đợt HU đặt ngưỡng lui về 19 vì lý do này và đếm số lần phải lui. Đợt HT chạy cả hai công
thức trên cùng một nhánh để đo thẳng chênh lệch.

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

# Đợt HK: gộp điểm lệch từ nhiều dòng, và nó chữa được chỗ vỡ

Tiền đăng ký `PREREGISTRATION_HK.md` (05:04 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 05:22
cùng ngày. **Sáu dự đoán: năm đạt, một trượt**, và câu trượt trượt theo chiều tốt.

## Câu một dòng

Gộp điểm lệch từ bảy dòng giữ lại, thay vì hiệu chuẩn trên một lát cắt ngẫu nhiên, nâng độ phủ ở **8
trên 10** thuốc, đưa số thuốc đúng danh nghĩa từ **6 lên 8 trên 10**, và chữa hẳn chỗ vỡ ở Kentucky, từ
**0,465 lên 0,918**. Giá phải trả là tập rộng thêm **0,28** mức.

## 1. Đường đi của ba đợt

| đợt | cách hiệu chuẩn | thuốc đúng danh nghĩa | nalidixic acid | Kentucky, nalidixic |
|---|---|---:|---:|---:|
| HI | lát cắt ngẫu nhiên, chuẩn | 6 trên 10 | 0,801 | **0,465** |
| HJ | **một** dòng giữ lại | 4 trên 10 | 0,845 | 0,668 |
| **HK** | **gộp bảy** dòng giữ lại | **8 trên 10** | **0,915** | **0,918** |

Đợt HJ thử ý tưởng đúng theo cách sai: một dòng không cho ta biến thiên giữa các dòng, nó cho ta đặc thù
của đúng dòng ấy, nên ngưỡng tản hơn 1,73 lần và độ phủ tệ đi. Đợt này giữ ý tưởng, bỏ chỗ hỏng.

## 2. Cách làm

Với serovar đem chấm là S, bảy serovar còn lại là T. Với mỗi `t` trong T: khớp trên `T trừ t`, chấm điểm
lệch trên `t`. **Gộp cả bảy bộ điểm lệch** rồi mới lấy phân vị. Mô hình đem dự đoán khớp trên toàn bộ T.

Đây là cấu trúc conformal chéo đã có trong y văn; chỗ mới là chia theo **dòng vi khuẩn** thay vì chia
ngẫu nhiên, và điểm lệch **chịu được kiểm duyệt** trên lưới pha loãng.

## 3. Kết quả

| thuốc | A ngẫu nhiên | **B chéo theo dòng** | C một dòng | B trừ A | bề rộng A | bề rộng B |
|---|---:|---:|---:|---:|---:|---:|
| nalidixic acid | 0,801 | **0,915** | 0,845 | **+0,114** | 1,64 | 1,89 |
| chloramphenicol | 0,826 | **0,928** | 0,885 | +0,102 | 1,43 | 1,74 |
| azithromycin | 0,852 | **0,929** | 0,899 | +0,077 | 1,79 | 2,34 |
| streptomycin | 0,889 | 0,915 | 0,877 | +0,026 | 4,27 | 4,95 |
| gentamicin | 0,882 | 0,907 | 0,841 | +0,025 | 2,38 | 2,53 |
| cefoxitin | 0,888 | 0,908 | 0,865 | +0,020 | 2,01 | 2,17 |
| amoxicillin/clavulanic acid | 0,939 | 0,955 | 0,874 | +0,016 | 5,36 | 5,00 |
| sulfisoxazole | 0,914 | 0,924 | 0,851 | +0,010 | 2,34 | 2,01 |
| ciprofloxacin | 0,902 | 0,896 | 0,790 | âm 0,006 | 2,20 | 3,52 |
| ceftiofur | 0,904 | 0,868 | 0,868 | âm 0,036 | 1,68 | 1,75 |

## 4. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HK1** | B hơn C về độ phủ, từ 8 trên 10 | 70 | **ĐẠT** | 9 trên 10, cộng 0,055 |
| **HK2** | B đạt từ 7 trên 10 thuốc đúng danh nghĩa | 60 | **ĐẠT** | **8 trên 10** (A 6, C 4) |
| **HK3** | B hơn A về độ phủ, từ 6 trên 10 | 50 | **ĐẠT** | 8 trên 10, cộng 0,035 |
| **HK4** | ngưỡng của B lớn hơn của A, từ 8 trên 10 | 70 | **ĐẠT** | 8 trên 10 |
| **HK5** | bề rộng của B lớn hơn của A, từ 8 trên 10 | 70 | **ĐẠT** | 8 trên 10, cộng 0,280 |
| **HK6** | Kentucky của nalidixic vẫn dưới 0,87 | 65 | **TRƯỢT** | **0,918**, tức đã chữa được |

Sáu phép thử thật, tin đặt trước dự báo 2,15 lần trượt, trượt 1. Đợt trước em tự tin quá mức (dự báo
2,25, trượt 5); đợt này ngược lại, hơi dè dặt.

## 5. Một lỗi cài đặt, và quy tắc đọc đã bắt được nó

Lần chạy đầu cho HK3 đạt **10 trên 10** trong khi bề rộng **giảm** 0,077. Quy tắc đọc chốt trước có câu:
"Nếu HK4 hoặc HK5 trượt trong khi HK3 đạt thì phải nghi ngờ cài đặt: độ phủ không thể lên mà ngưỡng và
bề rộng đều không đổi." Em đi kiểm và tìm ra lỗi của chính mình.

Nhánh A ban đầu hiệu chuẩn trên **906 trong khoảng 1.200** quan sát, nên chỉ còn khoảng 300 bộ gen để
huấn luyện, trong khi nhánh B huấn luyện trên cả 1.200. Khi ấy HK3 đang đo **cỡ tập huấn luyện** chứ
không đo cách hiệu chuẩn. Sửa nhánh A về tỉ lệ chuẩn 75/25 rồi chạy lại thì bức tranh thành nhất quán:
độ phủ lên, ngưỡng lên, bề rộng lên, đúng cái đánh đổi phải có.

Tệp của lần chạy sai giữ lại ở `hk_theo_o_LOI_NHANH_A.csv` làm bằng chứng.

## 6. Được phép viết

- Conformal chéo **theo dòng** hơn conformal chuẩn dưới dịch chuyển dòng: 8 trên 10 thuốc, và số thuốc
  đúng danh nghĩa từ 6 lên 8.
- Nó chữa được chỗ vỡ nặng nhất mà đợt HI tìm ra: Kentucky ở nalidixic acid từ 0,465 lên 0,918.
- Giá phải trả rõ ràng và phải nói: tập rộng thêm trung bình **0,28** mức, ciprofloxacin rộng thêm 1,32.
- Hai thuốc **không** được cải thiện là ciprofloxacin (âm 0,006) và ceftiofur (âm 0,036).

## 7. Không được viết

- Không được nói nó chữa hết: hai thuốc tệ đi, và ceftiofur 0,868 vẫn dưới danh nghĩa.
- Không được bỏ qua phần bề rộng. Không có bữa trưa miễn phí ở đây, và lần đầu tưởng có thì đó là lỗi.
- Conformal chéo là kỹ thuật chuẩn, không mới. Phần mới là chia theo **dòng** và điểm lệch chịu được
  **kiểm duyệt**.
- Vẫn **chưa biết vì sao** độ phủ vỡ ở nalidixic acid và Kentucky; đợt này **chữa** mà không **giải
  thích**.
