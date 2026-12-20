# Đợt HC và HD: dự đoán MIC khi phần lớn số đo bị kiểm duyệt

> # ĐÍNH CHÍNH SAU PHÉP SOÁT ĐỘC LẬP, viết 14/12/2026. Đọc trước mọi mục bên dưới.
>
> Một agent độc lập soát bản thảo và trả về **mười bảy vấn đề**; em kiểm chín vấn đề nặng nhất và **chín
> trên chín đều đúng**. Bản đầy đủ ở `SOAT_DOC_LAP_VI.md`. Bốn chỗ phải sửa ngay trong tệp này:
>
> 1. **Con số âm 15,38 ở mục 5 và mục 9.3 là của hằng số B0, KHÔNG phải của hồi quy M1.** Nó sinh từ
>    `fit_const`, tức phép khớp hằng số. Số đúng của M1 ở ceftriaxone: trung bình **âm 5,14**, tức 3,14
>    bậc dưới sàn, và **91,2 phần trăm** dự đoán của nó nằm dưới sàn panel. Đó mới là lý do EA chặt của
>    M1 bằng 0,056. Hiệu ứng vẫn có thật nhưng nhẹ hơn hẳn điều em đã viết.
> 2. **Mục 10, câu "đúng 0,000 khi không có kiểm duyệt" sai.** Trong 15 cặp kiểm duyệt dưới 0,3 chỉ có 5
>    cặp đúng bằng 0, lớn nhất 0,2520; hai cặp kiểm duyệt bằng 0 vẫn chênh 0,0983 và âm 0,0044. Đó là
>    **trung vị**. Câu "đúng bằng không" ở mục 9.1 thì đúng thật, nhưng là một phép so khác.
> 3. **Đã đăng ký 14 dự đoán, không phải 13, và HC6 chưa chấm.** HC6 không chấm được từ tệp đã lưu vì
>    `hc_fold.csv` không có EA theo fold. Biên độ qua tám lần bỏ serovar mà cả hai tiền đăng ký bắt phải
>    báo thì **chưa báo**.
> 4. **HC7 phải chấm là TRƯỢT.** Với B0 đúng định nghĩa đã đăng ký, B3 thắng B0 ở 14 trên 14 thuốc. Nó
>    chỉ đạt khi thay bằng B0m, là nhánh hậu nghiệm. **Chấm lại: 14 dự đoán, 8 đạt, 5 trượt, 1 chưa
>    chấm được.** Bảng ở mục 9.4 phải đọc kèm chỗ này.
>
> Mười ba vấn đề còn lại nằm ở bản thảo tiếng Anh và ở `SOAT_DOC_LAP_VI.md`; theo lệ, em không sửa chữ
> trong các mục dưới mà để nguyên cùng khối đính chính này.

Tiền đăng ký `PREREGISTRATION_HC.md` (01:45 ngày 14/12/2026 giờ thật) và `PREREGISTRATION_HD.md`
(01:36 cùng ngày, có khối tự đính chính về giờ). Dữ liệu: cohort ngoài, 14 thuốc, 998 tới 1.677 bộ gen
mỗi thuốc, chỉ dòng `evidence = Laboratory Method`.

> Phần kết quả HD và phần chấm điểm nằm ở cuối tệp. Phần dưới đây là những gì đã chốt được.

## Câu một dòng

Trên dữ liệu MIC thật, thước đo mà ngành dùng để chứng nhận mô hình (essential agreement) và phép khớp
đúng về mặt xác suất **kéo về hai hướng ngược nhau**, và cả hai đều có chỗ hỏng riêng: EA thưởng cho
việc tái tạo lại **quy ước ghi chép** chứ không phải ước lượng MIC, còn Gauss có kiểm duyệt thì **mất
định danh** khi phân bố thật có hai đỉnh, điều gần như luôn đúng với MIC.

## 1. Dữ liệu: kiểm duyệt là chuyện thường, không phải ngoại lệ

Trên 22.746 dòng đo thật, tỉ lệ bị kiểm duyệt chạy từ **0,3 phần trăm** (azithromycin) tới **95,8 phần
trăm** (trimethoprim/sulfamethoxazole). Bốn thuốc chính của bài báo gốc đều nặng: tetracycline 94,6 phần
trăm (52,2 trái cộng 41,9 phải), ampicillin 87,3, ceftriaxone 90,2, ciprofloxacin 80,3. Mỗi thuốc chỉ có
**5 tới 9** giá trị khác nhau.

Nghĩa là với phần lớn thuốc, con số MIC trong bảng **không phải một số đo**, nó là một **khoảng**.

> **Hai mẫu số, phải gọi đúng tên.** Bảng điều tra trên tính trên **toàn bộ** dòng đo thật; các bảng
> mô hình ở mục 9 tính trên **tập con** bộ gen có đủ cả chú giải gene lẫn serovar. Tỉ lệ kiểm duyệt giữa
> hai cách chênh nhau nhiều nhất **0,0038** ở mọi thuốc, nên không đổi kết luận nào, nhưng con số trích
> ra phải nói rõ lấy từ bảng nào.

## 2. Hai thước đo xếp hạng ngược nhau, trên dữ liệu thật

Bốn thuốc kiểm duyệt nặng nhất, nhánh ngây thơ B2 (coi `nhỏ hơn hoặc bằng 1` là số 1) so với nhánh khớp
có kiểm duyệt M1:

| thuốc | kiểm duyệt | EA chặt B2 | EA chặt M1 | trúng khoảng B2 | trúng khoảng M1 |
|---|---:|---:|---:|---:|---:|
| trimethoprim/sulfamethoxazole | 0,958 | 0,981 | **0,038** | 0,567 | 0,943 |
| tetracycline | 0,946 | 0,984 | **0,383** | 0,496 | 0,927 |
| ceftriaxone | 0,902 | 0,978 | **0,056** | 0,491 | 0,930 |
| ampicillin | 0,873 | 0,933 | **0,460** | 0,335 | 0,840 |
| azithromycin | 0,003 | 0,983 | 0,955 | 0,443 | 0,702 |

Và M1 hơn B2 ở log hợp lý có kiểm duyệt trên **14 trên 14** thuốc (HC1 đạt).

## 3. Chỉ riêng quy ước tính toán đã đổi con số tới 0,90

Cùng một bộ dự đoán của M1 ở ceftriaxone: **EA chặt 0,056**, **EA khoan dung 0,955**. Khác biệt duy nhất
là cách xử lý giá trị bị kiểm duyệt, thứ mà ISO 20776-2 và gói `MIC` của R có quy tắc còn các bài học máy
thì thường không ghi.

Rõ hơn nữa, chỉ với **một tham số tự do**: hằng số chọn theo hợp lý cho ceftriaxone EA **0,000**, hằng số
chọn bằng giá trị hay gặp cho **0,905**. Cùng dữ liệu, cùng "mô hình", hai mục tiêu ước lượng.

## 4. Đối chứng sinh: EA chặt xếp sai thứ hạng, 4 trên 4

Sinh dữ liệu từ một sự thật đã biết, rồi "đo" bằng panel có sàn và trần:

| mức | kiểm duyệt | EA chặt mô hình ĐÚNG | EA chặt mô hình SAI | sai số so với SỰ THẬT, đúng | sai |
|---|---:|---:|---:|---:|---:|
| nhẹ | 0,121 | 0,758 | **0,814** | **1,170** | 1,293 |
| vừa | 0,269 | 0,786 | **0,864** | **1,177** | 1,358 |
| nặng | 0,377 | 0,816 | **0,908** | **1,197** | 1,442 |
| rất nặng | 0,505 | 0,830 | **0,952** | **1,230** | 1,564 |

**Bốn trên bốn:** EA chặt xếp mô hình sai lên trên, trong khi mô hình đúng thật sự gần sự thật hơn, và
khoảng cách giãn đều theo tỉ lệ kiểm duyệt. Đây là chỗ không cãi được, vì sự thật do em sinh ra.

## 5. Nhưng luận điểm của em cũng có chỗ hỏng, và em tìm ra nó

Em định viết "EA chặt phạt oan mô hình đúng". Kiểm kỹ thì **không hoàn toàn**: trên dữ liệu thật, M1 ở
ceftriaxone cho μ bằng **âm 15,38**, tức MIC khoảng 0,00002 mg/L, **13,4 bậc dưới sàn panel**, với sigma
10,56. Log hợp lý quanh đó **phẳng**: đổi μ đi 4 bậc chỉ đổi 0,024. Tức tham số **không còn xác định
được**, và EA chặt phạt nó là **đúng**.

Nguyên nhân thì không phải kiểm duyệt. Hai đối chứng sinh tách bạch được:

- **Kiểm duyệt một mình không phá định danh.** Dữ liệu sinh thuần Gauss, kiểm duyệt 95,4 phần trăm: μ
  khớp 1,15 so với sự thật 1,00. Vẫn tốt.
- **Hai đỉnh thì phá.** Giữ kiểm duyệt khoảng 90 phần trăm, chỉ thêm **2 phần trăm** khối lượng ở một
  đỉnh cao: μ tụt từ âm 0,92 xuống **âm 3,23**, sigma nhảy từ 0,72 lên 2,81, độ cong sập từ 2,28 còn
  **0,31**. Thêm 10 phần trăm thì μ xuống âm 4,27.

Mà MIC thì **gần như luôn hai đỉnh**: một quần thể nhạy và một quần thể kháng. Nên câu đúng là: **hàm
hợp lý có kiểm duyệt là nguyên lý đúng, nhưng Gauss là họ phân bố sai**.

## 6. Và thước đo "trúng khoảng" thì bị lừa được

Một hằng số vô lý bằng **âm 30** (MIC khoảng một phần tỉ mg/L) đạt trúng khoảng **0,901** ở ceftriaxone
và **0,941** ở trimethoprim/sulfamethoxazole, gần bằng M1 (0,930 và 0,943). Vì với số đo ghi `nhỏ hơn
hoặc bằng v`, mọi dự đoán đủ thấp đều "trúng".

Nó chỉ phân biệt được ở thuốc kiểm duyệt **hai phía**: tetracycline 0,535 so với M1 0,927, azithromycin
0,002 so với 0,702. Nên trúng khoảng không dùng một mình được.

## 7. Hệ quả lâm sàng, và đây là chỗ đáng giá nhất

VME là tỉ lệ ca kháng bị gọi thành nhạy, tức loại lỗi nguy hiểm. Chỉ tính thuốc có từ 50 ca kháng:

| thuốc | n ca kháng | VME của B2 ngây thơ | VME của M1 có kiểm duyệt |
|---|---:|---:|---:|
| **ampicillin** | **463** | **0,821** | **0,043** |
| tetracycline | 775 | 0,019 | 0,019 |
| gentamicin | 256 | 0,168 | 0,465 |
| ceftriaxone | 157 | 0,076 | 0,076 |
| amoxicillin/clavulanic acid | 152 | 0,671 | 0,743 |
| cefoxitin | 132 | 0,242 | 0,288 |
| chloramphenicol | 66 | 0,546 | 0,606 |

Ở **ampicillin, trên 463 ca kháng**, EA xếp B2 (0,933) cao hơn hẳn M1 (0,460), nhưng VME thì ngược hẳn:
B2 bỏ sót **82,1 phần trăm** ca kháng còn M1 bỏ sót **4,3 phần trăm**. Thước đo ngành báo cáo và thước đo
có hậu quả lâm sàng chỉ ngược nhau, trên cùng một thuốc và cùng một bộ dự đoán.

Phải loại khỏi VME: ciprofloxacin (chỉ **2** ca kháng), sulfisoxazole (**0** ca), nalidixic acid (23 ca).

## 8. Không được viết

- Không được viết rằng phép khớp có kiểm duyệt là mới: y văn đã có trên bộ Klebsiella 77.382 số đo.
- Không được viết rằng EA khoan dung là của em: ISO 20776-2 và gói `MIC` của R đã có.
- Không được viết "EA chặt luôn phạt oan": ở ceftriaxone nó phạt **đúng**, vì mô hình mất định danh.
- Không được trích VME của ciprofloxacin hay sulfisoxazole.
- Mọi câu về nhánh B3 phải kèm "trong mẫu", vì các bộ gen NARMS này gần như chắc chắn nằm trong tập
  huấn luyện của mô hình XGBoost của BV BRC.

---

## 9. Kết quả đợt HD, và phép chữa thật sự chạy được

### 9.1. Swing của quy ước đi theo tỉ lệ kiểm duyệt, rất sạch

Cùng một bộ dự đoán của nhánh M1, chỉ đổi cách xử lý giá trị bị kiểm duyệt:

| thuốc | kiểm duyệt | EA chặt | EA khoan dung | swing |
|---|---:|---:|---:|---:|
| trimethoprim/sulfamethoxazole | 0,958 | 0,038 | 0,948 | **0,910** |
| ceftriaxone | 0,903 | 0,056 | 0,955 | **0,899** |
| tetracycline | 0,944 | 0,383 | 0,939 | 0,556 |
| ampicillin | 0,875 | 0,460 | 0,868 | 0,408 |
| ciprofloxacin | 0,801 | 0,429 | 0,809 | 0,380 |
| streptomycin | 0,443 | 0,722 | 0,892 | 0,169 |
| amoxicillin/clavulanic acid | 0,742 | 0,835 | 0,887 | 0,052 |
| **bảy thuốc còn lại, kiểm duyệt từ 0,003 tới 0,374** | | | | **đúng 0,000** |

Tương quan giữa swing và tỉ lệ kiểm duyệt: **r = 0,827** (HD2 đạt). Và bảy thuốc nhẹ nhất có swing
**đúng bằng không**, không phải gần không.

### 9.2. Phép chữa: đổi HỌ PHÂN BỐ, không đổi nguyên lý

Mô hình thứ tự có kiểm duyệt M2 (logit tích luỹ trên chính các bậc của lưới, kiểm duyệt vào thẳng hàm
hợp lý) **không thể** trôi xuống dưới bậc thấp nhất, nên nó giữ được định danh. Ở ceftriaxone, thuốc mà
Gauss hỏng nặng nhất:

| | EA chặt | trúng khoảng | log hợp lý |
|---|---:|---:|---:|
| M1, Gauss có kiểm duyệt | 0,056 | 0,930 | âm 0,322 (thước đo chung) |
| **M2, thứ tự, đọc theo bậc lớn nhất** | **0,977** | **0,944** | **âm 0,235** (hợp lý riêng) |

M2 hơn M1 trên EA chặt ở **13 trên 14** thuốc (HD4 đạt).

**Một chi tiết bắt buộc phải nói:** với M2 thì **cách đọc ra điểm** quyết định. Lấy kỳ vọng trên lưới
thì trúng khoảng ở ceftriaxone chỉ **0,024**, vì kỳ vọng không bao giờ nằm dưới bậc thấp nhất; lấy bậc
có xác suất lớn nhất thì lên **0,944**. Cùng một mô hình.

### 9.3. Ba dự đoán trượt, và chỗ trượt đáng đọc

- **HD1 trượt (1 trên 14, cần 6).** Em đoán hai cách tính EA sẽ **đảo thứ hạng** B2 với M1. Thật ra
  chúng đổi **độ lớn** tới 0,910 nhưng hầu như không đổi **thứ hạng**: chỉ streptomycin đảo. Nên câu
  được phép viết là quy ước đổi con số rất nhiều, **không** phải quy ước đổi kết luận so sánh. Phần đảo
  thứ hạng của đêm nay đứng trên hai chỗ khác: đối chứng sinh (mục 4) và VME ở ampicillin (mục 7).
- **HD3 trượt (1 trên 14, cần 10).** M2 không hơn M1 trên **thước đo chung** (một điểm cộng một sigma
  khớp sau). Nhưng thước đo ấy **sai cho M2**: nó vứt mất phân bố rời rạc của M2, và nó thưởng cho sigma
  lớn, tức thưởng cho sự mơ hồ, mà sigma của M1 ở ceftriaxone là 10,56. Tính bằng hợp lý **riêng** của
  M2 thì M2 hơn (âm 0,235 so với âm 0,322). Em chấm theo đúng cái đã chốt, rồi nói thẳng rằng phép đo
  đã chọn là phép đo sai.
- **HD6 trượt sát (9 trên 14, cần 10).** Mô hình đã triển khai của BV BRC đứng đầu EA chặt ở 9 thuốc.
  Nhắc lại: con số của nó là **trong mẫu**.

### 9.4. Chấm đầy đủ

| đợt | đạt | trượt |
|---|---|---|
| HC | HC1, HC2, HC4, HC5, HC7 | HC3 |
| HD | HD2, HD4, HD5, HD7 | HD1, HD3, HD6 |

Mười ba dự đoán, **chín đạt bốn trượt**. HC3 trượt là một chỗ khác với lệ của dự án: bảng tra theo họ
gene **không** thắng ở bài toán MIC (0 trên 14 thuốc), khác hẳn kết luận nhiều đêm trước ở bài toán phân
loại kháng hay nhạy.

## 10. Rút lại cho một bài báo

Phần **không mới**, phải ghi rõ: khớp có kiểm duyệt đã có trong y văn (bộ Klebsiella 77.382 số đo, 41
kháng sinh, 76,6 phần trăm kiểm duyệt); EA khoan dung đã có trong ISO 20776-2 và gói `MIC` của R.

Phần **có thể mới**:

1. Đo xem chọn quy ước nào thì đổi con số bao nhiêu, trên 14 thuốc: tới **0,910**, và đúng **0,000** khi
   không có kiểm duyệt.
2. Chứng minh trên dữ liệu sinh ra từ sự thật đã biết rằng EA chặt xếp sai thứ hạng ở **4 trên 4** mức.
3. Chỉ ra rằng chỗ hỏng của khớp có kiểm duyệt là **họ phân bố**, không phải nguyên lý: **2 phần trăm**
   khối lượng ở đỉnh thứ hai đủ phá định danh, trong khi kiểm duyệt 95 phần trăm một mình thì không.
4. Chỉ ra rằng thước đo "trúng khoảng" **bị một hằng số vô lý lừa được** ở thuốc kiểm duyệt một phía.
5. Một hệ quả lâm sàng: ở ampicillin trên 463 ca kháng, EA và VME **xếp ngược nhau**.
6. Một phép chữa chạy được: mô hình thứ tự có kiểm duyệt, **đọc theo bậc có xác suất lớn nhất**, đạt
   đồng thời EA chặt 0,977, trúng khoảng 0,944 và hợp lý tốt nhất ở thuốc khó nhất.

---

## 11. Bổ sung: chấm M2 bằng chính phân bố của nó, và cách đọc ra điểm

Phép chấm chung của HC và HD quy mọi nhánh về "một điểm dự đoán cộng một sigma khớp sau", để so sánh
được với nhau. Cách ấy **vứt mất** phân bố rời rạc vốn là ưu thế của M2, và nó còn **ưu ái M1**, vì
sigma của M1 được khớp trên chính tập giữ lại. Chấm lại M2 bằng hợp lý riêng:

| thuốc | kiểm duyệt | trúng khoảng, đọc kỳ vọng | trúng khoảng, đọc bậc lớn nhất | log hợp lý riêng của M2 | log hợp lý của M1 |
|---|---:|---:|---:|---:|---:|
| trimethoprim/sulfamethoxazole | 0,958 | 0,044 | **0,950** | **âm 0,210** | âm 0,217 |
| tetracycline | 0,944 | 0,409 | **0,933** | **âm 0,371** | âm 0,383 |
| ceftriaxone | 0,903 | 0,024 | **0,944** | **âm 0,235** | âm 0,322 |
| ampicillin | 0,875 | 0,370 | **0,860** | **âm 0,541** | âm 0,578 |
| ciprofloxacin | 0,801 | 0,455 | **0,800** | **âm 0,636** | âm 0,725 |
| amoxicillin/clavulanic acid | 0,742 | 0,227 | **0,850** | **âm 0,637** | âm 0,650 |

Hai điều rút ra:

1. **Cách đọc ra điểm quyết định, và phải đọc theo bậc có xác suất lớn nhất.** Đọc theo kỳ vọng thì
   trúng khoảng sụp (ceftriaxone 0,024, trimethoprim 0,044), vì kỳ vọng trên lưới không bao giờ nằm
   dưới bậc thấp nhất, mà số đo `nhỏ hơn hoặc bằng v` lại đòi đúng thế. Đọc theo bậc lớn nhất thì lên
   0,944 và 0,950. **13 trên 14** thuốc tốt hơn khi đọc theo bậc.
2. **M2 hơn M1 trên log hợp lý ở 9 trên 14 thuốc**, dù phép chấm đang thiên vị M1. Gộp với việc M2 hơn
   M1 trên EA chặt ở 13 trên 14, câu đúng là: đổi **họ phân bố** vừa giữ được nguyên lý kiểm duyệt vừa
   lấy lại thước đo lâm sàng, còn đổi **thước đo** thì không cần thiết.

Nên khuyến nghị cuối cùng của đêm nay, gọn trong một câu: **khớp bằng hàm hợp lý có kiểm duyệt trên
chính lưới pha loãng bằng một mô hình thứ tự, đọc ra bậc có xác suất lớn nhất, và báo cáo kèm cả quy
ước tính essential agreement đã dùng.**

---

## 12. Đợt HE: lặp lại trên ba loài khác, 89 cặp loài với thuốc

> **Khai trước: đợt HE không có tiền đăng ký, và không có dự đoán nào được tính vào sổ.** Nó lặp lại
> ba phép đo đã cố định ở HC và HD, với đúng quy tắc rỗng ấy (từ 300 cặp, từ 4 giá trị), trên dữ liệu
> chưa mở. Em đã biết chiều của kết quả từ Salmonella, nên đặt dự đoán ở đây sẽ là đặt vào chỗ gần như
> chắc chắn. Đọc nó như một phép lặp lại, không phải một phép thử mới.

Một phản biện chắc chắn sẽ hỏi: có phải chuyện riêng của panel NARMS không? Đợt HE lấy MIC đo thật từ
BV-BRC cho **Klebsiella pneumoniae**, **Escherichia coli** và **Pseudomonas aeruginosa**, chỉ dòng
`evidence = Laboratory Method`, rồi đo lại phần lõi **không cần đặc trưng bộ gen**: cùng một mô hình
một tham số, chọn hằng số theo **hợp lý** so với chọn theo **giá trị hay gặp**, xem essential agreement
chênh bao nhiêu.

Sau quy tắc rỗng (từ 300 cặp và từ 4 giá trị): **89 cặp loài với thuốc**.

| loài | số cặp | kiểm duyệt trung vị | chênh lệch EA trung vị | chênh lệch lớn nhất |
|---|---:|---:|---:|---:|
| Escherichia coli | 43 | 0,534 | 0,105 | **0,916** |
| Klebsiella pneumoniae | 31 | 0,748 | 0,000 | 0,866 |
| Pseudomonas aeruginosa | 15 | 0,362 | 0,000 | 0,048 |

**Liều đáp ứng rất sạch:**

| nhóm | số cặp | chênh lệch EA trung vị |
|---|---:|---:|
| kiểm duyệt từ 0,8 | 21 | **0,555** |
| kiểm duyệt dưới 0,3 | 15 | **0,000** |

Tương quan giữa tỉ lệ kiểm duyệt và chênh lệch trên cả 89 cặp: **r = 0,560** (Salmonella cho 0,827).

Mười cặp nặng nhất, tất cả đều là cùng một hiện tượng:

| loài | thuốc | n | kiểm duyệt | EA hằng số hay gặp | EA hằng số hợp lý |
|---|---|---:|---:|---:|---:|
| E. coli | doripenem | 2.601 | 0,967 | 0,916 | **0,000** |
| E. coli | amikacin | 4.713 | 0,852 | 0,916 | **0,028** |
| E. coli | chloramphenicol | 3.063 | 0,844 | 0,917 | **0,033** |
| K. pneumoniae | cefazolin | 2.447 | 0,912 | 0,866 | **0,000** |
| E. coli | fosfomycin | 2.801 | 0,910 | 0,854 | **0,001** |
| K. pneumoniae | ceftriaxone | 3.097 | 0,905 | 0,772 | **0,000** |

Nên kết quả **không phải chuyện riêng của NARMS hay của Salmonella**. Kiểm duyệt nặng là chuyện thường
của dữ liệu MIC công khai (trung vị 0,569 trên 89 cặp, cao nhất 0,967), và ở đâu nó nặng thì ở đó việc
chọn mục tiêu ước lượng quyết định con số essential agreement, tới mức gần như toàn bộ thang đo.

---

## 13. Tệp, và phép tính lại độc lập

**Mã.** `code/gr1_mic/chay_hc.py` (năm nhánh, đợt HC), `chay_hd.py` (hai cách tính EA và nhánh thứ tự),
`mo_hinh_thu_tu.py` (mô hình thứ tự có kiểm duyệt), `hd_m2_rieng.py` (chấm M2 bằng chính phân bố của
nó), `hc_hau_nghiem.py` (hằng số theo giá trị hay gặp), `cham_hd.py` (chấm dự đoán),
`doi_chung_sinh.py` (đối chứng sinh có sự thật đã biết), `doi_chung_dinh_danh.py` và
`doi_chung_hai_dinh.py` (tách nguyên nhân mất định danh), `he_lay_loai_khac.py` và `he_phan_tich.py`
(lặp lại ba loài), `build_deck114_vi.py` (deck, đọc thẳng số từ CSV chứ không chép tay).

**Dữ liệu.** `hc_ket_qua.csv`, `hc_tat_ca.csv`, `hd_ket_qua.csv`, `hd_du_doan.csv` (dự đoán từng bộ
gen), `hd_m2_rieng.csv`, `hd_swing.csv`, `doi_chung_*.csv`, `he_ket_qua.csv`, `he_mic_*.json` (dữ liệu
thô ba loài).

**Phép tính lại độc lập.** `code/gr1_catalog/verify.py` in **`TAT CA KHOP`, 1.389 phép kiểm**, trong đó
có 7 phép kiểm mới cho đợt HE, đếm lại thẳng từ tệp JSON thô chứ không đọc bảng kết quả.

Đường tính lại ấy **bắt được ba lỗi của chính em** trong đêm: một con số em viết mà chưa tính (25.175,
số thật 22.746), và một phép tương quan em tính trên hai dãy **lệch chỉ mục** vì `pivot` sắp xếp theo
bảng chữ cái còn `groupby(sort=False)` giữ thứ tự gốc (sau khi căn đúng thì tương quan là 0,9908 và
khẳng định đứng). Cộng với hai lỗi cùng kiểu của đêm trước, sổ phương pháp nay có một mục riêng: **không
được viết một con số vào tệp nếu không tính nó trong cùng một bước.**

**Deck.** `slides/114_censored_mic_vi.pptx`, chín slide, đã render qua PowerPoint để kiểm tràn chữ.

**Bản thảo tiếng Anh.** `BAN_THAO_EN.md`.

**Xuất xứ số liệu của bản thảo.** `code/gr1_mic/soat_so_ban_thao_hc.py` dò từng con số trong chính văn
bản thảo tiếng Anh về tập nguồn (34 tệp kết quả, console và mã): **130 con số, 127 truy được, 3 không**.
Ba số không truy được đều chính đáng: **77.382** và **5.584** là trích dẫn bộ Klebsiella trong y văn,
còn **0,015625** là ví dụ nồng độ viết trong câu.

Chính bộ dò này lúc đầu báo sai 8 số, và nguyên nhân là lỗi của nó chứ không phải của bản thảo: biểu
thức chính quy từ chối số đứng ngay sau dấu phẩy (để khỏi cắt đôi số có dấu phẩy hàng nghìn), mà trong
một tệp CSV thì **mọi** giá trị đều đứng sau dấu phẩy. Sau khi sửa, nó bắt được một lỗi thật trong bản
thảo: em viết `0,496` trong khi giá trị thật là `0,4955` (Python làm tròn ba số ra `0,495`), đã sửa.

---

## 14. Sau phép soát độc lập: những gì còn đứng, và chấm lại

Phép soát trả về mười bảy vấn đề (`SOAT_DOC_LAP_VI.md`), em kiểm chín vấn đề nặng nhất, **chín trên chín
đều đúng**. Sau khi sửa, đây là trạng thái thật của đêm nay.

### Còn đứng, không bị phép soát chạm tới

| kết quả | số |
|---|---|
| Khớp có kiểm duyệt hơn cách ngây thơ trên log hợp lý | **14 trên 14** thuốc |
| EA chặt của nó kém đi | trung bình **0,277**, nhiều nhất **0,943** |
| Quy ước tính EA đổi con số | tới **0,910**, tương quan với kiểm duyệt **0,827** |
| Trên dữ liệu sinh có sự thật đã biết, EA chặt xếp sai thứ hạng | **4 trên 4** mức, tương quan 0,991 |
| Ampicillin, 463 ca kháng: EA và VME ngược nhau | 0,933 so với 0,460, mà VME 0,821 so với **0,043** |
| Trúng khoảng bị hằng số vô lý lừa | 0,903 và 0,941 so với 0,930 và 0,943 |
| Lặp lại ba loài, 89 cặp | chênh lệch tới **0,916**, trung vị **0,555** ở cặp kiểm duyệt từ 0,8 |

### Phải sửa, và sửa làm yếu bài

- Con số sụp định danh là của **hằng số**, không phải hồi quy. Hồi quy chỉ ở âm 5,14, tức 3,1 bậc dưới
  sàn; điều đúng để nói là **91,2 phần trăm dự đoán của nó nằm dưới sàn panel**.
- "Đúng bằng không" ở đợt lặp lại là **trung vị**; mười trên mười lăm cặp vẫn nhúc nhích, và hai cặp
  **không kiểm duyệt gì** vẫn đổi 0,098 và 0,004. Nên liều đáp ứng ở đợt lặp lại là **xu thế**, không
  phải sàn sạch như ở Salmonella.
- Quy ước đổi **con số** chứ hầu như không đổi **thứ hạng**: B2 vẫn trên M1 ở **13 trên 14** thuốc.
  Tiêu đề bản thảo đã đổi theo.
- Kiểm duyệt một mình **cũng** làm phẳng log hợp lý (độ cong 5,28 xuống 0,60); tương phản với đối chứng
  hai đỉnh chỉ là 1,9 lần, không phải khác về chất.

### Chấm lại

**14 dự đoán đã đăng ký: 8 đạt, 5 trượt, 1 không chấm được.** HC7 trượt vì nó chỉ đạt với nhánh hậu
nghiệm; HC6 không chấm được vì `hc_fold.csv` không lưu EA theo fold, và vì thế **biên độ qua tám lần bỏ
serovar mà cả hai tiền đăng ký bắt phải báo thì chưa báo**. Đó là một thiếu sót của thiết kế chạy, không
phải của dữ liệu, và sửa được bằng cách lưu thêm một cột.
