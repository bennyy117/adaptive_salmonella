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

> # ĐÍNH CHÍNH, 04:46 ngày 14/12/2026
>
> **Cách đọc hậu nghiệm ở mục 6 của bản này SAI về cơ chế, và cũng không đáng tin về mặt thống kê.**
> Em tự tìm ra khi định dựng đợt sau để kiểm nó.
>
> **Sai về cơ chế.** Em viết rằng nalidixic acid tụt sâu vì "kháng quinolone do đột biến QRDR chứ không
> do gene mắc phải, nên bộ đặc trưng không mang cơ chế ấy". Kiểm lại thì trong đoàn hệ có MIC phòng thí
> nghiệm **chỉ 23 trên 1.677 bộ gen kháng nalidixic, tức 1,4%**, và **chỉ 17 bộ gen** mang thay thế QRDR
> kinh điển, gồm vỏn vẹn **3 loại** (gyrA D87Y chín lần, S83F bảy lần, D87G một lần). Gần như **không ai
> kháng**. Nên biến thiên MIC ở thuốc này là biến thiên **trong vùng nhạy cảm**, và chuyện thiếu cơ chế
> kháng không giải thích được gì.
>
> Chỗ thật sự xảy ra: **Kentucky có nền nhạy cảm thấp hơn một bậc pha loãng**, trung bình 1,367 so với
> 1,911 của phần còn lại, lệch **âm 0,544**, lớn gấp sáu lần mọi serovar khác ở thuốc này. Mô hình huấn
> luyện không có Kentucky nên đoán theo mức chung, với tập hẹp 1,16, và trượt.
>
> **Không đáng tin về mặt thống kê.** Em đã thử **ba** cách đọc trên cùng mười điểm: R bình phương của
> gene cho Pearson cộng 0,434; độ lệch nền giữa các dòng cho **cộng 0,013**; tỉ số lệch trên độ tán cho
> **âm 0,103**. Cách đầu chỉ là cái hợp nhất trong ba lần thử, tức đúng kiểu lời nguyền người thắng mà
> đợt GZ đã bắt được. **Không được trích con số 0,434 như một phát hiện.**
>
> **Phần được chấm của đợt này không đổi:** HI1 tới HI6 giữ nguyên kết quả, ba đạt ba trượt, vì chúng
> không dựa vào cách đọc ở mục 6. Riêng mục 6 phải đọc là **chưa biết vì sao độ phủ vỡ ở nalidixic acid**.

# Đợt HI: tập dự đoán có bảo đảm, và dòng vi khuẩn làm bảo đảm ấy cong chứ không gãy

Tiền đăng ký `PREREGISTRATION_HI.md` (04:20 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 04:27
cùng ngày. Dữ liệu là **Salmonella**, đúng tập của bài. **Sáu dự đoán: ba đạt, ba trượt.**

## Câu một dòng

Dự đoán phù hợp cho độ phủ **đúng danh nghĩa ở 10 trên 10 thuốc** khi chia ngẫu nhiên, **tụt ở 9 trên 10
thuốc** khi chia theo dòng, và tập của nó **gọn hơn** tập xác suất của chính mô hình ở 8 trên 10.

## 1. Thêm gì vào kiến trúc

Không đổi mô hình. Thêm một lớp hiệu chuẩn bọc ngoài mô hình thứ tự M2: chia tập huấn luyện 75 phần khớp
và 25 phần hiệu chuẩn, điểm lệch của một quan sát là **một trừ khối xác suất mô hình đặt lên khoảng quan
sát được** nên quan sát bị kiểm duyệt vẫn dùng được, rồi lấy phân vị và trả về tập mọi mức pha loãng đủ
xác suất. Mức danh nghĩa 0,90.

Đây là chỗ đợt HF để hở: độ tin của chính mô hình hỏng, chỉ hơn từ chối ngẫu nhiên ở 4 trên 9 thuốc. Lớp
này không hỏi mô hình tự tin bao nhiêu, nó **hiệu chuẩn từ dữ liệu giữ lại**.

## 2. Kết quả

| thuốc | gene giải thích | độ phủ, chia ngẫu nhiên | độ phủ, chia theo dòng | tụt | bề rộng phù hợp | bề rộng M2 |
|---|---:|---:|---:|---:|---:|---:|
| nalidixic acid | 0,398 | 0,914 | **0,774** | **âm 0,139** | 1,61 | 2,05 |
| azithromycin | 0,164 | 0,912 | 0,866 | âm 0,046 | 1,81 | 2,13 |
| streptomycin | 0,559 | 0,923 | 0,887 | âm 0,036 | 4,30 | 4,38 |
| amoxicillin/clavulanic acid | 0,893 | 0,928 | 0,905 | âm 0,023 | 4,63 | 4,28 |
| chloramphenicol | 0,531 | 0,905 | 0,882 | âm 0,023 | 1,52 | 2,01 |
| ciprofloxacin | 0,397 | 0,904 | 0,883 | âm 0,021 | 4,39 | 2,01 |
| gentamicin | 0,881 | 0,921 | 0,901 | âm 0,020 | 2,32 | 2,54 |
| ceftiofur | 0,798 | 0,917 | 0,900 | âm 0,017 | 1,72 | 2,04 |
| cefoxitin | 0,727 | 0,898 | 0,882 | âm 0,015 | 1,89 | 2,46 |
| sulfisoxazole | 0,619 | 0,915 | **0,923** | **cộng 0,008** | 1,95 | 3,10 |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HI1** | chia ngẫu nhiên, độ phủ trong 0,03 quanh 0,90, từ 8 trên 10 | 80 | **ĐẠT** | **10 trên 10** |
| **HI2** | chia theo dòng, độ phủ dưới 0,87, từ 5 trên 10 | 65 | **TRƯỢT** | 2 trên 10 |
| **HI3** | độ phủ chia dòng thấp hơn chia ngẫu nhiên, từ 8 trên 10 | 75 | **ĐẠT** | **9 trên 10** |
| **HI4** | tập phù hợp nhỏ hơn tập 0,90 của M2, từ 6 trên 10 | 55 | **ĐẠT** | 8 trên 10 |
| **HI5** | bề rộng lớn hơn ở hồ sơ gene chưa thấy, từ 7 trên 10 | 70 | **TRƯỢT** | 3 trên 10 |
| **HI6** | tụt độ phủ tương quan với tỉ lệ hồ sơ chưa thấy, từ âm 0,4 | 50 | **TRƯỢT** | **cộng 0,019** |

Sáu phép thử thật, tin đặt trước dự báo 2,05 lần trượt, trượt 3.

## 4. Ba điều được phép viết

**Một, lớp hiệu chuẩn chạy đúng.** HI1 đạt tuyệt đối, 10 trên 10 thuốc nằm trong 0,03 quanh mức danh
nghĩa. Lý thuyết bảo đảm điều đó khi tính hoán đổi được còn giữ, nên đây là phép kiểm cài đặt, và nó qua.

**Hai, dòng vi khuẩn làm bảo đảm cong chứ không gãy.** HI3 đạt, độ phủ tụt ở 9 trên 10 thuốc, nên chiều
của tác động là thật và nhất quán. Nhưng HI2 trượt: chỉ 2 trên 10 thuốc tụt xuống dưới 0,87, và mức tụt
trung bình chỉ **âm 0,033**. Em đã đoán bảo đảm sẽ vỡ rộng, và nó không vỡ. Theo quy tắc đọc đã chốt,
**không được nói quá thành "conformal không dùng được"**: phải viết đúng rằng nó cong, kèm con số.

**Ba, tập phù hợp gọn hơn tập của chính mô hình.** HI4 đạt, 8 trên 10 thuốc. Ví dụ sulfisoxazole 1,95 so
với 3,10, chloramphenicol 1,52 so với 2,01. Tức lớp này vừa hiệu chuẩn tốt hơn vừa **hẹp hơn**, không
phải đánh đổi. Hai ngoại lệ là ciprofloxacin và amoxicillin clavulanate, nơi tập phù hợp rộng hơn.

## 5. Cơ chế em đoán đã bị bác

Em chốt trước rằng chỗ tụt là do **hồ sơ gene chưa từng thấy** trong tập huấn luyện, nối tiếp phát hiện
của đêm 31 và đợt HF. Sai hẳn: bề rộng chỉ lớn hơn ở hồ sơ chưa thấy ở **3 trên 10** thuốc, và tương quan
giữa tỉ lệ hồ sơ chưa thấy với mức hụt độ phủ, qua 74 ô, là **cộng 0,019**, tức không có gì.

Nên luật "hồ sơ chưa thấy" giải thích được chuyện **từ chối trả lời** ở đợt HF nhưng **không** giải thích
được chuyện **mất độ phủ** ở đây. Hai hiện tượng ấy không cùng một nguyên nhân.

## 6. Cách đọc hậu nghiệm, và một chỗ em viết sai

**Ghi rõ: phần này nghĩ ra sau khi thấy số, không phải phép thử.**

Mức tụt bám theo chuyện **đặc trưng gene giải thích được bao nhiêu phần MIC của thuốc đó**. Ba thuốc mà
hồi quy tuyến tính trên họ gene chỉ đạt R bình phương dưới 0,5 tụt trung bình **âm 0,069**; bảy thuốc còn
lại tụt **âm 0,018**. Tương quan Pearson **cộng 0,434**, Spearman **cộng 0,479**.

Nalidixic acid là ca rõ nhất: kháng quinolone do **đột biến QRDR** chứ không do gene mắc phải, nên bộ đặc
trưng gần như không mang cơ chế ấy (R bình phương 0,398 so với ampicillin 0,880). Giữ lại Kentucky thì độ
phủ chỉ còn **0,465** với bề rộng tập **1,159**, tức mô hình **hẹp và sai**, dạng hỏng tệ nhất.

**Một chỗ em viết sai và sửa lại:** em đã in sẵn câu "bỏ điểm cực đi thì tương quan biến mất" trước khi
tính. Số bác lại: bỏ nalidixic acid thì Pearson **cộng 0,469** và Spearman **cộng 0,383**, tức cách đọc
này **không** dựa vào một thuốc. Đây đúng là lỗi viết số trước khi tính mà sổ phương pháp đã ghi, lần này
em tự bắt được ngay.

## 7. Không được viết

- Không được viết rằng chia theo dòng phá bảo đảm: HI2 trượt, nó chỉ làm cong, trung bình âm 0,033.
- Không được viết rằng hồ sơ gene chưa thấy gây mất độ phủ: HI5 và HI6 đều trượt.
- Không được quảng cáo cách đọc ở mục 6 như kết quả: nó **hậu nghiệm**, trên 10 điểm.
- Dự đoán phù hợp là kỹ thuật chuẩn, không mới. Phần mới là điểm lệch **chịu được kiểm duyệt** trên lưới
  pha loãng, và con số đo mức cong khi chia theo dòng.
