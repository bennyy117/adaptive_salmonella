# Ghi chú làm rõ, viết 10:35 ngày 14/12/2026

Bản dưới chạy Mondrian theo **mức mô hình đoán nặng nhất**, tức một thuộc tính có lúc test. Mục 5 của
nó đã ghi đúng phạm vi ("không được đề xuất Mondrian **theo mức dự đoán**"), nhưng câu đầu dòng chỉ
viết "Mondrian không thu hẹp được độ tản", và mục trong `BAT_DAU_O_DAY_VI.md` cũng viết không kèm
phạm vi. Câu ấy **rộng hơn** thứ đã đo.

Có một biến thể khác cũng mang tên Mondrian, và nó mới là biến thể chuẩn của bài toán phân lớp: chia
tập hiệu chuẩn theo **nhãn thật**, rồi khi xét xem mức L có vào tập hay không thì dùng ngưỡng của
riêng nhóm L. Đó là phép chữa mà công trình gần nhất về chuyện conformal biên bỏ rơi lớp thiểu số
dùng, và nó báo cáo phục hồi từ 64,8% lên 90,3% trên dữ liệu phân tử.

Bản dưới **chưa thử** biến thể ấy. Nên phát biểu đúng là: Mondrian theo **mức dự đoán** không giúp, vì
nhóm suy biến; Mondrian theo **nhãn thật** chưa được đo ở đây. Em đã xếp nó thành một đợt riêng có
chốt trước.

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

# Đợt HL: hai cách làm tập thích ứng, cả hai đều hỏng ở đúng chỗ chúng được dựng ra để chữa

Tiền đăng ký `PREREGISTRATION_HL.md` (05:37 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 05:45
cùng ngày. **Sáu dự đoán: ba đạt, ba trượt.**

## Câu một dòng

Mondrian **không** thu hẹp được độ tản của độ phủ (2 trên 9 thuốc, trung bình còn nới rộng ra), và chuẩn
hoá theo độ khó thì **bám đúng độ khó** nhưng làm tập **rộng gấp 1,8 lần**, nên không dùng được như một
cách làm tập gọn.

## 1. Hỏi gì

Đợt HK đưa độ phủ **chung** lên tốt. Nhưng độ phủ chung dễ che: đợt HI có nalidixic acid độ phủ chung
0,774 mà riêng Kentucky chỉ 0,465. Thứ cần là **độ phủ có điều kiện**. Hai cách chuẩn để chữa, thử cả
hai, nền là nhánh thắng của HK.

- **A, một ngưỡng**: nhánh thắng của HK, giữ nguyên.
- **B, Mondrian**: chia điểm lệch theo mức mô hình đoán nặng nhất, mỗi nhóm một ngưỡng.
- **C, chuẩn hoá**: điểm lệch chia cho độ khó của chính bộ gen, nên bề rộng khác nhau theo từng bộ gen.

## 2. Kết quả

| thuốc | độ tản A | độ tản **B** | nhóm tệ nhất A | nhóm tệ nhất **B** | bề rộng A | bề rộng **C** |
|---|---:|---:|---:|---:|---:|---:|
| amoxicillin/clavulanic acid | 0,168 | **0,116** | 0,833 | **0,885** | 5,00 | 6,43 |
| gentamicin | 0,130 | **0,047** | 0,792 | **0,880** | 2,53 | 4,22 |
| streptomycin | 0,121 | 0,129 | 0,879 | 0,871 | 4,95 | 6,47 |
| cefoxitin | 0,099 | 0,122 | 0,863 | 0,817 | 2,17 | 4,53 |
| nalidixic acid | 0,095 | **0,264** | 0,875 | **0,705** | 1,89 | 5,73 |
| sulfisoxazole | 0,071 | 0,082 | 0,907 | 0,896 | 2,01 | 2,52 |
| ceftiofur | 0,050 | 0,050 | 0,946 | 0,946 | 1,75 | 5,54 |
| chloramphenicol | 0,038 | 0,038 | 0,916 | 0,916 | 1,74 | 3,51 |
| azithromycin | 0,000 | 0,000 | 1,000 | 1,000 | 2,34 | 3,81 |

## 3. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| **HL1** | B thu hẹp độ tản, từ 7 trên 10 | 65 | **TRƯỢT** | **2 trên 9**, trung bình 0,086 lên 0,094 |
| **HL2** | nhóm tệ nhất dưới B cao hơn, từ 7 trên 10 | 60 | **TRƯỢT** | 2 trên 9, trung bình 0,890 xuống 0,880 |
| **HL3** | C giảm bề rộng, từ 6 trên 10 | 55 | **TRƯỢT** | **0 trên 10**, bề rộng 2,79 lên 4,94 |
| HL4 | độ phủ chung của B vẫn đúng, từ 7 trên 10 | 55 | ĐẠT | 8 trên 10, bằng A |
| HL5 | C bám theo độ khó hơn A, từ 8 trên 10 | 70 | ĐẠT | 8 trên 10, tương quan 0,425 lên **0,759** |
| HL6 | Kentucky của nalidixic dưới B vẫn từ 0,87 | 65 | ĐẠT | 0,918, không thụt lại |

Sáu phép thử thật, tin đặt trước dự báo 2,25 lần trượt, trượt 3. Hiệu chuẩn sát.

## 4. Vì sao Mondrian hỏng: nhóm suy biến

Đây là **đo trực tiếp**, không phải tương quan uốn cho vừa số. Cỡ các nhóm hiệu chuẩn, khi giữ lại
Kentucky:

- chloramphenicol: **[1, 1366, 1]**, chỉ **1 trên 3** nhóm đủ 20 điểm
- nalidixic acid: **[108, 1305]**
- gentamicin: **[8, 731, 16, 35, 77]**, chỉ 3 trên 5 nhóm đủ

Mô hình đoán gần như **cùng một mức** cho hầu hết bộ gen, nên chia theo mức dự đoán thì hoặc nhóm là cả
tập, hoặc nhóm quá nhỏ. Ba thuốc có độ tản y hệt giữa A và B (ceftiofur, chloramphenicol, azithromycin)
chính là ba thuốc mà **chỉ một nhóm đủ điều kiện**, nên Mondrian **bằng đúng A**.

Nalidixic acid là ca hỏng rõ nhất: nhóm 108 điểm nhận ngưỡng **0,712** so với ngưỡng chung 0,884, tức tập
**hẹp hơn** cho đúng nhóm ấy, nên độ phủ nhóm tệ nhất rơi từ 0,875 xuống **0,705** và độ tản nới từ 0,095
lên 0,264.

## 5. Một mạch chung với đợt HJ

Đợt HJ thu tập hiệu chuẩn về **một dòng** và ngưỡng tản hơn 1,73 lần. Đợt này thu tập hiệu chuẩn về
**một mức dự đoán** và nhóm thành suy biến. Hai lần, cùng một hình dạng hỏng: **thu hẹp tập hiệu chuẩn
thì thừa hưởng luôn phần nhiễu của lát cắt ấy, và phần lợi không bao giờ trả đủ.**

Ghi rõ: câu này là cách đọc **hậu nghiệm**, nhưng dựa trên hai phép **đo** ở hai đợt độc lập, không phải
một tương quan trên mười điểm.

## 6. Chuẩn hoá: cơ chế chạy đúng, nhưng vô dụng

HL5 đạt, tương quan giữa bề rộng và độ khó tăng từ 0,425 lên **0,759**, tức cơ chế **đúng như thiết kế**.
Nhưng HL3 trượt tuyệt đối, **0 trên 10**: tập rộng từ 2,79 lên 4,94, ceftiofur từ 1,75 lên 5,54.

Độ phủ của C có cao hơn, và nó **chữa được ceftiofur**, thuốc duy nhất mà A còn dưới danh nghĩa, từ 0,868
lên 0,901. Nhưng nó chữa bằng cách **rộng ra**, không bằng cách thông minh hơn.

## 7. Không được viết

- Không được đề xuất Mondrian theo mức dự đoán: HL1 và HL2 đều trượt, và nhóm suy biến.
- Không được quảng cáo chuẩn hoá là cách làm tập gọn: HL3 trượt 0 trên 10.
- Không được nói đợt này cải thiện gì. Nó **loại trừ hai cách**, và xác nhận nhánh của HK vẫn là nhánh
  nên dùng.
- Mục 5 là **hậu nghiệm**, phải ghi rõ khi trích.
