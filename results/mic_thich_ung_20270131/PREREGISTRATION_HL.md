# Tiền đăng ký đợt HL: một ngưỡng chung che được số trung bình, nhưng bỏ rơi cả một nhóm

Viết **05:37 ngày 14/12/2026** (đã chạy `date`). Viết **trước khi chạy bất kỳ mô hình nào**. Dữ liệu là
**Salmonella**.

## Vì sao đợt này

Đợt HK đưa độ phủ **chung** lên 8 trên 10 thuốc. Nhưng độ phủ chung là con số dễ che. Đợt HI đã cho thấy
đúng chuyện đó: nalidixic acid có độ phủ chung 0,774 trong khi riêng Kentucky chỉ **0,465**. Một ngưỡng
chung cho mọi bộ gen thì phủ thừa ở chỗ dễ và phủ thiếu ở chỗ khó, mà trung bình vẫn đẹp.

Thứ cần là **độ phủ có điều kiện**: trong mọi nhóm con, độ phủ đều gần mức danh nghĩa. Đó là chỗ
conformal có hai cách chuẩn để chữa, và đợt này thử cả hai.

## Ba nhánh, chốt trước

Nền chung là conformal **chéo theo dòng** của đợt HK, vì đó là nhánh thắng.

- **A, một ngưỡng**: đúng nhánh thắng của HK. Một ngưỡng cho mọi bộ gen.
- **B, Mondrian**: chia điểm lệch hiệu chuẩn theo **mức mô hình đoán nặng nhất**, mỗi nhóm một ngưỡng
  riêng. Nhóm nào dưới 20 điểm hiệu chuẩn thì lùi về ngưỡng chung.
- **C, chuẩn hoá**: điểm lệch chia cho một **ước lượng độ khó** của chính bộ gen đó, lấy là
  `1 trừ xác suất lớn nhất` cộng 0,1 cho khỏi chia cho số quá nhỏ. Ngưỡng vẫn một, nhưng bề rộng thành
  khác nhau theo từng bộ gen.

Mức danh nghĩa 0,90. Điểm lệch vẫn chịu được kiểm duyệt. Chấm vẫn chỉ trên quan sát đo chính xác.

**Thước đo chính là độ tản của độ phủ giữa các nhóm**, nhóm chia theo mức mô hình đoán nặng nhất. Nhóm
dưới 10 quan sát ở tập chấm thì bỏ khỏi phép tính độ tản.

## Sáu dự đoán

| mã | dự đoán | tin |
|---|---|---:|
| **HL1** | B thu hẹp độ tản của độ phủ giữa các nhóm so với A, ở **từ 7 trên 10** thuốc | 65 |
| **HL2** | Độ phủ của **nhóm tệ nhất** dưới B cao hơn dưới A, ở **từ 7 trên 10** thuốc | 60 |
| **HL3** | C giảm bề rộng trung bình so với A ở **từ 6 trên 10** thuốc | 55 |
| **HL4** | Độ phủ **chung** của B vẫn trong 0,03 quanh 0,90 ở **từ 7 trên 10** thuốc | 55 |
| **HL5** | Ở nhánh C, tương quan giữa bề rộng tập và độ khó của bộ gen cao hơn ở nhánh A, tại **từ 8 trên 10** thuốc | 70 |
| **HL6** | Ô Kentucky của nalidixic acid dưới B vẫn **từ 0,87** trở lên, tức không thụt lại | 65 |

**HL1 là câu chính.** HL4 là câu canh chừng: Mondrian chia nhỏ tập hiệu chuẩn nên có thể mất độ phủ
chung, và nếu mất thì phải nói.

## Quy tắc rỗng, chốt trước

- Vẫn mười thuốc của đợt HI. Một ô chỉ vào phép tính nếu tập chấm có từ **20** quan sát đo chính xác.
- Độ tản chỉ tính khi một ô có từ **2** nhóm, mỗi nhóm từ **10** quan sát ở tập chấm.
- Mỗi thuốc phải có từ **5** ô dùng được ở cả ba nhánh.
- Nếu dưới **5** thuốc đạt thì dự đoán ấy **không phải phép thử**.

## Quy tắc đọc, chốt trước

- Nếu **HL1 trượt**, tức Mondrian không thu hẹp được độ tản, thì phải viết rằng **chia nhóm theo mức dự
  đoán không phải chỗ hỏng**, và không được đề xuất nó.
- Nếu HL1 đạt mà **HL4 trượt** thì phải viết rõ cái giá: độ phủ có điều kiện tốt lên **đổi bằng** độ phủ
  chung, và người dùng phải chọn.
- Nếu **HL3 trượt** thì không được quảng cáo chuẩn hoá là cách làm tập gọn hơn.
- Nếu **HL5 trượt** trong khi HL3 đạt thì phải nghi ngờ cài đặt: bề rộng không thể giảm nhờ thích ứng mà
  lại không thích ứng theo độ khó.
- **Không được** quay lại giải thích nguyên nhân chỗ vỡ ở nalidixic acid bằng dữ liệu này.
- Mọi cách đọc nghĩ ra sau khi thấy số phải ghi rõ là **hậu nghiệm**.
