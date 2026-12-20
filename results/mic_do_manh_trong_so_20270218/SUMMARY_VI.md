# Đợt HAD: khuyến nghị em vừa viết vào bản thảo có đứng được trên fold mới không

Chạy xong 14:21, chấm xong 14:22 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAD.md`, viết 14:15
sau phép kiểm khả thi 14:14, không sửa sau khi chạy.

## Câu một dòng

**Khuyến nghị sống nhưng phải đổi chữ, và quy tắc đọc đã viết sẵn chính câu chữ ấy trước khi em biết
kết quả.** Nửa trọng số cân bằng vẫn **rẻ hơn** mỗi đơn vị (0,128 so với 0,159) nhưng **không** cho
cùng tỉ lệ bỏ sót như phép quét mô tả đã nói (0,0401 so với 0,0285). Nó là một **điểm khác trên đường
đánh đổi**, không phải một món lợi không mất gì.

Và khẳng định thứ hai thì **lặp lại hoàn hảo**: quan hệ bề rộng với giá bên trong một phép chữa cho
tương quan hạng **1,000** trên 107 ô, y như trên 22 ô.

## Vì sao đợt này tồn tại

Lúc 14:06 em chạy một phép quét mô tả và nó cho kết quả mạnh: nửa trọng số cân bằng cho **đúng cùng**
tỉ lệ bỏ sót với trọng số đầy đủ, mà nới tập ít hơn gần mười lần. Em viết thẳng vào bản thảo như một
**khuyến nghị triển khai**, rồi lập tức chốt trước một đợt thử lại, vì đó là một cực tiểu tìm được
**sau khi** nhìn dữ liệu, trên 22 ô, và đợt HAC vừa dạy đúng bài học ấy.

Đây là một chỗ mạo hiểm có chủ ý: quy tắc đọc viết sẵn rằng nếu HAD3 trượt thì **gỡ khuyến nghị khỏi
bản thảo ngay**.

## Bảng đầy đủ, 107 ô sau chặn nghiệm, 115 ô chạy được

| hệ số | bề rộng | tỉ số | độ phủ | dám quyết | bỏ sót | giá mỗi đơn vị |
|---|---|---|---|---|---|---|
| 0,0 | 1,967 | 1,000 | 0,870 | 0,916 | 0,1162 | nền |
| **0,5** | 1,966 | **0,9993** | 0,864 | 0,906 | **0,0401** | **0,128** |
| 1,0 (cân bằng) | 2,096 | 1,066 | 0,861 | 0,902 | **0,0285** | 0,159 |
| 1,5 | 2,473 | 1,258 | 0,865 | 0,841 | 0,0211 | 0,780 |
| 2,0 | 3,166 | 1,610 | 0,870 | 0,721 | 0,0218 | 2,067 |

**Nhất quán:** bỏ sót ở hệ số 0 là **0,1162** trên fold mới, so với **0,1131** trên fold cũ. Trong
khoảng 0,05 tới 0,25 đã chốt trước, và sát đến mức đáng mừng.

## Chấm sáu dự đoán: sai một, dự báo sai 2,25

| | nội dung | ngưỡng | đo được | kết quả |
|---|---|---|---|---|
| HAD1 | bỏ sót ở 0,5 không cao hơn 0,01 so với 1,0 | ≤ 0,01 | **+0,0116** | **TRƯỢT** |
| HAD2 | tỉ số bề rộng ở 0,5 thấp hơn ở 1,0 | thấp hơn | 0,9993 so với 1,0657 | ĐẠT |
| HAD3 | giá ở 0,5 thấp hơn ở 1,0 | thấp hơn | 0,128 so với 0,159 | ĐẠT |
| HAD4 | giá tăng đơn điệu theo hệ số | đơn điệu | 0,128; 0,159; 0,780; 2,067 | ĐẠT |
| HAD5 | tương quan hạng bề rộng với giá | từ 0,80 | **1,000** | ĐẠT |
| HAD6 | giá ở 2,0 gấp ít nhất năm lần giá ở 0,5 | từ 5 lần | **16,1 lần** | ĐẠT |

## HAD1 trượt, và quy tắc đọc đã viết sẵn phải làm gì

Chốt trước nói nguyên văn:

> Nếu **HAD1 TRƯỢT** mà HAD3 đạt thì khuyến nghị phải đổi chữ: nửa trọng số **rẻ hơn** nhưng **không**
> cho cùng tỉ lệ bỏ sót, và con số chênh phải viết ra.

Nên câu đúng, đã sửa vào bản thảo:

> Nửa trọng số cân bằng tốn **0,128** mỗi đơn vị bỏ sót tránh được, so với **0,159** của trọng số đầy
> đủ, và gần như không nới tập (tỉ số 0,9993 so với 1,0657). Nhưng nó dừng ở bỏ sót **0,0401** trong
> khi trọng số đầy đủ xuống **0,0285**. Nó là một **điểm khác trên đường đánh đổi**, rẻ hơn và dè dặt
> ít hơn, chứ không phải một phiên bản tốt hơn của cùng một thứ.

**Phép quét mô tả 22 ô đã nói "đúng cùng tỉ lệ bỏ sót". Sai, và sai vì mẫu nhỏ.** Đây chính là thứ mà
đợt HAC vừa đo trên M15, lặp lại ở một chỗ khác: cực trị tìm sau khi nhìn dữ liệu thì lùi về trung
bình. Lần này em đã biết trước nên đã chốt trước ngay, và mất tám phút thay vì mất một người phản biện.

## HAD5 đạt, nên M22 lên chốt trước

Quan hệ bề rộng với giá **bên trong một phép chữa** cho tương quan hạng **1,000** trên 107 ô, y hệt
trên 22 ô. Giá tăng đơn điệu qua cả bốn hệ số, và tỉ lệ giữa đầu và cuối là **16,1 lần**.

Nên câu "quan hệ ấy sạch hơn khi ở trong một phép chữa" nay là **khẳng định đã thử lại**, không còn là
mô tả. Hình 5 bảng B giữ nguyên, chú thích đã sửa cho khớp.

## Cái đợt này KHÔNG nói

Fold mới **chồng lấn** fold cũ ở tập huấn luyện, nên là phép lặp **bán độc lập**. Và đợt này chỉ chạy
trên **năm thuốc** có đủ ca kháng, không phải bảy: sulfisoxazole và ciprofloxacin cho **không ô nào**
đạt mức năm ca kháng khi bỏ hai serovar.

## Sổ cái

Sáu phép thử thật, sai một, dự báo sai 2,25. Buổi này (HR tới HAD): **63 phép thử, 26 sai, dự báo
28,4**.
