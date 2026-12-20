# Chốt trước, đợt AP: nhãn nhiễu ở phía huấn luyện có phải lý do mô hình thua luật không (08/12/2026, đêm thứ năm)

## Chuyện gì đang treo

Đợt AH4 đặt các bộ gen bất thường sang một bên **khi chấm**: luật bỏ sót 4 ô, mô hình L1 ở ngân
sách gọi kháng bằng luật bỏ sót 61 ô. Một người phản biện sẽ hỏi ngay: chính các nhãn ấy cũng nằm
trong tập **huấn luyện** của mô hình. Ở chiều huấn luyện trên 2015 và 2016, 18 trên 454 bộ gen
mang nhãn kháng mà bộ gen trông như chủng nhạy, tức khoảng 6 tới 7 phần trăm số ô kháng của tập
huấn luyện là nhiễu. Nếu mô hình thua vì bị dạy sai thì con số 4 so với 61 không công bằng. Em chưa
đo nửa này.

## Những gì em đã biết trước khi chạy

`part_ah4_console.txt`, huấn luyện khác thời kỳ, L1, ngân sách bằng luật, chấm trên ô sạch:
kiểm trên 2015 và 2016 (huấn luyện trên 713 bộ gen mới) mô hình bỏ sót **12**; kiểm trên 2017 tới
2022 (huấn luyện trên 454 bộ gen cũ) mô hình bỏ sót **49**; gộp **61**. Luật: 2, 2 và 4. Em chưa
huấn luyện mô hình nào với tập huấn luyện đã làm sạch.

## Định nghĩa, chốt trước khi chạy (chép giao thức của `part_ah4.py`)

- `s, Xacc, _ = C.load()`; `M = Xacc[:, C.band(Xacc)]` (4.073 cột); `Xfam, Y, _, _ = K.load_internal()`
  xếp lại theo `s.index`. Bảy thuốc chính; ô mức trung gian bỏ khỏi cả huấn luyện lẫn kiểm.
- `cu = s.year <= 2016`. **S20** = bộ gen có `nFN > 0` trong `C.genome_table(s)`.
- Luật = danh mục sửa 08/12, `r = K.rule_pred(Xfam, cat_sua, d)`.
- L1 = `LogisticRegression(penalty="l1", C=1.0, solver="liblinear", random_state=0)`.
  L2 = `LogisticRegression(C=1.0, solver="lbfgs", max_iter=3000)`.
- **Khác thời kỳ**: với mỗi thuốc và mỗi thời kỳ kiểm, huấn luyện trên thời kỳ còn lại.
- **Ba cách huấn luyện**:
  - `V0`, như cũ: mọi bộ gen có nhãn của thời kỳ huấn luyện.
  - `V1`, bỏ: loại các bộ gen S20 khỏi tập huấn luyện.
  - `V2`, sửa nhãn: giữ các bộ gen S20, nhưng ô nào nhãn là kháng mà luật gọi nhạy thì đổi thành nhạy.
- **Chấm, giống nhau cho cả ba cách**: tập kiểm là mọi bộ gen có nhãn của thời kỳ kiểm; ngân sách
  `k` = số ô mà luật gọi kháng trên tập kiểm ấy; mô hình gọi kháng `k` ô điểm cao nhất; **ô bỏ sót
  sạch** = ô kháng, mô hình không gọi, bộ gen không thuộc S20. Ở ngưỡng 0,5: ô bỏ sót sạch và ô báo
  nhầm sạch (cả hai chỉ đếm bộ gen không thuộc S20). AP sạch = AP trên các bộ gen kiểm không thuộc S20.
- **Gộp** = cộng ô trên bảy thuốc và hai chiều.
- **Nhánh ngẫu nhiên** (phụ): 5 phần phân tầng theo nhãn, 10 hạt (0 tới 9), cùng ba cách huấn
  luyện, cùng cách chấm, báo trung bình trên hạt.
- Phép tái lập bắt buộc: `V0`, L1, khác thời kỳ phải ra đúng 12, 49 và 61. Nếu không ra thì dừng và
  tìm chỗ lệch trước khi đọc bất cứ số nào khác.

## Dự đoán, viết trước khi chạy

**AP1.** Khác thời kỳ, L1, ngân sách bằng luật, gộp hai chiều: số ô bỏ sót sạch của `V1` và của `V2`
đều nằm trong khoảng 58 tới 64, tức lệch không quá 3 ô so với 61. Tin chừng 70 phần trăm. *Chấm ở
ngân sách cố định là chấm thứ hạng, và nhãn nhiễu trông như chủng nhạy chủ yếu đẩy hệ số chặn chứ
ít đổi thứ hạng.*

**AP2.** Riêng chiều huấn luyện trên 2015 và 2016 (nơi 18 trên 20 bộ gen S20 nằm trong tập huấn
luyện): số ô bỏ sót sạch của `V1` nằm trong khoảng 46 tới 52. Tin chừng 65 phần trăm.

**AP3.** Cùng chiều ấy, L2, ngưỡng 0,5: tỉ lệ bỏ sót sạch của `V1` lệch so với `V0` dưới 0,01. Tin
chừng 60 phần trăm.

**AP4.** Cùng chiều ấy, L1, ngưỡng 0,5: số ô báo nhầm sạch của `V1` lệch so với `V0` không quá 2 ô.
Tin chừng 65 phần trăm.

**AP5.** AP sạch gộp lệch dưới 0,005 giữa `V0` và mỗi cách làm sạch, cho cả L1 lẫn L2. Tin chừng 70
phần trăm.

**AP6, chiều của thay đổi.** Ở chiều huấn luyện trên 2015 và 2016, L2, ngưỡng 0,5: làm sạch **giúp**
(số ô bỏ sót sạch của `V1` không lớn hơn của `V0`). Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- AP1 và AP2 đạt: nhãn nhiễu ở phía huấn luyện **không** phải lý do mô hình thua. Con số 4 so với
  61 đứng, và em ghi thêm một dòng vào bảng hậu quả của đợt AH.
- Số ô bỏ sót sạch ở chiều huấn luyện cũ tụt từ 10 ô trở lên (49 xuống 39 hoặc thấp hơn): một phần
  chỗ thua là do nhãn. Khi đó em phải sửa câu so sánh ở deck 62 và 63 và ghi con số mới.
- Ở giữa: báo con số, không đổi kết luận.

## Không được nói

- "Sạch" ở đây là theo tiêu chí của đợt AH, do em dựng. Nếu tiêu chí sai thì cả ba cách đều sai theo.
- Đợt này không nói gì về các mô hình khác L1 và L2, và không nói gì về cohort ngoài.
