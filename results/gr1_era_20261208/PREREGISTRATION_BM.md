# Chốt trước, đợt BM: mô hình có góp thêm được gì lên trên luật tra gene không (08/12/2026, đêm thứ mười hai)

## Chuyện gì đang treo

Đây là câu cuối của nhánh mô hình. Sau mười một đêm, luật tra gene vẫn hơn mọi cấu hình mô hình ở cả
hai thời kỳ (đợt BB: tốt nhất 0,0896 so với 0,0702 của luật). Nhưng "hơn" không phải "thay thế": câu
đúng cần hỏi là **mô hình có thêm được gì mà luật không có**, chứ không phải mô hình một mình có hơn
luật một mình không.

Đợt AF (đêm thứ hai) đã hỏi một lần và trả lời "luật cộng mô hình: mô hình không góp được một ô nào".
Nhưng đợt ấy dùng **L2 ở C bằng 1**, tức đúng cấu hình mà đợt AY và BB sau này chứng minh là đặt sai
chỗ. Hỏi lại với mô hình thưa và ngưỡng hiệu chỉnh là một phép thử khác.

## Những gì em đã biết trước khi chạy

- Đợt AF: với L2, mô hình không góp thêm ô nào lên trên luật. Vì thế dự đoán BM1 dưới đây **được
  thông tin một phần**.
- Đợt BB: luật bỏ sót 0,0702 ở thời kỳ cũ và 0,0177 ở thời kỳ mới; L1 với C chọn trung thực bỏ sót
  0,1308 vượt thời kỳ và 0,1090 chia ngẫu nhiên.
- Đợt BK (chạy cùng đêm nay, nhưng em viết bản chốt này **trước** khi nhìn kết quả BK).
- Em **chưa** khớp một mô hình nào có luật làm đầu vào.

## Định nghĩa, chốt trước khi chạy

**Ba cách gộp.**
1. **Luật một mình**: dự đoán của danh mục máy đợt AV trên ma trận họ gene nội bộ.
2. **Luật cộng mô hình, dạng cộng điểm**: hồi quy L1 (C chọn trung thực như đợt AY) trên 4.073 cột
   accessory **cộng thêm một cột** là dự đoán nhị phân của luật. Ngưỡng 0,5.
3. **Luật cộng mô hình, dạng chữa**: luật quyết định trước; mô hình chỉ được phép **lật** các ô mà
   luật nói nhạy, và chỉ khi xác suất của mô hình vượt một ngưỡng chọn bằng CV trong tập huấn luyện.

**Hai cách chia** như mọi đợt: CV 5 phần (ba hạt 20261208, 1, 2, lấy trung bình xác suất) và vượt thời
kỳ (huấn luyện ở thời kỳ kia).

**Ô sai** = bỏ sót cộng báo nhầm, gộp bảy thuốc chính, đo trên từng thời kỳ.

**Phần thêm của mô hình (AP)**: AP của cách 2 trừ AP của luật một mình, dùng điểm của luật là 0 hoặc 1.

## Dự đoán, viết trước khi chạy

**BM1, phép chính (được thông tin một phần từ đợt AF).** Cách 2 **không** ít ô sai hơn luật một mình,
ở nhánh vượt thời kỳ, thời kỳ cũ. Tin chừng 65 phần trăm.

**BM2.** Cách 2 cũng không ít ô sai hơn luật một mình ở nhánh chia ngẫu nhiên, thời kỳ cũ. Tin chừng
55 phần trăm.

**BM3.** Cách 3 (chỉ được lật ô luật nói nhạy) **không** bớt được quá 5 ô sai so với luật một mình,
gộp cả hai thời kỳ, nhánh vượt thời kỳ. Tin chừng 60 phần trăm.

**BM4.** Phần thêm AP của mô hình dưới 0,02 ở ít nhất một trong hai thời kỳ. Tin chừng 50 phần trăm.

**BM5.** Với ít nhất một thuốc, cách 2 bớt được ít nhất 3 ô sai so với luật một mình. Tin chừng 50
phần trăm.

**BM6.** Khi thêm cột của luật vào, hệ số của chính cột ấy là hệ số dương lớn nhất của mô hình, ở ít
nhất 5 trên 7 thuốc. Tin chừng 70 phần trăm.

## Luật đọc kết quả, chốt trước

- BM1 và BM3 đạt: câu cho bản bàn giao là "trên dữ liệu này, mô hình không thêm được gì lên trên một
  danh mục gene đúng", và nó đã được thử với cả L2 (đợt AF) lẫn L1 thưa (đợt này).
- BM1 hay BM3 trượt: có một chỗ mô hình góp được; em liệt đúng các ô ấy và xem chúng là gì.

## Phải báo dù kết quả thế nào

- Bảng ba cách nhân hai cách chia nhân hai thời kỳ: bỏ sót, báo nhầm, ô sai.
- Bảng theo thuốc cho cách 2 so với luật một mình.
- Các ô mà cách 2 chữa được và các ô nó làm hỏng, kèm allele và nhãn.

## Không được nói

- Một cohort Typhimurium; cohort ngoài không có ma trận accessory nên phép này không lặp được ở đó.
- "Mô hình không thêm được gì" chỉ nói về **không gian accessory của chính dự án này**, không nói về
  mọi mô hình có thể có.
