# Chốt trước, đợt BL: ở cohort ngoài, mô hình học có hơn danh mục không, khi giữ lại một serovar (08/12/2026, đêm thứ mười hai)

## Chuyện gì đang treo

Mọi phép so "mô hình học với luật tra gene" của dự án đều chạy ở cohort **nội bộ**: 1.167 bộ gen, một
serovar duy nhất, và ma trận accessory 18.125 cột chỉ có ở đó. Cohort ngoài có 2.518 bộ gen và **tám
serovar**, nhưng chưa đêm nào huấn luyện một mô hình nào trên nó.

Đó là chỗ hở lớn: câu "luật tra gene hơn mọi mô hình" đứng trên một cohort một serovar. Phép thử công
bằng là cho mô hình **đúng cùng thông tin** mà luật có (ma trận 30 cột họ gene), rồi giữ lại một
serovar để kiểm.

## Những gì em đã biết trước khi chạy

- Cohort ngoài: 2.518 bộ gen, 8 serovar, ma trận họ gene 30 cột; **không** có ma trận accessory.
- Danh mục máy của đợt AV sai 157 ô (gộp chín thuốc) trên cohort này, danh mục sửa cộng `blaFOX` sai
  158 ô, danh mục gốc sai 501 ô.
- Đợt AG (đêm thứ hai) thấy một lô Anatum một năm xóa sạch mô hình nội bộ khi thay thế ngoài cohort.
  Vì thế dự đoán BL5 dưới đây **được thông tin một phần**.
- Em **chưa** huấn luyện một mô hình nào trên cohort ngoài.

## Định nghĩa, chốt trước khi chạy

**Dữ liệu.** Cohort ngoài, ma trận 30 cột họ gene, chín thuốc (mười thuốc trừ CIP, như mọi đợt từ AV).

**Giữ lại một serovar.** Tám vòng: huấn luyện trên bảy serovar, đo trên serovar còn lại. Trong mỗi
vòng, C được chọn bằng CV 5 phần **chỉ trong bảy serovar huấn luyện**, tiêu chí F1 ở ngưỡng 0,5, trên
lưới C thuộc {0,01; 0,03; 0,1; 0,3; 1; 3; 10} cho cả L1 và L2 (`liblinear`, `max_iter=5000`,
`random_state=0`). Hạt hoán vị CV: 20261211.

**Bốn mốc so.** (a) danh mục máy của đợt AV ở mức allele; (b) danh mục sửa cộng `blaFOX` ở mức họ;
(c) danh mục gốc `canon.FAM_DRUG`; (d) mô hình học, L1 và L2, mỗi bên C chọn trung thực.

**Ô sai** = bỏ sót cộng báo nhầm, gộp chín thuốc, cộng dồn qua tám vòng giữ lại.

## Dự đoán, viết trước khi chạy

**BL1, phép chính.** Gộp tám vòng và chín thuốc, **danh mục máy có ít ô sai hơn** mô hình học tốt
nhất trong hai mô hình. Tin chừng 60 phần trăm.

**BL2.** Mô hình học có tỉ lệ **bỏ sót thấp hơn** nhưng tỉ lệ **báo nhầm cao hơn** danh mục máy. Tin
chừng 55 phần trăm.

**BL3.** Có ít nhất một serovar mà mô hình học ít ô sai hơn danh mục máy. Tin chừng 50 phần trăm.

**BL4.** Mô hình học ít ô sai hơn **danh mục gốc** (501 ô trong mẫu). Tin chừng 60 phần trăm.

**BL5 (được thông tin một phần từ đợt AG).** Anatum là serovar mà mô hình học sai nhiều ô nhất tính
theo tỉ lệ trên số ô có nhãn. Tin chừng 45 phần trăm.

**BL6.** L1 và L2, mỗi bên chọn C trung thực, chênh nhau không quá 20 phần trăm số ô sai gộp (vì chỉ
có 30 cột nên chuyện thưa không còn quan trọng). Tin chừng 60 phần trăm.

## Luật đọc kết quả, chốt trước

- BL1 đạt: câu "luật tra gene hơn mô hình học" đứng ở cohort thứ hai, trên tám serovar, với cùng đầu
  vào. Đây là chỗ dựa mạnh nhất dự án có cho câu ấy.
- BL1 trượt: câu ấy chỉ đúng ở cohort nội bộ với không gian accessory, và bản bàn giao phải viết hẹp
  lại đúng như thế.

## Phải báo dù kết quả thế nào

- Bảng tám vòng nhân bốn mốc: ô có nhãn, ô kháng, bỏ sót, báo nhầm, ô sai.
- C được chọn ở mỗi vòng cho mỗi phạt.
- Bảng theo thuốc cho mốc tốt nhất và cho danh mục máy.

## Không được nói

- Ma trận 30 cột là **đầu vào của chính luật**, nên đây là phép so "cùng thông tin", không phải phép
  so "mô hình với tất cả những gì bộ gen có".
- Giữ lại một serovar không phải giữ lại một quần thể độc lập: các serovar chia sẻ plasmid.
