# Đêm thứ hai mươi ba: em tấn công bảng tra, nó đứng; và lời giải thích của đêm qua bị chính em bác

Năm đợt chốt trước trong `results/gr1_era_20261210/PREREGISTRATION_*.md` (DJ, DK, DL, DM, DN), tất cả viết trước khi chạy lượt nào. **20 dự đoán, 11 sai**,
đêm tự tin quá tay: độ tin trung bình 60,5 phần trăm dự báo 7,9 lần trượt, em trượt 11.

> **Đính chính đêm thứ hai mươi hai.** Hôm qua em viết, ở đợt DI và trên deck 82, rằng mô hình "học cả băng gene" vì `floR` đi cùng `blaCMY` ở bảy serovar
> huấn luyện mà ở Infantis thì không. **Cách đọc ấy sai.** Đợt DK đêm nay đo thẳng bên trong mô hình: bộ gen chỉ mang `floR` cho xác suất **1,0000**, và
> `floR` cộng `blaCMY` cũng 1,0000, tức mô hình **không** cần `blaCMY`. Chỗ hỏng là một **tương tác hai họ**: `tet` cộng `aac` kéo điểm của `floR` từ 1,0000
> xuống 0,0001. Mục DK dưới đây viết đầy đủ.

## Đợt DJ: bảng tra vững qua phép lấy mẫu lại, và chỗ không vững nằm ngoài bảy thuốc chính

Rút lại 2.518 bộ gen cohort ngoài có hoàn lại, 1.000 lần, chạy đúng phép soát và phép sửa danh mục cũ, rồi chấm luật trên cohort **nội bộ**.

| chỗ đổi | kiểu | số lần trên 1.000 | thấy trên toàn cohort |
|---|---|---|---|
| AXO `blaHERA` | bỏ | 1.000 | có |
| CIP `gyrA` | bỏ | 1.000 | có |
| GEN `aph` | bỏ | 1.000 | có |
| GEN `ant` | thêm | 957 | có |
| NAL `qnr` | bỏ | 132 | không |
| CIP `qnr` | bỏ | 6 | không |

- **DJ1, DJ3, DJ4 đạt.** Cả bốn chỗ đổi lặp lại ở 95,7 tới 100 phần trăm số lần rút. Và luật trên cohort nội bộ, bảy thuốc chính: **bỏ sót 38 ở cả 1.000
  lần, báo nhầm 11 ở cả 1.000 lần**, biên độ đúng bằng **không**.
- **DJ2 trượt:** em đoán ít nhất ba cặp khác sẽ đổi ở từ 5 phần trăm trở lên; chỉ có một, `NAL qnr` ở 13,2 phần trăm.
- **Phần làm sau** (`part_dj_muoi_thuoc.py`): chấm trên cả mười thuốc thì biên độ bỏ sót là **12 ô** và báo nhầm **19 ô**, và **toàn bộ** chỗ ấy nằm ở ba
  thuốc CIP, NAL, GEN. Bảy thuốc chính không nhúc nhích. Ba thuốc kia đều đã có điều treo riêng (nhãn CIP không dùng được, ngưỡng GEN chưa chốt).
- Đọc theo luật đã chốt: **bảng tra vững**, và mọi câu so luật với mô hình trong hai mươi hai đêm đứng nguyên ở bảy thuốc chính.

## Đợt DK: không phải băng gene, mà là một tương tác hai họ

Chạy lại hai ô của đợt DI có lưu checkpoint; cả hai cho lại **đúng** con số cũ (AMP Infantis 0,9746, CHL Infantis 0,5787). Rồi dò bằng bộ gen tổng hợp.

| mô hình CHL bỏ Infantis, bộ gen tổng hợp | xác suất |
|---|---|
| chỉ `floR` | **1,0000** |
| `floR` cộng `blaCMY` | 1,0000 |
| `floR` cộng `aac` cộng `aadA` | 1,0000 |
| `floR aph sul tet aac aadA`, hồ sơ Infantis điển hình | **0,0131** |

- **Cả bốn dự đoán trượt.** DK1 và DK2 trượt vì `floR` một mình đã đủ. DK3 trượt: thêm `blaCMY` vào bộ gen Infantis thật chỉ làm điểm tăng ở 62,2 phần trăm
  (trung vị 0,0001 lên 0,2239). DK4 trượt: ở mô hình AMP, `blaCTX M` một mình cho 0,9995.
- **Phần làm sau, tìm chỗ đàn áp** (`part_dk_dan_ap.py`): thêm **từng** họ một vào `floR`, chỉ **một** họ trong 29 kéo được xuống dưới 0,5 (`blaCARB`, mà
  Infantis không mang). Nhưng trong các tập con của hồ sơ Infantis, `floR tet aac` cho **0,0001**, còn bỏ `tet` ra thì 0,9991 và bỏ `aac` ra thì 0,9996.
  **Phải có cả `tet` lẫn `aac` mới đàn áp được `floR`.**
- **Vì sao** (`part_dk_to_hop.py`): trong bảy serovar huấn luyện, `tet` cộng `aac` có ở **150** bộ gen mà chỉ 6 kháng CHL (0,040), vì 147 trong số ấy không
  mang `floR`; còn `floR` không đủ cả hai thì 56 trên 57 kháng. Số bộ gen huấn luyện mang **cả ba** `floR tet aac` là **ba**. Ở Infantis thì đó là hồ sơ
  chính: 32 bộ gen, 29 kháng.
- Vậy đây vẫn là chuyện **hiếm**, nhưng hiếm của một **tổ hợp**, không phải của một gene; và nó hỏng nặng vì có một quy luật học được khác (`tet aac` thì
  nhạy) đè lên. Điều ấy nối thẳng với đợt DH đêm qua.

## Đợt DL: bỏ ngẫu nhiên họ gene chữa được CHL, nhưng làm hỏng AMP

Bỏ mỗi họ bộ gen mang với xác suất 0,3 khi huấn luyện, rút lại mỗi epoch, **không dùng danh mục**; mười sáu ô như đợt DI.

| bỏ sót kỳ vọng ở ngân sách của luật | đợt DI, không bỏ | đợt DL, bỏ 0,3 |
|---|---|---|
| AMP, tám serovar | 12,0 | **19,0** |
| CHL, tám serovar | 26,0 | **12,0** |
| gộp | 38,0 | **31,0** |
| CHL ở Infantis, diện tích ROC | 0,579 | **0,973** |

- **DL1, DL2, DL4 đạt.** Phép bỏ ngẫu nhiên xóa đúng quy luật giả `tet aac thì nhạy`, nên CHL ở Infantis từ 0,579 lên **0,973** và CHL gộp từ 26,0 xuống
  12,0.
- **DL3 trượt:** AMP đi từ 12,0 lên 19,0. Bỏ ngẫu nhiên cũng bỏ cả gene cơ chế, nên nó thêm nhiễu ở chỗ tín hiệu là **một** gene.
- Gộp lại 38,0 xuống 31,0, vẫn xa 13 của luật. Đây là một **cuộc đổi**, không phải phép chữa: nó chữa bệnh tương tác và làm nặng bệnh gene đơn.

## Đợt DM: ở đúng chỗ luật hỏng, không có gì học được

Giữ các bộ gen **luật gọi âm**, huấn luyện L1 trên nhóm ấy của cohort **nội bộ**, kiểm trên nhóm ấy của cohort **ngoài**.

| thuốc | ca kháng trong nhóm luật âm, nội bộ | ngoài cohort | diện tích ROC ngoài mẫu | bắt được ở ngân sách |
|---|---|---|---|---|
| AMP | 12 | 11 | 0,440 | 0 |
| FIS | 7 | 11 | 0,614 | 0 |
| TET | 9 | 19 | 0,428 | 0 |

- **DM1 và DM3 đạt.** Gộp ba thuốc đủ điều kiện, diện tích ROC 0,481, tức **dưới mức may rủi**, và ở ngân sách bằng số ca kháng nó bắt được **0 trên 41**.
- **DM2 trượt** (không thuốc nào đạt 0,70). **DM4 trượt**: họ mạnh nhất là `tet` ở cả AMP lẫn FIS.
- Đọc theo luật đã chốt: **nhóm luật hỏng không học được từ 30 họ gene**, nên bảng tra là **trần** của cách tiếp cận này. Đó là câu kết cho hai mươi ba đêm
  so sánh.

## Đợt DN: đường cong cỡ trên chính cohort ấy bị dao động chạy chứ không phải cỡ

| cỡ tập huấn luyện | 100 | 250 | 500 | 1.000 | đủ |
|---|---|---|---|---|---|
| AMP, bỏ sót kỳ vọng gộp tám serovar | 37,9 | 34,0 | **49,0** | 20,0 | 12,0 |

- **DN4 đạt** (không cỡ nào xuống dưới 11 của luật). **DN1, DN2, DN3 trượt.**
- Chỗ 49,0 ở cỡ 500 đến **trọn vẹn từ một ô**: Kentucky đi 0, 0, **21**, 0, 0 qua năm cỡ. Một lần rút tập huấn luyện làm sập hẳn một serovar.
- **Lỗi thiết kế của em:** tệ chốt trước chỉ cho **một** hạt mỗi cỡ, nên đường cong này đo dao động chạy nhiều hơn đo cỡ. Đáng lẽ phải ba hạt mỗi cỡ, đúng
  như đợt CZ đã làm. Em ghi vào đây chứ không sửa tệ chốt trước.
