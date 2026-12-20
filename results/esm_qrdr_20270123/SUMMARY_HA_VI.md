# Đợt HA: beta lactamase không chạy được, và đợt GZ phải rút phần lớn

Chạy 14/12/2026 (giờ thật, đã chạy `date`). Đợt này bắt đầu từ việc thầy bảo chạy ý tưởng trên allele
beta lactamase, và kết thúc ở hai chỗ khác hẳn dự tính. **Không có tiền đăng ký**, vì đây là đợt kiểm dữ
liệu và sửa lỗi, không có dự đoán nào; mọi con số dưới đây là mô tả hoặc đếm.

## Câu một dòng

Beta lactamase **không chạy được trên cohort này** vì cả hai cohort chỉ có 19 allele beta lactamase riêng
biệt và mỗi họ bị một allele chiếm gần hết; và khi đi tìm MIC để chạy, em phát hiện **đích MIC của đợt GZ
đêm qua bị nhiễm dự đoán của một mô hình**, nên phần lớn đợt GZ phải rút.

## 1. Vì sao beta lactamase không chạy được

Em đã đề xuất hướng này cuối đêm qua dựa trên số allele trong **cơ sở dữ liệu tham chiếu** NCBI, và đó là
một lỗi đếm: trong **cohort của dự án** thì không có. Đếm trên `unified_raw_calls.csv`, 3.685 bộ gen cả
hai cohort, không lọc tần suất:

| họ | allele riêng biệt trong cohort | allele riêng biệt trong CSDL tham chiếu | allele chiếm đa số |
|---|---:|---:|---|
| blaTEM | 4 | 234 | `blaTEM-1` 384 trên 403 |
| blaCMY | 2 | 219 | `blaCMY-2` 228 trên 253 |
| blaCTX-M | 5 | 267 | `blaCTX-M-65` 49 trên 54 |
| blaCARB | 1 | — | `blaCARB-2` 119 trên 119 |
| blaHER | 1 | — | `blaHER-3` 24 trên 24 |
| blaOXA | 2 | 1.444 | 1 và 1 |
| blaSHV | 1 | 216 | `blaSHV-12` 3 trên 3 |

Tổng **19** allele beta lactamase riêng biệt. Đa dạng thay thế **bên trong** một họ gần như bằng không:
`blaTEM` có 4 biến thể với n lần lượt 384, 14, 4, 1. Phép bỏ một thay thế cần ít nhất ba thay thế có đủ
bộ gen, và không họ nào đạt.

**Bài học, và nó lặp lại đúng điều ghi trong sổ phương pháp:** mọi cỡ mẫu hay số nhóm nêu trong một đề
xuất phải có một dòng chứng minh dữ liệu cung cấp được, **trước khi** đề xuất. Em viết khuyến nghị
beta lactamase cuối đêm qua mà không đếm, đúng một đêm sau khi chính em chép lại quy tắc ấy vào tiền
đăng ký GZ.

## 2. Lỗi nặng hơn: đích MIC của đợt GZ bị nhiễm

Bảng `genome_amr` của BV-BRC có hai loại dòng cho cùng một bộ gen và cùng một thuốc:

| | `evidence` | `laboratory_typing_method` | kiểu viết giá trị | n (CIP) |
|---|---|---|---|---:|
| đo thật | `Laboratory Method` | Broth dilution, Agar dilution... | `<=0.015`, `=0.03`, có dấu kiểm duyệt | 2.738 |
| **dự đoán** | `Computational Method` | rỗng | `0.015625`, `0.03125`, phân số nhị phân chính xác | 5.330 |

Loại thứ hai là **đầu ra của `MIC XGBoost Model`**, chính mô hình của BV-BRC. Tệp cache
`raw_ast.json` mà đợt GZ đọc **không có cột `evidence`**, nên em lấy trung vị của cả hai làm đích.
Xác nhận trên API sống (`ha_kiem_nguon.py`, 40 bộ gen, 131 dòng): 80 dòng không có phương pháp **đều** là
Computational Method, 51 dòng có **đều** là Laboratory Method, tách hoàn hảo.

Mô hình ấy khớp phòng thí nghiệm **62,3 phần trăm**: trên 1.701 bộ gen có cả hai, 1.060 khớp, 638 lệch
đúng một bậc, và một bộ lệch **8 bậc**. Nên câu "874 bộ gen có hai bản ghi lệch nhau một bậc" của đêm qua
không phải chuyện độ lặp lại của kháng sinh đồ; nó là **sai số của một mô hình dự đoán**.

Đường ống nhãn của chính dự án không dính lỗi này: `code/gr1_residual/part_d.py` lọc đúng
`evidence == "Laboratory Method"`, dựng khoảng `lo`/`hi` từ dấu kiểm duyệt, và còn có sẵn tệp
`d3_machine_vs_new_lab.csv` so máy với phòng. **Đợt AS và mọi nhãn của dự án đứng nguyên.**

## 3. Chạy lại trên MIC đo thật, và vì sao câu hỏi không trả lời được

| | bộ gen có MIC đo thật | gọi được cả gyrA và parC | trong đó **mang đột biến QRDR** | thang đo |
|---|---:|---:|---:|---|
| ciprofloxacin | 1.718 | 1.701 | **16** | 0,0078 tới **1,0**; 1.340 trên 1.718 bị chặn dưới `<=` |
| nalidixic acid | 1.724 | 1.702 | **22** | 1 tới 64; **19 bộ bị chặn trên `>`** |

Hai mẫu số ấy khác nhau và phải nói rõ cái nào: đường tính lại trong `verify.py` bắt được đúng chỗ em
lẫn chúng (1.718 so với 1.701, 1.724 so với 1.702), cộng một tỉ lệ em **viết ra mà chưa tính** (0,788 so
với 0,779). Đó là lỗi "chép số từ bản tóm tắt thay vì từ console" đã ghi trong sổ phương pháp, lặp lại.

Hai thuốc hỏng theo **hai chiều ngược nhau**, và đó là lý do cấu trúc:

- **CIP có phân giải nhưng gần như không đo trên bộ gen đột biến.** Chỉ 16 bộ, ba thay thế: D87G 1 bộ
  (0,0625), D87Y 8 bộ (0,125 tới 0,25), S83F 7 bộ (0,25 tới 1,0). MIC đo thật cao nhất của **cả cohort**
  là 1,0 mg/L.
- **NAL có đo trên bộ gen đột biến nhưng hết thang.** 22 bộ, mà **16 bộ ghi `>32`**, tức đụng trần panel:
  D87Y 9 trên 10 bị chặn, S83F 7 trên 7 bị chặn. Nền của bộ gen kiểu dại là 4,0.

Nghĩa là panel CMV của NARMS được thiết kế để **gọi lớp theo ngưỡng lâm sàng**, không phải để đo một đột
biến nâng MIC lên bao nhiêu lần. Đây đúng là chuyện sổ bẫy dữ liệu đã ghi cho cohort nội bộ ("kiểm duyệt
ở trần panel, không có dấu lớn hơn"), chỉ khác là ở cohort ngoài thì dấu `>` **có** được ghi.

Chạy lại CV lồng nhau trên 16 bộ gen có MIC CIP đo thật, chỉ để ghi lại, **không đọc như một phép thử**:

| đặc trưng | chiều | RMSE bỏ một thay thế |
|---|---:|---:|
| B2 one-hot | 3 | 1,589 |
| **B0 sàn hằng số** | **0** | **1,598** |
| B1 luật đếm | 1 | 1,598 |
| B4 lý hoá | 4 | 1,879 |
| V1_mut ESM-2 | 320 | 2,044 |
| V1_non ESM-2 | 320 | 3,326 |

Không đặc trưng nào hơn sàn hằng số quá 0,01 bậc, tức **không gì dự đoán được gì**, đúng như n bằng 16
và ba thay thế thì phải thế.

## 4. Cái gì của đợt GZ còn đứng

- **Lỗi neo của bộ trích QRDR cũ**: cửa sổ neo của vị trí 87 chứa vị trí 83, nên **119 trên 119** bộ gen
  đột biến `gyrA` 83 mất `gyrA_87` và **73 trên 73** bộ đột biến `parC` 80 mất `parC_84`. Gọi lại trên cả
  chiều dài protein thu hồi **80 bộ gen mang hai đột biến `gyrA`** mà bảng `n_qd` của đợt AS in là 0.
- **GZ5**: 99,9 phần trăm trong 9.625 thay thế ngoài QRDR cách túi gắn thuốc từ 15 Å, trung vị 59 Å.
- **GZ6**: các thay thế `parC` chứng kiến áp đảo ở bộ gen nhạy NAL (T57S 1.233 nhạy so với 141 kháng).
- **Infantis D87Y và S83Y là hai dòng vô tính khác nhau** (k-mer nhiễm sắc thể, giữa nhóm gấp 2,18 lần
  trong nhóm, hoán vị p 0,0005).
- Hai bộ gen kháng NAL (`28901.24543`, `590.14817`) **không có một thay đổi axit amin nào** trên cả bốn
  tiểu đơn vị topoisomerase.

Tất cả đều không dính tới MIC, nên đính chính không chạm tới chúng.

## 5. Kết luận cho thầy

Ý tưởng mã hoá SNP bằng ESM-2 **không kiểm được trên bộ dữ liệu này**, và lý do đo được chứ không phải
phỏng đoán: với quinolone thì chỉ có sáu thay thế và MIC đo thật hoặc hết phân giải (CIP, trần 1,0) hoặc
hết thang (NAL, 16 trên 22 bộ đụng `>32`); với beta lactamase thì cả cohort chỉ có 19 allele và mỗi họ bị
một allele chiếm gần hết. Muốn kiểm thì phải đổi **bộ dữ liệu**, không phải đổi mô hình: cần một bộ có
MIC đo thật chưa bị kiểm duyệt trên hàng chục thay thế riêng biệt của cùng một protein. Những bộ như vậy
tồn tại trong y văn về đột biến điểm, nhưng không nằm trong dự án này.

## 6. Tệp

Mã: `code/gr1_esm/ha_kiem_nguon.py` (xác nhận nguồn trên API sống), `ha_chay_lai.py` (chạy lại trên MIC
đo thật). Dữ liệu: `ha_long_nhau_mic_phong.csv`. Đính chính nằm ở đầu `SUMMARY_VI.md`.
