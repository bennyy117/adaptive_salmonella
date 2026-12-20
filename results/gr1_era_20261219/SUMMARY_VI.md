# Đêm thứ ba mươi hai (19/12/2026): cần gạt cuối cùng, và nó không chuyển được

Chốt trước: `PREREGISTRATION_EY.md`, `_EZ.md`, `_FA.md`, `_FB.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 16 phép thử thật, 8 sai.** Độ tin trung bình 59,8 phần trăm, dự báo 6,4 lần trượt.

## Câu hỏi của đêm nay

Đêm thứ ba mươi mốt chốt rằng không có gì bắt được ô báo nhầm **sau khi đã gọi**, nên cần gạt duy nhất còn lại là **thu hẹp danh mục**: bỏ bớt cặp
(thuốc, họ gene) để đổi ô báo nhầm lấy ô bỏ sót. Chưa đêm nào đo phép đổi ấy. Đêm nay đo, và câu trả lời là: phép đổi ấy **có lãi, nhưng không chuyển
được giữa hai quần thể**, nên nó không vào được bản giao.

## Đợt EY: chỉ đúng một cặp đáng bỏ, và nó không tốn gì

Bỏ từng cặp một trong 20 cặp, chấm lại trên đúng 7.742 ô của cohort ngoài:

| thuốc, họ gene | thêm ô bỏ sót | bớt ô báo nhầm | lãi ròng |
|---|---|---|---|
| AXO, blaHERA | 0 | 23 | **23** |
| AXO, blaSHV | 1 | 1 | 0 |
| AMP, blaOXA | 0 | 0 | 0 |
| AMP, blaCTX M | 21 | 0 | âm 21 |
| TET, tet | 836 | 10 | âm 826 |

Chỉ **một** cặp có lãi ròng dương, và nó **không thêm một ô bỏ sót nào**: trong 7.742 ô, không bộ gen kháng AXO nào cần blaHERA để được gọi đúng, còn
23 bộ gen mang blaHERA mà không kháng AXO thì bị gọi nhầm. Đây không phải phép đánh đổi mà em tưởng; đây là một phép xóa sạch.

EY1, EY2, EY3 đạt. **EY4 trượt**: em đoán không cặp nào một mình giảm hơn 20 ô, mà cặp này giảm 23.

## Đợt EZ: trần của cách thu hẹp là một bước

Thuật toán tham lam bỏ **(AXO, blaHERA)** rồi **dừng ngay**: 100 ô sai xuống **77**, giảm 23 phần trăm. Không cặp nào khác còn lãi dương. EZ1, EZ2, EZ3
đạt; **EZ4 trượt** (báo nhầm còn 48, không dưới một nửa của 71).

Con số 77 ấy là **chặn trên trong mẫu**, vì cặp bị bỏ được chọn trên chính dữ liệu đang chấm.

## Đợt FA: và nó không chuyển được, đây là kết quả của đêm

| chấm ở | nền | thu hẹp trong mẫu | thu hẹp học ở cohort kia |
|---|---|---|---|
| cohort ngoài, 7.742 ô | 100 | 77 (lãi 23) | **117 (lỗ 17)** |
| cohort nội bộ, 8.078 ô | 49 | 48 (lãi 1) | **49 (lãi 0)** |

- Tham lam học ở cohort **nội bộ** bỏ **(AMP, blaHERA)**, đáng đúng **1** ô.
- Tham lam học ở cohort **ngoài** bỏ **(AXO, blaHERA)**, đáng **23** ô.
- Hai tập **không chung một cặp nào**.
- Đem tập học ở nội bộ sang cohort ngoài thì ô sai đi từ 100 lên **117**, vì blaHERA ở cohort ngoài thật sự gánh kháng AMP cho 17 bộ gen.
- Đem tập học ở ngoài sang cohort nội bộ thì **không đổi gì**, vì danh mục nền của cohort nội bộ vốn đã bỏ (AXO, blaHERA) từ bản sửa tháng trước.

**FA1, FA2, FA4 trượt; FA3 đạt.** Em đoán phép thu hẹp chuyển được ít nhất một chiều. Không chiều nào.

Điều đáng nói nhất: cùng một họ gene **blaHERA**, nhưng ở hai cohort nó phải bị bỏ khỏi **hai thuốc khác nhau**, và ở mỗi nơi thì việc bỏ nó khỏi thuốc
kia lại gây hại. Đó không phải chuyện danh mục thừa; đó là chuyện **cùng một gene làm việc khác nhau ở hai quần thể khác nhau**.

## Đợt FB: chạy cả quy trình với danh mục chuyển sang

| danh mục dùng ở cohort ngoài | ô sai trước | đo lại | ô sai bắt được | ô sai còn lại | tỉ lệ bắt | giá |
|---|---|---|---|---|---|---|
| nền (soát ở nội bộ) | 100 | 265 | 21 | 79 | 0,2100 | 12,6 |
| thu hẹp học ở nội bộ, chuyển sang | 117 | 265 | 21 | **96** | 0,1795 | 12,6 |
| thu hẹp học ở ngoài, trong mẫu | 77 | 265 | 21 | **56** | 0,2727 | 12,6 |

- **FB1 trượt** (tin 65): 96 ô sai còn lại, không dưới 79.
- **FB2 trượt** (tin 55): tỉ lệ bắt **giảm** xuống 0,1795.
- **FB3 trượt** (tin 62). Em đoán giá **tăng** trên 12,6 vì cờ không đọc danh mục nên ngân sách không đổi trong khi số ô bắt được sẽ giảm. Số ô bắt được
  **không đổi**: đúng 21 ở cả ba danh mục, nên giá y hệt 12,619 ở cả ba. Thuật toán chấm cho "đạt" vì 12,619 lớn hơn mốc 12,6 em viết, nhưng mốc ấy
  chính là con số nền đã làm tròn, nên em **chấm trượt**: đại lượng không hề đổi. Đây là lỗi của bản chốt, không phải của dữ liệu.
- **FB4 đạt** (tin 50).

Hàng cuối bảng là hàng đáng đọc: nếu được soát danh mục **trên chính quần thể sẽ áp dụng**, quy trình kết thúc ở **56** ô sai thay vì 79, tức tốt hơn 29
phần trăm. Nhưng đó đúng là thứ không làm được khi chuyển sang quần thể mới, vì muốn soát thì phải có nhãn của chính quần thể ấy.

## Em đoán sai ở đâu

- **FA1, FA2, FA4:** em cho rằng danh mục có những cặp "thừa" theo nghĩa phổ quát, nên bỏ ở đâu cũng tốt. Thực tế mỗi cohort có cặp thừa **của riêng nó**,
  và chúng không giao nhau. Lẽ ra em phải chốt rõ hơn một dự đoán cho khả năng "không chuyển được chiều nào", vì nó là khả năng thật.
- **FB1, FB2:** hệ quả trực tiếp của FA, em đã chốt chúng trước khi biết FA.
- **FB3:** em đặt mốc so sánh bằng chính con số nền đã làm tròn, nên phép thử hóa ra nhạy với chữ số thập phân thứ hai thay vì với điều em muốn hỏi. Mốc
  phải là "đổi hay không đổi", không phải một con số làm tròn.
- **EY4, EZ4:** hai lần đánh giá thấp một hiệu ứng có thật.

## Kết luận của đêm

Cần gạt cuối cùng **có tồn tại nhưng không dùng được**. Trên cohort ngoài, bỏ đúng một cặp (AXO, blaHERA) cắt được 23 phần trăm số ô sai mà không mất một
ô bỏ sót nào. Nhưng cặp đáng bỏ của cohort này không phải cặp đáng bỏ của cohort kia, và đem nhầm sang thì hại 17 ô. Không có danh mục "hẹp hơn và đúng
hơn" theo nghĩa phổ quát.

Vậy câu cho bản giao là: **soát danh mục trên chính quần thể sẽ áp dụng, nếu có nhãn của quần thể ấy**; nếu không có thì dùng danh mục nền và chấp nhận
báo nhầm, vì mọi cách sửa thử trong hai đêm vừa rồi đều không chuyển được. Đây là điều treo số 37 và nó đóng với câu trả lời "không".

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` chạy **925 phép kiểm** và in `TAT CA KHOP` cho đêm này.

> **Ghi chú thêm ngày 20/12/2026.** Tệp console của đêm này bị một lần chạy nhầm ghi đè khi em quên đổi đường dẫn đầu ra. Bản chạy còn giữ
> được là của đêm thứ ba mươi ba, `results/gr1_era_20261220/verify_console.txt`, và nó bao gồm **toàn bộ** phép kiểm của đêm này cùng với
> phép kiểm mới. Con số 925 ở trên là con số của lần chạy gốc, đã ghi lại trong nhật ký lúc ấy. Khối của đêm này đếm lại ô sai bằng vòng lặp viết riêng trên từng thuốc
thay vì gọi `hepdm.dem_sai`, và kiểm thẳng rằng bỏ (AXO, blaHERA) cho ra 29 ô bỏ sót với 48 ô báo nhầm, còn chuyển phép bỏ của cohort nội bộ sang thì cho
46 và 71. Console: `results/gr1_era_20261219/verify_console.txt`.

Một việc về cách chạy: lần chạy đầu bị giết giữa chừng mà không kịp xả bộ đệm nên tệp console chỉ có cảnh báo. Nay chạy bằng `python -u` qua một tệp
`.cmd` có ghi `RC=` ở cuối, để lần sau phân biệt được giữa "đang chạy" và "đã chết".
