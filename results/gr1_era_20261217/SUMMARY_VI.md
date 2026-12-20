# Đêm thứ ba mươi (17/12/2026): chạy cả quy trình giao trên cohort ngoài, đợt EQ tới ET

Chốt trước: `PREREGISTRATION_EQ.md` tới `_ET.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 15 phép thử thật, 4 sai.** Độ tin trung bình 59,5 phần trăm, dự báo 6,1 lần trượt.

## Câu hỏi của đêm nay

Đêm thứ hai mươi bảy chạy quy trình giao theo đúng thứ tự thời gian và cho con số đẹp: bảy năm, 23 lần đo lại trên 1.379 ô, ô sai từ 15 xuống 9. Nhưng
cohort nội bộ chỉ có **một serovar**. Đêm thứ hai mươi tám lặp lại được phần mô tả ở cohort ngoài nhưng không chạy quy trình. Cohort ngoài có 2.463 bộ
gen có năm thu thập, tám serovar, trải từ 2002 tới 2024. Đây là phép thử thật của thứ dự án sắp giao, và nó cho con số xấu hơn hẳn.

**Một điều quan trọng về cách chấm.** Danh mục dùng ở đây soát trên **cohort nội bộ** rồi áp sang cohort ngoài. Mọi đêm trước đều dùng danh mục soát trên
chính cohort ngoài, và nếu làm thế ở đây thì đó là rò rỉ: ta sẽ chấm một luật trên chính dữ liệu đã dạy nó. Giá của việc làm cho đúng là 100 ô sai thay vì
77 ô sai của bản trong mẫu. Mọi con số dưới đây là của bản không rò rỉ.

## Đợt EQ: cờ hậu kiểm chạy được, và rẻ

| | cohort nội bộ (đêm 27) | cohort ngoài (đêm nay) |
|---|---|---|
| ô được chấm | 1.379 | 7.742 |
| tỉ lệ ô bị đánh dấu | 0,0167 | 0,0342 |
| ca luật bỏ sót bắt được | 14 trên 16 | 17 trên 29 |
| giá, lần đo lại mỗi ô sai | 3,8 | 12,6 |

Cả bốn dự đoán đạt: bắt **58,6 phần trăm** ca bỏ sót (cần từ 50), bật **3,42 phần trăm** số ô (cần dưới 40), giá **12,6** (cần trên 3,8), và **6 trên 8**
serovar bắt được ít nhất một ô sai (cần từ 6, sát ngưỡng).

## Đợt ER: nhưng cả quy trình thì yếu hơn hẳn

| chạy đủ bảy bước | nội bộ | ngoài |
|---|---|---|
| ô sai trước | 15 | 100 |
| lần đo lại | 23 | 265 |
| ô sai còn lại | 9 | 79 |
| cắt | 0,4000 | **0,2100** |

- **ER1 trượt** (tin 70): em đoán cắt được ít nhất 30 phần trăm; thực tế **21,0**.
- **ER2 đạt** (tin 60): số lần đo lại là 3,42 phần trăm số ô, dưới 10.
- **ER3 đạt** (tin 55): mức cắt nhỏ hơn 0,4000 của nội bộ.
- **ER4 trượt** (tin 50): **không serovar nào** đủ ngưỡng kết thúc sạch. Mức cắt theo serovar đi từ 0,40 (Kentucky) xuống 0,00 (Newport, Infantis).

**Vì sao yếu hơn.** Tách ra thì thấy ngay: cờ bắt **17 trên 29** ô bỏ sót (0,586) nhưng chỉ **4 trên 71** ô báo nhầm (0,056). Cohort ngoài có nhiều ô báo
nhầm hơn hẳn vì danh mục nội bộ gọi kháng quá tay ở các serovar khác, và phép hậu kiểm sinh đôi vốn không được thiết kế để bắt loại lỗi ấy. Ở cohort nội
bộ, ô báo nhầm chỉ có 11 trên 49 ô sai; ở cohort ngoài là 71 trên 100.

## Đợt ES: điều kiện serovar vẫn đáng giữ, vì nó không mất gì

| bản | ô đánh dấu | tỉ lệ | ô sai bắt được | giá |
|---|---|---|---|---|
| cùng serovar | 265 | 0,0342 | 21 | 12,6 |
| bỏ điều kiện serovar | 348 | 0,0449 | **21** | 16,6 |

- **ES1 trượt** (tin 70): em đoán số ô đánh dấu tăng hơn 50 phần trăm; nó tăng **31,3**.
- **ES2 đạt** (tin 60): bỏ serovar bắt thêm **0** ô sai.
- **ES3 đạt** (tin 62): giá xấu đi, 12,6 lên 16,6.
- **ES4 trượt** (tin 55): 83 ô chỉ bản rộng đánh dấu, dưới ngưỡng 100 em đặt.

Kết luận thực dụng: giữ điều kiện serovar. Bỏ nó làm phải đo lại thêm 83 ô mà **không** bắt thêm được một ô sai nào.

## Đợt ET: ở cohort ngoài, soát lại hằng năm **có** giúp, và chỉ vì đúng một họ gene

- **ET1 đạt** (tin 55): danh mục cập nhật hằng năm cho **94** ô sai so với **100** của danh mục cố định. Em đã đổi chiều dự đoán so với đợt EH của đêm
  thứ hai mươi bảy, nơi câu trả lời là "không cần", và lần này đổi đúng.
- **ET2 đạt** (tin 55): tổng cộng **một** cặp (thuốc, họ gene) khác nhau giữa hai danh mục.
- **ET3 không phải phép thử** (tin 60): luật rỗng của chính bản chốt đòi từ 5 cặp trở lên; chỉ có 1 cặp.
- **ET4 đạt** (tin 50): bốn năm có danh mục cập nhật tốt hơn.

Cặp duy nhất ấy là **(AXO, blaHERA)**: danh mục soát trên cohort nội bộ giữ nó, còn phép soát trên kho ngoài thì bỏ. Toàn bộ chênh lệch 6 ô đến từ đúng
họ gene ấy. Nó cũng chính là cặp mà bản sửa danh mục tháng trước đã loại khi soát trên cohort ngoài, nên ba đường độc lập cùng chỉ vào một chỗ.

## Em đoán sai ở đâu

- **ER1 và ER4:** em mang kỳ vọng từ cohort một serovar sang cohort tám serovar mà không nghĩ tới chuyện **thành phần lỗi đổi**. Ở nội bộ, lỗi chủ yếu là
  bỏ sót, đúng loại mà phép hậu kiểm bắt được; ở ngoài, 71 trên 100 ô sai là báo nhầm, loại mà nó gần như không bắt. Lẽ ra phải đếm thành phần lỗi trước
  khi chốt mức cắt.
- **ES1 và ES4:** em đoán quá tay về độ rộng của bản bỏ serovar. Nó chỉ rộng thêm 31 phần trăm chứ không phải hơn một nửa.

## Kết luận của đêm

Quy trình giao **chạy được** trên cohort nhiều serovar, theo đúng thứ tự thời gian, với danh mục không rò rỉ. Nhưng nó cắt **21 phần trăm** số ô sai chứ
không phải 40, và tốn **12,6** lần đo lại mỗi ô sai chứ không phải 3,8. Lý do nằm ở chỗ nó là một phép kiểm cho **ô bỏ sót**: nó bắt 58,6 phần trăm loại
ấy và 5,6 phần trăm ô báo nhầm.

Bản giao phải viết đúng như thế, kèm cả hai cặp số, và kèm câu rằng ở nơi danh mục phải chuyển sang quần thể khác, phần lỗi báo nhầm sẽ lớn lên và phép
hậu kiểm sẽ kém hiệu quả theo.

> **Hiệu chỉnh, thêm vào cùng đêm.** Bản chốt trước viết "mọi năm có ít nhất một ô, trừ năm nhỏ nhất". Mã chấm lần đầu lấy năm nhỏ nhất trong **mọi bộ
> gen có năm** (1949) thay vì năm nhỏ nhất **có ô** (1969), nên giữ lại 4 ô của 1969. Phép tính lại độc lập bắt được chỗ ấy. Đã sửa: tổng ô là **7.742**
> chứ không phải 7.746. Bốn ô ấy không phải ô sai và không bị đánh dấu, nên **không một con số nào khác đổi**, kể cả ở bốn chữ số thập phân.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **878 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này dựng lại toàn bộ phép chấm bằng một bảng dài một dòng mỗi
ô rồi groupby, thay cho vòng lặp lồng của `ngoai30.py`, và chính nó **bắt được một chỗ sai thật**: mã chấm lần đầu loại năm nhỏ nhất trong mọi bộ gen có
năm (1949) thay vì năm nhỏ nhất có ô (1969), nên giữ thừa 4 ô. Đã sửa, tổng ô là 7.742, và không con số nào khác đổi. Console:
`results/gr1_era_20261217/verify_console.txt`.
