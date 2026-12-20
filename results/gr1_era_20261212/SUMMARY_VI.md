# Đêm thứ hai mươi lăm: bảng tra không nhúc nhích theo ngưỡng, và phép hậu kiểm có giá đo được

Bốn đợt chốt trước trong `results/gr1_era_20261212/PREREGISTRATION_*.md` (DU, DV, DW, DX), tất cả viết trước khi chạy lượt nào. **16 dự đoán, 2 sai**; độ
tin trung bình 63,1 phần trăm dự báo 5,9 lần trượt, em trượt 2, tức lại dè dặt quá tay.

Đêm nay không đi tìm mô hình nữa. Hai mươi bốn đêm đã chốt: bảng tra là trần, phần sai còn lại phần lớn là nhãn, mức allele không giúp. Việc còn lại là
**siết lại chính bảng tra** và **đưa phép hậu kiểm thành thứ giao được**.

## Đợt DU: đổi cả bốn ngưỡng soát danh mục cũng không đổi được con số nào

Lưới 81 tổ hợp: `N_MIN` trong {5, 10, 20}, `P_SAI` trong {0,15, 0,25, 0,35}, `P_THIEU` trong {0,65, 0,75, 0,85}, `P_NEN` trong {0,15, 0,25, 0,35}.

| 81 tổ hợp ngưỡng | kết quả |
|---|---|
| số ô bỏ sót của luật ở cohort nội bộ | **38 ở cả 81 tổ hợp** |
| số ô báo nhầm | **11 ở cả 81 tổ hợp** |
| số danh mục khác nhau rút được | **2** |
| bốn chỗ đổi hiện tại (`AXO blaHERA`, `CIP gyrA`, `GEN aph`, `GEN ant`) | có ở **81 trên 81** |
| chỗ đổi duy nhất thay đổi theo ngưỡng | `NAL qnr`, 9 trên 81 |

- **Cả bốn dự đoán đạt.** Cùng với đợt DJ (rút lại mẫu 1.000 lần, biên độ bằng không), danh mục bền với **cả** phép lấy mẫu **lẫn** ngưỡng do em chọn.
- Báo cáo được phép trích con số của luật mà không cần nói về ngưỡng, với điều kiện chỉ nói về bảy thuốc chính.

## Đợt DV: cờ hậu kiểm vẫn chạy khi tra sang cohort khác, nhưng chạy nhờ nhóm trống gene

Cờ chéo: ô của cohort này, tra bản giống hệt ở cohort kia. Hai cohort không chung serovar nào nên **bỏ điều kiện cùng serovar**, và đó là khác biệt duy
nhất so với đợt DS.

| chấm ô ở | tra vào | tỉ lệ ô bị bật | bắt được ca bỏ sót | độ chính xác |
|---|---|---|---|---|
| ngoài cohort | nội bộ | 0,3496 | **0,5370** | 0,0111 |
| nội bộ | ngoài cohort | 0,6934 | **0,8947** | 0,0062 |
| ngoài cohort, chỉ bộ gen mang gene | nội bộ | 0,0081 | 0,1379 | 0,3438 |
| nội bộ, chỉ bộ gen mang gene | ngoài cohort | 0,0724 | 0,2000 | 0,0164 |

- **Cả bốn dự đoán đạt.**
- **Nhưng phải đọc kèm hai hàng dưới:** bản hạn chế cho bộ gen **có mang gene** sụp hẳn khi tra chéo (0,138 và 0,200 so với 0,655 và 0,600 khi tra trong
  cùng cohort). Nghĩa là cờ chéo chạy gần như hoàn toàn nhờ việc ghép hai bộ gen **cùng không mang gene nào**, một kiểu "giống hệt" rất yếu.
- Câu đúng để giao: cờ dùng được trong **kho của chính phòng xét nghiệm**; tra sang kho khác thì chỉ còn bắt được nhóm trống gene.

## Đợt DW: giá của phép hậu kiểm, và một cách xếp hạng không chạy

| số ô phải đo lại cho mỗi ô sai bắt được | mọi bộ gen | chỉ bộ gen có mang gene |
|---|---|---|
| ngoài cohort | **50,3** | **18,9** |
| nội bộ | 153,3 | **5,3** |

- **DW1, DW2, DW4 đạt.** Bản hạn chế rẻ hơn hẳn ở cả hai cohort; ở cohort nội bộ nó chỉ tốn 48 lần đo lại để bắt 9 ô sai.
- **DW3 trượt, và trượt hẳn:** em đề nghị xếp hạng ô bị bật theo **tỉ lệ nhãn thiểu số trong nhóm sinh đôi** rồi đo lại phần nhỏ nhất trước. Đo lại 25 phần
  trăm số ô chỉ lấy lại **5,8** phần trăm số ô sai ở cohort ngoài, tức tệ hơn đo ngẫu nhiên. Cách xếp hạng ấy không dùng được, và em bỏ nó.
- Câu đúng để giao: chạy cờ ở **bản hạn chế**, đo lại trọn nhóm bị bật, chừng 19 lần đo cho mỗi ô sai ở cohort ngoài và 5 lần ở cohort nội bộ.

## Đợt DX: bảng điểm vận hành, trước và sau khi lọc

Bootstrap theo bộ gen, 2.000 lần. Trích phần cohort ngoài **sau khi lọc** (bảng đầy đủ ở `dx_diem_van_hanh.csv`):

| ngoài cohort, sau khi lọc | n | kháng | bỏ sót | báo nhầm | tỉ lệ bỏ sót | khoảng 95 phần trăm | bỏ sót mỗi nghìn |
|---|---|---|---|---|---|---|---|
| AMP | 1.421 | 494 | 3 | 7 | 0,0061 | 0,0000 tới 0,0141 | 2,1 |
| AUG | 428 | 53 | 1 | 0 | 0,0189 | 0,0000 tới 0,0625 | 2,3 |
| AXO | 1.473 | 171 | 2 | 4 | 0,0117 | 0,0000 tới 0,0298 | 1,4 |
| CHL | 1.890 | 89 | 0 | 6 | 0,0000 | 0,0000 tới 0,0000 | 0,0 |
| FIS | 1.335 | 236 | 1 | 11 | 0,0042 | 0,0000 tới 0,0135 | 0,7 |
| FOX | 1.566 | 152 | 1 | 4 | 0,0066 | 0,0000 tới 0,0214 | 0,6 |
| TET | 1.340 | 826 | 2 | 8 | 0,0024 | 0,0000 tới 0,0063 | 1,5 |

- **DX1, DX2, DX4 đạt.** Trước khi lọc có 8 ô thuốc nhân cohort mà khoảng không chứa 0; sau khi lọc, ở cohort nội bộ **không còn ô nào**.
- **DX3 trượt:** thuốc có tỉ lệ bỏ sót cao nhất khác nhau giữa hai cohort (nội bộ AUG, ngoài cohort AXO).
- Sau khi lọc, ở cohort ngoài báo nhầm gộp (0,0054) nhỉnh hơn bỏ sót gộp (0,0049): hai loại lỗi đã về cùng một bậc.
- **Phải nói kèm:** bootstrap theo bộ gen không tính chuyện các bộ gen cùng dòng không độc lập, nên các khoảng này là **chặn dưới** của độ rộng thật.
