# Tiền đăng ký đợt GW, đêm thứ sáu mươi lăm: các ô bỏ sót có mang đột biến mất chức năng ở bơm đẩy hay porin không

Viết **12:37 giờ máy ngày 23/01/2027** (giờ dự án; đồng hồ thật 00:37 ngày 13/12/2026), **sau** khi chạy xong hiệu chuẩn trên ba đối chứng
dương thật (console ở `gw_hieu_chinh_console.txt`, chạy xong 00:36) và **trước khi** chạy bất kỳ lượt nào của cohort.

## Câu hỏi

Bài nói: ở 74 trên 86 ô bỏ sót soi được, gene kháng của lớp thuốc **vắng trong chính ADN đã giải trình tự**. Phản bác còn sống là **cơ chế
ngoài danh mục**. Đêm 58 tìm trong chú giải CARD của bản lắp ráp và không thấy ứng viên; đêm 60 đang soi ở mức protein. Cả hai đều chỉ tìm
**họ hàng của gene mắc phải**.

Nhưng cơ chế kháng **không mắc phải** quen thuộc nhất ở Salmonella không phải là một gene lạ, mà là **mất chức năng** một gene điều hoà sẵn có:
hỏng `ramR` hay `acrR` hay `marR` thì bơm AcrAB-TolC được mở, kéo theo tetracycline, chloramphenicol và một phần beta-lactam; hỏng `ompF`,
`ompC` hay `ompD` thì porin đóng bớt, giảm beta-lactam vào tế bào. Đó đúng là bốn lớp thuốc của bài. Chưa đêm nào trong dự án nhìn vào đấy.

## Phép đo và hiệu chuẩn, đã chạy xong trước khi khoá ngưỡng

`code/gr1_era/doc_tho_locus.py`: dựng lại trình tự bảy cửa sổ nhiễm sắc thể từ đọc thô bằng k-mer 21 **duy nhất trong toàn bộ LT2**, định vị
mỗi đọc bằng đường chéo, rồi gọi base đồng thuận. Toạ độ CDS **không** lấy từ trường `start`/`end` của BV-BRC (lệch 1 tới 3 base tuỳ gene) mà
lấy chính trình tự CDS qua `/api/feature_sequence` rồi tìm khớp đúng chuỗi trong LT2; cả mười CDS đã kiểm: có mã mở đầu, không mã dừng giữa,
mã dừng đúng cuối.

**Đối chứng dương thật** (ba bộ gen công khai mà AMRFinderPlus đã ghi sẵn một thay đổi ở `ramR`, không bộ nào nằm trong cohort của phép thử):

| Bộ gen | Chú giải ghi | Phép của em tìm được | Khớp |
|---|---|---|---|
| GCA_015919205.1 (Typhimurium) | `ramR_T50P` | thay axit amin **T50P** | đúng |
| 192955.92 (Kentucky) | `ramR_L74RfsTer9` | lệch khung +1 quanh **codon 74** | đúng |
| 28901.814 | `ramR_T57HfsTer89` | lệch khung −1 quanh **codon 56** | lệch một codon |

**Ba trên ba.** Và quan trọng không kém là **độ đặc hiệu**: trên bộ gen **cùng serovar với tham chiếu** (Typhimurium), phép đo cho **không một
dương tính giả nào** trên cả mười gene, không một SNP điều hoà nào, không một sự kiện nào đạt ngưỡng. Trên hai bộ gen **khác serovar**, nó cho
nhiều điểm gãy và indel ở `ompC` và `ompD` — đó là phân kỳ thật giữa serovar so với LT2, không phải mất chức năng.

**Vì vậy đợt này chỉ chạy trên cohort nội bộ (toàn Typhimurium).** Đây là giới hạn do hiệu chuẩn quyết định, không phải chọn sau khi thấy kết
quả.

## Tập chạy, chốt trước

46 bộ gen Typhimurium, mỗi bộ **600.000 đọc đầu** của R1:

- **17 bộ gen có ô bỏ sót** loại "gene vắng trong đọc thô" (34 ô).
- **19 bộ gen sinh đôi không kháng** (đối chứng âm, cùng tập allele, nhãn không kháng cho chính thuốc ấy).
- **10 bộ gen `dung_khang`** (kháng và luật gọi đúng) làm đối chứng dương cho chất lượng đọc.

## Định nghĩa, chốt trước

- **Gene soi được**: độ sâu trung vị của CDS từ **10** trở lên **và** từ **90 phần trăm** chiều dài CDS có độ sâu từ 4 trở lên. Gene không đạt
  thì bị loại khỏi mọi phép đếm của bộ gen ấy.
- **Mất chức năng (LOF)** của một trong bảy gene `ramR`, `acrR`, `marR`, `soxR`, `ompF`, `ompC`, `ompD`, là có **ít nhất một** trong:
  (a) indel **lệch khung** (độ lệch không chia hết cho 3) bên trong CDS, từ **5 đọc** trở lên **và** từ **20 phần trăm** độ sâu tại chỗ;
  (b) **mã dừng sớm** trước 90 phần trăm chiều dài protein;
  (c) **mất mã mở đầu**;
  (d) **điểm gãy** bên trong CDS, từ 5 đọc trở lên và từ 20 phần trăm độ sâu tại chỗ.
- **SNP điều hoà**: base đồng thuận khác LT2 trong một trong bảy cửa sổ điều hoà đã liệt kê trong mã, ở chỗ độ sâu từ 4 trở lên.

## Dự đoán, chốt trước khi chạy

| Mã | Dự đoán | Độ tin |
|---|---|---|
| GW1 | Từ **85 phần trăm** số lượt trở lên có ít nhất **6 trên 7** gene soi được | 75 |
| GW2 | **Nhiều nhất 2** trong 17 bộ gen bỏ sót mang LOF ở bất kỳ gene nào trong bảy | 60 |
| GW3 | Tỉ lệ LOF ở nhóm bỏ sót **không cao hơn** nhóm sinh đôi không kháng (Fisher một phía **p từ 0,05 trở lên**) | 70 |
| GW4 | **Nhiều nhất 3** trong 17 bộ gen bỏ sót mang một SNP điều hoà mà **không** bộ sinh đôi nào mang | 55 |

**Luật rỗng:** nếu dưới **12** bộ gen bỏ sót hoặc dưới **12** bộ sinh đôi có từ 6 trên 7 gene soi được, thì GW2, GW3 và GW4 không phải phép thử.

## Cách đọc, chốt trước

- **GW2 và GW3 đạt**: đột biến mất chức năng ở bơm đẩy và porin **không** giải thích các ô bỏ sót. Cách đọc "cơ chế ngoài danh mục" hẹp thêm
  một bậc nữa, tại đúng lớp locus mà cơ chế không mắc phải được mô tả rõ nhất ở Salmonella.
- **GW3 trượt** (nhóm bỏ sót có nhiều LOF hơn hẳn): có ứng viên cơ chế thật. Khi ấy bài **phải** hạ luận điểm trung tâm xuống đúng mức, nêu tên
  gene và số bộ gen, và không được tiếp tục nói "gene vắng trong ADN" như thể đã loại trừ cơ chế.
- **GW2 trượt mà GW3 đạt** nghĩa là cả hai nhóm đều mang LOF như nhau: đó là nền của dòng Typhimurium, không phải cơ chế của ô bỏ sót.
- **GW4 trượt**: có khác biệt ở vùng điều hoà; phải báo, nhưng chỉ được gọi là **quan sát cần cohort khác xác nhận**, vì phép đo của em không
  đo mức biểu hiện.

## Phải khai, dù kết quả nào

- Danh mục AMRFinderPlus **đã** có mục `POINT_DISRUPT` cho **năm** trong bảy gene (`ramR`, `acrR`, `marR`, `ompF`, `ompC`), và chú giải do
  BV-BRC chạy **không** báo một đột biến nào ở bất kỳ bộ gen nào trong 92 bộ của đêm nay. Nên với **năm** gene ấy, kết quả âm là **một phép
  đối chiếu**, phần lớn đã biết trước, chứ không phải phát hiện mới. Chỉ `ompD` (và `ramA`, `marA`, `soxS` cùng toàn bộ bảy vùng điều hoà) là
  chỗ chú giải chuẩn **không** nhìn tới.
- Phép đo này **không** đo biểu hiện, nên một gene nguyên vẹn vẫn có thể bị điều hoà khác đi.
- Phép đo này chỉ phủ **bảy locus**. Nó không bác được "cơ chế chưa ai mô tả" nói chung, và không đêm nào trong dự án bác được.

## Không được nói

- Không nói đợt này loại trừ mọi cơ chế chưa biết.
- Không gọi một SNP điều hoà là "gây kháng" khi chưa có phép đo biểu hiện nào.
- Không gộp kết quả bảy gene thành một con số rồi bỏ qua chuyện năm trong bảy đã được chú giải chuẩn soi.
- Không mở rộng kết luận sang cohort ngoài: hiệu chuẩn cho thấy phép đo không đủ đặc hiệu khi serovar khác tham chiếu.

## Khai thêm

- Mã chạy: `code/gr1_era/gw_chay.py` (chưa viết lúc này), chấm: `code/gr1_era/part_gw.py`. Đường kiểm thứ hai thêm vào
  `code/gr1_catalog/verify.py` sau khi chấm.
- Không tải tệp nào xuống đĩa; đọc thô chỉ chảy qua bộ nhớ, như mọi đêm đọc thô trước.
