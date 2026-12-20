# Đêm thứ sáu mươi lăm: các ô bỏ sót không mang đột biến mất chức năng ở bơm đẩy hay porin

Tiền đăng ký: `PREREGISTRATION_GW.md` (12:37 giờ máy, 00:37 giờ thật ngày 13/12/2026), viết **sau** hiệu chuẩn trên ba đối chứng dương thật và **trước** khi chạy lượt nào của
cohort. Chấm xong 18:31 ngày 13/12/2026. Hiệu chuẩn: `HIEU_CHINH_VI.md`. Sự cố tải giữa chừng và lần chạy lại 16 lượt: `LUONG_BI_CAT_VI.md`. Chấm: `part_gw_console.txt`.

## Câu hỏi

Cách đọc đối thủ còn sống của bài là một cơ chế **không mắc phải**: hỏng `ramR`, `acrR` hay `marR` thì bơm AcrAB TolC mở ra; hỏng `ompF`,
`ompC` hay `ompD` thì thuốc vào ít đi. Hai cơ chế ấy tác động lên beta-lactam, chloramphenicol và tetracycline, phần lớn các thuốc
của bài. (Tiền đăng ký viết "đúng là bốn lớp thuốc của bài"; câu ấy nói quá, vì sulfonamide không thuộc phạm vi của bơm đẩy hay porin.) Đêm 58 (CARD) và đêm 60 (protein) chỉ tìm **họ hàng của gene mắc
phải**, nên chưa đêm nào nhìn vào đây.

## Bốn dự đoán, đạt cả bốn

| Mã | Dự đoán | Tin | Kết quả | Số thật |
|---|---|---|---|---|
| GW1 | Từ 85 phần trăm lượt có ít nhất 6 trên 7 gene soi được | 75 | ĐẠT | **46 trên 46** (cả 7 trên 7 gene) |
| GW2 | Nhiều nhất 2 trong 17 bộ gen bỏ sót mang mất chức năng | 60 | ĐẠT | **0 trên 17** |
| GW3 | Tỉ lệ mất chức năng ở nhóm bỏ sót không cao hơn nhóm sinh đôi | 70 | ĐẠT | 0 trên 17 so với 0 trên 19, Fisher p 1,0 |
| GW4 | Nhiều nhất 3 bộ gen bỏ sót mang SNP điều hoà mà không sinh đôi nào mang | 55 | ĐẠT | **2 trên 17** |

## Đọc kết quả theo đúng quy tắc đã viết

**GW2 và GW3 đạt**: đột biến mất chức năng ở bơm đẩy và porin **không** giải thích các ô bỏ sót. Cách đọc "cơ chế ngoài danh mục" hẹp thêm một
bậc, tại đúng lớp locus mà cơ chế không mắc phải được mô tả rõ nhất ở Salmonella.

**Phải khai, theo tiền đăng ký:** danh mục AMRFinderPlus đã có mục `POINT_DISRUPT` cho năm trong bảy gene (`ramR`, `acrR`, `marR`, `ompF`,
`ompC`) và đã không báo gì ở các bộ gen này, nên với năm gene ấy đây là **phép đối chiếu**, không phải phát hiện. `ompD` và bảy vùng điều hoà
là chỗ chú giải chuẩn không nhìn tới. Phép đo không đo biểu hiện, và chỉ phủ bảy locus.

## Một quan sát ở vùng điều hoà, chưa đủ để kết luận

Hai bộ gen bỏ sót mang SNP ở cùng vị trí 1597970 của vùng `marO` (một C>T, một C>A), và không bộ sinh đôi nào mang đúng SNP ấy, nên GW4
đạt theo định nghĩa đã chốt. Nhưng **hậu nghiệm** (`part_gw_hau_nghiem_console.txt`): hai bộ **sinh đôi** chạy sau cùng lại mang SNP ở
1597967 và 1597974, cách đó ba base. Các SNP `marO` trải trên đúng 8 base, ở **2 trên 17** bộ bỏ sót và **2 trên 19** bộ sinh đôi (0 trên 10
bộ đúng kháng), Fisher một phía p 0,65, và bốn bộ ấy nằm ở ba cụm dòng lõi khác nhau (90, 98, 75). Vậy đó là một đoạn hay biến đổi ở cả hai
nhóm, **không phải tín hiệu của ô bỏ sót**. Lần chấm tạm ở 18 bộ gen (chưa chấm chính thức) chỉ thấy hai bộ bỏ sót vì hai sinh đôi kia chưa chạy
tới: đó là lý do không đọc kết quả trước khi đủ tập.

Theo quy tắc đọc, đây chỉ được gọi là **quan sát cần cohort khác xác nhận**, vì phép đo không đo mức biểu hiện. Và cần nhớ: các ô bỏ sót của
bài nằm ở đỉnh thang MIC (chín trên mười ở hai thuốc còn phân giải), trong khi mất điều hoà `marRAB` thường chỉ nâng MIC vài lần, nên khó một
mình giải thích được kháng mạnh như vậy.

## Kiểm tra mất chức năng bằng hai đường độc lập

Cột `mat_chuc_nang` rỗng ở cả 460 dòng gene. Đường kiểm trong `verify.py` không đọc cột ấy mà đếm lại từ hai nguồn thô:

- **Bảng sự kiện**: 2.191 sự kiện (2.117 điểm gãy, 74 indel); 5 sự kiện đạt ngưỡng tiền đăng ký (từ 5 đọc và từ 20 phần trăm độ sâu), và
  **không sự kiện nào nằm trong CDS** của bảy gene. Hai indel ở cửa sổ `sox` của hai bộ sinh đôi nằm sau đầu 3' của `soxS`; điểm gãy ở
  `ompF` 1089584 nằm cách mã dừng `ompF` chừng 200 base và lặp lại ở bốn bộ gen; sự kiện thứ năm ở vùng `marO` của một bộ đúng kháng.
- **Protein dịch từ trình tự đồng thuận**: không mã dừng sớm, không mất mã mở đầu (một bộ sinh đôi có 14 axit amin chưa gọi ở `ompD`, không
  phải đột biến), không protein nào khác chiều dài.

## Phải khai

- **Luồng bị cắt giữa chừng** và 16 lượt chạy lại sau khi sửa bộ tải: `LUONG_BI_CAT_VI.md`. Sau khi sửa, 44 trên 46 lượt đọc từ 590.000 trở
  lên; hai lượt ngắn hơn (478.409 và 378.842 đọc) đã đối chiếu với số đọc kho lưu trữ ghi (479.036 và 379.152): tệp hết thật, không bị cắt
  (`gw_so_doc_ena_console.txt`). `so_doc` chỉ đếm đọc dài từ 50 base, nên lượt đọc tròn ra 592.000 tới 600.000.
- **Chạy trùng**: để xong nhanh, em mở thêm hai luồng phụ cho phần của worker 1; hai bộ gen bị chạy hai lần cùng đầu vào, kết quả ghi đè giống
  hệt. Worker thừa (PID 25580) em dừng theo PID khi đủ 46 bộ; mọi tệp kết quả đủ dòng (46 bảng gene 11 dòng, 46 bảng điều hoà 8 dòng).
- **Chú giải chuẩn**: năm trong bảy gene đã có mục `POINT_DISRUPT` trong danh mục AMRFinderPlus, nên với chúng đây phần lớn là phép đối chiếu.
- Phép đo không đo biểu hiện, chỉ phủ bảy locus và chỉ áp được cho Typhimurium (hiệu chuẩn cho thấy không đặc hiệu khi serovar khác LT2).

## Tệp

`part_gw_console.txt` (chấm), `part_gw_hau_nghiem_console.txt` (hậu nghiệm `marO`), `gw_so_doc_ena_console.txt` (lượt ngắn), `gw_bo_gen.csv`,
`gw_ket_qua.csv`, `ket_qua/` (46 bộ gen, mỗi bộ ba bảng), `verify_console.txt`. Mã: `code/gr1_era/doc_tho_locus.py`, `gw_chay.py`, `part_gw.py`,
`part_gw_hau_nghiem.py`, `gw_so_doc_ena.py`.
