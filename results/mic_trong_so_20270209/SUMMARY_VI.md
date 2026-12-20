# Đợt HT: phép chữa chuẩn của ngành dùng được, và cộng với cách của mình thì tốt nhất

Viết 11:14 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HT.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Conformal **có trọng số** dưới dịch chuyển hiệp biến (Tibshirani và cộng sự
2019), tức phép chữa chuẩn mà dự án này chưa từng thử, nâng độ phủ từ 0,8644 lên **0,9158** và đưa
số thuốc đạt mức danh nghĩa từ 0 lên **8 trên 10**. Nó **hơn** cách gộp chéo dòng của đợt HK
(0,9014), tức ngược hẳn dự đoán của em.

Nhưng nó đắt: tập rộng thêm **0,887** mức, gấp hơn hai lần cái giá 0,371 của gộp chéo dòng.

**Và cộng cả hai thì tốt nhất.** Gộp chéo dòng cộng trọng số đạt độ phủ **0,9220**, **9 trên 10**
thuốc đúng mức danh nghĩa, mà giá độ rộng chỉ **+0,400**, gần y hệt gộp chéo dòng một mình.

## Biên đánh đổi, bốn nhánh cộng hai công thức ngưỡng

| nhánh | độ phủ | số mức | giá độ rộng | thuốc đạt 0,90 |
|---|---|---|---|---|
| A, chia đôi thường, công thức ngưỡng chuẩn | 0,8644 | 2,2835 | nền | 0 trên 10 |
| A, cùng nhánh ấy, công thức của dự án | 0,8691 | 2,3457 | +0,062 | |
| C, gộp chéo dòng, tức đợt HK | 0,9014 | 2,6544 | +0,371 | 5 trên 10 |
| B, **conformal có trọng số** | 0,9158 | 3,1706 | +0,887 | 8 trên 10 |
| **D, gộp chéo dòng CỘNG trọng số** | **0,9220** | 2,6832 | **+0,400** | **9 trên 10** |

D trội hơn cả B lẫn C ở mọi cột. Đây là khuyến nghị của bài.

## Nhất quán trong, và đối chứng bắt buộc

Nhánh A khớp `phu_hep` của đợt HR trên cả **74 ô**, lệch lớn nhất **0,0000**. Nhánh C khớp `phu_rong`
cũng **0,0000**. Và đối chứng bắt buộc chốt trước: ép mọi trọng số bằng 1 thì phép tính ngưỡng có
trọng số cho ra **đúng** công thức ngưỡng chuẩn, tới chữ số thứ mười hai.

## Chuyện bậc thống kê thứ tự: đóng lại bằng số đo

Ghi chú kỹ thuật 10:38 cùng ngày đã phát hiện hàm ngưỡng của dự án lấy cao hơn công thức chuẩn đúng
một bậc, vì `np.quantile` nội suy theo `(n-1)*q`. Đợt này chạy **cả hai công thức trên cùng một
nhánh A** và đo thẳng:

- độ phủ: công thức dự án **0,8579**, công thức chuẩn **0,8511**, chênh **0,0068**
- số mức: 2,2675 so với 2,1925
- khác nhau ở **13 trên 74 ô**

Nên chênh lệch là **0,68 điểm phần trăm độ phủ**, theo hướng bảo thủ. Không đổi kết luận nào của chín
đợt trước, và giờ đã có con số thay vì ước lượng. Bản thảo ghi công thức chuẩn và ghi rõ con số này.

## Vì sao trọng số đắt: cỡ mẫu hiệu dụng sụp

Dự đoán HT4 đúng và đúng mạnh. Cỡ mẫu hiệu dụng Kish của vector trọng số dưới **50%** ở **10 trên 10**
thuốc, trung vị chỉ **0,2115**. Tức tập hiệu chuẩn 240 điểm hoạt động như chỉ còn chừng 51 điểm.

Đó là cơ chế của cái giá: phân vị tính trên ít điểm hiệu dụng thì tản hơn, nên ngưỡng phải lùi xa
hơn, nên tập rộng ra. Và nó khớp với đợt HR: AUC phân biệt miền vượt 0,80 ở 10 trên 10 thuốc, tức
dịch chuyển lớn, nên tỉ số hợp lý lệch mạnh.

Nhưng HT6 **trượt**, và trượt theo hướng ngược: ô có cỡ mẫu hiệu dụng nhỏ **không** ít được lợi hơn
(rho am 0,198, p 0,120). Nên cỡ mẫu hiệu dụng giải thích cái giá **trung bình** nhưng không xếp hạng
được **từng ô**. Lại đúng cái kiểu mà đợt HR đã gặp: đại lượng tính được từ dữ liệu chưa gắn nhãn
không xếp hạng được ô.

## Chặn nghiệm suy biến

Quy tắc chốt trước loại **11 trên 74 ô** vì có nhánh trả tập bằng toàn bộ lưới trên hơn nửa số quan
sát. Streptomycin chiếm 3 trong số đó và tập của nó rộng 4,6 tới 5,3 mức ở mọi nhánh, tức thuốc ấy
gần như vô dụng xuyên suốt. Kentucky chiếm 4 ô bị loại.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HT1 | B nâng độ phủ ở từ 6 thuốc | 55 | **ĐẠT**, 9 trên 10 |
| HT2 | B không đạt tới độ phủ của C | 60 | **TRƯỢT**, B 0,9158 hơn C 0,9014 |
| HT3 | giá độ rộng của B nhỏ hơn của C | 50 | **TRƯỢT**, +0,887 so với +0,371 |
| HT4 | cỡ mẫu hiệu dụng dưới 50% ở từ 6 thuốc | 65 | **ĐẠT**, 10 trên 10, trung vị 0,21 |
| HT5 | D hơn C về độ phủ | 45 | **ĐẠT**, 0,9220 so với 0,9014 |
| HT6 | ô ít mẫu hiệu dụng thì B ít giúp | 50 | **TRƯỢT**, rho am 0,198 |

Sáu phép thử thật, 3 sai. Dự báo 2,75 lần sai trên 6.

## Nghĩa là gì

Phép chữa chuẩn của ngành **dùng được ở đây**, và điều đó phải nói rõ: bài không được trình bày gộp
chéo dòng như thể nó là cách duy nhất. Đóng góp đúng của bài là **biên đánh đổi** giữa ba cách, và
phát hiện rằng **cộng hai cách lại thì trội hơn cả hai**, vì gộp chéo dòng làm tập điểm lệch lớn hơn
nên bù lại được chỗ cỡ mẫu hiệu dụng mà trọng số đánh mất.

## Thêm sau chốt trước: vì sao streptomycin rộng, và cái gì thật sự quyết định độ rộng

Viết 11:30 ngày 14/12/2026, sau khi bản trên đã xong. Không chấm dự đoán nào.

Phần "còn mở" ở dưới hỏi vì sao streptomycin gần như vô dụng ở mọi nhánh. Đo trên mười thuốc, với
mỗi thuốc tính hai đại lượng từ chính nhãn MIC:

| thuốc | tản GIỮA các dòng | tản TRONG từng dòng | số mức của nhánh D |
|---|---|---|---|
| streptomycin | **1,218** | 1,117 | **4,065** |
| amox clav | 0,898 | **1,314** | 3,726 |
| ciprofloxacin | 0,524 | 0,791 | 2,400 |
| gentamicin | 0,427 | 1,229 | 2,745 |
| cefoxitin | 0,382 | 0,803 | 2,362 |
| chloramphenicol | 0,288 | 0,411 | 2,060 |
| nalidixic acid | 0,221 | 0,514 | 2,100 |
| ceftiofur | 0,202 | 0,466 | 2,111 |
| azithromycin | 0,197 | 0,491 | 2,720 |
| sulfisoxazole | 0,171 | 0,545 | 2,544 |

Streptomycin đứng đầu cột tản **giữa** các dòng và cũng rộng nhất, nên lời giải trực giác là "nó
rộng vì MIC của nó đổi theo dòng". Nhưng đo trên cả mười thuốc thì **không phải thế**:

- tản **giữa** các dòng: rho 0,491, p 0,150
- tản **trong** từng dòng: rho **0,770**, p **0,009**

Độ rộng bám cái tản **trong** dòng, tức phần bất định mà ma trận gene không giải thích nổi dù ở cùng
một dòng. Đó là bất định **không rút gọn được**, nên tập rộng là **đúng** chứ không phải hỏng.
Streptomycin cao ở cả hai cột nên nó rộng vì cả hai lý do.

Điểm phương pháp đi kèm: hai chuyện bài này bàn là **hai chuyện khác nhau**. Dịch chuyển theo dòng
làm vỡ **độ phủ**; tản trong dòng quyết định **độ rộng**. Một phép chữa cho cái này không động tới
cái kia.

Em thử **hai** đại lượng trên mười điểm, nên con số 0,770 là cực đại hậu nghiệm trên hai lần thử và
phải đọc như một giả thuyết cho đợt sau, không phải một phép thử.

**Còn mở:** (đã bớt một mục, xem phần thêm ở trên) Và chưa biết nhánh D có
giữ được khi dòng giữ lại xa hơn mọi dòng trong tập huấn luyện không, vì tám serovar là tất cả những
gì đoàn hệ này có.
