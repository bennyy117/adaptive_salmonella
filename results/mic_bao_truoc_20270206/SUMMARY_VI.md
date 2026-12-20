# Đính chính một con số trong chốt trước, viết 10:41 ngày 14/12/2026

Chốt trước `PREREGISTRATION_HR.md` dòng 35 viết "Dem qua chay 74 phep thu, sai 37, du bao 27,4". Con
số ấy **sai**. Em lấy nó từ một bản tóm tắt phiên làm việc chứ không đếm lại từ `du_doan_tat_ca.csv`.
Số đếm được lúc ấy là **53 phép thử thật, 28 sai, dự báo 20,0** cho các đợt HG tới HQ.

Tệp chốt trước **không được sửa sau khi chạy**, nên nó giữ nguyên và đính chính nằm ở đây. Lỗi này
không đổi dự đoán nào, không đổi độ tin nào, và không đổi ngưỡng nào: nó chỉ là câu lý giải vì sao em
hạ độ tin xuống, mà hướng hạ thì vẫn đúng (cả hai con số đều nói em đang tự tin quá mức).

Bài học, đã ghi vào bộ nhớ: **đếm lại từ sổ cái trước khi viết bất kỳ con số hiệu chuẩn nào**, giống
hệt quy tắc chạy `date` trước khi viết giờ.

---

# Phần thêm, viết 10:29 ngày 14/12/2026, sau khi bản tóm tắt dưới đã xong

Bản dưới để lại câu "chưa biết vì sao chloramphenicol ở Kentucky vỡ xuống 0,472". **Đã biết**, và cơ
chế là **ảnh gương** của ô Enteritidis ở streptomycin.

Kentucky có **196 trên 231** số đo chính xác ở mức log2 bằng 2, chỉ 35 ở mức 3, cộng 14 quan sát chặn
trái. Mọi serovar huấn luyện thì dồn ở mức 3: Anatum 144 trên 178, Heidelberg 273 trên 337, Saintpaul
283 trên 338. Nên Kentucky nằm thấp hơn **đúng một mức pha loãng**.

Và đây là lý do thước đo hiếm nhãn không thấy gì ở ô đó: mức 2 **không hiếm** trong tập huấn luyện,
nó chiếm chừng 22%. Cái dịch chuyển ở đây là dịch chuyển **đỉnh**, không phải dịch chuyển **độ hiếm**.
Hai chuyện khác nhau, và thước đo của em chỉ bắt được một.

## Nhưng thước đo đỉnh cũng không chữa được

Em thử tiếp hai thước đo nữa, nâng tổng số đại lượng **cần nhãn** đã thử hậu nghiệm lên **năm**:

| đại lượng cần nhãn | rho với chỗ hụt phủ | p |
|---|---|---|
| `hiem_nhan`, tỉ lệ rơi vào mức hiếm | 0,299 | 0,010 |
| `tv`, khoảng cách biến phân giữa hai phân bố mức | 0,151 | 0,200 |
| `lech_nhan`, lệch trung vị | 0,006 | 0,962 |
| `lech_tb`, lệch trung bình | am 0,029 | 0,805 |
| `lech_dinh`, lệch đỉnh | am 0,003 | 0,979 |

Khoảng cách biến phân xếp đúng ba ô tệ nhất (0,933 rồi 0,638 rồi 0,447) nhưng hỏng ở phần còn lại:
sulfisoxazole ở Montevideo phủ 0,667 với khoảng cách chỉ 0,023. Quan hệ là một chiều, nên em đo lại
bằng khung chính xác và bao phủ thay vì bằng tương quan hạng. Trong 74 ô có 15 ô phủ dưới 0,80:

| ngưỡng | số ô báo động | độ chính xác | độ bao phủ |
|---|---|---|---|
| 0,25 | 24 | 0,333 | 0,533 |
| 0,40 | 12 | 0,417 | 0,333 |
| 0,50 | 7 | 0,571 | 0,267 |

Tỉ lệ nền là 0,203, nên ở ngưỡng cao nhất nó cho lợi **2,8 lần** so với bốc ngẫu nhiên, mà vẫn sai
43% số lần báo và vẫn bỏ sót 11 trên 15 ô vỡ. Đó không phải một tiếng chuông đáng hành động.

## Trần nhiễu, kiểm lại với dòng vô tính

Viết 11:00 ngày 14/12/2026. Trần nhiễu ở bản dưới coi mỗi bộ gen trong một ô là một lần rút độc lập.
Giả định ấy **sai theo hướng có hại cho em**: bộ gen trong cùng một serovar là dòng vô tính nên các
chỉ báo phủ tương quan dương, và phần phương sai do lấy mẫu bị tính thiếu.

Đo lại: trung vị mỗi ô chỉ có **12 kiểu hồ sơ gene phân biệt** trên 120 bộ gen, tức **11,3%**; ô ít
nhất có **3** kiểu. Lấy số kiểu gene làm cỡ mẫu hiệu dụng là một **cận dưới cố tình khắc nghiệt**,
vì hai bộ gen cùng hồ sơ vẫn có thể có MIC thật khác nhau và vẫn đóng góp thông tin.

| cỡ mẫu hiệu dụng giả định | độ tin cậy | trần trên của mọi \|rho\| |
|---|---|---|
| số bộ gen, tức giả định độc lập | 0,947 | 0,973 |
| số kiểu gene phân biệt, cận dưới khắc nghiệt | 0,647 | 0,804 |

Trần thật nằm đâu đó giữa **0,804 và 0,973**. Đại lượng mạnh nhất đạt **0,272**, tức thấp hơn hẳn cả
đầu khắc nghiệt. Kết luận "các đại lượng yếu vì chúng không mang tin, không phải vì đích đo nhiễu"
**đứng vững ở cả hai đầu**.

**Ô không độc lập, và hướng của chuyện đó có lợi cho kết luận.** Đo lúc 10:59 ngày 14/12/2026: đoàn
hệ ngoài có **đúng 8 serovar**, 1.677 bộ gen có nhãn, không còn serovar nào khác để thêm. Nên 74 ô
của đợt HR đến từ 8 dòng nhân 10 thuốc, và chúng **không độc lập**. Một phép xử lý gộp cụm sẽ làm
giảm bậc tự do hiệu dụng, nên các trị p đã in là **lạc quan**.

Hướng của chuyện này quan trọng. Kết quả chính của HR là một kết quả **âm**: không đại lượng nào đạt
ngưỡng. Một đại lượng đã trượt ngay cả với trị p lạc quan thì càng trượt với trị p dè dặt. Nên tính
không độc lập làm kết luận âm **chắc hơn**, không yếu đi. Điều cần dè dặt là chiều ngược lại: hai
đại lượng có p dưới 0,05 (`nghi_ngo` 0,019 và `kc_gene` 0,027) **không** được đọc là có ý nghĩa, vì
chính chúng mới là thứ trị p lạc quan nâng đỡ.

## Phải nói rõ đây là gì

Năm đại lượng cần nhãn này đều **thử sau** khi đã thấy kết quả, nên con số 0,299 là một **cực đại hậu
nghiệm trên năm lần thử**, không phải một phép thử. Nó là giả thuyết cho một đợt sau chốt trước, không
phải kết luận. Em ghi đúng như vậy, và không đưa cái nào vào bảng chấm.

Điều này **củng cố** kết luận của bản dưới chứ không làm nó yếu đi: chỗ vỡ độ phủ theo dòng không được
đoán tốt bởi **bất cứ thứ gì** đã thử, dù cần nhãn hay không, và không phải vì đích đo nhiễu.

---

# Đợt HR: không đoán trước được dòng nào sắp vỡ, và không phải tại thước đo nhiễu

Viết 10:10 ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HR.md`, không sửa sau khi chạy.

**Kết quả đầu dòng.** Trên một dòng vi khuẩn mới ta không đo được độ phủ vì không có nhãn MIC.
Đợt này thử năm đại lượng tính hoàn toàn từ bộ gen chưa gắn nhãn. **Không cái nào đạt ngưỡng**:
mạnh nhất là 0,272 so với bar 0,30. Điều đáng giá hơn: chỗ hụt phủ **không phải là đại lượng nhiễu**.
Độ tin cậy của nó là **0,947**, tức trần trên của mọi hệ số tương quan là khoảng **0,973**. Nên các
đại lượng yếu vì chúng thật sự không mang tin, chứ không phải vì đích đo bị nhiễu lấy mẫu che mất.

## Nhất quán trong, kiểm trước khi tin bất cứ gì

Quy tắc đọc chốt trước bắt em phải dựng lại nhánh chuẩn và đối chiếu với đợt HK. Trên cả **74 ô**
chung, lệch lớn nhất là **0,0000**. Cài đặt đúng là cài đặt của HK.

Đối chứng rỗng cho phép đo dịch chuyển: chia ngẫu nhiên chính tập huấn luyện làm đôi thì AUC phải
về 0,5, và nó về **0,4975**. Lần thử đầu em chia `itr[:h]` với `itr[h:]` theo thứ tự và được 0,796;
đó là chia nhầm theo serovar, không phải đối chứng. Đã sửa và đã đưa đối chứng ngẫu nhiên vào thẳng mã.

## Năm hệ số, in cả năm

Em thử năm đại lượng trên 74 ô. Đây là cả năm, không phải chỉ cái tốt nhất.

| đại lượng | nghĩa | rho với chỗ hụt phủ | p |
|---|---|---|---|
| `auc_mien` | AUC phân biệt miền, **thực hành chuẩn của ngành** | am 0,099 | 0,400 |
| `nghi_ngo` | mô hình tự nghi ngờ | am 0,272 | 0,019 |
| `kc_gene` | khoảng cách gene gần nhất | 0,258 | 0,027 |
| `gene_la` | họ gene chưa từng thấy | 0,205 | 0,080 |
| `lech_tam` | lệch tâm dự đoán | am 0,231 | 0,047 |

## Ba điều quyết định cách đọc

**Một, phép đo chuẩn của ngành vô dụng ở đây, mà không phải vì các dòng giống nhau.** Trung vị AUC
phân biệt miền vượt 0,80 ở **10 trên 10** thuốc, chạy từ 0,726 tới 0,996, tức các dòng tách được rất
rõ chỉ với 30 họ gene kháng thuốc. Nhưng chính nó lại là đại lượng **yếu nhất** trong năm, rho am 0,099,
p 0,400. Tách được không nói gì về chuyện có vỡ hay không. Đây là một phát biểu sạch: phép thử dịch
chuyển hiệp biến đo sai thứ.

**Hai, đại lượng mạnh nhất mạnh vì một lý do máy móc, không phải vì nó phát hiện được dịch chuyển.**
`nghi_ngo` tương quan **0,594** với độ rộng tập. Mô hình nghi ngờ thì xác suất phẳng, tập rộng ra, độ
phủ tăng theo. Nên dấu của nó là dấu **ngược** với cơ chế em đề ra: càng nghi ngờ thì độ phủ càng
tốt. HR2 đạt về mặt con số, nhưng nó đạt rỗng và em ghi đúng như vậy.

**Ba, chỗ hụt phủ không nhiễu.** Phương sai quan sát 0,02331, phần do lấy mẫu Bernoulli chỉ 0,00124,
nên độ tin cậy 0,947. Số bộ gen mỗi ô chạy từ 20 tới 342, trung vị 120. Nếu không đo cái này, em đã
có thể đổ lỗi thất bại cho cỡ mẫu. Không đổ được.

## Nói rộng có chọn lọc: quy tắc rỗng nổ

Bộ chọn theo `nghi_ngo`, ngưỡng ở trung vị gộp, chỉ cho **4 trên 10** thuốc có cả ô bị gắn cờ lẫn ô
không, dưới mức 6 đã chốt trước, nên **HR4 và HR5 không phải phép thử**. Lý do đo được: phương sai của
`nghi_ngo` **giữa** các thuốc gấp **2,24 lần** phương sai **trong** từng thuốc, nên một ngưỡng gộp
thành ra bộ chọn thuốc chứ không phải bộ chọn dòng.

Để trên hồ sơ, con số mô tả nếu cứ tính: lấy được 0,681 phần lợi độ phủ với 0,730 phần giá độ rộng,
tức **trượt** cả hai vế của bar 0,80 và 0,60. Đối chứng ngẫu nhiên cùng số ô cho lợi 0,0179 so với
0,0244, và **15,2%** lần bốc ngẫu nhiên bằng hoặc hơn chẩn đoán. Kể cả khi quy tắc rỗng không nổ thì
nó cũng đã trượt.

## Sửa một tiền đề của chính em

Câu còn mở ghi ở đợt HQ là "vì sao độ phủ vỡ ở Kentucky". Câu ấy **đặt sai tiền đề**. Đếm trên bảng
độ phủ: Kentucky có 5 ô dưới 0,85, **đúng bằng Infantis**, và 24 trên 74 ô của cả bảng nằm dưới mức
ấy. Ô tệ nhất không phải của Kentucky mà là **Enteritidis ở streptomycin, độ phủ 0,037**. Chỗ vỡ tản
ra theo ô, không tụ vào một dòng. Kentucky nổi lên ở đợt HI chỉ vì nó là ô tệ nhất của **một** thuốc.

## Thêm sau chốt trước, không chấm dự đoán nào

**Dịch chuyển ở nhãn.** `hiem_nhan`, tỉ lệ quan sát test rơi vào mức pha loãng hiếm trong tập huấn
luyện, cần nhãn test mới tính được nên không bao giờ là công cụ triển khai. Nó đạt rho **0,299**, tức
**cũng dưới** ngưỡng 0,30 mà em đặt cho các đại lượng không cần nhãn. Nó giải thích gọn **một** ô:
Enteritidis ở streptomycin có 26 trên 27 bộ gen ở mức t bằng 2 trong khi bảy serovar huấn luyện gần
như không có mức ấy, `hiem_nhan` 0,963, độ phủ 0,037. Nhưng nó **không** giải thích mẫu hình chung:
chloramphenicol ở Kentucky phủ 0,472 với `hiem_nhan` bằng 0,000.

Đây là chỗ em suýt tự lừa mình. Nhìn 8 ô đầu bảng đã sắp theo chính `hiem_nhan`, quan hệ trông rất
chặt. Trên cả 74 ô thì chỉ còn 0,299. Đó đúng là cái bẫy chọn lọc mà chốt trước đã dặn chống.

**Trong từng thuốc.** Trừ trung bình thuốc đi, `nghi_ngo` lên am 0,311 và `kc_gene`, `gene_la` giữ
0,234 và 0,237 với **đúng dấu** cơ chế, còn `lech_tam` sụp về 0,017 nên con số gộp của nó là giả hiệu
ứng thuốc. Nhưng HR1 chốt trên hệ số **gộp**, nên HR1 vẫn trượt, và em không lấy con số trong thuốc để
cứu nó. Ở mức 0,24 thì dù sao cũng chỉ giải thích chừng 6% phương sai, quá nhỏ để hành động.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HR1 | cái tốt nhất đạt \|rho\| từ 0,30 | 55 | **TRƯỢT**, 0,272 |
| HR2 | `nghi_ngo` mạnh hơn `auc_mien` | 40 | **ĐẠT** nhưng đạt rỗng, nó là cái đo độ rộng |
| HR3 | AUC miền vượt 0,80 ở từ 6 thuốc | 45 | **ĐẠT**, 10 trên 10 |
| HR4 | chọn lọc lấy 80% lợi với 60% giá | 35 | **không phải phép thử**, 4 trên 10 thuốc |
| HR5 | hơn đối chứng ngẫu nhiên | 50 | **không phải phép thử**, cùng lý do |
| HR6 | `gene_la` yếu, \|rho\| dưới 0,20 | 45 | **TRƯỢT**, 0,205, sát bar |

Bốn phép thử thật, 2 sai. Dự báo 3,30 lần sai trên 6.

## Nghĩa là gì

Độ phủ theo dòng **không chứng nhận được từ bộ gen chưa gắn nhãn**, ít nhất trong tầm với của năm
đại lượng này cộng phép thử chuẩn của ngành, và lý do không phải vì đích đo nhiễu. Hệ quả thực dụng
đứng về phía đợt HK: vì không biết trước ô nào sẽ vỡ, phải **trả giá độ rộng cho mọi ô**, trung bình
2,268 lên 2,480 mức, để nâng độ phủ 0,858 lên 0,894. Nói rộng có chọn lọc là một ý hay mà dữ liệu
không đỡ.

**Còn mở:** nalidixic acid vẫn bỏ sót 38,9% ca kháng dưới chốt chặn của đợt HQ. Và chưa biết vì sao
chloramphenicol ở Kentucky vỡ xuống 0,472 trong khi mọi đại lượng, kể cả đại lượng cần nhãn, đều
không thấy gì bất thường ở ô đó.
