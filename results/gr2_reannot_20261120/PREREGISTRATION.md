# Chốt trước: chạy lại chú giải có chữa được lỗi ngưỡng của FIS không

Viết ngày 20/11/2026, **sau khi** tải trình tự protein ứng viên nhưng **trước khi**
chạy AMRFinderPlus trên cohort đầy đủ và trước khi khớp mô hình nào. Mọi con số
về mô hình trong tệp này là **dự đoán của em**, không phải kết quả.

Thứ em đã nhìn thấy trước khi viết: bảng đếm tên product của các feature tải về
(không có nhãn kháng thuốc trong đó), và toàn bộ kết quả đã công bố ngày 18/11.

## 0. Vì sao làm cái này, và nó dám sai ở đâu

`results/gr2_scaling_20261118/SUMMARY_VI.md` mục 7 điểm 3, do chính em viết, nói:
*việc đáng làm nhất bây giờ không phải thu thêm bộ gen mà là chạy lại chú giải
determinant.* Câu đó dựa trên hai con số **tương quan**: `sul` được gọi tên ở 4,7
phần trăm bộ gen ngoài so với 17,3 phần trăm nội bộ, và mô hình chuyển từ ngoài
vào Typhimurium bỏ sót 82,1 phần trăm ca FIS kháng. Chưa ai **làm phép can thiệp**:
vá cột `sul` rồi đo lại. Bằng chứng tầng 13 của `NEWGAP_DARKMATTER.md` chỉ chạy
AMRFinderPlus trên 55 bộ gen kháng chưa giải thích được và 40 chứng âm, tức là
trên một tập **chọn theo nhãn**, không phải trên cả cohort.

Phép đo này có thể bác bỏ khuyến nghị. Nếu vá `sul` trên cả 2.675 bộ gen mà VME
khi chuyển mô hình vẫn cao, thì nút cổ chai không phải chú giải mà là thứ khác
(lệch tỉ lệ nền, nhãn FIS trộn phương pháp, hoặc khác biệt allele), và em phải
viết ra như vậy.

## 1. Can thiệp

1. Với mỗi bộ gen trong 2.675 bộ gen ngoài, lấy từ BV BRC mọi feature protein có
   tên product chứa `Dihydropteroate`, không phân biệt nguồn chú giải, khử trùng
   theo md5 của trình tự trong từng bộ gen.
2. Chạy AMRFinderPlus 4.2.7, cơ sở dữ liệu 2026-08-07.1, chế độ protein,
   `--organism Salmonella` **không bật** (chỉ quan tâm gene thu nhận).
3. `sul_vá` = 1 khi bộ gen có ít nhất một protein được gọi là `sul1`, `sul2`,
   `sul3` hoặc `sul4` bằng phương pháp EXACTP, ALLELEP, BLASTP hoặc PARTIALP.
   Lượt HMM đơn thuần **không** tính.
4. Cột họ `sul` mới = `sul_vá`. Cột cũ **không** được OR vào, để phép đo là về
   công cụ mới chứ không phải hợp của hai công cụ. Độ đồng thuận cũ so với mới
   báo riêng. Mọi cột khác giữ nguyên.

Giới hạn biết trước: ứng viên lấy theo tên product, nên một `sul` bị BV BRC đặt
tên product hoàn toàn khác sẽ lọt. Đây là can thiệp **bảo thủ**: nó chỉ có thể
đánh giá thấp lợi ích của việc chú giải lại từ đầu trên bản lắp ráp.

## 2. Phép đo, đều dùng lại nguyên giao thức 18/11

LR C = 1, không gian 31 cột họ, ngưỡng 0,5, chỉ số AP, F1, VME. Nhãn nội bộ và
nhãn ngoài như 18/11. Không đổi siêu tham số nào.

- **M1, độ nhạy catalog FIS** ở cohort ngoài: trên toàn bộ nhãn và trên tập nhãn
  broth MIC.
- **M2, chuyển vào Typhimurium:** huấn luyện trên 8 serovar ngoài, kiểm thử trên
  1.167 bộ gen nội bộ, FIS. So `sul` cũ với `sul` vá.
- **M3, giữ lại một serovar trong cohort ngoài:** các ô FIS đủ lực của 18/11, mô
  hình học và luật tra catalog, cũ so với vá.
- **M4, trọng số** của `sul` trong mô hình huấn luyện ở ngoài.

## 3. Dự đoán, viết trước

| mã | dự đoán | bị bác khi |
|---|---|---|
| R1 | tỉ lệ bộ gen ngoài mang `sul` tăng từ 4,7 phần trăm lên **ít nhất 12 phần trăm** | dưới 12 |
| R2 | độ nhạy catalog FIS trên nhãn broth MIC tăng từ 0,00 lên **ít nhất 0,85** | dưới 0,85 |
| R3 | độ nhạy catalog FIS trên toàn bộ nhãn tăng từ 0,2032 lên **ít nhất 0,60** nhưng **vẫn dưới 0,90**, vì em nghi nhãn FIS không phải broth cũng bẩn như CHL | ngoài khoảng 0,60 tới 0,90 |
| R4 | VME khi chuyển vào Typhimurium giảm từ 0,8213 xuống **không quá 0,20** | trên 0,20 |
| R5 | trọng số `sul` tăng từ 0,493 lên **ít nhất 3,0** | dưới 3,0 |
| R6 | AP chuyển vào Typhimurium **không đổi quá 0,02** theo chiều nào, vì 18/11 đã nói lỗ hổng phá ngưỡng chứ không phá thứ tự | lệch quá 0,02 |
| R7 | ở M3, luật tra catalog cho FIS hết thua mô hình học: khoảng cách trung bình từ 0,6285 xuống **dưới 0,10** | từ 0,10 trở lên |
| R8 | ở M3, VME trung bình của mô hình học trên các ô FIS giảm **ít nhất 0,10** | giảm dưới 0,10 |

Chỗ em nghĩ mình dễ sai nhất là **R4**. VME khi chuyển còn phụ thuộc tỉ lệ nền FIS
kháng ở cohort ngoài và độ sạch của nhãn FIS ngoài; nếu nhãn FIS ngoài bẩn thì
trọng số `sul` vẫn bị ghìm dù chú giải đã đúng.

## 4. Quy tắc phán xử

- R1 tới R6 là so một con số với một ngưỡng, không cần kiểm định. Kèm khoảng tin
  cậy bootstrap 2.000 lần trên bộ gen kiểm thử cho R4 và R6.
- R7 và R8: đảo dấu ghép cặp trên các ô FIS, **liệt kê đủ** tổ hợp dấu, báo kèm
  sàn p. Với số ô FIS ít thì sàn p cao; nếu sàn trên 0,05 thì kết luận chỉ được
  viết là *đúng chiều, chưa đủ lực*, không được viết là *đã chứng minh*.
- **Khuyến nghị 18/11 được coi là xác nhận** khi R4 và R5 cùng đạt. **Bị bác** khi
  R1 và R2 đạt (chú giải đã được chữa) mà R4 không đạt (lỗi ngưỡng vẫn còn).

## 5. Phép thử phụ, báo riêng, không gộp vào phán xử

**P1, `sul` có phải lỗ hổng duy nhất không.** Cùng cách lấy ứng viên với các từ
khoá `lactamase`, `tetracycline`, `chloramphenicol`, `florfenicol`, chạy cùng
AMRFinderPlus, quy về họ bằng `canon`, so từng họ với cột NDARO cũ. Dự đoán: mọi
họ ngoài `sul` có tỉ lệ đồng thuận theo bộ gen **ít nhất 0,97** và không họ nào
được gọi thêm ở quá 2 phần trăm bộ gen.

**P2, lỗi ngưỡng của AMP.** 18/11 ghi VME 0,4523 cho AMP khi chuyển vào
Typhimurium và chưa giải thích. Sau khi có chú giải lại của họ bla, đo xem VME đó
đổi bao nhiêu. Em **không có dự đoán** đủ tin để viết ngưỡng; ghi là thăm dò.

**P3, sửa ngưỡng không cần sửa chú giải.** Nếu không chạy lại được chú giải thì
còn một cách rẻ: hiệu chỉnh lại ngưỡng bằng một ít bộ gen có nhãn ở cohort đích.
Đo VME của FIS khi chuyển vào Typhimurium sau khi khớp lại riêng hệ số chặn và
một hệ số tỉ lệ (Platt) trên n thuộc {10, 20, 50, 100} bộ gen đích bốc ngẫu
nhiên, 200 lần lặp, đánh giá trên phần còn lại. Dự đoán: với cột `sul` cũ, cần
**ít nhất 50** bộ gen đích để VME trung vị xuống dưới 0,20; với cột `sul` vá thì
không cần bộ gen đích nào.

---

## Bổ sung A1, viết 20/11 sau khi R4 sai và sau khi xem bảng chẩn đoán

**Thứ em đã thấy trước khi viết phần này:** toàn bộ phán xử R1 tới R8, và bảng
`threshold_diagnosis.csv` (trọng số, tỉ lệ mang từng họ ở hai cohort, hồ sơ họ của
các ca bị bỏ sót). **Chưa** khớp mô hình nào trong ba nhánh dưới đây.

**Điều đã đo được:** vá `sul` xong, mô hình vẫn bỏ sót 62,8 phần trăm ca FIS kháng
của Typhimurium, dù độ nhạy catalog đã là 0,99 và trọng số `sul` đã là 6,19. Hệ số
chặn là −6,92, nên một bộ gen **chỉ** mang `sul` có logit −0,73 và bị gọi là nhạy.
Phần còn thiếu do `qac` (trọng số 3,56) và `ant` (1,66) gánh: ở cohort ngoài 83
phần trăm ca kháng mang `qac` và 88 phần trăm mang `ant`, ở cohort nội bộ là 0,5
và 4,8 phần trăm.

**Giả thuyết:** hai pipeline chú giải dùng hai bộ từ vựng khác nhau. NDARO ghi
`qac` và ghi một lớp `ANT`; cột `Resistance Determinants` của NARMS thì không.
Mô hình học ở ngoài đã chia bằng chứng sang những cột mà cohort đích không bao giờ
bật. Nếu đúng, lỗi ngưỡng còn lại là **lỗi từ vựng giữa hai pipeline**, không phải
lỗi sinh học và không phải lỗi chú giải thiếu gene.

**Ba nhánh, cùng LR C = 1, cùng ngưỡng 0,5, cột `sul` đã vá, chuyển từ 8 serovar
ngoài vào 1.167 bộ gen Typhimurium, cả 7 thuốc chính:**

- **(a) đủ 31 họ.** Đã chạy, là mốc.
- **(b) bỏ ba họ lệch pipeline:** `aac`, `ant`, `qac`. Tiêu chí: có ở ít nhất 5
  phần trăm bộ gen của một cohort và dưới 2 phần trăm ở cohort kia, **và** không
  nằm trong `FAM_DRUG` của thuốc chính nào. Tiêu chí chỉ dùng tỉ lệ mang, không
  dùng nhãn đích. `blaCARB` cũng thoả phần tỉ lệ (1,8 so với 6,3 phần trăm) nhưng
  nó là họ nhân quả của AMP và khác biệt đó là sinh học thật (DT104), nên giữ. Em
  chọn tiêu chí này **sau khi** nhìn bảng tỉ lệ, phải nói rõ.
- **(c) chỉ các họ nhân quả của từng thuốc** theo `FAM_DRUG`.

Kèm chi phí: chạy (a), (b), (c) trên 39 ô giữ lại một serovar **bên trong** cohort
ngoài, nơi không có lệch từ vựng, để đo cái giá của việc bỏ cột.

| mã | dự đoán | bị bác khi |
|---|---|---|
| A1.1 | FIS, VME chuyển vào: nhánh (b) **không quá 0,15**, nhánh (c) **không quá 0,10** | vượt ngưỡng |
| A1.2 | AMP, VME chuyển vào: nhánh (b) **không quá 0,25**, nhánh (c) **không quá 0,15** | vượt ngưỡng |
| A1.3 | VME trung bình 7 thuốc khi chuyển vào: nhánh (c) **không quá 0,08**, tức ngang luật tra catalog (0,044) | trên 0,08 |
| A1.4 | chi phí bên trong cohort ngoài, AP trung bình 39 ô: nhánh (c) thấp hơn (a) **từ 0,01 tới 0,06**; nhánh (b) thấp hơn (a) **dưới 0,01** | ngoài khoảng |
| A1.5 | AP chuyển vào Typhimurium trung bình 7 thuốc: (c) **không thấp hơn** (a) quá 0,01 | thấp hơn quá 0,01 |

Chỗ em dễ sai nhất: **A1.2 nhánh (c)**. `blaCARB` chỉ có ở 47 bộ gen ngoài nên L2
có thể vẫn ghìm trọng số của nó dưới mức cần để một mình vượt ngưỡng.

**Phán xử giả thuyết từ vựng:** xác nhận khi A1.1 đạt ở cả hai nhánh. Nếu (b)
không đạt mà (c) đạt thì nguyên nhân rộng hơn ba cột đó (đồng mang nói chung),
và phải viết như vậy.

**Kiểm tra mô tả kèm theo, không có ngưỡng:** ở cohort ngoài, lớp `ANT` và cột
`aadA` có loại trừ nhau không. Nếu `ANT` hoặc `aadA` gần bằng 1 ở mọi serovar mà
hiếm khi cùng bật, thì `ANT` là cùng một gene được gọi bằng tên khác qua các đợt
chú giải, tức là một biến **đợt chú giải**, không phải sinh học.

---

## Bổ sung A2, viết 20/11 sau khi có kết quả A1, trước khi chạy

**Đã thấy:** toàn bộ phán xử A1. **Chưa chạy:** ô `sul` cũ kèm bỏ ba cột, và
chiều ngược.

**A2.1, giai thừa 2 nhân 2 cho FIS khi chuyển vào Typhimurium:** chú giải `sul`
{cũ, vá} nhân từ vựng {đủ 31 họ, bỏ ba cột}. Ba ô đã có: cũ và đủ 0,8213; vá và
đủ 0,6280; vá và bỏ 0,0386. Dự đoán ô còn lại, **cũ và bỏ ba cột: VME ít nhất
0,50**, tức là sửa từ vựng một mình **không** đủ, phải có cả hai. Bị bác khi dưới
0,50.

**A2.2, chiều ngược:** huấn luyện trên 1.167 bộ gen Typhimurium, kiểm thử trên
2.675 bộ gen ngoài, 7 thuốc, cột `sul` đích cũ so với vá. Dự đoán: **FIS VME
trên toàn bộ nhãn giảm từ trên 0,70 xuống không quá 0,10**; sáu thuốc còn lại
không đổi quá 0,01. Ở chiều này bỏ ba cột **không đổi gì đáng kể** (VME trung
bình lệch dưới 0,01), vì mô hình học ở nội bộ chưa bao giờ thấy ba cột đó bật.
Báo cả trên toàn bộ nhãn lẫn trên tập nhãn broth MIC.

**A2.3, hiệu chỉnh ít mẫu thay cho sửa từ vựng:** với `sul` vá và đủ 31 họ, P3 đã
cho VME trung vị 0,039 chỉ với 10 bộ gen đích có nhãn. Lặp lại P3 cho AMP. Dự
đoán: **20 bộ gen đích đủ đưa VME trung vị của AMP xuống không quá 0,15**.

---

## Bổ sung A3, viết 20/11 sau khi A2.1 sai, trước khi chạy

**Đã thấy:** phán xử A2 và bảng `factorial_weights.csv`. A2.1 sai theo hướng làm
đổi câu chuyện: với `sul` **cũ**, chỉ cần bỏ ba cột là VME của FIS đã từ 0,8213
xuống 0,0725. Bảng trọng số cho biết vì sao: khi `sul` bị gọi thiếu, mô hình đặt
**+7,39 lên `qac`** làm vật thế thân cho `sul` (cùng nằm trên integron lớp 1), và
`sul` chỉ còn +0,49. Cohort đích không bao giờ bật `qac`, nên mất luôn vật thế
thân. Kết luận Tám của 18/11 ("lỗ hổng chú giải phá ngưỡng") vì vậy **chưa đủ**:
cơ chế đầy đủ là *lỗ hổng chú giải → mô hình học vật thế thân → vật thế thân không
có trong từ vựng của cohort đích*.

Mọi thứ ở trên vẫn dựa trên so sánh **giữa hai pipeline**, nơi nhãn, phòng thí
nghiệm và serovar cũng khác. A3 đưa cơ chế về **một pipeline duy nhất** để tách
nguyên nhân.

**A3.1, loại bỏ in silico bên trong cohort ngoài.** Giao thức giữ lại một serovar
của 18/11, 39 ô, `sul` đã vá, đủ 31 họ, huấn luyện bình thường. Lúc kiểm thử, đặt
ba cột `aac`, `ant`, `qac` của tập kiểm thử về 0, mô phỏng một pipeline đích không
ghi ba cột này. Dự đoán: **VME trung bình 39 ô tăng từ 0,119 lên ít nhất 0,25**,
và **AP đổi dưới 0,03**. Tức là lệch từ vựng một mình, không cần đổi phòng thí
nghiệm hay serovar, đủ gây lỗi ngưỡng mà AP không nhìn thấy.

**A3.2, bản đồ độ giòn.** Với mỗi thuốc, lần lượt đặt **từng họ không nhân quả**
về 0 ở tập kiểm thử, đo ΔVME trung bình trên các ô của thuốc đó. Dự đoán: họ làm
VME tăng nhiều nhất là **`ant` ở ít nhất 4 trong 7 thuốc**, vì nó có ở 72 phần
trăm bộ gen và gần như là một hằng số đội lốt đặc trưng. Thăm dò, không phán xử
ngoài câu này.

**A3.3, cách chữa không cần biết trước cột nào lệch: che cột khi huấn luyện.**
Nhân tập huấn luyện thành 1 bản gốc cộng 20 bản sao; ở mỗi bản sao, mỗi cột
**không nhân quả** của thuốc đang xét bị đặt về 0 trên **toàn bộ** bản sao với xác
suất 0,5 (che theo cột, vì lệch từ vựng là mất cả cột). Cột nhân quả không bao
giờ bị che. LR C = 1 trên tập chồng. Hạt giống cố định. Dự đoán:

| mã | dự đoán | bị bác khi |
|---|---|---|
| A3.3a | bên trong cohort ngoài, không loại bỏ: AP của che cột thấp hơn đủ 31 họ **dưới 0,015** | từ 0,015 |
| A3.3b | dưới phép loại bỏ A3.1: VME của che cột **không quá 0,16** | trên 0,16 |
| A3.3c | chuyển thật vào Typhimurium, đủ 31 họ, không bỏ cột nào bằng tay: VME trung bình 7 thuốc **không quá 0,08** (đủ 31 họ thường: 0,1887; bỏ ba cột bằng tay: 0,0593) | trên 0,08 |
| A3.3d | che cột giữ được lợi thế đồng mang ở nơi nhãn bẩn: AP bên trong cohort ngoài của che cột **cao hơn chỉ họ nhân quả ít nhất 0,03** | dưới 0,03 |

Chỗ em dễ sai nhất: **A3.3d**. Che cột với xác suất 0,5 có thể đẩy mô hình về gần
như chỉ họ nhân quả, và khi đó nó mất luôn lợi thế 0,0546 AP.

**A3.4, kết luận Bốn của 18/11 có phải cùng một hiện tượng không.** 18/11 viết
rằng VME tốn dữ liệu gấp mấy lần AP: nhánh B đi từ 175 bộ gen lên toàn bộ giảm VME
0,1655. Giả thuyết mới: phần lớn con số đó là do mô hình rải trọng số lên các cột
đồng mang khi dữ liệu ít, không phải do bản thân bài toán tốn dữ liệu. Chạy lại
nhánh B, cùng hạt giống, cùng cách bốc, `sul` vá, ba bộ đặc trưng: đủ 31 họ, chỉ
họ nhân quả, che cột. Dự đoán: với **chỉ họ nhân quả, VME ở 175 bộ gen không quá
0,20 và mức giảm từ 175 lên toàn bộ không quá 0,06**. Nếu đúng, câu "chỉ số lâm
sàng tốn dữ liệu gấp mấy lần" phải viết lại thành "mô hình rải trọng số tốn dữ
liệu để gom trọng số về". Nếu sai, kết luận Bốn đứng vững và em ghi rõ.

---

## Bổ sung A4, viết 20/11 sau khi có kết quả A3: tấn công phép che cột

**Đã thấy:** toàn bộ A3. Che cột là một tuyên bố về **phương pháp**, nên phải bị
tấn công trước khi được viết ra. Sáu phép tấn công, chốt trước.

| mã | tấn công | dự đoán của em | che cột **thua** khi |
|---|---|---|---|
| A4.1 | **Chỉ là dịch hệ số chặn?** LR đủ 31 họ với `class_weight="balanced"`, không che gì. | VME trung bình khi chuyển vào Typhimurium nằm **giữa 0,05 và 0,12**, nhưng tỉ lệ báo động giả (ca nhạy bị gọi kháng, ME) **ít nhất gấp đôi** che cột | cân bằng lớp đạt VME không quá 0,06 **và** ME không quá 1,25 lần che cột: khi đó che cột là thừa |
| A4.2 | **Có cần prior `FAM_DRUG` không?** Che mọi cột, kể cả cột nhân quả, cùng xác suất 0,5. | kém hơn che có prior: VME dưới phép loại bỏ ba cột nằm **giữa 0,13 và 0,22**; VME chuyển vào Typhimurium **không quá 0,10** | che không prior ngang che có prior ở cả hai (lệch dưới 0,01): khi đó prior là thừa và phải nói vậy |
| A4.3 | **May rủi của hạt giống và siêu tham số.** 5 hạt giống che nhân xác suất {0,25; 0,5; 0,75}. | VME chuyển vào Typhimurium của cả 15 cấu hình **không quá 0,08**, biên độ **không quá 0,03** | có cấu hình vượt 0,08 |
| A4.4 | **Không gian 59 cột thô.** Lặp A3.1 và A3.3b bên trong cohort ngoài; cột nhân quả là cột có `canon` thuộc `FAM_DRUG`, cột bị loại bỏ là cột có `canon` thuộc ba họ. | VME dưới phép loại bỏ của che cột **thấp hơn** đủ cột **ít nhất 0,08** | chênh dưới 0,08 |
| A4.5 | **Che cột có cứu được chú giải chưa vá không?** `sul` cũ, che cột, chuyển vào Typhimurium, FIS. | VME **không quá 0,15** | trên 0,15 |
| A4.6 | **Nhãn sạch.** Gom dự đoán ngoài serovar của 39 ô, chỉ chấm trên bộ gen có nhãn broth MIC, theo thuốc. | dưới phép loại bỏ ba cột, VME trung bình 7 thuốc của che cột **không quá 0,10** và thấp hơn đủ 31 họ **ít nhất 0,05** | không đạt một trong hai |

Kèm theo, không phán xử: tỉ lệ ME của mọi nhánh ở mọi phép đo, vì giảm VME bằng
cách gọi kháng bừa thì không phải là chữa.

**Che cột được viết ra như một kết quả dương khi** A4.1, A4.3, A4.4, A4.6 cùng
không làm nó thua. A4.2 và A4.5 quyết định **phạm vi** của tuyên bố chứ không
quyết định nó sống hay chết.

---

## Bổ sung A5, viết 20/11 trong lúc dữ liệu còn đang tải: chú giải thống nhất

**Đã thấy:** toàn bộ A1 tới A4. **Chưa thấy:** một dòng nào của bảng dưới đây.

Mọi cách chữa ở A1 tới A4 (bỏ ba cột, chỉ họ nhân quả, che cột) đều là **chữa ở
phía mô hình**. Cách chữa tận gốc là cho hai cohort **cùng một bộ từ vựng**. NCBI
Pathogen Detection đã chạy AMRFinderPlus cho mọi isolate Salmonella và công bố ở
`pathogen/Results/Salmonella/latest_snps/AMR/PDG000000002.4305.amr.metadata.tsv`.
Cohort nội bộ có sẵn mã PDT trong khoá; cohort ngoài nối qua `biosample_accession`
lấy từ BV BRC (có ở 99,6 phần trăm bộ gen).

**Đặc trưng thống nhất:** cột `AMR_genotypes` của bảng đó, tách theo dấu phẩy, bỏ
hậu tố `=...`, quy về họ bằng đúng hàm `canon` đang dùng. Chỉ giữ lượt gọi
`COMPLETE` và `POINT` cùng các lượt một phần ở đầu contig; lượt `MISTRANSLATION`
và `HMM` bỏ. Từ vựng là hợp các họ có mặt ở ít nhất một cohort. Nhãn giữ nguyên.

| mã | dự đoán | bị bác khi |
|---|---|---|
| U1 | nối được **ít nhất 95 phần trăm** bộ gen nội bộ và **ít nhất 90 phần trăm** bộ gen ngoài | dưới ngưỡng |
| U2 | dưới chú giải thống nhất, `qac` có ở **ít nhất 10 phần trăm** bộ gen nội bộ (hiện 0,1 phần trăm) | dưới 10 |
| U3 | **phép thử chính.** LR C = 1, **đủ mọi họ, không bỏ cột, không che cột**, huấn luyện trên cohort ngoài thống nhất, kiểm thử trên cohort nội bộ thống nhất: VME trung bình 7 thuốc **không quá 0,08**, FIS **không quá 0,10**, AMP **không quá 0,15** | vượt một trong ba |
| U4 | AP trung bình của U3 **không thấp hơn 0,955** (đủ 31 họ, `sul` vá: 0,9654) | dưới 0,955 |
| U5 | lượt gọi `sul` của NCBI và lượt chú giải lại của em (chế độ protein, lấy ứng viên theo tên product) **trùng nhau ở ít nhất 97 phần trăm** bộ gen ngoài nối được | dưới 0,97 |
| U6 | chiều ngược, nội bộ sang ngoài, đủ mọi họ, nhãn broth: VME trung bình **không quá 0,08** (hiện 0,0698 với `sul` vá) | trên 0,08 |

**Giả thuyết từ vựng được coi là xác nhận tận gốc khi U3 đạt.** Nếu U3 không đạt
dù U1 và U2 đạt, thì lệch từ vựng không phải toàn bộ câu chuyện và phần còn lại là
khác biệt thật giữa hai cohort (đồng mang khác nhau theo serovar); khi đó các cách
chữa phía mô hình ở A1 tới A3 vẫn cần, và em phải viết như vậy.

Chỗ em dễ sai nhất: **U3 cho AMP**. Hồ sơ DT104 (`blaCARB` cùng `floR`, `aadA`,
`sul`, `tet`) gần như vắng ở cohort ngoài, nên dù từ vựng đã thống nhất, mô hình
vẫn có thể ghìm `blaCARB` vì hiếm. Đó là khác biệt sinh học thật, không chữa được
bằng chú giải.

**Phép đối chứng dùng proteome đầy đủ.** Song song, toàn bộ proteome PATRIC của
2.675 bộ gen ngoài được chạy qua AMRFinderPlus 4.2.7 chế độ protein. Dùng để (i)
kiểm U5 trên **mọi** họ chứ không riêng `sul`, và (ii) đo giới hạn đã nêu ở mục 1:
cách lấy ứng viên theo tên product bỏ lọt bao nhiêu. Dự đoán: bỏ lọt **không quá
1 phần trăm** bộ gen ở mỗi họ trong năm nhóm đã lấy.

**Sửa A5, viết sau khi đọc dòng tiêu đề và đúng một dòng dữ liệu của bảng NCBI
(một isolate Enteritidis năm 2013, chưa nối với cohort nào, chưa có con số nào).**
Bảng tách `qacEdelta1` sang cột `stress_genotypes` chứ không để trong
`AMR_genotypes`. Theo đúng câu chữ ở trên thì `qac` sẽ vắng ở **cả hai** cohort và
U2 sai một cách tầm thường. Vì vậy chạy **hai** bộ từ vựng thống nhất và báo cả
hai: **U-AMR** là `AMR_genotypes` đúng như đã chốt và vẫn là bộ dùng để phán xử
U3, U4, U6; **U-AMR+stress** thêm cột `stress_genotypes`, dùng để phán xử U2 và
báo kèm U3. Khoá nối nội bộ là mã PDT bỏ số phiên bản, vì phiên bản trong bảng
mới có thể đã tăng.

---

## Bổ sung A6, viết 20/11 trong lúc chờ dữ liệu A5: ghép luật tra catalog với mô hình học

**Đã thấy:** A1 tới A4, trong đó chiều ngược còn một chỗ hỏng chưa giải thích:
AXO, VME 0,2857 trên nhãn broth. **Chưa chạy** gì dưới đây.

**Giả thuyết cho AXO:** các ca AXO kháng bị bỏ sót ở cohort ngoài mang `blaCTX-M`,
họ gần như vắng ở Typhimurium nội bộ, nên mô hình học ở nội bộ không có trọng số
cho nó. Luật tra catalog thì biết `blaCTX-M` mà không cần thấy nó lúc huấn luyện.
Kiểm bằng đếm: trong các ca AXO kháng nhãn broth bị bỏ sót, **ít nhất 80 phần
trăm mang `blaCTX-M`**.

**Cách ghép:** điểm ghép = giá trị lớn hơn giữa xác suất của mô hình và chỉ báo 0/1
của luật tra catalog; ngưỡng 0,5. Tức là gọi kháng khi mô hình gọi kháng **hoặc**
bộ gen mang một họ nhân quả đã biết. Mô hình là LR đủ 31 họ, `sul` vá, không bỏ
cột, không che cột.

| mã | phép đo | dự đoán | bị bác khi |
|---|---|---|---|
| A6.1 | chiều ngược, nhãn broth, 7 thuốc | VME trung bình **không quá 0,05**, AXO **không quá 0,06** | vượt |
| A6.2 | chuyển vào Typhimurium, 7 thuốc | VME trung bình **không quá 0,05** dù mô hình vẫn đủ 31 họ (không ghép: 0,1887) | vượt |
| A6.3 | bên trong cohort ngoài, 39 ô | VME từ 0,1189 xuống **không quá 0,09** | vượt |
| A6.4 | cái giá | báo động giả tăng **không quá 0,015** tuyệt đối ở cả ba phép đo; AP ghép **không thấp hơn** AP mô hình quá 0,01 | vượt ở bất kỳ phép đo nào |

Chỗ em dễ sai nhất: **A6.4 bên trong cohort ngoài**, vì nhãn CHL bẩn ở Anatum và
Enteritidis có thể biến mọi lượt gọi của luật thành báo động giả theo nhãn.

---

## Bổ sung A7, viết sau khi có A5 và A6, trước khi chạy: hai phép đo mà chú giải thống nhất mới cho phép

**Đã thấy:** mọi thứ tới mục 8c. **Chưa chạy** gì dưới đây. Đặc trưng: U-AMR (30
họ từ `AMR_genotypes` của NCBI), cùng nguồn cho cả hai cohort. LR C = 1, ngưỡng
0,5. Che cột: 20 bản sao, xác suất 0,5, hạt giống 20261120, không che họ nhân quả.

**A7.1, chỗ hỏng AMP ở chiều ngược có phải cùng một bệnh không.** Typhimurium sang
8 serovar ngoài, nhãn broth, bốn nhánh: đủ họ, chỉ họ nhân quả, che cột, luật.
Mốc đã có: đủ họ VME trung bình 0,0834, AMP 0,2637.

| mã | dự đoán | bị bác khi |
|---|---|---|
| A7.1a | che cột: AMP **không quá 0,10**, trung bình 7 thuốc **không quá 0,06** | vượt |
| A7.1b | chỉ họ nhân quả: AMP **không quá 0,08** | vượt |
| A7.1c | AXO **vẫn trên 0,10** ở cả che cột lẫn chỉ họ nhân quả, vì `blaCTX-M` gần như vắng ở Typhimurium và không cách huấn luyện nào học được trọng số cho một cột không có; chỉ luật mới cứu | một trong hai xuống tới 0,10 |

**A7.2, Typhimurium làm serovar thứ chín, lần này không lẫn pipeline.** 18/11 mục
6(a) đo +0,0014 AP khi thêm Typhimurium vào tập cho và ghi rõ con số đó lẫn với
khác biệt pipeline, với FIS âm 0,0202. Lặp lại trên chú giải thống nhất, các ô
giữ lại một serovar ngoài đủ lực theo quy tắc 18/11 (tính lại trên tập bộ gen nối
được), mô hình đủ họ.

| mã | dự đoán | bị bác khi |
|---|---|---|
| A7.2a | thêm 1.167 bộ gen Typhimurium đổi AP trung bình **dưới 0,01** theo chiều nào | từ 0,01 |
| A7.2b | phần âm ở FIS **biến mất**: chênh AP trung bình các ô FIS **không dưới −0,005** | dưới −0,005 |
| A7.2c | VME trung bình **giảm**, vì Typhimurium mang hồ sơ DT104 mà cohort ngoài thiếu: chênh VME (thêm trừ không thêm) **không dương** | dương |

Chỗ em dễ sai nhất: **A7.1c**. Nếu `blaCTX-M` đồng mang đủ chặt với họ khác thì
che cột có thể không cần nó.

---

## Bổ sung A8, viết sau A7, trước khi chạy: che cột có qua được hai phép tấn công đã thua không, trên chú giải thống nhất

**Đã thấy:** mọi thứ tới mục 8d. Che cột đã thua A4.3 (giòn ở xác suất che 0,25)
và A4.4 (không gian cột thô) trên chú giải hai pipeline. Lặp lại hai phép đó trên
chú giải thống nhất, **cả hai chiều**: vào Typhimurium (mọi nhãn nội bộ) và ra
ngoài (nhãn broth). Quy tắc che không đổi.

| mã | phép đo | dự đoán | che cột thua khi |
|---|---|---|---|
| A8.1 | 5 hạt giống nhân xác suất che {0,25; 0,5; 0,75}, không gian 30 họ | với p từ 0,5: cả 10 cấu hình có VME trung bình **không quá 0,08 khi vào và không quá 0,06 khi ra**; với p 0,25 **vẫn giòn**: ít nhất một cấu hình vượt ngưỡng ở ít nhất một chiều | có cấu hình p từ 0,5 vượt ngưỡng |
| A8.2 | số bản sao {5, 20, 50} ở p 0,5, hạt giống 20261120 | biên độ VME trung bình **không quá 0,02** ở mỗi chiều | vượt |
| A8.3 | không gian ký hiệu gene của NCBI (mỗi allele một cột, giữ cột có ở ít nhất 5 bộ gen của cả hai cohort gộp lại); cột nhân quả là cột có `canon` thuộc `FAM_DRUG` | che cột giảm VME trung bình so với đủ cột **ít nhất 0,03 ở mỗi chiều** | dưới 0,03 ở một chiều |
| A8.4 | mổ AXO ở chiều ra: trọng số `blaCTX-M` của mô hình học ở nội bộ | dưới che cột, trọng số `blaCTX-M` **ít nhất gấp 1,5 lần** đủ họ và một bộ gen chỉ mang `blaCTX-M` có logit **dương** | một trong hai không đạt: khi đó cơ chế cứu AXO không phải là cột nhân quả được giữ trọng số, và em phải tìm tiếp |

**Che cột được nâng lên thành kết quả dương có điều kiện** ("dùng p từ 0,5") khi
A8.1 và A8.2 đạt. A8.3 quyết định nó có giữ được ở mức allele hay chỉ ở mức họ.

---

## Bổ sung A9, viết sau A8, trước khi chạy: bảng tổng kết chín serovar trên một nguồn chú giải

**Đã thấy:** mọi thứ tới mục 8e. Giờ cả hai cohort chung một nguồn chú giải, nên
lần đầu có thể gộp **3.685 bộ gen, 9 serovar** và giữ lại từng serovar, kể cả
Typhimurium, trong cùng một giao thức. Đây là phép đo tổng kết của nhánh này: dưới
chú giải sạch, mô hình học còn hơn luật tra catalog ở đâu.

Đặc trưng U-AMR 30 họ. Ô đủ lực theo quy tắc 18/11 (ít nhất 10 ca kháng và 10 ca
nhạy). Ba nhánh: luật tra catalog; LR đủ họ; che cột **p 0,5, 20 bản sao** (cấu
hình đã chốt từ A3). Báo kèm, **ghi rõ là chọn sau khi xem A8**, cấu hình p 0,75
với 50 bản sao; nó không dùng để phán xử.

Hai tập nhãn: (i) mọi nhãn; (ii) **nhãn sạch**: broth MIC cho 8 serovar ngoài,
gom dự đoán ngoài serovar theo thuốc, cộng toàn bộ nhãn Typhimurium (NARMS).

| mã | dự đoán | bị bác khi |
|---|---|---|
| A9.1 | mọi nhãn, VME trung bình các ô: đủ họ cao hơn che cột **ít nhất 0,02** | dưới 0,02 |
| A9.2 | mọi nhãn: VME của che cột **cách luật không quá 0,015** theo chiều nào | quá 0,015 |
| A9.3 | mọi nhãn: AP của che cột cao hơn luật **ít nhất 0,02** và thấp hơn đủ họ **không quá 0,01** | không đạt một trong hai |
| A9.4 | nhãn sạch, trung bình theo thuốc: VME của luật **không quá 0,05**, của che cột **không quá 0,06** | vượt |
| A9.5 | nhãn sạch: **không thuốc nào** mà che cột có VME thấp hơn luật quá 0,02, tức là dưới nhãn sạch mô hình học không cứu thêm ca kháng nào đáng kể so với tra catalog | có thuốc như vậy |

Chỗ em dễ sai nhất: **A9.5**. A7 cho thấy che cột bắt được vài ca AUG và FOX mà
luật bỏ sót ở chiều ra.

## Bổ sung A10, viết 21/11 sau mục 8g, trước khi chạy: họ gene chưa từng thấy, và đưa luật vào làm đặc trưng

**Đã thấy trước khi viết:** toàn bộ A9 (nhãn sạch VME luật 0,0320 / đủ họ 0,0634 /
che cột 0,0504) và mục 8g thăm dò: giữ lại Infantis thì mô hình bỏ sót thêm 36 ca
AXO mang `blaCTX-M` mà luật không bỏ sót. Kết quả ghép luật OR mô hình của A6 (VME
bản ghép = VME luật khi chuyển cohort). CHƯA thấy: bất kỳ phép giữ lại theo họ gene
nào, và bất kỳ mô hình nào có cột luật làm đặc trưng.

**Giả thuyết.** 8g nói mô hình học hỏng với họ gene chưa có trong tập huấn luyện,
còn luật thì không. Nếu đúng, (a) phải tái lập được có hệ thống bằng cách giữ lại
từng họ, không chỉ ở Infantis; (b) thêm một cột "có bất kỳ họ nhân quả nào của
thuốc này" (luật làm đặc trưng, viết tắt RF) phải chữa được, vì khi đó mô hình học
trọng số cho cả lớp họ chứ không cho từng họ.

**Giao thức giữ lại theo họ (LOFO).** Ma trận thống nhất 3.685 bộ gen của A9. Với
thuốc d và họ f thuộc `FAM_DRUG[d]`: tập thử = bộ gen KHÁNG d mang f và không mang
họ nhân quả nào khác của d ("mang đơn"); tập huấn luyện = mọi bộ gen có nhãn d và
KHÔNG mang f. Ô đủ lực khi tập thử ≥ 15 bộ gen. Số đo = tỉ lệ bỏ sót (xác suất
< 0,5) trên tập thử. Nhánh: `full` (LR C=1), `masked` (p 0,5, 20 bản), `rf` (full
+ cột bất-kỳ-họ-nhân-quả), và mô tả thêm `collapsed` (cột bất-kỳ + các cột không
nhân quả, bỏ cột họ riêng; không phán xử). Luật bỏ sót 0 theo định nghĩa.

**Dự đoán và quy tắc.**
- A10.1 `full`: tỉ lệ bỏ sót trung bình các ô ≥ 0,50. Dưới 0,30 là giả thuyết 8g
  không tổng quát (đồng mang gene khác đã cứu).
- A10.2 `masked`: trung bình ≥ 0,40. Che cột KHÔNG chữa được họ chưa thấy (cột
  toàn 0 lúc huấn luyện thì che hay không cũng không có trọng số).
- A10.3 `rf`: trung bình ≤ 0,15. Trên 0,30 là cách chữa thất bại.
- A10.4 trong giao thức LOSO 45 ô của A9, mọi nhãn: VME trung bình `rf` ≤ VME luật
  + 0,010; AP `rf` ≥ AP `full` − 0,005; ME `rf` ≤ max(ME luật, ME `full`) + 0,005.
  Cả ba phải đạt.
- A10.5 nhãn sạch, gom theo thuốc: VME trung bình `rf` ≤ 0,040.
- A10.6 Infantis AXO: số ca `rf` bỏ sót − số ca luật bỏ sót ≤ 5 (nhánh `full`: 36).

Dự đoán riêng của em về chỗ dễ sai nhất: A10.4 phần VME, vì L2 chia trọng số giữa
cột bất-kỳ và cột họ riêng, và các ô nhãn bẩn kéo trọng số cột bất-kỳ xuống.

## Bổ sung A11, viết cùng lúc, trước khi chạy: 12 bộ gen Typhimurium kháng AMP mà trống determinant

**Đã thấy:** 12 bộ gen nội bộ kháng AMP không có họ nhân quả nào ở cả NARMS lẫn
NCBI; 7 kháng thêm thuốc khác. CHƯA thấy: cột `AST_phenotypes`,
`asm_stats_length_bp`, `asm_stats_n_contig` của bảng NCBI Pathogen Detection cho
bất kỳ bộ gen nào.

Nhóm D = kháng AMP, trống họ nhân quả (chú giải thống nhất); C = kháng AMP, có họ
nhân quả; S = nhạy AMP. Đều trong 1.167 Typhimurium nội bộ.

- A11.1 (nhãn có trung thành với nguồn không): trong các bộ gen D mà NCBI có ghi
  ampicillin trong `AST_phenotypes`, ≥ 80% ghi R. Nếu < 6 bộ gen có ghi thì KHÔNG
  KẾT LUẬN. Nếu đa số ghi S: lỗi nằm ở khâu nối nhãn của dự án, phải đính chính.
- A11.2 (thiếu yếu tố mang gene, không phải chú giải sót): trung vị độ dài bản lắp
  ráp C − S ≥ 30 kb; và trung vị của D gần S hơn gần C. Mann–Whitney D < C một
  phía p < 0,05 thì gọi là "mạnh", không thì chỉ là "đúng chiều". Nếu D ≈ C hoặc
  dài hơn C: giả thuyết "bản lắp ráp thiếu yếu tố" bị bác, phải nghĩ tới cơ chế
  không nằm trong catalog.
- Mô tả, không phán xử: số contig và N50 của D so với C, S (bản lắp ráp vụn hơn?);
  và cùng phép so cho mọi cặp (bộ gen, thuốc) kháng-mà-trống ở cả 7 thuốc.

Giới hạn nói trước: độ dài bản lắp ráp không tách được "mất plasmid trước khi giải
trình tự" khỏi "lệch mẫu"; A11 chỉ tách hai khả năng đó khỏi "có gene mà chú giải
sót" và "cơ chế mới trên nền bộ gen đủ".

## Bổ sung A12, viết 21/11 sau khi có A10 và A11, trước khi chạy: vì sao luật-làm-đặc-trưng thua, và hai cách chữa

**Đã thấy trước khi viết:** toàn bộ A10 (A10.3, A10.4 VME, A10.5, A10.6 SAI) và
A11. Bảng trọng số thăm dò của ba nếp gấp (AXO giữ Heidelberg, AMP và AXO giữ
Typhimurium): ở nhánh `rf` cột bất-kỳ chỉ được 3,1–4,7 trong khi chặn −5,8 đến
−6,3, phần còn lại nằm ở cột họ riêng (`blaCMY` +5,1), và `blaCTX-M` mang trọng số
ÂM (−1,0) ở AXO; ở nhánh `collapsed` cột bất-kỳ được 5,9–7,2 nhưng `aac` mang
−3,3 đến −3,5 ở AXO và làm hỏng 19/36 ca Heidelberg mà mọi nhánh khác bắt đủ.
CHƯA thấy: bất kỳ mô hình nào huấn luyện chỉ trên nhãn sạch, và nhánh gộp cột
cộng che cột.

**Hai giả thuyết về trọng số âm sai chỗ.** (H-nhãn) nhãn trộn phương pháp trong
tập huấn luyện (Infantis mang `blaCTX-M` + `aac` bị ghi nhạy AXO) dạy mô hình
trọng số âm; (H-cột) kể cả nhãn sạch, cột không nhân quả vẫn nhận trọng số âm do
tương quan thành phần gene, và phải che cột mới hết.

**Nhánh mới, cùng giao thức LOSO 45 ô của A9, chấm trên nhãn sạch gom theo thuốc:**
- `cm`: gộp cột (cột bất-kỳ + cột không nhân quả) rồi che cột không nhân quả
  (p 0,5, 20 bản), huấn luyện trên mọi nhãn.
- `full_sach`, `collapsed_sach`: như `full`, `collapsed` nhưng CHỈ huấn luyện trên
  nhãn sạch (broth MIC ngoài + nội bộ) của các serovar còn lại. Nếp gấp có < 10 ca
  kháng sạch để huấn luyện thì bỏ ô và báo số ô bỏ.

**Dự đoán và quy tắc.**
- A12.1 `cm` nhãn sạch: VME trung bình ≤ 0,040 VÀ AP trung bình ≥ 0,9661 (luật +
  0,010). Đạt cả hai thì đây là mô hình học đầu tiên của dự án vừa gần luật về bỏ
  sót vừa hơn luật về xếp hạng mà không cần ghép OR.
- A12.2 `cm` trong LOFO, sáu ô còn họ nhân quả khác trong tập huấn luyện (AMP ×4,
  AXO `blaCTX-M`, CHL `floR`): tỉ lệ bỏ sót trung bình ≤ 0,10. Năm ô độc quyền
  (FIS `sul`, TET `tet`, AUG/FOX/AXO `blaCMY`) báo riêng; em dự đoán vẫn ≥ 0,9 vì
  không còn họ nào để học trọng số lớp. Đây là giới hạn cấu trúc em KHÔNG lường
  trước khi viết A10.3.
- A12.3 (H-nhãn) `full_sach` nhãn sạch: VME trung bình ≤ 0,050 (từ 0,0634). Nếu
  vẫn > 0,058 thì nhãn bẩn KHÔNG phải nguyên nhân chính của khoảng cách mô hình–luật.
- A12.4 Heidelberg AXO, mọi nhãn: `collapsed_sach` bỏ sót ≤ 3/36 (từ 19), `cm` ≤ 3.
  Hai nhánh cùng đạt thì cả H-nhãn lẫn H-cột đều đủ để chữa; chỉ một nhánh đạt thì
  giả thuyết kia bị bác ở ô này.

Chỗ em nghĩ dễ sai nhất: A12.3, vì tập huấn luyện nhãn sạch nhỏ hơn hẳn và AMP
(phần lớn khoảng cách) không có dấu hiệu nhãn bẩn.

## Bổ sung A13, viết 21/11 sau A12, trước khi chạy: tấn công nhánh `cm`, và tách vì sao huấn luyện nhãn sạch hỏng

**Đã thấy:** A12 đủ. `cm` nhãn sạch VME 0,0357 / AP 0,9678 (luật 0,0320 / 0,9561)
với MỘT hạt giống, p 0,5. Theo thuốc, AP `cm` hơn luật ở 6/7 thuốc và kém ở CHL
(0,9470 so với 0,9611). `full_sach` VME 0,1582 (A12.3 sai). CHƯA thấy: hạt giống
khác, p khác, `cm` trong hai phép chuyển cohort, bootstrap, mọi nhánh lấy mẫu con.

**Phần 1, tấn công `cm` (cùng kiểu A4/A8 đã áp cho che cột).**
- A13.1 5 hạt giống × p ∈ {0,25; 0,5; 0,75}, LOSO 45 ô, nhãn sạch: cả 15 cấu hình
  có VME ≤ 0,045 và AP ≥ 0,9611. Một cấu hình trượt là kết quả phải ghi kèm điều
  kiện (như p 0,25 của A4).
- A13.2 bootstrap 2.000 lần theo bộ gen trong từng thuốc (hạt giống gốc, p 0,5):
  khoảng 95% của hiệu AP trung bình `cm` − luật KHÔNG chứa 0; khoảng 95% của hiệu
  VME trung bình `cm` − luật CÓ chứa 0. Nếu khoảng AP chứa 0: không được viết "hơn
  luật về xếp hạng", chỉ được viết "không kém".
- A13.3 chuyển cohort trên chú giải thống nhất, trung bình 7 thuốc: vào Typhimurium
  VME `cm` ≤ VME luật + 0,010; ra ngoài (nhãn broth) VME `cm` ≤ VME luật + 0,015.
- A13.4 CHL là chỗ `cm` kém luật về AP; mô tả, không phán xử: ME và AP theo serovar.

**Phần 2, vì sao `full_sach` hỏng.** Ba khả năng: (cỡ) tập nhãn sạch nhỏ hơn;
(thành phần) tập nhãn sạch gần như chỉ còn Typhimurium, tức cohort hẹp; (nhãn) lọc
nhãn tự nó có hại. Hai nhánh đối chứng, mỗi nhánh trung bình 3 hạt giống lấy mẫu,
huấn luyện bằng nhãn MỌI phương pháp:
- `full_co`: lấy ngẫu nhiên số dòng bằng đúng cỡ tập nhãn sạch của nếp gấp đó.
- `full_tp`: lấy theo đúng số dòng từng serovar của tập nhãn sạch của nếp gấp đó.
- A13.5 `full_co` nhãn sạch VME ≤ 0,080 (cỡ mẫu KHÔNG giải thích; khớp kết luận
  bão hoà 18/11).
- A13.6 `full_tp` nhãn sạch VME ≥ 0,120 (thành phần giải thích; khớp "đa dạng
  serovar thay thế số lượng"). Nếu `full_tp` < 0,09 trong khi `full_sach` 0,158
  thì lọc nhãn tự nó có hại và em không có lời giải thích sẵn.

## Bổ sung A14, viết 21/11 sau A13, trước khi chạy: số ca dương có giải thích được nhánh nhãn sạch không

**Đã thấy:** A13 đủ, và bảng thăm dò `a13_explore_train_counts.csv` (tập broth
ngoài có tỉ lệ kháng thấp hơn: CHL 5,4 so với 15,4 phần trăm). CHƯA thấy: bất kỳ
nhánh nào khớp số ca dương.

Nhánh `full_duong`: huấn luyện bằng nhãn mọi phương pháp, lấy mẫu sao cho từng
serovar có đúng số ca KHÁNG và số ca NHẠY như tập nhãn sạch của nếp gấp đó (thiếu
thì lấy hết). Trung bình 3 hạt giống lấy mẫu. LOSO 45 ô, chấm nhãn sạch.

- A14.1 VME `full_duong` ≥ 0,130 (so với `full_sach` 0,1582, `full_tp` 0,0914):
  số ca dương theo serovar giải thích phần lớn chỗ xấu đi, lọc nhãn tự nó trung
  tính. Nếu ≤ 0,105: số ca dương KHÔNG giải thích, và lọc nhãn sang broth tự nó
  làm mô hình xấu đi theo một cách em chưa hiểu.

## Bổ sung A15, viết cùng lúc, trước khi chạy: `cm` trên chú giải HAI pipeline

**Đã thấy:** `cm` trên chú giải thống nhất (A12, A13). Trên chú giải hai pipeline
(NDARO ngoài đã vá `sul` → NARMS nội bộ), kết quả cũ của A4/A6: VME vào Typhimurium
luật 0,0438, đủ họ 0,1887, che cột 0,0514, chỉ-họ-nhân-quả 0,0473; AP luật 0,9559.
Che cột đã THUA A4.4 ở thiết lập này. CHƯA thấy: `cm` trên bất kỳ ma trận hai
pipeline nào.

Vì sao đáng thử: thống nhất chú giải đòi chạy lại cả hai cohort bằng một công cụ.
Nếu `cm` chịu được lệch từ vựng mà không cần biết cột nào lệch, nó dùng được
ngay trên dữ liệu chú giải sẵn.

- A15.1 vào Typhimurium, ma trận ngoài đã vá `sul`, 5 hạt giống × p ∈ {0,5; 0,75}:
  cả 10 cấu hình có VME trung bình 7 thuốc ≤ 0,0488 (luật + 0,005) và AP ≥ 0,9609
  (luật + 0,005).
- A15.2 loại bỏ ba cột `aac`/`ant`/`qac` lúc kiểm thử trong LOSO cohort ngoài
  (giao thức A3, nhãn mọi phương pháp, hạt giống gốc, p 0,5): VME `cm` đổi không
  quá 0,010 (đủ họ: 0,1189 → 0,2607).
- A15.3 ma trận ngoài CHƯA vá `sul` (lỗ hổng chú giải còn nguyên): FIS VME `cm`
  vào Typhimurium ≤ 0,10 (đủ họ 0,8213). Lập luận: cột bất-kỳ hiếm khi bật nhưng
  khi bật thì gần như luôn kháng, nên trọng số vẫn lớn. Nếu > 0,30: `cm` không
  chịu được chú giải thiếu ở tập huấn luyện, và phải nói rõ.
- A15.4 chiều ngược (NARMS → NDARO đã vá `sul`, nhãn broth): VME `cm` trung bình ≤
  VME luật + 0,015.

## Bổ sung A16, viết 21/11 sau A14 và A15, trước khi chạy: chữa nhánh nhãn sạch bằng cách bù ca dương

**Đã thấy:** A14 (khớp số ca dương thì nhãn bẩn hỏng như nhãn sạch: 0,1558 so với
0,1582). CHƯA thấy: bất kỳ nhánh nhãn sạch nào có cân lớp hay gộp-rồi-che.

Nếu chẩn đoán "nghèo ca kháng" đúng thì hai cách bù phải chữa được, vẫn chỉ huấn
luyện trên nhãn sạch, LOSO 45 ô, chấm nhãn sạch:
- A16.1 `cm_sach` (gộp-rồi-che, p 0,5, chỉ nhãn sạch): VME ≤ 0,060. Lập luận: `cm`
  chỉ phải học MỘT trọng số nhân quả cho mỗi thuốc, vài chục ca dương là đủ.
- A16.2 `bal_sach` (LR đủ họ, cân lớp, chỉ nhãn sạch): VME ≤ 0,090 (từ 0,1582).
  ME báo kèm; em đoán ME ≥ 2 lần `full_sach` (0,0021), như A4.1.
- Nếu cả hai trượt: chẩn đoán "số ca dương" của A14 đúng về tương quan nhưng không
  dẫn tới cách chữa, và phải ghi vậy.

## Bổ sung A17, viết cùng lúc, trước khi chạy: lợi ích xếp hạng của `cm` đến từ đâu

**Đã thấy:** AP `cm` hơn luật 0,012 trên nhãn sạch (A13.2). CHƯA thấy: bất kỳ phép
tách theo tầng nào của điểm `cm`, và bất kỳ điểm số "luật + đếm" nào.

Luật cho điểm nhị phân nên mọi bộ gen cùng phía bị hoà nhau. Câu hỏi: phần AP
`cm` hơn luật là do HỌC được ngữ cảnh, hay chỉ do có một điểm phá hoà bất kỳ?
Điểm `cm` gốc (hạt giống gốc, p 0,5, huấn luyện mọi nhãn), nhãn sạch gom theo thuốc.

- A17.1 trong tầng luật-âm (không họ nhân quả), AUC của điểm `cm` cho ca kháng,
  trung bình các thuốc có ≥ 5 ca kháng và ≥ 5 ca nhạy trong tầng: ≥ 0,65.
- A17.2 trong tầng luật-dương: AUC trung bình ≥ 0,60 (cùng điều kiện đủ ca).
- A17.3 điểm tầm thường `luat_dem` = cột bất-kỳ + 0,001 × số họ KHÔNG nhân quả
  mang theo (không học gì): AP trung bình ≥ AP `cm` − 0,003. Nếu đúng: phần học
  của `cm` thừa, và mô hình tốt nhất của cả dự án cho bài toán này là luật cộng
  một phép đếm. Nếu `luat_dem` kém `cm` quá 0,006: ngữ cảnh HỌC được có giá trị.
  Giữa hai mức: không phân định.

Em nghiêng về A17.3 đúng, và A17.1 dễ sai nhất (A11 cho thấy nhóm kháng-mà-trống
của Typhimurium trống cả ngữ cảnh).

## Bổ sung A18, viết 21/11 sau A17, trước khi chạy: tấn công kết quả "luật cộng phép đếm"

**Đã thấy:** A17 và bootstrap sau đó (`luat_dem` AP 0,9655, `cm` 0,9678, luật
0,9561 trên nhãn sạch LOSO). AP `cm` khi chuyển cohort: vào 0,9703, ra 0,9649
(A13.3). LOSO mọi nhãn, trung bình 45 ô: `cm` 0,9359, đủ họ 0,9443, luật 0,8937.
CHƯA thấy: `luat_dem` ở bất kỳ thiết lập nào khác, và mọi kiểu phá hoà khác.

- A18.1 hai tập thử của phép chuyển cohort (Typhimurium nội bộ; cohort ngoài nhãn
  broth), trung bình 7 thuốc: AP `luat_dem` ≥ AP `cm` − 0,005 ở CẢ HAI.
- A18.2 LOSO 45 ô, nhãn mọi phương pháp: AP `luat_dem` ≥ 0,9309 (`cm` − 0,005).
  Em thấy đây là chỗ dễ sai nhất: nhãn bẩn làm luật hụt nhiều ca, và ngữ cảnh học
  được có thể bù ở đó.
- A18.3 đối chứng phá hoà NGẪU NHIÊN (cột bất-kỳ + 0,001 × số ngẫu nhiên, trung
  bình 20 lần), nhãn sạch: AP ≤ AP luật + 0,003. Nếu phá hoà ngẫu nhiên cũng đạt
  ~0,965 thì cả "lợi ích xếp hạng" là artifact của cách tính AP với điểm hoà, và
  phép đếm không mang thông tin gì.
- A18.4 mô tả: thay phép đếm bằng số họ không nhân quả CÓ TRỌNG SỐ đều nhưng chỉ
  tính trong tầng luật-âm hoặc chỉ trong tầng luật-dương, để biết phá hoà ở tầng
  nào tạo ra AP.

## Bổ sung A19, viết 21/11 sau A18, trước khi chạy: đo lại lợi ích xếp hạng với mốc so sánh công bằng

**Đã thấy:** A18 đủ. A18.3 SAI: phá hoà ngẫu nhiên nâng AP của luật từ 0,9561 lên
0,9626 (0,9552 tới 0,9676) trên nhãn sạch LOSO. Vậy AP của một điểm nhị phân bị
tính thiệt so với mọi điểm liên tục, và mọi câu "AP hơn luật" của dự án (kể cả
A13.2 của em) đã so với mốc quá thấp. Trên nhãn sạch LOSO, `cm` − luật-ngẫu-nhiên
= 0,0052 (suy ra được từ số đã thấy). CHƯA thấy: luật-ngẫu-nhiên trong hai phép
chuyển cohort và trong LOSO mọi nhãn; mọi khoảng tin cậy so với mốc mới.

Mốc mới `luat_nn`: cột bất-kỳ + 0,001 × số ngẫu nhiên, AP lấy trung bình 20 lần.

- A19.1 nhãn sạch LOSO, bootstrap 2.000 lần (mỗi lần rút lại số ngẫu nhiên):
  khoảng 95% của AP `cm` − `luat_nn` CÓ chứa 0. Tức trên nhãn sạch, không còn
  bằng chứng `cm` xếp hạng hơn luật.
- A19.2 vào Typhimurium: AP `cm` − `luat_nn` ≤ 0,008 (phần lớn là artifact).
- A19.3 ra ngoài, nhãn broth: AP `cm` − `luat_nn` ≥ 0,015 (lợi ích thật: ở đây
  cả luật lẫn `luat_dem` đều ~0,93 trong khi `cm` 0,965).
- A19.4 LOSO mọi nhãn, 45 ô: AP `cm` − `luat_nn` ≥ 0,020, và đủ họ − `luat_nn` ≥
  0,025 (nhãn trộn phương pháp có nhiều ca kháng luật-âm mà ngữ cảnh tìm được).
- Dù kết quả thế nào, mục 8j, 8k, 8o phải gắn ghi chú đính chính về mốc so sánh.

## Bổ sung A20, viết 21/11 sau A19, trước khi chạy: tính lại R8 với mốc công bằng

**Đã thấy:** A19; và R8 của phần chính (sau khi vá `sul`, mô hình hơn luật 0,0349
AP trên 6 ô FIS giữ lại một serovar ở cohort ngoài, p 0,031 = sàn; từng ô ở
`loso_fis.csv`: hiệu dương ở 4 ô, bằng 0 ở Kentucky và Newport). CHƯA thấy:
`luat_nn` trên ma trận hai pipeline của cohort ngoài.

Cùng 6 ô FIS, ma trận ngoài đã vá `sul`, LR đủ họ như phần chính:
- A20.1 hiệu AP trung bình mô hình − `luat_nn` ≤ 0,020.
- A20.2 số ô mô hình hơn `luat_nn` (hiệu > 0,001) ≤ 4/6, nên phép đảo dấu 6 ô
  không còn đạt sàn 0,031.
- Mô tả: cùng phép tính cho mọi ô đủ lực của 7 thuốc ở cohort ngoài.
Nếu A20.1 đúng: câu của kết luận Một ("khoảng cách AP tụt xuống 0,0349") phải sửa
thành "tụt xuống mức không còn phân định được".
