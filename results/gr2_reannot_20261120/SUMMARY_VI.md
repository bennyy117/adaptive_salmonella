> **Đính chính 08/12/2026:** tầng họ gene thống nhất dựng trong đợt này (`unified_family_amr.csv`,
> qua `canon.canon`) gộp theo tiền tố ba chữ, nên nó trộn các enzyme khác phổ vào một họ. Hậu quả
> đo được: `aph` (gồm strA và strB, tức `aph(3'')-Ib` và `aph(6)-Id`, của streptomycin) bị liệt là
> họ gây kháng gentamicin, làm luật tra gene báo nhầm 337 ô trên cohort ngoài và 95 ô trên cohort
> nội bộ; đồng thời `ant(2'')-Ia`, họ thật sự gây kháng gentamicin, bị bỏ. Luật allele của bảng
> NARMS (`gr2_residual/common.py`) **không** mang lỗi này. Mọi phép so ở cohort ngoài đi qua
> `canon.FAM_DRUG` từ 20/11 trở đi đều mang nó. Xem `results/gr2_catalog_20261208/`.

> **Đính chính 29/11/2026:** các kết quả trên "toàn bộ nhãn" của cohort ngoài trong tệp này dùng nhãn mà 75,9% là dự đoán của mô hình XGBoost của BV-BRC, không phải đo; nhóm "(unknown)" / "nhãn trộn phương pháp" chính là nhóm đó. Kết quả trên nhãn broth không bị ảnh hưởng. Xem `results/SUMMARY_20261129_VI.md`.

# Chạy lại chú giải có chữa được lỗi bỏ sót không: có, nhưng không phải theo cách em đã viết ngày 18/11

Chạy ngày 20/11/2026 theo `PREREGISTRATION.md` chốt trước, gồm phần chính và sáu
bổ sung A1 tới A6, mỗi bổ sung viết trước khi chạy và ghi rõ đã nhìn thấy gì. Kết
quả 18/11 ở `../gr2_scaling_20261118/` **không bị ghi đè**; hai kết luận của nó
(Bốn và Tám) được **đính chính** ở mục 6 dưới đây.

Ngày 21/11 thêm mười một bổ sung A10 tới A20 (mục 8h tới 8r). Mục 8q đính chính
cách so AP với luật ở mọi mục trước: họ gene chưa từng
thấy, 12 bộ gen kháng mà trống gene, và nhánh gộp cột rồi che cột.

Câu hỏi: `gr2_scaling_20261118/SUMMARY_VI.md` mục 7 điểm 3, do chính em viết, nói
*việc đáng làm nhất là chạy lại chú giải determinant*, dựa trên hai con số tương
quan. Lượt này làm **phép can thiệp** thật: chú giải lại họ `sul` trên cả 2.675 bộ
gen ngoài bằng AMRFinderPlus 4.2.7, cơ sở dữ liệu 2026-08-07.1, rồi đo lại.

---

## 1. Tám kết luận của phần chính và A1 tới A4 (A5 và A6 ở mục 8, 8b, 8c)

**Một. Chú giải lại chữa được catalog, đúng như dự đoán.** Tỉ lệ bộ gen ngoài
mang `sul` tăng từ 4,75 lên **19,78 phần trăm**; không lượt gọi cũ nào bị mất. Độ
nhạy catalog của FIS tăng từ 0,2032 lên **0,9900** trên toàn bộ nhãn và từ 0,00
lên **0,9231** trên nhãn broth MIC. Luật tra catalog hết thua mô hình học: khoảng
cách AP trên 6 ô FIS giữ lại một serovar tụt từ 0,6285 xuống **0,0349**, p 0,031,
đúng bằng sàn của phép đảo dấu 6 ô.

**Hai. Nhưng chú giải lại KHÔNG chữa được lỗi bỏ sót khi chuyển mô hình, và đây
là dự đoán quan trọng nhất em viết sai.** Em đoán VME của FIS khi chuyển từ 8
serovar ngoài vào Typhimurium sẽ từ 0,8213 xuống không quá 0,20. Thực tế nó chỉ
xuống **0,6280** (khoảng tin cậy 0,56 tới 0,69), dù trọng số `sul` đã từ 0,49 lên
6,19. Theo đúng quy tắc chốt trước, **khuyến nghị 18/11 bị bác**: chú giải đã
được chữa mà lỗi ngưỡng vẫn còn.

**Ba. Nguyên nhân thật là lệch từ vựng giữa hai pipeline chú giải.** Hệ số chặn
của mô hình là −6,92, nên một bộ gen chỉ mang `sul` có logit −0,73 và bị gọi là
nhạy. Phần còn thiếu do `qac` (trọng số 3,56) và `ant` (1,66) gánh. Ở cohort
ngoài, 83 phần trăm ca FIS kháng mang `qac` và 88 phần trăm mang `ant`; ở cohort
nội bộ là **0,5 và 4,8 phần trăm**, vì cột `Resistance Determinants` của NARMS
không ghi hai thứ này. Mô hình học ở ngoài đã chia bằng chứng sang những cột mà
cohort đích không bao giờ bật.

**Bốn. Bỏ ba cột lệch pipeline là đủ, và rẻ.** Bỏ `aac`, `ant`, `qac` rồi huấn
luyện lại: VME của FIS **0,0386**, của AMP từ 0,4573 xuống **0,1457**, trung bình
7 thuốc từ 0,1887 xuống **0,0593**. Cái giá bên trong cohort ngoài, nơi không có
lệch từ vựng, là **0,0046 AP**, p 0,20. Cả tám dự đoán của bổ sung A1 đều đạt.

**Năm. Phép giai thừa 2 nhân 2 lật thứ tự quan trọng của hai cách chữa, và em
lại đoán sai.** VME của FIS khi chuyển vào Typhimurium:

| | đủ 31 họ | bỏ ba cột |
|---|---:|---:|
| `sul` cũ | 0,8213 | **0,0725** |
| `sul` vá | 0,6280 | **0,0386** |

Em đoán ô `sul` cũ kèm bỏ ba cột vẫn trên 0,50. Nó là 0,0725. **Sửa từ vựng một
mình gần như đủ; sửa chú giải một mình thì không.** Bảng trọng số cho biết vì
sao: khi `sul` bị gọi thiếu, mô hình đặt **+7,39 lên `qac`** làm vật thế thân cho
`sul` (hai gene cùng nằm trên integron lớp 1) và `sul` chỉ còn +0,49. Cơ chế đầy
đủ vì vậy là: *lỗ hổng chú giải → mô hình học vật thế thân → vật thế thân không
có trong từ vựng của cohort đích → bỏ sót*. Cắt mắt xích nào cũng được, nhưng cắt
ở mắt xích từ vựng thì rẻ hơn nhiều.

**Sáu. Cơ chế này tái lập được bên trong MỘT pipeline, nên không phải do khác
phòng thí nghiệm hay khác serovar.** Giữ nguyên giao thức giữ lại một serovar của
18/11 trong cohort ngoài, huấn luyện bình thường, rồi lúc kiểm thử đặt ba cột về
0: VME trung bình 39 ô từ 0,1189 lên **0,2607**, riêng FIS từ 0,0224 lên
**0,7616**, trong khi **AP đổi 0,0007**. Đây là con số đáng nhớ nhất của lượt
này: *một lệch từ vựng làm lỗi bỏ sót tăng gấp đôi mà AP không nhúc nhích*. Ai
chỉ báo AP hay AUC khi chuyển mô hình giữa hai nguồn chú giải sẽ không bao giờ
thấy nó.

**Bảy. Kết luận Bốn của 18/11 ("VME tốn dữ liệu gấp mấy lần AP") phần lớn là cùng
một hiện tượng.** Đường cong nhánh B chạy lại với ba bộ đặc trưng:

| VME theo số bộ gen | 175 | 350 | 700 | 1.400 | tất cả |
|---|---:|---:|---:|---:|---:|
| đủ 31 họ | 0,2978 | 0,1897 | 0,1421 | 0,1308 | 0,1189 |
| chỉ họ nhân quả | 0,1950 | 0,1334 | 0,1325 | 0,1311 | 0,1183 |
| che cột khi huấn luyện | **0,1336** | 0,1322 | 0,1370 | 0,1265 | 0,1282 |

Với đủ 31 họ, đi từ 175 lên toàn bộ giảm VME 0,1790. Với che cột, cùng quãng đó
chỉ giảm **0,0054**: 175 bộ gen đã đủ. Dữ liệu thêm không mua được lỗi bỏ sót
thấp hơn; nó chỉ mua thời gian để mô hình gom trọng số từ cột đồng mang về cột
nhân quả. (Dự đoán của em cho nhánh chỉ họ nhân quả sai nhẹ ở một nửa: mức giảm
0,0767, trên ngưỡng 0,06 em viết.)

**Tám. Che cột khi huấn luyện là cách chữa không cần biết trước cột nào lệch,
nhưng nó KHÔNG qua được hết các phép tấn công của chính em, nên chưa được viết
thành kết quả dương sạch.** Chi tiết ở mục 4. Tóm tắt: nó chuyển thật vào
Typhimurium với VME 0,0514 mà không bỏ cột nào bằng tay, giữ AP 0,9572 bên trong
cohort ngoài (cao hơn chỉ họ nhân quả 0,0581, p 0,0013), và thắng phép cân bằng
lớp về báo động giả. Nhưng nó **giòn ở xác suất che 0,25** và lợi ích ở không
gian 59 cột thô chỉ bằng nửa ngưỡng em chốt.

---

## 2. Phán xử đầy đủ của phần chính

| mã | dự đoán | đo được | kết quả |
|---|---|---:|---|
| R1 | `sul` ở ngoài ít nhất 12 phần trăm | 19,78 | đạt |
| R2 | độ nhạy FIS, nhãn broth, ít nhất 0,85 | 0,9231 | đạt |
| R3 | độ nhạy FIS, mọi nhãn, từ 0,60 tới dưới 0,90 | 0,9900 | **sai** |
| R4 | VME chuyển vào Typhimurium không quá 0,20 | 0,6280 | **sai** |
| R5 | trọng số `sul` ít nhất 3,0 | 6,186 | đạt |
| R6 | AP chuyển vào đổi không quá 0,02 | +0,0183 | đạt |
| R7 | khoảng cách học trừ luật dưới 0,10 | 0,0349 | đạt, p ở sàn 0,031 |
| R8 | VME mô hình học trên ô FIS giảm ít nhất 0,10 | 0,1178 | đạt chiều, p 0,0625, **chưa đủ lực** |

**R3 sai theo hướng có ý nghĩa.** Em nghi nhãn FIS không phải broth cũng bẩn như
CHL, nên đoán độ nhạy trên mọi nhãn sẽ kẹt dưới 0,90. Nó là 0,99. Vậy nhãn FIS
của cohort ngoài **sạch**; con số 0,2032 ngày 18/11 hoàn toàn là lỗ hổng chú
giải, không có phần nào là nhãn. Điều này khác CHL, nơi độ nhạy vẫn 0,4867 sau
chú giải lại (họ `floR`, `cat`, `cmlA` đồng thuận 100 phần trăm với lượt gọi cũ),
tức CHL đúng là nhãn bẩn như 18/11 đã kết luận.

**`sul` là lỗ hổng duy nhất trong năm nhóm đã kiểm.** Cùng cách lấy ứng viên cho
bla, tet, phenicol: mọi họ đồng thuận ít nhất 0,9993 với lượt gọi NDARO cũ, không
họ nào được gọi thêm ở bộ gen nào. Dự đoán P1 đạt.

**Hiệu chỉnh ít mẫu.** Khớp lại hệ số chặn và hệ số tỉ lệ trên n bộ gen đích có
nhãn, 200 lần lặp. Với `sul` cũ, VME trung vị kẹt quanh 0,20 dù n = 100. Với
`sul` vá, **10 bộ gen đích** đã cho VME trung vị 0,039, và 20 bộ gen thì 92 phần
trăm số lần lặp xuống dưới 0,20. Tức là chú giải đúng cộng một nhúm nhãn đích
cũng chữa được, không cần sửa từ vựng. Với AMP, 20 bộ gen cho trung vị 0,1429.

---

## 3. Chiều ngược, và vì sao hai chiều hỏng theo hai kiểu khác nhau

Huấn luyện trên 1.167 bộ gen Typhimurium, kiểm thử trên 2.675 bộ gen ngoài.

| FIS, VME | `sul` đích cũ | `sul` đích vá |
|---|---:|---:|
| mọi nhãn | 0,7629 | **0,0100** |
| nhãn broth | 0,8654 | **0,0769** |

Ở chiều này chú giải lại là **toàn bộ** cách chữa, còn bỏ ba cột không đổi gì
(lệch 0,0041), đúng như dự đoán: mô hình học ở nội bộ chưa bao giờ thấy ba cột đó
bật nên không đặt trọng số lên chúng. VME trung bình 7 thuốc trên nhãn broth từ
0,1965 xuống **0,0698**.

Hai chiều vì vậy hỏng theo hai kiểu, và phải chữa theo hai cách:

- **Nguồn giàu cột hơn đích** (NDARO sang NARMS): mô hình dựa vào cột đích không
  có. Chữa ở phía **mô hình**: bỏ cột, chỉ họ nhân quả, hoặc che cột.
- **Đích thiếu lượt gọi gene nhân quả** (NARMS sang NDARO cũ): không mô hình nào
  cứu được một gene không được gọi tên. Chữa ở phía **chú giải**.

Còn một chỗ hỏng thứ ba ở chiều ngược mà cả hai cách đều không chữa: **AXO, VME
0,2857 trên nhãn broth**. Nguyên nhân khả dĩ là `blaCTX-M` gần như vắng ở
Typhimurium nội bộ (0,2 phần trăm) nên mô hình không học được trọng số cho nó.
Đây là thiếu **đa dạng determinant ở cohort huấn luyện**, khớp với kết luận Hai
của 18/11, và em **chưa kiểm** nó ở lượt này.

Dự đoán "sáu thuốc còn lại không đổi quá 0,01" sai ở AMP (đổi 0,0277): mô hình
AMP học ở nội bộ dùng `sul` làm tín hiệu đồng mang, nên vá `sul` ở đích cũng kéo
AMP theo.

---

## 4. Che cột khi huấn luyện: sáu phép tấn công

Cách làm: nhân tập huấn luyện thành 1 bản gốc cộng 20 bản sao; ở mỗi bản sao, mỗi
cột **không nhân quả** của thuốc đang xét bị đặt về 0 trên toàn bản sao với xác
suất 0,5. Cột nhân quả theo `FAM_DRUG` không bao giờ bị che.

| | AP trong cohort ngoài | VME sạch | VME khi mất ba cột | VME chuyển vào Typhimurium | báo động giả khi chuyển |
|---|---:|---:|---:|---:|---:|
| đủ 31 họ | 0,9537 | 0,1189 | 0,2607 | 0,1887 | 0,0013 |
| cân bằng lớp | 0,9545 | 0,0609 | 0,0957 | 0,0650 | 0,0075 |
| chỉ họ nhân quả | 0,8991 | 0,1183 | 0,1183 | 0,0473 | 0,0006 |
| che cột, có prior | **0,9572** | 0,1282 | 0,1308 | 0,0514 | 0,0013 |
| che mọi cột, không prior | 0,9459 | 0,0873 | 0,0930 | 0,0467 | 0,0137 |

| mã | tấn công | kết quả | che cột |
|---|---|---|---|
| A4.1 | chỉ là dịch hệ số chặn? | cân bằng lớp đạt VME 0,0650 nhưng báo động giả gấp **5,9 lần**; bên trong cohort ngoài báo động giả 0,058 so với 0,012 | **sống** |
| A4.2 | có cần prior không? | che không prior đạt VME ngang hoặc thấp hơn, nhưng báo động giả gấp **10 lần** khi chuyển và gấp 6 lần bên trong cohort ngoài | prior cần cho **báo động giả**, không cần cho VME; khoảng dự đoán của em sai |
| A4.3 | hạt giống và xác suất che | p 0,5 và 0,75: cả 10 cấu hình trong 0,0452 tới 0,0480. **p 0,25: có hạt giống cho 0,1051** | **thua** theo quy tắc chốt trước |
| A4.4 | không gian 59 cột thô | VME khi mất cột: 0,1847 xuống 0,1416, chênh **0,0431**, ngưỡng chốt 0,08 | **thua** theo quy tắc chốt trước |
| A4.5 | cứu chú giải chưa vá? | `sul` cũ, che cột: VME FIS **0,1014** (đủ 31 họ: 0,8213), trọng số `sul` từ 0,49 lên 2,48 | đạt |
| A4.6 | nhãn broth | VME khi mất cột 0,0671 so với 0,1541 của đủ 31 họ, chênh 0,0870 | đạt |

**Phán xử theo đúng quy tắc em viết trước:** che cột chỉ được viết thành kết quả
dương khi A4.1, A4.3, A4.4, A4.6 cùng không làm nó thua. Nó thua A4.3 và A4.4.
Vậy câu được phép viết là: *che cột với xác suất từ 0,5 trở lên là một cách chữa
hoạt động trong không gian họ, ổn định qua hạt giống ở mức đó, nhưng giòn ở xác
suất che thấp và lợi ích ở không gian cột thô nhỏ hơn mức em chốt*. Không được
viết "che cột giải quyết lệch từ vựng".

Lý do khả dĩ của A4.4, ghi rõ là **giả thuyết**: ở không gian thô, mỗi họ bị xé
thành vài cột hiếm nên bản thân mô hình đủ 60 cột đã ít dựa vào ba họ đó hơn (mất
cột chỉ làm VME tăng 0,0342, so với 0,1418 ở không gian họ), tức là có ít thứ để
chữa hơn.

---

## 5. Hai phát hiện mô tả

**`ANT` và `aadA` là cùng một thứ dưới hai tên.** Ở cohort ngoài, lớp `ANT` có ở
71,6 phần trăm bộ gen và cột `aadA` ở 29,1 phần trăm, **ít nhất một trong hai có
ở 98,9 phần trăm**, cả hai cùng bật chỉ ở 1,8 phần trăm. Một đặc trưng có mặt ở
gần như mọi bộ gen dưới tên này hoặc tên kia không phải là sinh học biến thiên;
nó là **biến đợt chú giải**. Mô hình đã học `ant` dương và `aadA` âm cho FIS, tức
là học cả đợt chú giải.

**Bản đồ độ giòn.** Đặt từng họ không nhân quả về 0 lúc kiểm thử. Dự đoán của em
rằng `ant` đứng đầu ở ít nhất 4 thuốc **sai hoàn toàn** (0 thuốc). Họ nguy hiểm
nhất là `qac` cho FIS (+0,2483 VME) và `floR` cho AMP (+0,1078); AUG, AXO, FOX
không giòn với họ nào. Dưới che cột, mức tăng lớn nhất còn 0,0742.

---

## 6. Đính chính hai kết luận của 18/11

**Kết luận Tám của 18/11** viết: *lỗ hổng chú giải trong dữ liệu huấn luyện không
làm hỏng thứ tự, nó làm hỏng ngưỡng.* Câu đó **chưa đủ và dẫn tới khuyến nghị
sai**. Câu đúng: lỗ hổng chú giải khiến mô hình học vật thế thân (`qac` thay
`sul`), và ngưỡng hỏng vì **cohort đích không ghi vật thế thân đó**. Vá lỗ hổng
mà không sửa từ vựng thì VME vẫn 0,63.

**Kết luận Bốn của 18/11** viết: *chỉ số lâm sàng tốn dữ liệu gấp mấy lần chỉ số
xếp hạng.* Câu đó đúng **cho mô hình đủ 31 họ** và sai như một phát biểu về bài
toán. Với che cột, 175 bộ gen đã cho VME 0,1336, ngang toàn bộ dữ liệu.

**Mục 7 điểm 3 của 18/11** ("việc đáng làm nhất là chạy lại chú giải") thay bằng:

1. **Khi chuyển mô hình giữa hai nguồn chú giải, việc đầu tiên là đối chiếu từ
   vựng**, không phải chú giải lại. So tỉ lệ mang từng cột ở hai cohort; cột nào
   có nhiều ở nguồn mà gần như vắng ở đích thì bỏ, hoặc chỉ dùng họ nhân quả.
   Việc này không cần nhãn đích và không cần tải một trình tự nào.
2. **Chú giải lại vẫn cần, nhưng cho chiều ngược**: khi cohort *đích* thiếu lượt
   gọi gene nhân quả. Ở đó nó là toàn bộ cách chữa (FIS 0,76 xuống 0,01).
3. **Báo VME cùng AP ở mọi phép chuyển.** Lệch từ vựng vô hình với AP.

---

## 7. Những phát biểu KHÔNG được nói từ lượt chạy này

- **Không** được nói "chú giải lại vô ích". Nó chữa trọn chiều ngược và chữa
  catalog; nó chỉ không chữa được chiều NDARO sang NARMS.
- **Không** được nói "che cột giải quyết lệch từ vựng". Nó thua hai trong sáu
  phép tấn công chốt trước.
- **Không** được nói R8 đã chứng minh. Sáu ô có sàn p 0,031; p đo được 0,0625.
- **Không** được nói `sul` là lỗ hổng chú giải duy nhất của cohort ngoài. Nó là
  lỗ hổng duy nhất **cho 7 thuốc chính**; mục 8c tìm thêm `dfrA` (thiếu 15 lần)
  và `qnr` (thiếu gần 3 lần).
- **Không** được nói "thống nhất chú giải là đủ". Nó chữa chiều vào Typhimurium
  và làm xấu chiều ngược ở AMP (mục 8).
- **Không** được dùng con số VME 0,0386 của FIS mà quên rằng trần luật tra catalog
  trên cohort nội bộ cũng đúng 0,0386: mô hình chỉ **về tới** luật, không vượt.
- **Không** được nói gì về kiến trúc tập gene hay nhánh đồ thị từ lượt này.
- **Không** được nói "mô hình học suy rộng được sang gene kháng mới". Nó bỏ sót
  98 phần trăm ca của một họ chưa thấy (mục 8h); năm ô độc quyền không nhánh nào
  chữa được.
- **Không** được nói nhánh gộp-rồi-che "thắng luật". Nó ngang luật về bỏ sót;
  về xếp hạng nó hơn rõ chỉ ở cohort ngoài và nhãn mọi phương pháp, còn trên nhãn
  sạch LOSO thì không phân định (mục 8k, 8q).
- **Không** được nói "huấn luyện trên nhãn sạch có hại". Chỗ xấu đi là do tập
  broth nghèo ca kháng; khớp số ca dương thì nhãn bẩn hỏng y như vậy (mục 8l).
- **Không** được so AP của mô hình với AP của luật trần. Điểm nhị phân bị tính
  thiệt; phải so với luật phá hoà ngẫu nhiên (mục 8q).
- **Không** được nói "luật cộng phép đếm là đủ". Nó thua ở chiều ra ngoài và ở
  nhãn mọi phương pháp (mục 8p).
- **Không** được nói `cm` ngang luật trên dữ liệu chú giải sẵn của hai pipeline.
  Ở đó nó trượt ngưỡng chốt trước ở 3/10 cấu hình (mục 8m).
- **Không** được nói 12 bộ gen kháng-mà-trống là "cơ chế kháng mới". Bản lắp ráp
  của chúng ngắn như bộ gen nhạy (mục 8i).

---

## 8. Chú giải thống nhất hai cohort (bổ sung A5)

Mọi cách chữa ở trên là chữa ở phía mô hình. Cách chữa tận gốc là cho hai cohort
cùng một bộ từ vựng. NCBI Pathogen Detection đã chạy AMRFinderPlus cho mọi isolate
Salmonella (bảng `PDG000000002.4305.amr.metadata.tsv`, 914.768 isolate). Cohort
nội bộ nối qua mã PDT: **1.167 trên 1.167**. Cohort ngoài nối qua
`biosample_accession`: **2.518 trên 2.675**, 100 trong 157 bộ gen không nối được
thuộc Kentucky. Cả hai cohort đều là AMRFinderPlus 4.2.5 hoặc 4.2.7, chế độ
COMBINED ở 3.675 trên 3.685 bộ gen.

**Phép thử chính U3 đạt cả ba ngưỡng.** LR C = 1, **đủ mọi họ, không bỏ cột,
không che cột**, huấn luyện trên cohort ngoài, kiểm thử trên Typhimurium, trên
đúng tập bộ gen nối được:

| VME | hai pipeline, `sul` vá | chú giải thống nhất |
|---|---:|---:|
| AMP | 0,4724 | **0,1457** |
| FIS | 0,6473 | **0,0435** |
| trung bình 7 thuốc | 0,1949 | **0,0645** |
| AP trung bình | 0,9644 | 0,9663 |

Vậy giả thuyết từ vựng được **xác nhận tận gốc**: không đổi mô hình, không đổi
nhãn, không đổi bộ gen, chỉ đổi nguồn chú giải cho thống nhất, lỗi bỏ sót giảm
còn một phần ba. Con số 0,0645 gần trùng 0,0593 của cách bỏ ba cột bằng tay, tức
là cách chữa rẻ ở mục 1 đã lấy được gần hết lợi ích của cách chữa đắt.

**Bảng thống nhất cũng xác nhận `ANT` là artifact.** Lớp `ANT` của NDARO có ở 71,6
phần trăm bộ gen ngoài; dưới AMRFinderPlus của NCBI họ `ant` chỉ có ở **2,3 phần
trăm**. `qac` (từ cột `stress_genotypes`) có ở 14,3 phần trăm bộ gen ngoài và
**9,0 phần trăm** bộ gen nội bộ, so với 0,1 phần trăm trong cột NARMS; dự đoán U2
của em là ít nhất 10 phần trăm, **hụt**.

**Lượt chú giải lại của em khớp NCBI gần tuyệt đối.** Trên 2.518 bộ gen ngoài nối
được, lượt gọi `sul` của em (chế độ protein, ứng viên theo tên product) trùng
NCBI ở **99,96 phần trăm** bộ gen; mười hai họ còn lại trùng từ 99,96 tới 100
phần trăm. Giới hạn "lấy ứng viên theo tên product có thể bỏ lọt" vì vậy không
cắn: NCBI chạy trên cả bản lắp ráp và ra cùng kết quả.

**Chiều ngược thì chú giải thống nhất làm XẤU đi, và dự đoán U6 của em sai.**
Typhimurium sang 8 serovar ngoài, nhãn broth: VME trung bình **0,0834** (ngưỡng
0,08), so với 0,0460 của hai pipeline với `sul` vá trên cùng tập. Toàn bộ phần
xấu đi nằm ở **AMP: 0,0549 lên 0,2637**. Đã mổ: mô hình AMP học ở nội bộ cho một
bộ gen chỉ mang `blaTEM` logit **+0,16**, tức là sát mép ngưỡng; 12 trong 24 ca
bị bỏ sót có hồ sơ `aac + aadA + blaTEM (+ fosA) + tet`, và các trọng số âm nhỏ
của `aac` và `fosA` (hai họ gần như vắng ở nội bộ: 1,3 và 0,2 phần trăm, nhưng có
ở 11,9 và 20,5 phần trăm bộ gen ngoài) đủ kéo chúng xuống dưới 0,5. `fosA` ở đây
là khác biệt **sinh học thật** theo serovar, không phải lệch pipeline.

Đây là **cùng một bệnh ở dạng đối xứng**: cột hiếm ở nguồn mà phổ biến ở đích thì
mang một trọng số gần như ngẫu nhiên, và thống nhất từ vựng làm lộ ra nhiều cột
như vậy hơn chứ không ít đi. Thống nhất chú giải chữa được lệch pipeline; nó
**không** chữa được lệch thành phần gene thật giữa hai cohort. Luật tra catalog
(mục 8b) miễn nhiễm với cả hai.

### 8c. Đối chứng bằng proteome đầy đủ

Tải toàn bộ proteome PATRIC của cohort ngoài: 2.669 trên 2.675 bộ gen (6 bộ gen
tải hỏng), 278.151 trình tự protein khác nhau, chạy AMRFinderPlus 4.2.7 chế độ
protein có `--plus`. AMRFinderPlus sập ở bước `amr_report` với 7 protein; chúng
được cô lập bằng cách chia đôi dần và bỏ qua, danh sách ở
`amrfinder_full_skipped.txt`.

**Cách lấy ứng viên theo tên product không bỏ lọt gì.** Ở cả 15 họ thuộc năm nhóm
đã lấy (bla, tet, phenicol, `sul`), số bộ gen mà proteome đầy đủ gọi được còn
cách lấy theo tên product thì không là **0**. Dự đoán "bỏ lọt không quá 1 phần
trăm" đạt ở mức tuyệt đối. Giới hạn nêu ở mục 9 vì vậy **không cắn**.

**Ba nguồn độc lập khớp nhau.** Proteome đầy đủ của em so với NCBI, trên 2.512 bộ
gen chung, đồng thuận từ **99,56 tới 100 phần trăm** ở cả 26 họ so được; `sul`
99,96, `qac` 99,96, `ant` 100.

**Và nó lộ thêm hai lỗ hổng của bảng NDARO cũ ngoài `sul`**, ở những họ lượt chính
không kiểm vì chúng không thuộc 7 thuốc chính:

| họ | NDARO cũ | proteome đầy đủ | NCBI |
|---|---:|---:|---:|
| `sul` | 4,68 | 19,75 | 17,60 |
| `dfrA` | 0,37 | 5,58 | 5,21 |
| `qnr` | 0,86 | 2,44 | 2,23 |
| `ant` | 71,75 | 2,14 | 2,27 |
| `aadA` | 28,92 | 18,88 | 17,32 |

(Phần trăm bộ gen mang; cột NCBI tính trên tập nối được nên lệch nhẹ về mẫu số.)
`dfrA` bị gọi thiếu **mười lăm lần**, nặng hơn cả `sul`; `qnr` thiếu gần ba lần.
Câu "`sul` là lỗ hổng duy nhất" ở mục 2 vì vậy chỉ đúng cho 7 thuốc chính.

Em đã kiểm ngay (thăm dò, không chốt trước, `qnr_check.csv`) xem lỗ hổng `qnr`
có làm lệch các con số CIP và NAL cũ không: **không**. Vá `qnr` thêm 42 bộ gen
mang, trong đó **0 ca CIP kháng và 2 ca NAL kháng**; độ nhạy catalog của NAL chỉ
từ 0,1992 lên 0,2034 còn độ đặc hiệu tụt từ 0,9954 xuống 0,9772. `qnr` chỉ cho
giảm nhạy mức thấp, không vượt ngưỡng kháng lâm sàng, nên đây là lỗ hổng chú giải
**có thật nhưng không cắn** vào nhãn S/R. `dfrA` thì không có thuốc tương ứng
trong bộ nhãn (không có trimethoprim) nên không kiểm được.

### 8d. Hai phép đo mà chú giải thống nhất mới cho phép (bổ sung A7)

**Chiều ngược, bốn nhánh, nhãn broth.** Typhimurium sang 8 serovar ngoài, cùng một
nguồn chú giải cho cả hai phía.

| | AP | VME | báo động giả | VME của AMP | VME của AXO |
|---|---:|---:|---:|---:|---:|
| đủ 30 họ | 0,9676 | 0,0834 | 0,0048 | 0,2637 | 0,1282 |
| chỉ họ nhân quả | 0,9412 | 0,0832 | 0,0045 | 0,1978 | 0,1282 |
| che cột | 0,9638 | **0,0356** | 0,0052 | **0,0659** | **0,0513** |
| luật tra catalog | 0,9311 | 0,0299 | 0,0057 | 0,0220 | 0,0256 |

Che cột chữa được chỗ hỏng AMP mà mục 8 để ngỏ, và đây là lần đầu trong lượt này
nó làm được điều **chỉ họ nhân quả không làm được**: chỉ họ nhân quả vẫn bỏ sót
19,8 phần trăm ca AMP (dự đoán "không quá 0,08" của em **sai**), vì `blaTEM` chỉ
có ở 4 phần trăm bộ gen nội bộ nên trọng số của nó bị ghìm dù không còn cột nào
tranh. Che cột về gần tới luật ở VME (0,0356 so với 0,0299) mà giữ AP cao hơn
luật 0,0327.

Dự đoán thứ hai của em cũng **sai**, theo hướng có lợi cho che cột: em đoán không
cách huấn luyện nào cứu được AXO vì `blaCTX-M` gần như vắng ở Typhimurium. Che
cột đưa AXO từ 0,1282 xuống 0,0513. Em **chưa mổ** vì sao; giả thuyết là che cột
buộc mô hình giữ trọng số dương trên các họ đồng mang với kháng cephalosporin thế
hệ ba thay vì dồn hết vào `blaCMY`.

Giới hạn ở mục 4 vẫn nguyên: che cột thua hai phép tấn công chốt trước, nên kết
quả này **mở rộng phạm vi nơi nó có ích**, không gỡ được hai lần thua đó.

**Typhimurium làm serovar thứ chín, lần này không lẫn pipeline.** 18/11 mục 6(a)
đo +0,0014 AP với FIS âm 0,0202 và ghi rõ con số đó lẫn với khác biệt pipeline.
Trên chú giải thống nhất, 38 ô đủ lực: thêm 1.167 bộ gen Typhimurium đổi AP
**+0,0038** (p 0,084), VME −0,0016 (p 0,125), và ô FIS **+0,0013**. Phần âm ở FIS
ngày 18/11 vì vậy là **artifact pipeline**, đúng như lời cảnh báo khi đó. Kết
luận Một của 18/11 (cohort đã bão hoà về số bộ gen) đứng vững trên phép đo sạch:
thêm một nửa số bộ gen nữa, từ một serovar mới, không đổi gì đo được.

### 8e. Che cột trước hai phép tấn công đã thua, trên chú giải thống nhất (bổ sung A8)

Lặp lại A4.3 và A4.4 trên chú giải thống nhất, cả hai chiều. Mốc đủ 30 họ: VME
trung bình 0,0645 khi vào Typhimurium, 0,0834 khi ra ngoài (nhãn broth).

| VME trung bình, 5 hạt giống | vào, nhỏ nhất tới lớn nhất | ra, nhỏ nhất tới lớn nhất |
|---|---:|---:|
| xác suất che 0,25 | 0,0509 tới 0,0551 | 0,0562 tới **0,0703** |
| xác suất che 0,5 | 0,0408 tới 0,0509 | 0,0356 tới 0,0520 |
| xác suất che 0,75 | 0,0368 tới 0,0401 | 0,0272 tới 0,0272 |

Cả 10 cấu hình với xác suất che từ 0,5 đều dưới ngưỡng chốt trước ở cả hai
chiều; xác suất 0,25 vẫn giòn ở chiều ra, đúng như dự đoán. Báo động giả không
đổi theo cấu hình (0,0020 tới 0,0028 khi vào, 0,0052 khi ra). Số bản sao 5, 20,
50 cho biên độ 0,0192, sát ngưỡng 0,02, và **càng nhiều bản sao càng tốt** (vào:
0,0600, 0,0522, 0,0408).

**Không gian ký hiệu gene, 46 cột allele**, phép tấn công mà che cột đã thua ở
A4.4: lần này che cột giảm VME **0,0698** khi vào (0,1213 xuống 0,0515) và
**0,0362** khi ra (0,1066 xuống 0,0704), cả hai vượt ngưỡng 0,03. Báo động giả
tăng ở chiều ra (0,0053 lên 0,0098), phải nói kèm.

**Phán xử theo quy tắc chốt trước ở A8:** che cột được nâng lên thành **kết quả
dương có điều kiện**. Câu được phép viết: *trên chú giải thống nhất, che cột
không nhân quả với xác suất từ 0,5 trở lên giảm lỗi bỏ sót khi chuyển cohort ở cả
hai chiều, ở cả mức họ lẫn mức allele, ổn định qua hạt giống, không làm tăng báo
động giả ở mức họ.* Ba điều kiện đi kèm bắt buộc: (i) xác suất che thấp thì giòn;
(ii) trên chú giải **hai pipeline** nó vẫn thua A4.4, tức là nó không thay được
việc thống nhất từ vựng; (iii) nó cần biết họ nào là nhân quả, và về VME nó chỉ
**về gần tới** luật tra catalog chứ không vượt.

**Mổ AXO (A8.4): cơ chế em đoán đúng một nửa.** Dưới che cột, trọng số
`blaCTX-M` của mô hình học ở nội bộ tăng từ 0,928 lên **5,622**, gấp 6 lần, đúng
chiều em đoán: cột nhân quả không bị che nên giữ được trọng số dù chỉ có ở 2 bộ
gen. Nhưng một bộ gen **chỉ** mang `blaCTX-M` vẫn có logit **−0,80**, chưa vượt
ngưỡng (dự đoán "dương" của em sai). Các ca AXO được cứu vì vậy là nhờ
`blaCTX-M` **cộng** với họ đồng mang, không phải nhờ riêng nó.

### 8f. Bảng tổng kết: chín serovar, một nguồn chú giải (bổ sung A9)

Gộp 3.685 bộ gen của 9 serovar, giữ lại từng serovar kể cả Typhimurium, 45 ô đủ
lực. Đây là phép đo tổng kết của nhánh này.

| | mọi nhãn, 45 ô | | | nhãn sạch, gom theo thuốc | | |
|---|---:|---:|---:|---:|---:|---:|
| | AP | VME | báo động giả | AP | VME | báo động giả |
| luật tra catalog | 0,8937 | **0,0737** | 0,0131 | 0,9561 | **0,0320** | 0,0025 |
| LR đủ 30 họ | 0,9443 | 0,1001 | 0,0136 | 0,9668 | 0,0634 | 0,0049 |
| che cột, p 0,5, 20 bản sao | 0,9423 | 0,0924 | 0,0136 | 0,9692 | 0,0504 | 0,0030 |
| che cột, p 0,75, 50 bản sao (chọn sau A8) | 0,9381 | 0,0844 | 0,0151 | 0,9710 | 0,0378 | 0,0032 |

Nhãn sạch là broth MIC cho 8 serovar ngoài cộng nhãn NARMS của Typhimurium, từ
1.341 tới 1.747 bộ gen mỗi thuốc.

**Dưới chú giải sạch và nhãn sạch, không thuốc nào mà mô hình học bỏ sót ít hơn
luật tra catalog** (A9.5 đạt: chênh lớn nhất theo chiều có lợi cho che cột là
0,0000). Luật bỏ sót 3,2 phần trăm ca kháng; LR đủ họ bỏ sót gấp đôi. Thứ mô hình
học mua được là **xếp hạng**: AP hơn luật 0,011 tới 0,015 trên nhãn sạch và 0,049
trên mọi nhãn. Khoảng cách AP lớn trên mọi nhãn chủ yếu đến từ nhãn bẩn (CHL ở
Anatum và Enteritidis: VME 0,47 ở mọi nhánh), nơi mô hình học theo được nhãn còn
luật thì không.

**Hai dự đoán của em về che cột sai, và chúng thu hẹp kết quả dương ở mục 8e.**
Em đoán che cột giảm VME ít nhất 0,02 so với đủ họ; nó chỉ giảm **0,0076**. Em
đoán nó cách luật không quá 0,015; nó cách **0,0187**. Lý do đọc được từ bảng
theo serovar: khi tập huấn luyện đã gồm 8 serovar chung một từ vựng thì mô hình
đủ họ ít dựa vào cột đồng mang hơn, nên che cột còn ít thứ để chữa. Lợi ích của
che cột ở mục 8d và 8e (giảm một nửa VME) là lợi ích **khi cohort huấn luyện
hẹp**, một serovar hoặc lệch từ vựng; nó không phải lợi ích chung.

Câu ở mục 8e vì vậy phải đọc kèm điều kiện thứ tư: *(iv) lợi ích lớn khi cohort
huấn luyện hẹp hoặc khác thành phần với cohort đích; khi huấn luyện đã đa dạng và
chung từ vựng thì lợi ích còn dưới 0,01 VME.*

**Chỗ còn hỏng thật sau tất cả các cách chữa** nằm ở Infantis (VME của luật
0,1051, của LR đủ họ 0,2304) và ở AMP trên nhãn sạch (luật 0,0483, mọi mô hình
học từ 0,10 tới 0,16). Em chưa mổ hai chỗ này.

### 8g. Mổ hai chỗ còn hỏng sau A9 (thăm dò, KHÔNG chốt trước)

Mục này chỉ mô tả, không có dự đoán viết trước, nên đọc như giả thuyết đã có số
đỡ chứ không như phán xử. Bảng ở `a9_diag_infantis.csv` và
`a9_diag_amp_missed.csv`.

**Infantis: lỗi của luật là nhãn bẩn, lỗi riêng của mô hình là determinant chưa
từng thấy.** Giữ lại Infantis, luật bỏ sót 31 trong 85 ca AXO kháng và 21 trong 73
ca CHL kháng. Nhưng trong các ca bị bỏ sót đó, số ca có nhãn broth MIC là **0**
ở cả 7 thuốc; 30 trong 31 ca AXO không có nhãn broth, và 22 ca mang đúng một hồ
sơ `aadA + gyrA + sul + tet` không có beta lactamase nào. Trên nhãn broth của
Infantis luật không bỏ sót ca nào ở thuốc nào. Đây là lần thứ ba dự án gặp cùng
một artifact nhãn trộn phương pháp, sau Anatum NAL và CHL ở Anatum và
Enteritidis.

Còn phần mô hình bỏ sót **thêm** so với luật (36 ca AXO, 26 ca AMP) thì gần như
toàn bộ mang `blaCTX-M`, họ đặc trưng của Infantis. Giữ lại Infantis thì tập
huấn luyện gần như không còn `blaCTX-M`, nên mô hình cho nó trọng số 1,21 với
AXO (so với 7,89 của `blaCMY`) và không cho trọng số đáng kể nào với AMP. Luật
biết `blaCTX-M` mà không cần thấy nó. Đây là thiếu **đa dạng determinant ở tập
huấn luyện**, đúng cơ chế đã gặp ở AXO chiều ngược (mục 3), và là lý do thực tế
nhất để giữ luật tra catalog bên cạnh mọi mô hình học.

**AMP trên nhãn sạch: 12 trong 14 ca luật bỏ sót là Typhimurium không mang một
determinant nào ở cả hai nguồn chú giải.** Kiểu gen NCBI của cả 12 ca chỉ có
`mdsA, mdsB` (bơm nội tại), và cột NARMS cũng rỗng. 12 trong 199 ca AMP kháng
của Typhimurium là 6,0 phần trăm, tức là **toàn bộ** VME 0,0603 của luật trên
cohort nội bộ. Trong 12 ca đó, 7 ca còn kháng thêm thuốc khác (trung bình 2,25
thuốc), có một ca kháng cả 7 thuốc mà bộ gen không mang một gene kháng nào. Một
bộ gen kháng 7 thuốc mà trống determinant thì giải thích hợp lý nhất là **bản lắp
ráp không chứa yếu tố mang gene kháng** (mất plasmid trước khi giải trình tự,
hoặc lệch mẫu giữa isolate đo kháng sinh đồ và isolate giải trình tự), không phải
cơ chế mới. 5 ca chỉ kháng AMP thì em không phân biệt được với dữ liệu hiện có.

Hệ quả: sàn lỗi bỏ sót khoảng 3 phần trăm của mục 8f **không phải sàn của mô
hình hay của catalog**, mà là tỉ lệ bất đồng kiểu hình với kiểu gen của chính bộ
dữ liệu. Không đặc trưng bộ gen nào hạ được nó; muốn hạ phải quay lại đĩa nuôi
cấy. Và ở mọi họ nhân quả của AMP đứng một mình, tỉ lệ kháng trên nhãn sạch là
1,000 (`blaCARB` 73 ca, `blaCMY` 92, `blaCTX-M` 16) hoặc 0,963 (`blaTEM` 81 ca),
nên phía ngược lại, báo động giả, cũng gần như không còn chỗ để cải thiện.

Một chỗ thiếu nhỏ của catalog lộ ra trong lúc mổ: `blaFOX` không có trong danh
sách họ nhân quả của AMP ở `FAM_DRUG`, làm luật bỏ sót đúng 1 ca. Em **không
sửa** `canon.py` vì nó là đường chạy của kết quả đã công bố.

---

### 8h. Họ gene chưa từng thấy, và luật làm đặc trưng (bổ sung A10, chạy 21/11)

Mục 8g là thăm dò. A10 chốt trước rồi thử có hệ thống: với từng thuốc và từng họ
nhân quả, bỏ MỌI bộ gen mang họ đó khỏi tập huấn luyện, rồi thử trên các bộ gen
kháng chỉ mang đúng họ đó. 11 ô đủ lực (≥ 15 bộ gen thử), ma trận thống nhất
3.685 bộ gen. Luật tra catalog bỏ sót 0 theo định nghĩa.

| thuốc | họ giữ lại | số thử | đủ họ | che cột | luật làm đặc trưng | gộp cột |
|---|---|---|---|---|---|---|
| AMP | `blaCARB` | 108 | 1,0000 | 1,0000 | 0,1296 | 0,0000 |
| AMP | `blaCMY` | 209 | 0,9904 | 1,0000 | 0,4258 | 0,0000 |
| AMP | `blaCTX-M` | 27 | 1,0000 | 1,0000 | 0,0370 | 0,0000 |
| AMP | `blaTEM` | 335 | 0,9910 | 1,0000 | 0,7284 | 0,0955 |
| AUG | `blaCMY` | 236 | 1,0000 | 1,0000 | 1,0000 | 1,0000 |
| AXO | `blaCMY` | 235 | 1,0000 | 1,0000 | 0,9957 | 0,9957 |
| AXO | `blaCTX-M` | 38 | 0,8421 | 0,1053 | 0,0000 | 0,0000 |
| CHL | `floR` | 267 | 0,9888 | 1,0000 | 0,4719 | 0,4007 |
| FIS | `sul` | 613 | 1,0000 | 1,0000 | 1,0000 | 1,0000 |
| FOX | `blaCMY` | 231 | 1,0000 | 1,0000 | 1,0000 | 1,0000 |
| TET | `tet` | 1.127 | 1,0000 | 1,0000 | 1,0000 | 1,0000 |
| **trung bình** | | | **0,9829** | **0,9187** | **0,6171** | **0,4993** |

- **A10.1 và A10.2 ĐÚNG, mạnh hơn em đoán.** Mô hình đủ họ bỏ sót **98,29 phần
  trăm** ca kháng của một họ nó chưa thấy (em đoán ≥ 50). Che cột không cứu được
  (91,87). Giả thuyết 8g tổng quát: đồng mang gene khác KHÔNG cứu mô hình.
- **A10.3 SAI.** Em đoán thêm cột "có bất kỳ họ nhân quả nào" sẽ đưa tỉ lệ bỏ sót
  về ≤ 0,15; thực tế **0,6171**. Hai lý do, một em không lường trước:
  (i) năm ô là *độc quyền* (`sul`, `tet`, `blaCMY` ở AUG/FOX/AXO): bỏ họ đó thì
  tập huấn luyện không còn ca nào bật cột bất-kỳ, nên không có gì để học. Không
  mô hình học nào chữa được chỗ này; chỉ có tri thức từ ngoài dữ liệu (catalog).
  (ii) ở sáu ô còn lại, L2 chia trọng số giữa cột bất-kỳ (3,1 tới 4,7) và cột họ
  riêng (`blaCMY` +5,1), trong khi hệ số chặn là −5,8 tới −6,3: cột bất-kỳ một
  mình không qua được ngưỡng.
- **A10.4 VME, A10.5, A10.6 SAI** (đúng chỗ em ghi là dễ sai nhất). Trong LOSO 45
  ô: VME luật-làm-đặc-trưng 0,0909, luật 0,0737 (hiệu 0,0172 > 0,010); nhãn sạch
  0,0568 > 0,040; Infantis AXO bỏ sót 39 ca so với 31 của luật (đủ họ: 67). AP và
  ME thì đạt (AP 0,9422 so với 0,9443 của đủ họ).

**Câu chốt của A10:** mô hình học trên họ gene không tự suy rộng được sang họ
chưa thấy, và đưa luật vào làm một đặc trưng ngang hàng thì KHÔNG đủ.

### 8i. 12 bộ gen Typhimurium kháng AMP mà trống gene: bản lắp ráp thiếu yếu tố (bổ sung A11)

Dùng thông số lắp ráp trong bảng NCBI Pathogen Detection cho 1.167 bộ gen nội bộ.
D = kháng AMP, trống họ nhân quả; C = kháng, có họ nhân quả; S = nhạy.

| nhóm | n | trung vị độ dài (bp) | trung vị số contig |
|---|---|---|---|
| D | 12 | 4.844.877 | 35 |
| C | 187 | 5.005.276 | 54 |
| S | 968 | 4.873.894 | 49 |

- **A11.2 ĐÚNG, mức "mạnh".** Bộ gen kháng có gene dài hơn bộ gen nhạy 131 kb
  (em đòi ≥ 30 kb); nhóm D nằm ở phía S, thậm chí ngắn hơn S 29 kb; Mann–Whitney
  D < C một phía p 1,1 × 10⁻⁸. Cả 12 bộ gen D dài 4,72 tới 4,88 Mb, kể cả bộ gen
  kháng cả 7 thuốc (4,879 Mb). Nhóm D cũng ít contig hơn.
- Cùng hình ảnh ở các thuốc khác: nhóm D của TET (9 bộ gen) 4,861 Mb, của FIS
  (7 bộ gen) 4,839 Mb, đều ở phía S.
- **A11.1 KHÔNG KẾT LUẬN.** NCBI không ghi `AST_phenotypes` cho bộ gen nội bộ nào
  (0/1.167), nên không đối chiếu được nhãn với nguồn thứ hai.

Diễn giải được phép: bản lắp ráp của 12 bộ gen này **không chứa** đoạn DNA mà các
bộ gen kháng khác có thêm. Vậy không phải "có gene mà chú giải sót", cũng không
phải "cơ chế mới trên nền bộ gen đủ lớn". Không tách được "mất plasmid trước khi
giải trình tự" khỏi "lệch mẫu giữa isolate đo và isolate giải trình tự" (giới hạn
đã nói trước). Sàn bỏ sót ~3 phần trăm của 8g vì vậy là lỗi của cặp dữ liệu kiểu
hình–bộ gen, không đặc trưng bộ gen nào hạ được.

### 8j. Gộp cột rồi che cột (bổ sung A12): mô hình học đầu tiên vừa gần luật vừa hơn luật về xếp hạng

> **Đính chính (mục 8q):** các hiệu AP so với luật ở mục này dùng mốc luật trần,
> bị tính thiệt 0,005 tới 0,011. Đọc phần xếp hạng theo bảng ở 8q.

Mổ trọng số (thăm dò, ghi trong chốt trước của A12) cho thấy nhánh gộp cột của
A10 hỏng vì cột không nhân quả nhận trọng số âm: `aac` −3,3 ở AXO làm rơi 19/36
ca Heidelberg mà mọi nhánh khác bắt đủ. Nhánh mới `cm`: thay mọi cột họ nhân quả
bằng MỘT cột bất-kỳ, giữ cột không nhân quả, rồi che cột không nhân quả lúc huấn
luyện (p 0,5, 20 bản).

LOSO 45 ô, nhãn sạch gom theo thuốc:

| nhánh | VME | ME | AP |
|---|---|---|---|
| luật tra catalog | 0,0320 | 0,0025 | 0,9561 |
| **`cm` gộp + che** | **0,0357** | 0,0032 | **0,9678** |
| gộp cột, không che | 0,0446 | 0,0035 | 0,9698 |
| che cột (A9) | 0,0504 | 0,0030 | 0,9692 |
| luật làm đặc trưng | 0,0568 | 0,0031 | 0,9708 |
| đủ họ | 0,0634 | 0,0049 | 0,9668 |
| gộp cột, chỉ huấn luyện nhãn sạch | 0,1027 | 0,0023 | 0,9664 |
| đủ họ, chỉ huấn luyện nhãn sạch | 0,1582 | 0,0021 | 0,9622 |

- **A12.1 ĐÚNG:** `cm` VME 0,0357 ≤ 0,040 và AP 0,9678 ≥ 0,9661.
- **A12.2 ĐÚNG:** giữ lại theo họ, sáu ô còn họ khác trong tập huấn luyện: bỏ sót
  **0,0034** (đủ họ 0,97, luật làm đặc trưng 0,30 ở cùng sáu ô). Năm ô độc quyền
  vẫn 0,9030, đúng như giới hạn cấu trúc ở 8h.
- **A12.4 ĐÚNG ở cả hai nhánh:** Heidelberg AXO, gộp cột bỏ sót 19 → `cm` 1, huấn
  luyện nhãn sạch 0. Ở ô này cả che cột lẫn lọc nhãn đều chữa được.
- **A12.3 SAI nặng** (đúng chỗ em ghi dễ sai): huấn luyện chỉ trên nhãn sạch
  KHÔNG hạ VME xuống ≤ 0,050 mà đẩy lên **0,1582**. Xem 8k phần 2.

### 8k. Tấn công `cm`, và vì sao huấn luyện nhãn sạch hỏng (bổ sung A13)

> **Đính chính (mục 8q):** các hiệu AP so với luật ở mục này dùng mốc luật trần,
> bị tính thiệt 0,005 tới 0,011. Đọc phần xếp hạng theo bảng ở 8q.

**Phần 1. `cm` trước bốn phép thử.**

- **A13.1 SAI ở p 0,25, đúng ở p ≥ 0,5.** 5 hạt giống × 3 mức p: 11/15 cấu hình
  đạt. Cả 4 cấu hình trượt đều là p 0,25 (VME 0,0393 tới 0,0484, ngưỡng 0,045).
  Ở p 0,5 và 0,75 cả 10 cấu hình đạt: VME 0,0350 tới 0,0406, AP ≥ 0,9667. Đây là
  lần thứ ba p 0,25 giòn (A4, A8, A13).
- **A13.2 ĐÚNG.** Bootstrap 2.000 lần: AP `cm` − luật có khoảng 95% **[0,0044;
  0,0206]**, không chứa 0; VME `cm` − luật [−0,0007; 0,0083], chứa 0.
- **A13.3 ĐÚNG.** Chuyển cohort, trung bình 7 thuốc:

| chiều | nhánh | VME | ME | AP |
|---|---|---|---|---|
| vào Typhimurium | luật | 0,0381 | 0,0018 | 0,9570 |
| vào Typhimurium | `cm` | 0,0375 | 0,0024 | 0,9703 |
| vào Typhimurium | đủ họ | 0,0645 | 0,0043 | 0,9663 |
| ra ngoài, nhãn broth | luật | 0,0299 | 0,0057 | 0,9311 |
| ra ngoài, nhãn broth | `cm` | 0,0257 | 0,0057 | 0,9649 |
| ra ngoài, nhãn broth | đủ họ | 0,0834 | 0,0048 | 0,9676 |

  `cm` không bỏ sót nhiều hơn luật ở chiều nào, và giữ AP của mô hình học. Khác
  bản ghép OR của A6 (VME bằng luật nhưng AP chỉ nhích), đây là MỘT mô hình.
- **A13.4 (mô tả).** CHL là thuốc duy nhất `cm` kém luật về AP trên nhãn sạch
  (0,9470 so với 0,9611). Chỗ mất nằm ở Infantis: `cm` báo động giả 3,49 phần
  trăm, luật 0.

**Phần 2. Vì sao huấn luyện nhãn sạch hỏng: cả hai dự đoán của em đều SAI.**

| nhánh huấn luyện | VME nhãn sạch |
|---|---|
| đủ họ, mọi nhãn | 0,0634 |
| đủ họ, mọi nhãn, lấy ngẫu nhiên bằng cỡ tập sạch (3 lần) | 0,0818 |
| đủ họ, mọi nhãn, cùng thành phần serovar với tập sạch (3 lần) | 0,0914 |
| đủ họ, chỉ nhãn sạch | 0,1582 |

- **A13.5 SAI sát ngưỡng** (0,0818 > 0,080) và **A13.6 SAI** (0,0914 < 0,120).
  Cỡ mẫu và thành phần serovar cộng lại chỉ giải thích được khoảng 0,028 trong
  0,095 phần xấu đi. Sáu lần lấy mẫu dao động 0,068 tới 0,099, nên hai con số
  này nhiễu.
- **Thăm dò sau đó (không chốt trước):** phần xấu đi dồn vào nếp gấp giữ lại
  Typhimurium, nơi tập huấn luyện sạch chỉ còn 340 tới 580 bộ gen broth của 8
  serovar ngoài: AMP bỏ sót 90 ca (mọi nhãn: 29), CHL 59 (5), FIS 38 (9). Tập
  broth có ít ca kháng hơn hẳn: CHL 31 ca, tỉ lệ kháng 5,4 phần trăm so với 15,4
  ở mọi nhãn. Giả thuyết hợp lý nhất là thiếu ca dương, nhưng nó CHƯA được thử.
  Ngược lại ở Infantis AMP, lọc nhãn có lợi rõ: bỏ sót 5 ca thay vì 30.
- Điều rút ra được: trong bộ dữ liệu này "nhãn sạch" và "Typhimurium" gần như
  trùng nhau, nên **không thể dùng nó để đo lợi ích của việc lọc nhãn huấn
  luyện**. Mục 8l trả lời bằng một đối chứng khớp số ca dương.

**Phát biểu được phép về `cm`, phải kèm đủ điều kiện:** trên chú giải thống nhất,
với p ≥ 0,5, mô hình một-cột-luật-cộng-ngữ-cảnh-bị-che bỏ sót ngang luật tra
catalog (khoảng tin cậy của hiệu chứa 0) và xếp hạng tốt hơn luật (AP +0,012,
khoảng không chứa 0), ở cả LOSO lẫn hai chiều chuyển cohort. Nó vẫn KHÔNG bỏ sót
ít hơn luật, vẫn cần catalog làm đầu vào, vẫn mù với họ độc quyền chưa thấy, và
kém luật ở CHL. Toàn bộ lợi ích là xếp hạng.

**Dự đoán sai của em ngày 21/11:** A10.3, A10.4 (VME), A10.5, A10.6, A12.3,
A13.1 (ở p 0,25), A13.5, A13.6. A11.1 không kết luận.

### 8l. Số ca dương giải thích trọn nhánh nhãn sạch (bổ sung A14)

Nhánh đối chứng thứ ba: huấn luyện bằng nhãn mọi phương pháp, nhưng lấy mẫu để
từng serovar có đúng số ca kháng và số ca nhạy như tập nhãn sạch (thiếu 16 dòng
trên toàn bộ 45 nếp gấp, lấy hết). Ba lần lấy mẫu.

| nhánh huấn luyện | VME nhãn sạch | CHL | AMP | FIS |
|---|---|---|---|---|
| mọi nhãn, bằng cỡ | 0,0818 | 0,0602 | 0,1609 | 0,1282 |
| mọi nhãn, cùng thành phần serovar | 0,0914 | 0,0463 | 0,2506 | 0,1444 |
| **mọi nhãn, cùng số ca kháng và nhạy theo serovar** | **0,1558** | 0,4167 | 0,3057 | 0,1795 |
| chỉ nhãn sạch | 0,1582 | 0,4167 | 0,3310 | 0,1741 |

- **A14.1 ĐÚNG** (0,1558 ≥ 0,130). Khớp số ca dương theo serovar thì nhãn bẩn cho
  ra đúng mức hỏng của nhãn sạch: 0,1558 so với 0,1582. Vậy chỗ xấu đi của 8j là
  do tập broth **nghèo ca kháng**, không phải do lọc nhãn. Lọc nhãn tự nó trung
  tính về VME ở mức gộp.
- Hệ quả thực hành: muốn huấn luyện trên nhãn broth thì phải bù ca kháng (lấy mẫu
  có chủ đích hoặc cân lớp); bỏ dữ liệu disk/không rõ phương pháp mà không bù là
  mất phần lớn ca kháng của 8 serovar ngoài.
- Giới hạn: đây là đối chứng khớp, không phải can thiệp trên nhãn. Nó nói số ca
  dương ĐỦ để giải thích, không loại trừ rằng trên một bộ dữ liệu giàu ca kháng
  sạch thì lọc nhãn có lợi (như ở Heidelberg AXO và Infantis AMP, mục 8j, 8k).

### 8m. `cm` trên chú giải hai pipeline (bổ sung A15): gần luật, nhưng trượt ngưỡng em đặt

Thiết lập của A4: huấn luyện trên chú giải NDARO của cohort ngoài (đã vá `sul`),
thử trên cột NARMS của Typhimurium, KHÔNG bỏ cột nào.

- **A15.1 SAI sát ngưỡng.** 5 hạt giống × p ∈ {0,5; 0,75}: 7/10 cấu hình đạt. VME
  trung bình 7 thuốc 0,0445 tới **0,0501** (ngưỡng 0,0488; luật 0,0438; đủ họ
  0,1887; che cột 0,0514). AP 0,9600 tới 0,9657 (ngưỡng 0,9609; luật 0,9559). Báo
  động giả 0,0011 tới 0,0030, cao hơn luật (0,0009). Chỗ dao động là FIS (0,0386
  tới 0,0676) và AMP (0,0603 tới 0,0804).
- **A15.2 ĐÚNG, sát ngưỡng.** Đặt `aac`/`ant`/`qac` về 0 lúc kiểm thử trong LOSO
  cohort ngoài: VME `cm` 0,1033 → 0,1133 (đổi 0,0100, ngưỡng 0,010); đủ họ 0,1189
  → 0,2607. `cm` nhạy với lệch từ vựng kém đủ họ 14 lần, nhưng không miễn nhiễm.
- **A15.3 SAI.** Ma trận ngoài CHƯA vá `sul`: FIS VME `cm` **0,1208** (em đoán ≤
  0,10; đủ họ 0,8213; luật 0,0386). `cm` chịu được phần lớn lỗ hổng chú giải ở tập
  huấn luyện nhưng không hết.
- **A15.4 ĐÚNG.** Chiều ngược (NARMS → NDARO đã vá, nhãn broth): VME `cm` **bằng
  đúng** luật ở cả 7 thuốc (0,0241), AP 0,9434 so với 0,9404; đủ họ 0,0698.

Đọc chung với 8k: trên chú giải thống nhất `cm` ngang luật; trên chú giải hai
pipeline nó còn cách luật 0,001 tới 0,006 VME tuỳ hạt giống và báo động giả gấp
1,3 tới 3,4 lần. **Thống nhất chú giải vẫn là điều kiện** để nói `cm` ngang luật;
không có nó, `cm` chỉ ngang che cột và chỉ-họ-nhân-quả của A4.

**Dự đoán sai thêm:** A15.1 (3/10 cấu hình), A15.3.

### 8n. Bù ca dương chữa được nhánh nhãn sạch (bổ sung A16)

Chẩn đoán "nghèo ca kháng" của 8l dẫn tới cách chữa, vẫn chỉ huấn luyện trên nhãn
sạch, LOSO 45 ô, chấm nhãn sạch:

| nhánh (chỉ nhãn sạch) | VME | ME | AP |
|---|---|---|---|
| đủ họ | 0,1582 | 0,0021 | 0,9622 |
| đủ họ, cân lớp | 0,0733 | 0,0058 | 0,9605 |
| **gộp-rồi-che `cm`** | **0,0330** | 0,0029 | 0,9634 |
| luật tra catalog (không huấn luyện) | 0,0320 | 0,0025 | 0,9561 |

- **A16.1 ĐÚNG:** `cm` huấn luyện chỉ trên nhãn sạch bỏ sót 0,0330, sát luật. Nó
  chỉ phải học một trọng số nhân quả mỗi thuốc nên vài chục ca kháng là đủ.
- **A16.2 ĐÚNG:** cân lớp đưa đủ họ từ 0,1582 về 0,0733, đổi lại báo động giả gấp
  2,8 lần (0,0058 so với 0,0021), đúng kiểu đã thấy ở A4.1. AMP vẫn 0,3034.

### 8o. Lợi ích xếp hạng của `cm` đến từ đâu (bổ sung A17): gần như không phải từ việc học

> **Đính chính (mục 8q):** các hiệu AP so với luật ở mục này dùng mốc luật trần,
> bị tính thiệt 0,005 tới 0,011. Đọc phần xếp hạng theo bảng ở 8q.

- **A17.3 ĐÚNG, và là kết quả đáng nhớ nhất của ngày 21/11.** Điểm tầm thường
  `luat_dem` = cột bất-kỳ + 0,001 × số họ không nhân quả mang theo, KHÔNG học gì,
  KHÔNG cần nhãn: AP **0,9655**, so với `cm` 0,9678 (hiệu −0,0022, trong ngưỡng
  0,003) và luật 0,9561. VME và ME bằng đúng luật theo cách dựng. Bootstrap sau
  khi thấy kết quả (không chốt trước): `luat_dem` − `cm` [−0,0070; 0,0029], chứa
  0; `luat_dem` − luật [0,0025; 0,0180], không chứa 0.
- **A17.1 SAI.** Trong tầng luật-âm, điểm `cm` KHÔNG tìm ra ca kháng: AUC trung
  bình 0,5441 (AMP 0,4508 với 14 ca, FIS 0,4879 với 10 ca, TET 0,3485 với 10 ca;
  chỉ AUG 0,8893 với 6 ca). Khớp 8i: bộ gen kháng-mà-trống thì trống cả ngữ cảnh.
- **A17.2 ĐÚNG sát ngưỡng**, và chỉ hai thuốc đủ ca: trong tầng luật-dương AUC
  0,6226 (FIS) và 0,6042 (TET). Các thuốc khác có ≤ 4 ca nhạy mang gene trên nhãn
  sạch nên không đo được.

Diễn giải: luật cho điểm nhị phân nên hoà hàng loạt; phần AP mà mọi mô hình học
của dự án "hơn luật" chủ yếu là phá hoà, và một phép đếm số họ kháng khác đã phá
hoà gần tốt bằng mô hình học tốt nhất. **Trên chú giải đúng, không có bằng chứng
rằng việc học trên đặc trưng họ gene thêm được gì đo được so với catalog cộng một
phép đếm**: không thêm về bỏ sót (8f, 8k), không thêm về suy rộng (8h), và thêm
không quá 0,007 AP về xếp hạng.

Giới hạn: 7 thuốc có catalog gần đủ (determinant giải thích 96 tới 100 phần trăm
ca kháng). Kết luận này KHÔNG chuyển sang thuốc mà catalog thiếu, và không nói gì
về mô hình trên đặc trưng khác (k-mer, trình tự).

**Dự đoán sai thêm:** A17.1.

### 8p. Tấn công "luật cộng phép đếm" (bổ sung A18): kết quả 8o không đứng ngoài nhãn sạch LOSO

| thiết lập | luật | `luat_dem` | `cm` |
|---|---|---|---|
| nhãn sạch LOSO (8o) | 0,9561 | 0,9655 | 0,9678 |
| vào Typhimurium | 0,9570 | 0,9679 | 0,9703 |
| ra ngoài, nhãn broth | 0,9311 | **0,9283** | 0,9649 |
| LOSO mọi nhãn, 45 ô | 0,8937 | **0,9130** | 0,9359 |

- **A18.1 ĐÚNG một nửa.** Vào Typhimurium `luat_dem` kém `cm` 0,0024 (đạt). Ra
  ngoài nó kém `cm` **0,0366** và còn kém cả luật trần.
- **A18.2 SAI** (0,9130 < 0,9309), đúng chỗ em ghi dễ sai.
- **A18.3 SAI, và đây là phát hiện phương pháp quan trọng nhất của ngày.** Phá hoà
  bằng số NGẪU NHIÊN đã nâng AP của luật từ 0,9561 lên 0,9626 (20 lần: 0,9552 tới
  0,9676). AP của một điểm nhị phân bị tính thiệt so với bất kỳ điểm liên tục
  nào, vì cả tầng luật-âm bị chấm ở một ngưỡng duy nhất với precision bằng tỉ lệ
  kháng chung. Hai phần ba "lợi ích" của `luat_dem` trên nhãn sạch (0,0065 trong
  0,0094) là artifact này.
- A18.4: phá hoà chỉ trong tầng luật-âm cho 0,9620, chỉ trong tầng luật-dương
  0,9596.

**Câu "mô hình tốt nhất là luật cộng một phép đếm" của 8o bị RÚT LẠI.** Nó chỉ
đúng ở nhãn sạch LOSO và chiều vào Typhimurium.

### 8q. Đo lại lợi ích xếp hạng với mốc công bằng (bổ sung A19), và đính chính 8j, 8k, 8o

Mốc mới `luat_nn`: luật phá hoà ngẫu nhiên, AP trung bình 20 lần. Hiệu AP so với
mốc này:

| thiết lập | `luat_nn` | `cm` − `luat_nn` | đủ họ − `luat_nn` |
|---|---|---|---|
| nhãn sạch LOSO | 0,9613 | +0,0064, khoảng 95% [−0,0037; 0,0172] | +0,0055, [−0,0048; 0,0161] |
| vào Typhimurium | 0,9633 | +0,0070 | +0,0030 |
| ra ngoài, nhãn broth | 0,9420 | **+0,0229** | +0,0256 |
| LOSO mọi nhãn, 45 ô | 0,9044 | **+0,0315** | +0,0399 |

Cả bốn dự đoán A19 ĐÚNG:
- **A19.1:** trên nhãn sạch LOSO khoảng tin cậy của `cm` − `luat_nn` CHỨA 0. Không
  còn bằng chứng `cm` (hay đủ họ) xếp hạng hơn luật ở đây.
- **A19.2:** vào Typhimurium lợi ích còn 0,0070 (so với luật trần: 0,0134).
- **A19.3:** ra ngoài lợi ích thật 0,0229, dồn ở CHL (+0,047), FIS (+0,049), FOX
  (+0,025), AUG (+0,024).
- **A19.4:** nhãn mọi phương pháp lợi ích thật 0,0315 (`cm`) và 0,0399 (đủ họ).

**Đính chính.**
1. A13.2 (mục 8k) viết "AP `cm` hơn luật, khoảng [0,0044; 0,0206] không chứa 0".
   Mốc so sánh ở đó là luật trần, bị tính thiệt. So với `luat_nn` khoảng là
   [−0,0037; 0,0172]. **Trên nhãn sạch LOSO phải viết "không kém luật về xếp
   hạng", không được viết "hơn"**, đúng theo quy tắc em đã chốt ở A13.2.
2. Tiêu chí AP của A12.1 (≥ luật + 0,010) và của A15.1 cũng dùng mốc thiệt. Số
   liệu không đổi; diễn giải "hơn luật về xếp hạng" ở 8j phải đọc theo bảng trên.
3. Mọi hiệu AP "mô hình − luật" ở các mục trước của tệp này và của 18/11 (R8, A6,
   A7, A9) đều so với luật trần. Em KHÔNG tính lại từng cái; độ lệch đo được ở
   bốn thiết lập trên là 0,005 tới 0,011 AP, nên hiệu nào nhỏ hơn 0,011 phải coi
   là chưa phân định, hiệu lớn hơn hẳn (như 0,6285 của R8) không bị ảnh hưởng.
4. Bỏ sót (VME) và báo động giả (ME) không dính artifact này.

**Bức tranh sau đính chính.** Lợi ích xếp hạng của mô hình học so với catalog là
thật ở nơi luật hụt nhiều (nhãn trộn phương pháp, cohort ngoài) và không phân
định được ở nơi luật gần đủ (nhãn sạch LOSO, Typhimurium). Điều này nhất quán với
8i và A17.1: ngữ cảnh không tìm được ca kháng-mà-trống của Typhimurium (AUC 0,54),
nhưng tìm được ca kháng luật-âm ở cohort ngoài.

### 8r. Tính lại R8 với mốc công bằng (bổ sung A20): khoảng cách gần như giữ nguyên

Sáu ô FIS giữ lại một serovar ở cohort ngoài, ma trận đã vá `sul`, LR đủ họ.

- **A20.1 SAI.** Em đoán hiệu AP mô hình − `luat_nn` sẽ tụt về ≤ 0,020. Thực tế
  **0,0307** (so với luật trần: 0,0349). Artifact phá hoà ở đây chỉ 0,0042; phần
  còn lại là thật và dồn vào hai ô: Infantis +0,1042, Montevideo +0,0776.
- **A20.2 ĐÚNG.** Chỉ 3/6 ô mô hình hơn `luat_nn` quá 0,001; phép đảo dấu cho p
  0,125 (sàn 0,031). R8 vẫn "chưa chứng minh", như mục 7 đã ghi.
- Mô tả, cả 39 ô của 7 thuốc ở cohort ngoài (nhãn mọi phương pháp): mô hình − luật
  trần 0,0680, mô hình − `luat_nn` 0,0583.

Câu của kết luận Một ("khoảng cách AP tụt xuống 0,0349") **giữ nguyên**; chỉ cần
đọc 0,0349 là 0,0307 theo mốc công bằng. Đính chính 3 của 8q vì vậy nên hiểu
đúng mức: artifact lớn nhất ở nhãn sạch nơi luật gần đủ (0,005 tới 0,007 trên một
hiệu 0,012), và nhỏ so với hiệu ở nơi luật hụt nhiều.

**Tổng dự đoán sai của em ngày 21/11:** A10.3, A10.4 (VME), A10.5, A10.6, A12.3,
A13.1 (p 0,25), A13.5, A13.6, A15.1, A15.3, A17.1, A18.1 (chiều ra), A18.2,
A18.3, A20.1. A11.1 không kết luận. Trong 53 dòng của chín tệp `verdicts_A10` tới
`verdicts_A20` (kể cả vài dòng mô tả), 34 đạt.

## 8b. Ghép luật tra catalog với mô hình học (bổ sung A6): mô hình chỉ về tới luật

Gọi kháng khi mô hình đủ 31 họ gọi kháng **hoặc** bộ gen mang một họ nhân quả đã
biết. `sul` đã vá.

| phép đo | | AP | VME | báo động giả |
|---|---|---:|---:|---:|
| chuyển vào Typhimurium | mô hình | 0,9654 | 0,1887 | 0,0013 |
| | luật | 0,9559 | 0,0438 | 0,0009 |
| | ghép | 0,9627 | **0,0438** | 0,0018 |
| chiều ngược, nhãn broth | mô hình | 0,9587 | 0,0698 | 0,0052 |
| | luật | 0,9404 | 0,0241 | 0,0062 |
| | ghép | 0,9465 | **0,0241** | 0,0062 |
| bên trong cohort ngoài, 39 ô | mô hình | 0,9537 | 0,1189 | 0,0135 |
| | luật | 0,8857 | 0,0799 | 0,0152 |
| | ghép | 0,9195 | **0,0756** | 0,0207 |

Bốn dự đoán về VME đều đạt, kể cả AXO chiều ngược từ 0,2857 xuống 0,0408. Nhưng
**điều đáng viết ra không phải là "ghép thì tốt"**. Ở cả hai phép chuyển, VME của
bản ghép **bằng đúng** VME của luật ở mọi thuốc: mô hình học không cứu thêm được
một ca kháng nào mà luật bỏ sót. Chỉ bên trong cohort ngoài nó mới cứu thêm một
ít (0,0799 xuống 0,0756), dồn ở AMP và CHL.

Vậy **một khi chú giải đã đúng, luật tra catalog là quy tắc quyết định bền nhất
khi đổi cohort**: nó không có hệ số chặn để lệch, không có trọng số đồng mang để
mất, và nó biết những họ mà cohort huấn luyện chưa từng thấy. Mô hình học đóng
góp ở **xếp hạng** (AP cao hơn luật 0,01 tới 0,07), không ở quyết định kháng hay
nhạy. Kết luận này khớp với kết luận "determinant giải thích 96 tới 100 phần trăm
kháng" của `../NEWGAP_DARKMATTER.md` và làm nó mạnh hơn: nó đúng cả khi chuyển
cohort theo hai chiều.

Hai dự đoán sai. Thứ nhất, AP của bản ghép thấp hơn mô hình 0,0122 ở chiều ngược
và **0,0343** bên trong cohort ngoài, quá ngưỡng 0,01. Lý do: lấy giá trị lớn hơn
với một chỉ báo 0/1 dồn mọi bộ gen mang họ nhân quả về cùng điểm 1, xoá thứ tự
giữa chúng; đây là một thuộc tính của **cách ghép** chứ không phải của thông tin,
và cùng họ với lỗi "AP phụ thuộc thứ tự dòng khi điểm trùng nhau" đã bắt ngày
17/11. Ai dùng bản ghép thì dùng nó để **quyết định**, còn xếp hạng thì dùng điểm
của mô hình. Thứ hai, giả thuyết về AXO đúng chiều nhưng hụt ngưỡng: trong 14 ca
AXO kháng nhãn broth bị bỏ sót, 11 ca (0,786, ngưỡng 0,80) mang `blaCTX-M`, 12 ca
thuộc Infantis; `blaCTX-M` có ở 0,17 phần trăm bộ gen nội bộ.

---

## 9. Tệp và cách chạy lại

Mã ở `code/gr2_reannot/`. Bước tải dùng `/opt/anaconda3/bin/python` (cần
`requests`), còn lại dùng `.venv-string`.

| bước | câu lệnh |
|---|---|
| tải protein ứng viên | `/opt/anaconda3/bin/python code/gr2_reannot/fetch_proteins.py` |
| AMRFinderPlus, ma trận họ | `/opt/anaconda3/bin/python code/gr2_reannot/annotate.py` |
| phán xử R1 tới R8 | `.venv-string/bin/python code/gr2_reannot/evaluate.py` |
| mổ lỗi ngưỡng | `.venv-string/bin/python code/gr2_reannot/diagnose_threshold.py` |
| A1, lệch từ vựng | `.venv-string/bin/python code/gr2_reannot/run_vocab.py` |
| A2, giai thừa và chiều ngược | `.venv-string/bin/python code/gr2_reannot/run_factorial.py` |
| trọng số bốn ô | `.venv-string/bin/python code/gr2_reannot/weights_factorial.py` |
| A3, loại bỏ, che cột, đường cong | `.venv-string/bin/python code/gr2_reannot/run_knockout.py` |
| A4, sáu phép tấn công | `.venv-string/bin/python code/gr2_reannot/run_attack.py` |
| A5, chú giải thống nhất | `build_unified.py`, `run_unified.py`, xem mục 8 |
| A10 tới A13 (21/11) | `run_a10.py`, `run_a11.py <bảng NCBI>`, `run_a12.py`, `run_a13.py`, `run_a14.py` (A14 và A15), `run_a16.py` (A16 và A17), `boot_a17.py`, `run_a18.py`, `run_a19.py`, `run_a20.py` |
| kiểm tra đơn vị | `.venv-string/bin/python code/gr2_reannot/test_reannot.py` |

Bảng số ở thư mục này: `verdicts.csv`, `verdicts_A1.csv` tới `verdicts_A5.csv`,
`concordance.csv`, `sensitivity_reannot.csv`, `transfer_reannot.csv`,
`loso_fis.csv`, `fewshot_platt.csv`, `threshold_diagnosis.csv`,
`vocab_transfer.csv`, `vocab_cost_loso.csv`, `factorial_transfer.csv`,
`factorial_weights.csv`, `reverse_transfer.csv`, `knockout_loso.csv`,
`fragility_map.csv`, `masked_transfer.csv`, `vme_curve_arms.csv`,
`attack_*.csv`, `ant_aadA_exclusivity.csv`, cùng các tệp `*_console.txt` giữ
nguyên đầu ra. Thư mục `cache/` và `cache_full/` chứa dữ liệu tải về, không đưa
vào git.

Giới hạn của can thiệp chính: ứng viên được lấy theo **tên product** của BV BRC
(`Dihydropteroate`), nên một `sul` bị đặt tên khác hẳn sẽ lọt. Can thiệp vì vậy
bảo thủ. Mục 8c đo giới hạn này bằng proteome đầy đủ: bỏ lọt bằng 0.

Bước A5 cần bảng `PDG000000002.4305.amr.metadata.tsv` (882 MB) của NCBI Pathogen
Detection; nó được tải vào thư mục tạm, không lưu trong repo. Các tệp rút ra từ
nó (`unified_raw_calls.csv`, `unified_family_*.csv`) thì có trong thư mục này.
Proteome đầy đủ: `fetch_proteomes.py`, `amrfinder_chunked.py`, `compare_full.py`.

Bảng số 21/11: `verdicts_A10.csv` tới `verdicts_A13.csv`, `a10_lofo.csv`,
`a10_loso.csv`, `a10_clean.csv`, `a11_internal_meta.csv`, `a11_groups.csv`,
`a11_per_genome.csv`, `a12_lofo.csv`, `a12_loso.csv`, `a12_clean.csv`,
`a13_sweep.csv`, `a13_bootstrap.csv`, `a13_transfer.csv`, `a13_chl.csv`,
`a13_controls.csv`, `a13_explore_train_counts.csv`, `verdicts_A14_A15.csv`,
`a14_positives.csv`, `a15_into.csv`, `a15_knockout.csv`, `a15_old_sul.csv`,
`a15_reverse.csv`, `verdicts_A16_A17.csv`, `a16_clean.csv`, `a17_strata.csv`,
`a17_bootstrap.csv`, `verdicts_A18.csv`, `a18_transfer.csv`, `a18_loso.csv`,
`a18_tiebreak.csv`, `verdicts_A19.csv`, `a19_loso_all.csv`, `a19_bootstrap.csv`,
`a19_transfer.csv`, `verdicts_A20.csv`, `a20_r8.csv`.
