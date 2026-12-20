> **Đính chính 08/12/2026:** đêm đó em kết luận định tính rằng phần hơn của mô hình học so với luật
> tra gene là lỗi của catalog, dựa trên đúng một thuốc (AXO) và một họ (`blaHERA`). Đợt J tới N
> (`results/gr1_catalog_20261208/`) đã soát cả 30 họ × 10 thuốc và tìm thêm hai cặp liệt sai
> (`gyrA` cho CIP, `aph` cho GEN) cùng một cặp thiếu (`ant` cho GEN). Con số thay cho câu định
> tính: sửa bốn chỗ đó thì **84 phần trăm** phần hơn mất đi (+0,0500 trên +0,0597 AP), phần còn
> lại +0,0097 [−0,0038; +0,0256] không phân định được với 0. Ngoài ra các số AP của đêm 07/12
> dùng mốc luật phá hoà **20 lần**; sai số lấy mẫu của trung bình đó còn tới 0,02 AP ở ô nhỏ, nên
> ví dụ +0,0996 ở AXO phải đọc với sai số ấy. Từ 08/12 dùng 200 lần.
> Và phần F4 ghi rò rỉ thời kỳ là "chưa đo": đã đo, xem `results/gr1_era_20261208/`. Mức phạt
> khi chia theo thời kỳ thay vì chia ngẫu nhiên, đo trên 10 lần chia phần, là **+0,115** tỉ lệ bỏ
> sót (gộp theo ca kháng) với mô hình 4.073 cột accessory khi phải đoán ngược về thời kỳ cũ,
> +0,014 với mô hình 30 cột họ gene, và 0 với luật tra gene. Chiều ngược lại thì cắt qua 0.
> **Rút bớt một khuyến nghị:** deck 56 bảo giao hai chỗ sửa cho người giữ `canon.py`, trong đó có
> "họ `aac(6')II` có gây kháng gentamicin". Bằng chứng của nó mỏng hơn em trình bày: ở cohort nội
> bộ, thêm `aac(6')-II` vào luật allele cứu đúng **1** ca (bỏ sót 3 xuống 2 trên 13 ca kháng); ở
> cohort ngoài chỉ có **3** bộ gen mang nó, 2 kháng. Phép soát hệ thống ngày 08/12 đặt ngưỡng 10 bộ
> gen nên **không** gắn cờ cặp này, và bản bàn giao
> (`results/gr1_catalog_20261208/BAN_GIAO_canon.md`) chỉ gồm bốn dòng có bằng chứng đủ. Ở mức họ
> gene thì chuyện này không đổi gì, vì `canon.canon` vốn đã gộp mọi `aac*` vào một họ.

# Đêm 07/12/2026: chuyển serovar trên nhãn mở rộng, và cột dự đoán của NARMS là gì

Chạy theo `PREREGISTRATION.md` (đợt E tới H) và `ADDENDUM_posthoc.md` (I1 tới I3) trong thư mục này.
Chỉ dùng dữ liệu đã có trong máy. Mã ở `code/gr1_transfer/`.

## 1. Năm kết luận

**Một, và đây là kết quả quan trọng nhất đêm nay. Phần hơn duy nhất của mô hình học so với luật tra
catalog là giá của một lỗi trong catalog.** Trên nhãn đo mở rộng, 32 ô giữ lại một serovar, mô hình
hơn luật 0,0175 AP, khoảng tin cậy chứa 0. Tách theo thuốc thì chỉ **AXO** có khoảng loại trừ 0
(+0,1009). Luật AXO có 25 ô báo nhầm, trong khi mọi thuốc khác chỉ 4 tới 10. Nguyên nhân: `FAM_DRUG`
liệt kê `blaHERA` là họ gây kháng ceftriaxone, nhưng 17 bộ gen chỉ mang `blaHERA` thì kháng AMP **17
trên 17** và kháng AXO **0 trên 17**. Bỏ `blaHERA` khỏi luật AXO (giữ nguyên ở AMP), phần hơn của mô
hình ở AXO thành **−0,0039 [−0,0259; +0,0137]**, và gộp mọi ô thành **+0,0008 [−0,0125; +0,0169]**.
Tức trên nhãn đo sạch và catalog đúng, mô hình học và luật không phân định được về xếp hạng.

**Hai. Cột `Predictive Resistance Pattern` của bảng NARMS chính là luật tra gene, không phải nguồn
độc lập.** Trên 1.167 bộ gen và 10 thuốc, nó trùng từng ô với luật ở **8 thuốc** (0 ô lệch: AMP, AXO,
CHL, FIS, FOX, TET, STR, và AUG nếu dùng đúng họ của nó). Hai thuốc còn lại lệch 2 ô mỗi thuốc, đều
do một allele hiếm. Mọi phép so "luật tra catalog so với dự đoán chính thức của NARMS" trong dự án là
so một thứ với chính nó.

**Ba. Và cột đó đã mã hoá sẵn phát hiện của deck 54 về mức trung gian.** Dự đoán AUG của NARMS trùng
"có `blaCMY`" ở 1.166 trên 1.167 bộ gen: nó **không** coi `blaCARB` là gây kháng AUG. 68 ca trung gian
của AUG đều được nó gọi là không kháng. Deck 54 trình bày "blaCARB cho mức I" như một phát hiện mới;
nó đúng, nhưng bảng nguồn đi kèm bộ dữ liệu đã nói điều đó từ đầu, và không ai đọc cột ấy.

**Bốn. Luật vẫn bỏ sót ít hơn mô hình học ở mọi thuốc, lần này trên 8 serovar.** Gộp 32 ô: luật bỏ sót
0,0203, mô hình 0,0406; báo nhầm 0,0102 và 0,0060. Không thuốc nào mô hình bỏ sót ít hơn luật quá
0,01. Đây là lần thứ ba kết luận đó lặp lại (21/11 trên 45 ô, 06/12 trên 34 ô, nay 32 ô), nhưng là
lần đầu có Saintpaul trong tập đánh giá.

**Năm. Thời kỳ phân lập đọc được gần như hoàn hảo từ ma trận gene, kể cả qua dòng.** Hồi quy logistic
trên 4.073 cột accessory dự đoán "phân lập 2015 hoặc 2016" với **AUC 0,959** dưới phép chia ngẫu
nhiên và **0,930** khi giữ trọn dòng. Nghĩa là mọi phép chia ngẫu nhiên theo bộ gen đều cho mô hình
biết thời kỳ, và thời kỳ thì gắn với chất lượng nhãn (Phần A ngày 06/12). Đây là một đường rò rỉ chưa
ai trong dự án đo.

## 2. Phán xử

| mã | dự đoán | đo được | kết quả |
|---|---|---|---|
| E1 | Saintpaul đủ lực ở ít nhất 4 thuốc | 4 thuốc (AMP, AXO, FIS, TET) | đúng, sát ngưỡng |
| E2 | không thuốc nào mô hình bỏ sót ít hơn luật quá 0,01 | 0 trên 6 thuốc | đúng |
| E3 | AP của mô hình trừ luật phá hoà: khoảng chứa 0 | +0,0175 [−0,0042; +0,0440] | đúng |
| E4 | Saintpaul không phải ngoại lệ về bỏ sót | 0,0240, bảy serovar kia 0,0075 tới 0,0959 | đúng |
| E5 | thêm Saintpaul vào train đổi AP dưới 0,01 | +0,0058 [−0,0017; +0,0143] | đúng |
| F1 | mọi mô hình bỏ sót nhiều hơn ở 2015 và 2016, chênh ≥ 0,05 | trung bình **−0,022**, ngược chiều | **sai** |
| F2 | bỏ bộ gen kháng trống đổi F1 của G3 dưới 0,01 | +0,0079 | đúng |
| F3 | luật tốt lên nhiều hơn mô hình khi bỏ chúng | luật +0,0155, G3 +0,0079 | đúng |
| F4 | AUC đoán thời kỳ ít nhất 0,80 | 0,959 | đúng, cao hơn nhiều |
| G1 | LR trên 2015 tới 2019 bỏ sót ít hơn 61 | 32 | đúng |
| G2 | luật bỏ sót nhiều hơn báo nhầm ở mọi cách chia | 29 so với 7 | đúng |
| G3 | dự đoán của NARMS báo nhầm dưới 0,02 trên 2015 tới 2019 | 0,0097 | đúng |
| H1 | thêm `aac(6')-II` sửa 1 ô báo nhầm, không tạo bỏ sót mới | sửa 1 ô **bỏ sót**, không tạo báo nhầm | **sai chiều** |
| H2 | bỏ `blaHERA` khỏi AXO giảm báo nhầm ít nhất một nửa | 27 xuống 4, bỏ sót không đổi | đúng |

14 dòng, 12 đúng, 2 sai.

## 3. Chi tiết

### E. Chuyển serovar trên nhãn đo mở rộng
32 ô đủ lực trên 8 serovar (nhãn 29/11 chỉ cho 21 ô trên 6 serovar). Theo thuốc:

| thuốc | ô | ca kháng | bỏ sót luật | bỏ sót mô hình | báo nhầm luật | báo nhầm mô hình | AP luật phá hoà | AP mô hình |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| AMP | 7 | 517 | 11 | 38 | 8 | 8 | 0,9498 | 0,9299 |
| AXO | 5 | 162 | 5 | 12 | 25 | 2 | 0,8122 | 0,9119 |
| CHL | 2 | 84 | 0 | 5 | 4 | 3 | 0,9428 | 0,9802 |
| FIS | 6 | 241 | 5 | 6 | 8 | 8 | 0,9485 | 0,9853 |
| FOX | 4 | 140 | 1 | 2 | 4 | 4 | 0,9702 | 0,9543 |
| TET | 8 | 874 | 19 | 19 | 10 | 10 | 0,9649 | 0,9608 |

Theo serovar, tỉ lệ bỏ sót gộp của luật: Kentucky 0,0075; Newport 0,0091; Heidelberg 0,0142;
Infantis 0,0175; Saintpaul 0,0240; Montevideo 0,0303; Anatum 0,0364; Enteritidis 0,0959. Saintpaul,
lần đầu có nhãn đo, nằm giữa khoảng, không phải ngoại lệ.

Chỗ mô hình học thua nặng nhất là **Infantis**: luật bỏ sót 4 trên 229 ca, mô hình bỏ sót 36. Đúng
cơ chế đã mổ ngày 17/11 mục 7j: giữ Infantis ra thì tập huấn luyện gần như không còn `blaCTX-M`, nên
mô hình không học được trọng số cho nó, còn luật thì biết sẵn.

E5, giá trị của một serovar mới: thêm 350 bộ gen Saintpaul vào tập huấn luyện của bảy serovar kia cho
+0,0058 AP [−0,0017; +0,0143] và giảm bỏ sót 0,0045 [0,0000; 0,0108], tức 79 ca xuống 67 trên 1.518
ca kháng. Nhỏ, nhưng đây là lần đầu đo được vì trước đây Saintpaul không có nhãn nào.

### F. Đợt 2015 và 2016 trên các con số đã công bố
Dùng lại dự đoán test đã lưu, 234 bộ gen (98 thuộc 2015 tới 2016, 136 thuộc 2017 tới 2022), trong đó
chỉ **4** bộ gen thuộc nhóm kháng trống.

| mô hình | F1 cả test | F1 bỏ bộ gen kháng trống | bỏ sót 2015 tới 2016 | bỏ sót 2017 tới 2022 |
|---|---:|---:|---:|---:|
| GCN gốc | 0,0942 | 0,1001 | 0,9619 | 0,9207 |
| GCN sửa readout | 0,6767 | 0,6724 | 0,3227 | 0,3487 |
| Tập gene G3 | 0,8543 | 0,8622 | 0,0903 | 0,2152 |
| LR 18.125 cột | 0,8475 | 0,8541 | 0,2253 | 0,2036 |
| Luật allele | 0,9581 | 0,9736 | 0,0499 | 0,0798 |

Dự đoán F1 của em **sai**: trung bình các mô hình bỏ sót **ít hơn** ở 2015 tới 2016 (chênh −0,022),
ngược hẳn hình ảnh trên toàn cohort (luật bỏ sót 7,0 phần trăm ở thời kỳ đầu so với 2,2 phần trăm).
Lý do: tập test chỉ chứa 4 trong 20 bộ gen kháng trống, nên nó không đo được điều em định đo. Muốn đo
đúng phải huấn luyện lại, tức ra ngoài phạm vi đã chốt. Em ghi là trượt và dừng, không chạy thêm để
cứu nó.

F2 và F3 đạt: bỏ các bộ gen kháng trống làm F1 của tập gene G3 tăng 0,0079 (dưới ngưỡng 0,01) còn
luật tăng 0,0155, tức gấp đôi, đúng chiều đã dự đoán.

### G. Streptomycin nội bộ, chỉ các năm có đo
| tập | nguồn | ca kháng | bỏ sót | báo nhầm | F1 | tỉ lệ báo nhầm |
|---|---|---:|---:|---:|---:|---:|
| cả 8 năm | luật tra gene | 153 | 29 | 38 | 0,787 | 0,0375 |
| cả 8 năm | LR 20 allele, chia theo dòng | 153 | 58 | 28 | 0,688 | 0,0276 |
| 2015 tới 2019 | luật tra gene | 153 | 29 | 7 | 0,873 | 0,0097 |
| 2015 tới 2019 | LR 19 allele, chia theo dòng | 153 | 32 | 6 | 0,864 | 0,0083 |

Con số "mô hình học bỏ sót 61" của deck 53 thành **32** khi bỏ ba năm không đo. Mô hình vẫn không
hơn luật: 32 so với 29 ca bỏ sót, 6 so với 7 ca báo nhầm.

### H. Hai lỗ hổng catalog
- H1, gentamicin nội bộ: thêm `aac(6')-II` vào họ nhân quả sửa **một ô bỏ sót** (3 xuống 2), không tạo
  báo nhầm mới. Em dự đoán nó sửa một ô báo nhầm, tức sai chiều.
- H2, AXO ở cohort ngoài: bỏ `blaHERA` khỏi họ nhân quả giảm báo nhầm từ 27 xuống 4 và không đổi bỏ
  sót (8). Nhưng `blaHERA` **phải giữ** ở AMP: bỏ nó ở đó làm bỏ sót AMP tăng từ 11 lên 28. Vậy sửa
  đúng là: `blaHERA` gây kháng ampicillin, không gây kháng ceftriaxone hay cefoxitin.

### I. Hai phép đo hậu nghiệm
I1 ở kết luận Một. I2 ở kết luận Hai và Ba. I3: lý do F1 trượt, đã ghi ở trên.

## 4. Đính chính cho ngày 06/12

1. **Mốc "giải trình tự muộn"**. Kết luận Hai ngày 06/12 dựng mốc từ số BioSample. Số PDT cho đúng
   cùng một phân loại (tương quan hạng 1,000), nên hai dãy đó không độc lập. Số GCA độc lập một phần
   (0,716) và cũng gọi toàn bộ 2015 và 2016 là muộn, nhưng gọi thêm 118 bộ gen năm 2017 và 18 bộ gen
   năm 2018 là muộn, mà năm 2017 có **0** bộ gen kháng trống. Vậy câu đúng mức là *bất đồng dồn vào
   đợt 2015 và 2016*, **không** phải *dồn vào mọi bộ gen giải trình tự muộn*. Cơ chế và hướng không
   đổi; cái đổi là phạm vi của phát biểu.
2. **Deck 55 slide 4** nói "chúng là một đợt, giải trình tự muộn nhiều năm". Phải đọc kèm điểm 1: đợt
   đó là 2015 và 2016, và độ trễ chỉ là dấu hiệu đi kèm, không phải nguyên nhân đã chứng minh.

## 5. Đính chính cho deck 54

Thêm vào ba mục đã ghi ngày 06/12 (`gr1_residual_20261206/CORRECTION_deck54.md`):

4. **Slide 3 và 4, "blaCARB cho mức I" không phải phát hiện mới của dự án.** Cột
   `Predictive Resistance Pattern` của bảng mẫu NARMS, đi kèm bộ dữ liệu từ đầu, đã dự đoán AUG đúng
   bằng "có `blaCMY`" ở 1.166 trên 1.167 bộ gen, tức nó vốn không coi `blaCARB` là gây kháng AUG, và
   nó gọi cả 68 ca trung gian là không kháng. Phần mới thật sự của deck 54 là **đo** độ chính xác ba
   mức (0,988) và chỉ ra hai nhánh code đọc nhãn khác nhau, không phải bản thân quy tắc allele.
5. **Mọi chỗ trong dự án so "luật tra catalog" với "dự đoán chính thức của NARMS"** đang so một thứ
   với chính nó (trùng từng ô ở 8 trên 10 thuốc). Deck 53 slide 9 và `SUMMARY_20261129_VI.md` mục 3
   đều có phép so đó.

## 6. Không được nói
- Không được nói "catalog sai nên luật vô dụng". Một lỗi ở một họ gene của một thuốc; sửa xong thì
  luật lại ngang hoặc hơn mô hình ở mọi thuốc.
- Không được nói mô hình học "chỉ học lỗi catalog" như một phát biểu chung. Nó đúng cho AXO trên
  cohort ngoài; sáu thuốc kia vốn đã không phân định.
- F chỉ nói về các mô hình **đã công bố** qua dự đoán đã lưu, không nói mô hình huấn luyện lại sẽ ra sao.
- Không được nói kết quả G bác bỏ deck 53. Nó sửa mẫu số.
- AUG và CIP không có nhãn mở rộng, không được gộp vào trung bình của E.
- Kết luận Năm (thời kỳ đọc được từ gene) **không** nói mô hình đang gian lận; nó nói phép chia ngẫu
  nhiên cho mô hình biết thời kỳ, và cần đo xem điều đó có đáng kể không.

## 7. Việc còn lại
1. Gửi hai sửa catalog cho người giữ `canon.py`: `blaHERA` không gây kháng AXO hay FOX; `aac(6')-II`
   gây kháng gentamicin. Em không sửa vì nó là đường chạy của kết quả đã công bố.
2. Đo xem đường rò rỉ thời kỳ (kết luận Năm) có đáng kể không: chia theo thời kỳ thay vì ngẫu nhiên,
   rồi so với chia theo dòng.
3. Chạy lại phép so luật với mô hình trên cohort nội bộ bằng catalog đã sửa.
4. Hỏi người giữ cohort về đợt 2015 và 2016 (vẫn chưa làm, vẫn là câu hỏi rẻ nhất).

## 8. Tệp
| nội dung | tệp |
|---|---|
| Chốt trước E tới H | `PREREGISTRATION.md` |
| Bổ sung hậu nghiệm I | `ADDENDUM_posthoc.md` |
| Kết quả E | `e_loso_expanded.csv`, `e2_per_drug.csv` tới `e5_saintpaul_value.csv`, `part_e_console.txt` |
| Kết quả F, G, H | `f1_by_era.csv`, `f4_era_detectable.csv`, `g_str_by_era.csv`, `h2_blahera.csv`, `part_fgh_console.txt` |
| Kết quả I | `i1_axo_fixed_rule.csv`, `i2_narms_prediction_column.csv`, `part_i_console.txt` |
| Mã | `code/gr1_transfer/` |
