> **Đính chính thứ hai của đêm thứ hai mươi (08/12/2026): ba đợt tái phát hiện kết quả đã có trên đĩa.** Một agent quét các thư mục chưa
> được trích trong nhật ký (em tự kiểm lại các dòng chính) và thấy:
>
> 1. **Đợt CC** (đêm thứ mười tám): phần làm sau "`blaCARB` ở 64 trên 68 ca trung gian AUG" và luật AUG thích nghi "43 ô sai" đã có từ 06/12, trong
>    `gr2_newgap_20261206/SUMMARY_VI.md` mục 1 (luật ba mức: `blaCMY` thì R, chỉ `blaCARB` thì I; 64 trên 68 ca I gọi đúng) và
>    `gr2_residual_20261206/SUMMARY_VI.md` mục A8 (nhãn gộp I: luật 44 ô sai, hồi quy trên panel 71 allele 87). CC1 tới CC4 hỏi những phép so trên đĩa
>    chưa có, nên vẫn tính là phép thử; phần làm sau là **tái phát hiện**, không phải phát hiện.
> 2. **Đợt CI** (đêm thứ mười chín): "ca trung gian AUG ngoài cohort mang `blaTEM`, phần lớn Saintpaul" đã có ở `gr2_newgap_20261206` mục 5 và
>    `gr2_residual_20261206/CORRECTION_deck54.md` (95 ca I, 70 chỉ mang `blaTEM-1`, 74 thuộc Saintpaul). CI1 vẫn là phép thử (phép so gộp chín thuốc chưa có).
> 3. **Đợt CE** (đêm thứ mười tám): báo nhầm streptomycin là chuyện breakpoint đã có ở `SUMMARY_20261129_VI.md` (bản ghi ngoài gọi MIC 32 là nhạy, 131 ca;
>    NARMS gọi từ 32 là kháng), ở `gr2_newgap_20261206` mục 2 (breakpoint NARMS đưa báo nhầm từ 20 xuống 13), và kết luận đã viết sẵn trong
>    `CORRECTION_deck54.md`. **CE2 chuyển thành không phải phép thử mới.** CE1 và CE3 (nhãn chữ so với nhãn MIC) vẫn là phép thử.
> 4. Khối đính chính đêm thứ năm của nhật ký ghi mục AC "'vài chục nhãn' chưa từng được thử". Sai: đã thử ngày 29/09 (`NEWGAP_THRESHOLD_TRANSFER.md`, 20
>    và 50 nhãn) và 17/10 (`gr2_followup`), và kết quả chỉ có ý nghĩa ở FIS, làm hại AXO. Việc rút câu "vài chục nhãn là đủ" vẫn đúng.

> **Nói hẹp lại kết luận trung tâm, đêm thứ mười tám (08/12/2026).** "Luật tra gene hơn mọi mô hình học" được chấm bằng
> nhãn của dự án: kháng so với phần còn lại, bỏ mức trung gian. Tệp nhãn của bài báo gộp trung gian vào kháng cho AUG, CHL, FOX.
> Với nhãn ấy (đợt CC, cuối tệp), luật vẫn hơn ở AMP, AXO, CHL, FOX nhưng **thua ở amoxicillin clavulanate**: luật bỏ sót 73 trên
> 139 ca dương, L1 trên accessory 7, L1 trên 30 họ gene 5; gộp năm thuốc, tổng lỗi luật 106, accessory 94, họ gene 49. Lý do (làm
> sau, chưa kiểm ngoài mẫu): 64 trên 68 ca trung gian AUG mang `blaCARB`, enzym bị clavulanate ức chế nên cho mức trung gian chứ
> không cho kháng, và danh mục AUG cố ý không có nó. Thêm `blaCARB` vào AUG thì tổng lỗi của luật còn 43, lại thấp nhất. Mọi nơi
> trích kết luận trung tâm phải kèm định nghĩa nhãn.

> **Đính chính đêm thứ mười sáu (08/12/2026).** Mục đợt BJ viết "phiên bản mới tìm thấy nhiều gene hơn, nên
> nó gây nhiều báo nhầm hơn", dựa trên con số 0,892 allele mỗi bộ gen. Đợt BX (cuối tệp) tách theo serovar: 272
> bộ gen 4.2.7 dồn vào Kentucky (81) và Heidelberg (76), hai serovar mang nhiều allele, nên trong cùng serovar
> chênh chỉ còn **0,198** allele. Chỉ có ba allele mà 4.2.5 chưa từng gọi, mỗi allele ở một bộ gen, và bỏ
> chúng đi không đổi gì. Nhưng chỗ chênh về tỉ lệ có ô sai **vẫn còn** sau phân tầng (Mantel Haenszel 1,715)
> và gần như toàn là báo nhầm (36 trên 42 ô sai). Câu đúng: không phải phần mềm gọi thêm gene; nhãn 4.2.7 đánh
> dấu một lô mà kiểu hình trái với gene, dồn ở streptomycin với `aadA1`. Em không sửa số ở mục BJ.

> **Đính chính đêm thứ mười bốn (08/12/2026).** Mục "Ghép với đợt BN thì câu chuyện thời kỳ khép lại"
> (cuối phần đợt BO) viết rằng mức phạt thời kỳ lớn chỉ xuất hiện ở đúng một chỗ, và đổi sang L1 thì nó
> xuống +0,0218 (đợt AY). Con số ấy là của **chiều kiểm thời kỳ cũ**. Ở chiều xuôi thời gian (huấn luyện
> 2015 và 2016, kiểm 2017 tới 2022), bảng của chính đợt BN đã ghi L1 chọn C trung thực bị phạt **+0,0472**
> ở ngưỡng 0,5, và đợt BR cho thấy ở chỗ cắt bằng nhau nó là **+0,0650** (65 so với 32 ô), tức mất xếp hạng
> thật chứ không phải chỗ cắt. Câu đúng: mức phạt lớn có ở **hai** chỗ, L2 ở chiều ngược thời gian (phần
> lớn là chỗ cắt) và L1 ở chiều xuôi thời gian (phần lớn là xếp hạng); cohort ngoài và không gian 30 cột
> thì không có ở chiều nào. Chi tiết ở mục đợt BR của `gr2_era_20261208/SUMMARY_VI.md`. Em không sửa số
> ở các mục dưới.

> **Đính chính đêm thứ năm (08/12/2026), sau một đợt kiểm toán độc lập.** Mọi con số của tệp này
> tái lập đúng bằng mã mới viết từ dữ liệu thô; cái sai nằm ở cách đọc. Bảng đầy đủ ở
> `results/gr2_audit_20261208/KIEM_TOAN_VI.md`. Theo lệ của dự án em **không** sửa số ở các mục
> dưới. Những câu đúng:
>
> 1. **Mục AK và các bản chốt AK, AL:** nhóm nhãn `kieu_hinh` **không phải** dự đoán XGBoost, nó là
>    kiểu hình phòng thí nghiệm ghi; 75,9 phần trăm thuộc bảng nhãn cũ. AUG cũng có MIC đo. Đợt AM
>    (cuối tệp) chạy lại trên cả hai nửa: gộp lại, 25 trên 53 ô bỏ sót (**47,2 phần trăm**) nằm ở
>    bộ gen trống họ gene, và tỉ lệ bỏ sót đi từ 0,0254 xuống 0,0136.
> 2. **Mục AK, mức nền:** rút lại "thừa 13,2 bộ gen, p = 3 nhân 10 mũ trừ 8", "gấp mười sáu lần mức
>    nền" và "nửa 2017 tới 2022 khớp chính xác". Mức nền 1,12 phần trăm chạy từ 0 trên 112 tới 4
>    trên 17 theo serovar, và thấp chủ yếu vì ở nhiều serovar ngoài gần như không bộ gen nào trống
>    họ gene. Tính trên mỗi bộ gen trống họ gene thì nội bộ không thừa (16 trên 916 so với 9 trên
>    400, p = 0,52). Mười sáu lần là tỉ số giữa **hai thời kỳ nội bộ**. Điều còn đứng: hai thời kỳ
>    nội bộ khác nhau 16 lần (p = 0,00012), hay 25 lần tính trên bộ gen trống họ gene.
> 3. **Mục AL, dòng thứ năm "bỏ `qnr` khỏi CIP": rút.** Nhãn CIP của cả hai cohort gộp trung gian
>    vào nhạy; MIC CIP đo thật của bộ gen mang riêng `qnr` là 7 I, 1 R, của bộ gen mang riêng `gyrA`
>    là 15 I, 1 R, 1 S. Các "báo nhầm" là bộ gen trung gian. Câu "luật không nên dùng cho CIP và NAL
>    vì danh mục gene thu nhận chỉ sinh báo nhầm" sai lý do, và sai cho NAL (đợt AN).
> 4. **Mục AL:** "báo nhầm 511 xuống 97, bỏ sót 87 xuống 67" là cột **trong mẫu**. Bỏ từng serovar:
>    95 và **89**, tức bỏ sót tăng 2. Dòng `ant` vào GEN: Heidelberg là 3 chủng (bản trùng), 20 trên
>    21 ô kháng nằm đúng ở ngưỡng 16, và nội bộ 0 trên 3 bộ gen mang `ant(2'')-Ia` kháng. Mỏng cả cỡ
>    mẫu lẫn hướng.
> 5. **Mục AH:** Fisher p = 8 nhân 10 mũ trừ 22 là cấu trúc của phép chọn nhóm, không phải bằng
>    chứng; Mann Whitney p = 8 nhân 10 mũ trừ 16 đếm ô như độc lập (theo cụm dòng p = 0,12); "17 bộ
>    gen năm đường đều nói nhạy" là 16 bộ cộng 2016AM-3908, bộ có mang gene; "không một read" thành
>    "không họ kỳ vọng nào phủ quá nửa chiều dài"; "đặt 34 ô sang một bên" thực ra bỏ **51** ô kháng
>    (so cùng điều kiện: luật 4 trên 887, mô hình 65). Danh sách đúng để hỏi phòng giữ chủng:
>    `hoi_lab_bo_gen.csv`, không phải `ah_per_genome.csv`.
> 6. **Cả tệp:** cohort ngoài có **131 bộ gen bị đếm hai lần** (cùng BioSample, cùng bản lắp ráp),
>    nên là 2.387 chủng chứ không phải 2.518. Không kết luận bỏ từng serovar nào đổi.
> 7. **Mục 1:** "2.121 tới 2.056 nhãn mỗi thuốc" sai, thật là 428 (AUG) tới 2.121 (AMP), CIP 694.
>    **Đợt AB:** danh mục của luật được dò trên cả cohort trong khi mô hình bỏ từng serovar; dùng
>    danh mục bỏ từng serovar thì luật 72, mô hình 82, khoảng cách vẫn 10 ô, "1,2 lần" thành 1,14 lần.
>    **Đợt V:** 51 phần trăm là của +0,0365, không phải của +0,019. **Đợt AE:** 62 phần trăm phụ
>    thuộc việc chấm luật và mô hình bằng hai quy ước phá hòa khác nhau (một quy ước: 50 hoặc 72).
> 8. **Đếm dự đoán:** AH3, AH7, AH8, AH9 và AL1, AL2, AL4, AL5 có kết quả nằm trên đĩa trước khi em
>    chốt. Cả tám đều đạt, và không nên đếm như phép thử mới.

# Tóm tắt đợt J tới O, đêm 07 sang 08/12/2026

Chốt trước: `PREREGISTRATION.md` (J tới N). Phần làm sau: `ADDENDUM_O_allele.md` (O).
Mã: `code/gr2_catalog/`. Mọi con số trong tệp này đọc được lại từ các `part_*_console.txt`.

## Câu một dòng

Danh mục gene của dự án có ba cặp liệt sai và một cặp thiếu. Sửa bốn chỗ đó, giữ nguyên mọi thứ
khác, thì tỉ lệ báo nhầm gộp của luật tra gene ngoài mẫu tụt từ **0,0360 xuống 0,0067** (511 ô xuống
95 ô) mà bỏ sót chỉ tăng 2 ô; và **84 phần trăm** phần hơn của mô hình học so với luật tra gene biến
mất cùng với nó.

---

## 1. Danh mục sai ở đâu

Quét cả 300 cặp (30 họ gene × 10 thuốc) trên 2.121 tới 2.056 nhãn đo mỗi thuốc. Với cặp (họ, thuốc),
**tập đơn** là các bộ gen mang họ đó mà không mang họ nào khác đang được liệt cho thuốc đó, nên tỉ lệ
kháng trên tập đơn đọc được như tác dụng riêng của họ ấy.

| cặp | tập đơn | kháng | tỉ lệ | Wilson 95% |
|---|---|---|---|---|
| `blaHERA` cho ceftriaxone | 23 | 0 | 0,000 | 0,000 tới 0,143 |
| `gyrA` cho ciprofloxacin | 93 | 0 | 0,000 | 0,000 tới 0,040 |
| `aph` cho gentamicin | 317 | 16 | 0,051 | 0,031 tới 0,080 |
| `ant` **thiếu** cho gentamicin | 24 | 21 | 0,875 | 0,690 tới 0,957 |

Nền của từng thuốc, tức bộ gen không mang họ nào được liệt, kháng 0,1 tới 1,9 phần trăm. Nên ba cặp
đầu không phân biệt được với nền, còn cặp thứ tư thì rất khác nền.

Dưới danh mục gốc, gentamicin là thuốc tệ nhất trong mười: báo nhầm 0,1883, F1 0,566. Trong 575 lần
luật gọi kháng gentamicin thì **337 lần sai**. Ciprofloxacin đứng thứ hai, báo nhầm 0,1400. Bảy
thuốc chính đều dưới 0,017, nên lỗi nằm gọn ở ba thuốc mà các đợt trước không hề đo.

## 2. Vì sao sai, ở mức allele

`canon.canon` quy về họ bằng tiền tố ba chữ. Ở cohort ngoài, họ `aph` gồm `aph(3'')-Ib` 423 bộ gen,
`aph(6)-Id` 417, `aph(3')-Ia` 104, `aph(6)-Ic` 77, `aph(3')-IIa` 76, `aph(4)-Ia` 60. Hai cái đầu là
strA và strB, phosphotransferase của **streptomycin**; `aph(3')` là của kanamycin, `aph(4)` của
hygromycin. Không enzyme nào trong số đó nhận gentamicin làm chất nền. Nhóm theo đúng tổ hợp allele
mang theo:

| tổ hợp aminoglycoside | bộ gen | kháng gentamicin | luật gốc gọi | luật sửa gọi |
|---|---|---|---|---|
| `aph(3'')-Ib + aph(6)-Id` | 229 | **0** | kháng | nhạy |
| `aph(3'')-Ib + aph(3')-IIa + aph(6)-Ic + aph(6)-Id` | 34 | **0** | kháng | nhạy |
| `aph(3'')-Ib` | 11 | **0** | kháng | nhạy |
| `aadA2 + ant(2'')-Ia` | 24 | **21** | nhạy | kháng |
| `aac(3)-VIa + aadA1` | 80 | 77 | kháng | kháng |
| `aac(3)-IId + aadA1` | 53 | 52 | kháng | kháng |

Tức một operon streptomycin rất phổ biến bị đọc thành kháng gentamicin ở 274 bộ gen, và operon
gentamicin thật thì bị bỏ. Đây là tri thức enzyme có sẵn; phần đo được là **tầng từ vựng của dự án
đã bỏ mất nó, và bỏ mất bao nhiêu**.

Với ciprofloxacin thì khác: `gyrA` **có** đẩy MIC lên, trung vị 0,125 so với 0,0075 của nền, p dưới
1e-6 sau Holm. Nhưng ngưỡng kháng CLSI là 1, và 17 bộ gen mang gyrA một mình có MIC cao nhất đúng
bằng 1. Một đột biến QRDR đơn lẻ làm giảm độ nhạy mà không vượt ngưỡng kháng, đúng như sách. Còn
`blaHERA` thì không đẩy gì cả: trung vị MIC ceftriaxone 0,125, **bằng đúng nền**, p sau Holm 0,054.

## 3. Sửa rồi thì được gì, đo ngoài mẫu

Danh mục sửa suy từ dữ liệu, nên so nó với danh mục gốc trên cùng dữ liệu là gian lận. Phép đo thật
là **giữ lại một serovar**: suy danh mục chỉ từ bảy serovar kia, rồi đo trên serovar giữ lại, gộp 8
lần. Cả 8 lần đều tìm ra `blaHERA` và `gyrA` và `aph`; 7 trên 8 lần tìm ra `ant` (lần giữ Saintpaul
thì tập đơn của `ant` tụt dưới 10 nên không đủ điều kiện).

| | kháng | nhạy | bỏ sót | báo nhầm | F1 |
|---|---|---|---|---|---|
| danh mục gốc | 2.464 | 14.196 | 87 ô, 0,0353 | 511 ô, 0,0360 | 0,8883 |
| danh mục sửa, ngoài mẫu | 2.464 | 14.196 | 89 ô, 0,0361 | **95 ô, 0,0067** | **0,9627** |

Chuyển sang cohort nội bộ, 1.167 bộ gen Typhimurium, một serovar không có trong tám serovar ngoài và
không góp một dòng nào vào việc suy danh mục: báo nhầm 162 ô xuống **66 ô**, bỏ sót giữ nguyên 46 ô.
Riêng gentamicin, F1 từ 0,200 lên 0,774.

## 4. Phần hơn của mô hình học biến mất cùng với lỗi danh mục

Giao thuc của đợt E, giữ lại một serovar, hồi quy logistic trên ma trận họ, 41 ô đủ lực, 9 thuốc.
Mốc luật luôn được phá hoà ngẫu nhiên (kết luận 8q ngày 21/11), **200 lần** chứ không phải 20: với
20 lần, sai số lấy mẫu của trung bình còn tới 0,02 AP ở ô nhỏ, đủ để hai lần chạy cùng một phép đo
lệch nhau. Đêm 07/12 em đã dùng 20 lần, nên các số AP của đêm đó phải đọc với sai số ấy.

| so AP | hiệu | bootstrap 95% |
|---|---|---|
| mô hình học trừ luật **gốc** | +0,0597 | +0,0169 tới +0,1197 |
| mô hình học trừ luật **sửa** | +0,0097 | **−0,0038 tới +0,0256** |
| luật sửa trừ luật gốc | +0,0500 | +0,0120 tới +0,1016 |

0,0500 trên 0,0597 là **84 phần trăm**. Phần hơn còn lại không phân định được với 0.

Theo thuốc, sau khi sửa danh mục, mô hình học còn hơn ở gentamicin (+0,0645, khoảng loại trừ 0) và
sulfisoxazole (+0,0365, loại trừ 0); luật thì hơn ở ampicillin (−0,0202) và cefoxitin (−0,0175).

Đẩy tiếp lên mức allele (75 cột thay vì 30 họ), luật gentamicin viết từ cơ chế là `aac(3)`,
`aac(6')-II`, `ant(2'')`:

- Phần hơn của mô hình học ở **gentamicin** thành +0,0406 với khoảng **−0,0067 tới +0,1075**, tức
  không còn phân định; và 4 trên 6 ô dương là do một serovar, Infantis, góp +0,205.
- Phần hơn ở **sulfisoxazole** vẫn còn: +0,0191, khoảng +0,0027 tới +0,0378, dương ở 4 trên 6 ô.
- Gộp mọi ô, mô hình học trừ luật tốt nhất: −0,0039, khoảng −0,0235 tới +0,0147.

Vậy **sulfisoxazole là chỗ duy nhất trong mười thuốc mà mô hình học thật sự xếp hạng tốt hơn**, và
nó sống qua cả việc sửa danh mục lẫn việc tăng độ phân giải lên allele.

## 5. Nhưng phần hơn ở sulfisoxazole không phải cơ chế mới

Luật FIS chỉ là `sul`. Nó bỏ sót 11 ca và báo nhầm 12 ca trên 1.709 nhãn. Mổ ra:

- 11 ca kháng mà không mang `sul` hầu như **không mang gì cả**: 3 có `aph`, 2 có `blaTEM`, 2 có
  `tet`, tức ít hơn cả nền. Thêm **bất kỳ** một họ nào vào `sul` cũng không cứu được một ca nào,
  F1 ngoài mẫu đứng y nguyên 0,955 với cả 30 họ.
- Trong nhóm mang `sul`, AUC của mô hình học chỉ 0,559, gần như tung đồng xu. 12 ca mang `sul` mà
  không kháng vẫn nằm trong 15 phần trăm điểm cao nhất; 11 ca kháng không mang `sul` nằm giữa bảng.

Nên mô hình học không tìm ra cơ chế nào, cũng không hạ điểm được các ca báo nhầm. Phần +0,019 AP là
cái lợi của một điểm liên tục so với một điểm nhị phân khi sắp xếp hơn 1.400 ca nhạy, chứ không phải
tri thức sinh học. Em ghi nó là **phần hơn có thật nhưng không giải thích được**.

## 6. Sau khi sửa, còn gì cho người đọc được

Thêm đúng **một** họ nữa vào luật sửa, chọn trên bảy serovar rồi đo trên serovar giữ lại: lợi
**0,0000** ở cả 9 thuốc đo được. Các họ được chọn trên tập huấn luyện (`blaFOX` cho ampicillin,
`parC` cho ceftriaxone và cefoxitin, `blaCTX-M` cho nalidixic) đều là họ cực hiếm, và lợi của chúng
ngoài mẫu đúng bằng 0. Nếu chọn và đo trên cùng dữ liệu thì chúng có "lợi" 0,0156 ở gentamicin. Đây
là ví dụ gọn nhất trong cả dự án về việc chọn đặc trưng trên tập đo thì ra số thế nào.

Ở mức allele, chỉ còn **một** cặp (thuốc, họ) mà họ đang được liệt nhưng các allele bên trong khác
nhau có ý nghĩa: `aac` cho gentamicin, `aac(3)-IId` kháng 74 trên 75 còn `aac(3)-IVa` kháng 5 trên
23 (Fisher p dưới 1e-6). Em **không** sửa chỗ này: AAC(3)-IV theo sách có nhận gentamicin, 23 bộ gen
là quá ít, và 14 trong số đó là cùng một tổ hợp bốn allele nên có thể chỉ là một dòng.

## 7. Chấm từng dự đoán đã chốt trước

| | dự đoán | kết quả | |
|---|---|---|---|
| J1 | ngoài (blaHERA, AXO) còn từ 2 cặp liệt sai | đúng 2 cặp: (gyrA, CIP), (aph, GEN) | **đạt** |
| J2 | từ 1 cặp thiếu | 1 cặp: (ant, GEN) | **đạt** |
| J3 | gentamicin báo nhầm cao nhất | 0,1883, đứng đầu | **đạt** |
| J4 | không cặp liệt sai nào có tập đơn từ 100 ở 7 thuốc chính | 0 cặp | **đạt** |
| K1 | báo nhầm ngoài mẫu hạ từ 0,02; bỏ sót tăng dưới 0,02 | hạ 0,0293; tăng 0,0008 | **đạt** |
| K2 | mỗi cặp bị gắn cờ ở từ 6 trên 8 lần giữ lại | 8, 8, 8 và 7 | **đạt** |
| K3 | mô hình học trừ luật sửa: khoảng chứa 0 | +0,0097 [−0,0038; +0,0256] | **đạt** |
| L1 | nội bộ: báo nhầm hạ từ 20%, bỏ sót tăng không quá 5 ô | hạ 59,3%; tăng 0 ô | **đạt** |
| L2 | cứu 0 trong 20 bộ gen kháng mà trống gene | cứu 0 | **đạt** |
| M1 | ít nhất một cặp liệt sai vẫn đẩy MIC | 1 cặp: (gyrA, CIP) | **đạt** |
| M2 | không cặp nào có trung vị tập đơn từ ngưỡng R | 0 cặp | **đạt** |
| N1 | nhiều nhất 1 trong 10 thuốc lợi từ 0,02 nhờ một họ | 0 thuốc | **đạt** |

Mười hai trên mười hai. Em không đọc đó là điểm mạnh. Ba dự đoán đầu gần như chắc trước khi chạy,
vì đêm 07/12 đã có sẵn một ví dụ (`blaHERA`) và vì mục 4 của phần "đã biết" đã chỉ ra cơ chế gộp
tiền tố của `aph`; J3 em còn ghi thẳng là "ghi để khỏi tự khen sau". Phép kiểm thật là K1, K3, L1
và N1, vì chúng có thể trượt theo cả hai chiều.

### Hai thứ em đoán sai

- **Bên trong M1.** Em đoán (blaHERA, AXO) sẽ là một trong các cặp còn đẩy MIC. Sai: trung vị MIC
  ceftriaxone của 23 bộ gen mang blaHERA một mình **bằng đúng nền** (0,125), p sau Holm 0,054, và
  22 trên 23 bộ gen nằm đúng ở 0,125. `blaHERA` không làm gì ceftriaxone, kể cả dưới ngưỡng.
- **Giả thuyết cơ chế của phần O.** Em viết trước rằng AAC(6')-I bỏ qua gentamicin, nên người mang
  `aac(6')-Ib` phải không kháng. Thực tế 4 trên 12 bộ gen mang nó một mình (có nhãn) thì kháng. Cỡ
  mẫu nhỏ, nhưng chiều không sạch như em nói, nên luật allele giữ `aac(6')-Ib` ở ngoài là một lựa
  chọn **chưa được dữ liệu này ủng hộ**.

Và một thứ phải nói rõ: luật allele cho gentamicin **không** hơn luật họ đã sửa bao nhiêu. Ngoài
mẫu nó cho F1 0,9270 so với 0,9165, đổi 11 ô báo nhầm lấy 4 ô bỏ sót thêm; trên cohort nội bộ hai
luật giống nhau từng ô. Nghĩa là gần như toàn bộ cái lợi nằm ở **bốn dòng sửa trong danh mục họ**,
không ở việc đổi sang tầng allele.

## 8. Phải sửa gì trong các tệp cũ

Lỗi `aph` cho gentamicin **không** nằm trong luật allele của bảng NARMS nội bộ (`common.GENE["Gen"]`
là `aac(3)` và `ant(2'')`, đúng). Nó vào dự án cùng với **tầng họ gene thống nhất ngày 20/11**, và
từ đó mọi phép so ở cohort ngoài đi qua `canon.FAM_DRUG` đều mang nó. Kiểm lại trên cohort nội bộ:
luật allele của NARMS cho gentamicin bỏ sót 3 ô, báo nhầm 6 ô; luật họ gốc báo nhầm 95 ô.

Bảy thuốc chính thì gần như không bị ảnh hưởng: chỉ ceftriaxone đổi, báo nhầm 27 ô xuống 4 ô ở
cohort ngoài và 1 ô xuống 0 ô ở nội bộ. Gentamicin, ciprofloxacin và nalidixic acid chưa từng được
báo trong các đợt trước, nên không có con số đã công bố nào phải rút ở ba thuốc đó.

Đã thêm dòng đính chính vào: `gr2_transfer_20261207/SUMMARY_VI.md` (phần hơn của mô hình học ở AXO
giờ đã đo được trên cả 10 thuốc, và con số 84 phần trăm thay cho câu định tính của đêm đó),
`gr2_reannot_20261120/SUMMARY_VI.md` (tầng họ thống nhất mang ba cặp liệt sai).

## 9. Nên làm gì tiếp

1. **Giao bốn dòng sửa cho người giữ `canon.py`.** Em không sửa tệp đó: nó là đường chạy của các con
   số đã công bố. Bốn dòng: bỏ `blaHERA` khỏi AXO (giữ ở AMP), bỏ `gyrA` khỏi CIP (giữ ở NAL), bỏ
   `aph` khỏi GEN, thêm `ant` vào GEN. Kèm `j_catalog_revised_fulldata.csv`.
2. **Tách `aph` và `aac` trong `canon.canon`.** Gộp tiền tố ba chữ là chỗ sinh ra lỗi, không phải
   `FAM_DRUG`. Tách thành `aph3`, `aph6`, `aph4`, `aac3`, `aac6I`, `aac6II` thì `FAM_DRUG` viết
   theo cơ chế được, và chín họ khác cũng nên soát lại cùng cách.
3. **Hỏi về `aac(3)-IVa`.** 23 bộ gen mang nó một mình, 5 kháng gentamicin, trái với sách. Cần thêm
   bộ gen trước khi kết luận gì.
4. **Sulfisoxazole.** Đây là chỗ duy nhất mô hình học còn hơn sau khi sửa, và phần hơn đó không giải
   thích được bằng cơ chế. Hoặc tìm ra nó là gì, hoặc thôi dùng nó làm lập luận.
5. Những việc còn treo từ các đợt trước vẫn treo: chia theo thời kỳ thay vì chia ngẫu nhiên (thời
   kỳ đọc được từ ma trận ở AUC 0,959), và hỏi người giữ cohort về đợt 2015 và 2016.

## Không được nói

- Danh mục sửa suy từ **kiểu hình đo của 8 serovar ngoài**, qua một ngưỡng 0,25 và 0,75 do em chọn.
  Nó không phải tri thức sinh học mới và không phải khuyến nghị lâm sàng.
- "Liệt sai" chỉ có nghĩa: trong cohort này, mang họ đó một mình thì phần lớn không vượt ngưỡng
  kháng. Với `gyrA` và ciprofloxacin, họ đó **có** đẩy MIC lên, chỉ là chưa tới ngưỡng. Không được
  đọc thành "gene này không có chức năng".
- Không được dùng F1 0,9627 làm bằng chứng rằng luật tra gene thay thế được phòng thí nghiệm. Nó
  vẫn bỏ sót 89 trên 2.464 ca kháng, và 3,6 phần trăm số ca kháng bị bỏ sót là nhiều trong lâm sàng.
- Cặp có tập đơn dưới 20 bộ gen là tín hiệu yếu: `ant` cho gentamicin chỉ có 24, và một lần giữ
  serovar đã đủ làm nó tụt dưới ngưỡng.
- Mười hai trên mười hai dự đoán đạt **không** phải bằng chứng phương pháp tốt; ba dự đoán đầu gần
  như chắc trước khi chạy.

---

## Bổ sung V (chốt trước trong đầu tệp `code/gr2_catalog/part_v.py`, chạy sau)

Mục 5 kết luận phần hơn +0,019 AP của mô hình học ở sulfisoxazole là "có thật nhưng không giải thích
được", và đoán nó là cái lợi của một điểm liên tục so với một điểm nhị phân. Đoán thì phải đo.

Phép đo: cho luật một thang liên tục bằng cách tầm thường nhất nghĩ ra được, bậc một là "có họ gene
của thuốc", bậc hai là **số họ gene khác** bộ gen mang theo, chuẩn về nửa đơn vị. Không có tri thức
nào trong đó; nó chỉ phá thế hoà của luật nhị phân bằng một đại lượng sẵn có.

| thuốc | ô | LR trừ luật nhị phân | LR trừ luật có đếm | đóng được |
|---|---|---|---|---|
| FIS | 6 | +0,0365 | +0,0177 [+0,0033; +0,0357] | **51 phần trăm** |
| GEN | 6 | +0,0410 | +0,0804 | tệ đi |
| AMP | 7 | −0,0202 | −0,0104 | 49 phần trăm |
| FOX | 4 | −0,0175 | −0,0337 | tệ đi |

- **V1 đạt.** Hơn một nửa phần hơn của mô hình ở sulfisoxazole đóng lại được bằng một thang đếm
  không mang tri thức gì. Nên câu đúng là: khoảng một nửa là hiệu ứng thang đo, và phần còn lại
  (+0,018, khoảng +0,003 tới +0,036) vẫn chưa giải thích được. Deck 57 slide 10 nói "phần hơn có
  thật mà em không giải thích được" là **nói quá**; đúng hơn là "một nửa là thang đo, nửa kia chưa rõ".
- **V2 trượt.** Em đoán thang đếm không làm thuốc nào tệ đi quá 0,02. Ở cefoxitin nó làm luật tệ đi
  0,0337 và ở ceftriaxone 0,0130. Nên đây **không** phải một cải tiến cho luật; nó chỉ là một phép
  chẩn đoán. Không được đem thang đếm này dùng thật.

---

## Bổ sung AB: so lại mô hình với luật khi hai bên gọi kháng cùng số ô

Chốt trước ở `PREREGISTRATION_AB.md`, viết sau khi đợt Y và AA của nhánh `gr2_era_20261208` cho thấy
phần lớn chỗ mô hình thua là chuyện **ngưỡng 0,5**. Nếu vậy thì mọi phép so "mô hình học với luật
tra gene" của dự án, gồm cả deck 57, đều phải kiểm lại.

Cách so công bằng mà **không cần nhãn nào**: luật là nhị phân, nó gọi kháng đúng một số ô; đặt
ngưỡng của mô hình sao cho nó gọi kháng đúng bằng số ô ấy. Cùng ngân sách thì ai bỏ sót ít hơn
thắng thẳng.

### Cohort ngoài, 41 ô LOSO, 2.350 ca kháng

| | bỏ sót | báo nhầm |
|---|---|---|
| luật sửa | **0,0213** (50 ô) | 73 ô |
| mô hình ở ngưỡng 0,5 | 0,0536 (126 ô) | 70 ô |
| mô hình, khớp số ô của luật | 0,0255 (60 ô) | 83 ô |

### Cohort nội bộ, chia theo thời kỳ

| | bỏ sót, thời kỳ cũ | bỏ sót, thời kỳ mới |
|---|---|---|
| luật sửa | **0,0702** | **0,0177** |
| mô hình ở ngưỡng 0,5 | 0,2639 | 0,1654 |
| mô hình, khớp số ô của luật | 0,1622 | 0,1594 |

**Cả ba dự đoán đạt, và kết luận trung tâm của dự án đứng vững.** Ở ngân sách bằng nhau, luật vẫn bỏ
sót ít hơn: 50 ô so với 60 ô ở cohort ngoài, 0,0702 so với 0,1622 ở thời kỳ cũ.

**Nhưng biên độ thì đã bị thổi lên rất nhiều.** Ở cohort ngoài, chỗ mô hình thua co từ 76 ô xuống
**10 ô**, tức **87 phần trăm** chỗ thua là ngưỡng. Câu "mô hình bỏ sót gấp hai lần rưỡi luật" phải
thành "gấp 1,2 lần". Ở thời kỳ cũ của cohort nội bộ, chỗ thua co từ 80 ô xuống 38 ô, tức 47 phần
trăm là ngưỡng.

Phép so bằng **AP** (deck 57, mục 4) không ngưỡng nên **không** bị ảnh hưởng: mô hình trừ luật sửa
vẫn là +0,0097 với khoảng chứa 0.

### Phải nói lại thế nào

Từ giờ, mọi câu so mô hình với luật phải kèm ngưỡng. Dạng đúng là: *"ở ngân sách gọi kháng bằng
nhau, luật bỏ sót 50 ô còn mô hình 60 ô trên 2.350 ca kháng; ở ngưỡng 0,5 mà dự án vẫn dùng thì mô
hình bỏ sót 126 ô, nhưng phần lớn chênh lệch đó là chỗ cắt chứ không phải tri thức."*

---

## Bổ sung AE: nửa còn lại của chỗ hơn ở sulfisoxazole là bốn bộ gen trong một serovar

Chốt trước ở `PREREGISTRATION_AE.md`. Điều treo số 6 của `results/DEM_20261208_VI.md`. Mục 5 và bổ
sung V để lại +0,0177 AP [+0,0033; +0,0357] "chưa giải thích được". Giả thuyết đơn giản nhất chưa
thử: luật FIS chỉ có một họ `sul`, mà họ ấy gộp ba allele `sul1`, `sul2`, `sul3`, nên chỗ hơn có
thể là **số bản sao**.

**AE1 trượt, và giả thuyết chết ngay ở điều kiện cần.** Không có hiệu ứng liều nào:

| số allele sul | số bộ gen | kháng | tỉ lệ | khoảng Wilson |
|---|---|---|---|---|
| 0 | 1.453 | 11 | 0,0076 | 0,0042 tới 0,0135 |
| 1 | 228 | 218 | **0,9561** | 0,9212 tới 0,9760 |
| 2 | 28 | 26 | 0,9286 | 0,7735 tới 0,9802 |

Một allele đã cho 95,6 phần trăm kháng, nên không còn chỗ cho allele thứ hai làm gì. Hai allele
thậm chí thấp hơn một allele 2,75 điểm, tuy 28 bộ gen thì khoảng rộng tới mức không đọc được gì.
**AE2 cũng trượt, và trượt ngược chiều:** cho luật một thang đếm sul làm nó **tệ đi**, chỗ hơn của
mô hình tăng từ +0,0365 lên +0,0427.

**AE6 đạt.** Nhưng một thang khác, cũng không mang tri thức gì, đóng được nhiều hơn thang của đợt V:

| thang không dùng nhãn | mô hình trừ thang | khoảng | đóng được |
|---|---|---|---|
| 0,3 nhân số allele sul cộng 0,2 nhân số họ khác | +0,0137 | +0,0024 tới +0,0318 | **62,3 phần trăm** |
| số allele mang theo, bất kể họ | +0,0151 | +0,0026 tới +0,0339 | 58,5 phần trăm |
| số họ khác (thang của đợt V) | +0,0177 | +0,0030 tới +0,0357 | 51,4 phần trăm |
| số allele sul | +0,0427 | +0,0071 tới +0,1041 | tệ đi |

**AE3 đạt.** Trong 1.009 bộ gen **không** mang sul của sáu ô, AUC của mô hình là **0,5572**, tung
đồng xu. Nó không tìm ra cơ chế thứ hai nào. (Chỉ có 5 ca kháng không mang sul trong sáu ô ấy, nên
con số này mỏng, nhưng nó đi cùng chiều với AUC 0,559 trong nhóm có sul mà mục 5 đã đo.)

**AE5 đạt.** Trên cohort nội bộ Typhimurium với 5 lớp ngẫu nhiên, chỗ hơn chỉ **+0,0090**, dưới một
phần tư con số +0,0365 của cohort ngoài. Chuyện sulfisoxazole là chuyện của cohort ngoài.

### AE4 đạt, nhưng con số đằng sau nó mới là lời đáp

Bỏ ô serovar có lợi nhất thì chỗ hơn vẫn dương: +0,0115 [+0,0001; +0,0223], sát mép. Nhưng bảng
từng ô cho thấy vì sao:

| serovar | n | kháng | AP mô hình | AP luật | hiệu |
|---|---|---|---|---|---|
| Montevideo | 121 | 12 | 0,9614 | 0,8002 | **+0,1611** |
| Infantis | 147 | 30 | 0,9955 | 0,9718 | +0,0237 |
| Heidelberg | 311 | 77 | 0,9846 | 0,9618 | +0,0228 |
| Saintpaul | 304 | 61 | 0,9930 | 0,9744 | +0,0186 |
| Kentucky | 241 | 10 | 1,0000 | 1,0000 | 0,0000 |
| Newport | 129 | 51 | 0,9772 | 0,9845 | −0,0074 |

Một ô mang 0,1611 trong khi trung bình sáu ô là 0,0365, tức **Montevideo một mình chiếm 73 phần
trăm**. Y như gentamicin chỉ là Infantis.

Mổ Montevideo: 121 bộ gen, 12 kháng, 16 mang sul. Luật **không bỏ sót ô nào** và **báo nhầm đúng 4
ô**: bốn bộ gen mang sul mà kiểu hình nhạy. Điểm mô hình cho chúng là 0,776, 0,776, 0,956, 0,956,
còn mười hai bộ gen kháng được 0,897 tới 0,996. Số họ gene khác mà chúng mang: nhóm nhạy 2, 2, 4,
4; nhóm kháng 3, 3, 3, 3, 3, 3, 3, 5, 5, 6, 9.

Vậy mô hình hạ điểm bốn ô ấy **bằng số họ gene khác chúng mang theo**, tức bằng đúng cái đại lượng
mà thang đếm tái lập được. Đó là lý do thang 62,3 phần trăm đóng được nhiều hơn thang 51,4.

### Câu đúng cho điều treo số 6

Chỗ hơn +0,0365 AP của mô hình học ở sulfisoxazole, sau khi sửa danh mục và đẩy lên mức allele, là:
**62 phần trăm hiệu ứng thang đo**, và phần còn lại là **bốn bộ gen trong một serovar**, bốn ô mà
luật báo nhầm và mô hình hạ điểm nhờ đếm số họ gene đi kèm. Không có cơ chế sinh học nào ở đây.
Không có hiệu ứng liều của sul. Và trên cohort nội bộ chỗ hơn chỉ còn +0,009.

Deck 57 slide 10 đã sửa một lần thành "một nửa là thang đo, nửa kia chưa rõ". Bản đúng bây giờ:
**gần hai phần ba là thang đo, phần còn lại là bốn bộ gen trong một serovar.** Điều treo số 6
đóng lại.

---

## Đợt AH, 08/12/2026: 27 ô kháng mà không bộ gen nào mang gene là gì (điều treo số 5)

Chốt trước ở `PREREGISTRATION_AH.md`. Mười dự đoán, **ba trượt**: AH1, AH2, AH4. Script
`part_ah.py` tới `part_ah6.py`, console cùng tên.

### Câu hỏi và bốn lời giải thích

Luật tra gene bỏ sót 38 ô trên cohort nội bộ. 34 trong số ấy thuộc 20 bộ gen mà kiểu hình kháng
một lớp nào đó trong khi không có gene nào giải thích được. Đêm qua em để treo câu "sinh học hay
lỗi đo kiểu hình". Bốn lời giải thích loại trừ nhau: (a) đo sát ngưỡng, (b) bộ gen và kiểu hình
không thuộc cùng một chủng, (c) cơ chế ngoài danh mục nhưng trong genome, (d) mất khi lắp ráp.

### (a) đo sát ngưỡng: bác

Em đoán ô không gene nằm sát ngưỡng. Sai hẳn. **33 trên 34 ô nằm ở nồng độ cao nhất mà bảng từng
thử** cho thuốc ấy; ô còn lại là một ô AXO ở 16, tức hai nồng độ **trên** ngưỡng 4. Với `TET`, 0
trên 9 ô không gene nằm ở 16, tất cả ở 32.

Phải nói thêm một giới hạn của dữ liệu mà trước đây chưa ai trong dự án viết ra: **bảng nồng độ nội
bộ bị chặn đúng ở ngưỡng kháng cho năm trên bảy thuốc.** `AMP`, `AUG`, `CHL`, `FOX` có giá trị cao
nhất là 32 và ngưỡng cũng 32; `FIS` cao nhất 256 còn ngưỡng 512. Với năm thuốc ấy 100 phần trăm ô
kháng nằm ở trần, nên câu "cách ngưỡng bao xa" **không trả lời được**. Nhưng câu trả lời được, và
nó rõ: các ô này kháng hết mức, y như ô có gene. Không phải nhiễu phép đo.

### (c) cơ chế trong ma trận accessory: bác, và phép kiểm có đủ sức

Không cột nào trong 4.073 cột làm giàu ở mức Bonferroni 0,05 (ngưỡng 1,23 nhân 10 mũ trừ 5) cho bất
kỳ thuốc nào; p nhỏ nhất quan sát được là 1,71 nhân 10 mũ trừ 4 ở `AMP`. Quan trọng hơn con số ấy:
**phép kiểm có thể thắng nếu có gì để thắng.** Nếu một cột có ở tất cả ô nhóm thiếu gene và không
có ở bộ gen nhạy nào, p sẽ là 6,5 nhân 10 mũ trừ 28 tới 5,3 nhân 10 mũ trừ 9, tức dưới ngưỡng rất
xa. Vậy "không ý nghĩa" ở đây là một phủ định thật, không phải thiếu sức phát hiện.

Mô hình L1 xếp 27 ô ấy ở phân vị trung vị **0,368**, xác suất lớn nhất trong cả 27 ô là **0,0794**.
Đợt AF đã thấy phép hợp vớt được 0 ô; giờ thì biết tại sao.

### (d) mất khi lắp ráp: đã bác từ 29/11, và đọc lại cho chắc

17 trên 20 bộ gen này có mặt trong mẫu đọc read ngày 29/11 (ba bộ gen thiếu là đúng ba bộ gen có
cột determinant **không** trống, nên không thuộc tiêu chí chọn hôm ấy). Đọc lại `per_genome.csv`:
16 bộ gen có dữ liệu read, và **15 trên 16 có `n_expected_full` bằng 0 VÀ `n_expected_low` bằng 0**,
tức không một read nào, dù chỉ phủ một nửa chiều dài, gióng vào họ gene kỳ vọng nào, trên 600.000
read với độ sâu nhiễm sắc thể khoảng 30 lần. Ngoại lệ duy nhất là `2019AM-1167`, có `tet(A)` đủ
chiều dài cộng ba họ ở mức thấp: đó là ca mất khi lắp ráp thật, và nó là một trong hai bộ gen
**không** thuộc 2015 tới 2016.

### (b) bộ gen và kiểu hình không cùng một chủng: ba dấu hiệu, không chứng minh được

**AH8.** Trong 248 bộ gen kháng ít nhất một lớp, chỉ 16 mang **0** họ gene AMR, và cả 16 đều nằm
trong 20 bộ gen này. Trong 228 bộ gen kháng còn lại: **0 bộ gen** mang 0 họ. Fisher một phía
p = 8,12 nhân 10 mũ trừ 22. Mẫu nền phải là bộ gen có kháng chứ không phải cả cohort, vì mang 0 họ
gene là chuyện thường ở cohort này, 78,5 phần trăm, do phần lớn bộ gen nhạy thuốc.

**AH9.** Ô có gene nằm trong dòng có tỉ lệ kháng trung vị **81,8 phần trăm**. Ô không gene nằm
trong dòng có tỉ lệ kháng trung vị **2,6 phần trăm**. Mann Whitney p = 7,58 nhân 10 mũ trừ 16.
Theo thuốc, ô có gene 70,5 tới 100 phần trăm, ô không gene 0,29 tới 3,19 phần trăm. Mỗi ô ấy là một
bộ gen kháng đơn độc trong một dòng nhạy thuốc. Dấu hiệu này **không độc lập** với chuyện không
mang gene, vì ở cohort này kháng gần như luôn do gene; nó thêm thông tin "họ hàng nhạy thuốc", chứ
không thêm một bằng chứng rời.

**AH10.** Không có dấu vết đổi mẫu theo cặp: 8 bộ gen hụt gene có bộ gen thừa gene cùng năm để so,
khoảng cách số hiệu mẫu trung vị 546 so với nền bốc ngẫu nhiên 653, p một phía 0,22, và **0 trên 8**
có bộ gen thừa gene trong vòng 2 số hiệu. Cả cohort chỉ có 10 bộ gen thừa gene, nên sức phát hiện
của phép này thấp và em nói ra.

**Năm thu mẫu.** 18 trên 20 bộ gen thuộc 2015 tới 2016, mức nền của cohort là 38,9 phần trăm,
p nhị thức một phía 3,16 nhân 10 mũ trừ 6. Hai bộ gen còn lại thuộc 2019.

**Mất plasmid hay ghép nhầm: không tách được.** 20 bộ gen ấy mang trung vị 885 cột accessory, so
với 858 ở bộ gen không kháng gì (p = 0,31, không khác) và 989 ở bộ gen kháng có mang gene
(p = 2,2 nhân 10 mũ trừ 5). Tức chúng mang đúng lượng accessory của một bộ gen nhạy thuốc, và nằm
đúng trung vị của dòng chính nó (8 bộ gen thấp hơn họ hàng, 8 cao hơn). Một plasmid mất sạch và một
plasmid chưa bao giờ có thì giống hệt nhau ở phép đếm này. Câu ấy phải hỏi phòng giữ chủng.

### Hậu quả: con số của luật trong cả dự án bị phóng lên khoảng mười lần

| cách tính | luật tra gene | L1 ở ngân sách bằng luật |
|---|---|---|
| tính cả 34 ô | 38 trên 921 ô = **0,0413** [0,0302; 0,0561] | 99 trên 921 = 0,1075 [0,0891; 0,1292] |
| đặt 34 ô sang một bên | 4 trên 870 ô = **0,0046** [0,0018; 0,0118] | 61 trên 870 = 0,0701 [0,0550; 0,0890] |

34 trên 38 ô mà luật bỏ sót, tức **89,5 phần trăm**, thuộc các bộ gen mà năm đường đọc độc lập đều
không thấy gene nào. Theo thời kỳ: thời kỳ cũ 27 trên 29, thời kỳ mới 7 trên 9. Khoảng cách giữa
luật và mô hình **rộng ra**, từ 38 so với 99 thành 4 so với 61, vì mô hình cũng bỏ sót gần hết 34
ô ấy nhưng còn bỏ sót nhiều ô khác nữa.

### Bốn ô còn lại, và một dòng danh mục em khuyên ĐỪNG thêm

Bốn ô còn lại là bốn ô duy nhất nói được gì về danh mục. Cả bốn đều là **AUG**, cả bốn đều ở MIC 32
tức trần bảng, và cả bốn bộ gen đều mang **`blaCARB`**.

`blaCARB` đang nằm trong cột `AMP` của danh mục (73 trên 73 bộ gen mang nó đều kháng AMP) nhưng
không nằm trong cột `AUG`. Lý do thật nằm ở chỗ khác: trong 73 bộ gen mang `blaCARB`, **64 bộ gen có
kết luận AUG là trung gian**, nên bị bỏ khỏi nhãn; chỉ 9 bộ gen có kết luận dứt khoát, và 4 trên 9
là kháng. Thêm `blaCARB` vào cột `AUG` thì nội bộ bỏ sót đi từ 5 xuống 1 ô nhưng báo nhầm lên từ 0
thành 5 ô, tức đổi 4 ô được lấy 5 ô mất; ngoài cohort không có bộ gen nào mang `blaCARB` có nhãn
AUG, nên không có bằng chứng nào cả. **Khuyến nghị: đừng thêm.** Câu đúng là `blaCARB` đẩy AUG vào
dải trung gian, và một danh mục nhị phân không nói được điều đó.

### Câu đúng cho điều treo số 5

Không phải sinh học, và cũng không phải lỗi của danh mục. **34 trên 38 ô mà luật bỏ sót thuộc 17 bộ
gen, 16 trong đó thuộc lô 2015 tới 2016, mà năm đường đọc độc lập đều nói là nhạy thuốc: không họ
gene nào, cột determinant trống, không một read nào, không cột accessory nào làm giàu, họ hàng cùng
dòng nhạy thuốc. Trong khi kiểu hình nói kháng hết mức.** Bộ gen được giải trình tự và tế bào được
đo kiểu hình không khớp nhau, và đây là câu hỏi cho phòng giữ chủng, không phải cho mô hình.

Bốn ô còn lại đều là amoxicillin cộng clavulanate ở dải trung gian. Nghĩa là trên dữ liệu này,
**luật tra gene gần như không còn chỗ nào để sai.** Điều treo số 5 đóng lại, và nó gộp với điều
treo số 4 thành một câu hỏi duy nhất gửi phòng giữ chủng.

---

## Đợt AK, 08/12/2026: kết quả AH có lặp lại ở cohort thứ hai không

Chốt trước ở `PREREGISTRATION_AK.md`. Sáu dự đoán, **một trượt**: AK6, và nó trượt theo hướng làm
kết luận AH **mạnh hơn**. Script `part_ak.py`, `part_ak2.py`.

### Vì sao làm được, và vì sao chỉ làm được một phần

Đợt AH kết luận trên cohort nội bộ bằng một tiêu chí do chính em dựng lên. Hôm nay mới soi ra
`external_labels_lab_plus_mic_clsi_source.csv` ghi nguồn từng ô: `MIC` là nồng độ đo thật rồi áp
ngưỡng CLSI, `kieu_hinh` là kiểu hình nguyên của BV\_BRC, mà đính chính 29/11 đã nói nhóm ấy có
75,9 phần trăm là dự đoán của một mô hình XGBoost. Nên phép lặp chạy **chỉ trên nhóm `MIC`**:
1.510 ô kháng, sáu thuốc (AUG không có ô `MIC` nào), tám serovar.

Phép lặp này **chỉ lặp được hai trong năm đường đọc** của đợt AH: cohort ngoài không có ma trận
accessory 4.073 cột, không có read thô, và serovar thô hơn cụm dòng 300 rất nhiều.

### Hiện tượng lặp lại

| | cohort nội bộ | cohort ngoài, nhãn MIC |
|---|---|---|
| bộ gen có kháng mà mang 0 họ gene | 16 trên 248 = 6,45 phần trăm | **9 trên 805 = 1,12 phần trăm** |
| ô luật bỏ sót thuộc nhóm ấy | 34 trên 38 = 89,5 phần trăm | **17 trên 33 = 51,5 phần trăm** |
| tỉ lệ bỏ sót của luật, tính cả | 38 trên 921 = 0,0413 | 33 trên 1.510 = **0,0219** |
| tỉ lệ bỏ sót, đặt sang một bên | 4 trên 870 = **0,0046** | 16 trên 1.493 = **0,0107** |

AK2, AK3 đạt. Và AK4 đạt: ô không gene nằm trong serovar có tỉ lệ kháng thuốc ấy trung vị **3,3
phần trăm**, so với **47,5 phần trăm** ở ô có gene, Mann Whitney p = 0,00027. Cùng hướng với AH9,
ở đơn vị thô hơn nhiều, và vẫn rõ.

AK5 cũng đạt, và nó là chỗ **không** lặp lại, đúng như em đoán: chín bộ gen ấy rải từ 2005 tới
2015, năm đông nhất chiếm 22,2 phần trăm, và chúng thuộc năm serovar khác nhau. Không có lô mẫu
nào. Nội bộ thì 18 trên 20 thuộc hai năm liền nhau.

### AK6 trượt, và chỗ trượt là chỗ quan trọng nhất của đợt này

Em đoán cohort ngoài sẽ **cao hơn** 6,5 phần trăm của nội bộ, vì tám serovar sẽ mang những cơ chế
nhiễm sắc thể mà ma trận 30 cột không bắt được. Nó là **1,12 phần trăm**, thấp hơn sáu lần.

Nếu 1,12 phần trăm là mức nền thật của hiện tượng "kiểu hình và bộ gen không khớp", thì trong 248
bộ gen nội bộ có kháng, kỳ vọng là **2,8** bộ gen trống họ gene. Quan sát là **16**. Thừa 13,2 bộ
gen, p nhị thức một phía 3,09 nhân 10 mũ trừ 8, Fisher giữa hai cohort p = 1,49 nhân 10 mũ trừ 5.

Tách theo thời kỳ thì nó dứt khoát:

| cohort nội bộ | bộ gen có kháng | trống họ gene | kỳ vọng ở mức nền ngoài cohort |
|---|---|---|---|
| 2015 tới 2016 | 120 | **15** = 12,5 phần trăm [7,7; 19,6] | 1,3 |
| 2017 tới 2022 | 128 | **1** = 0,78 phần trăm [0,14; 4,29] | 1,4 |

Nửa sau của cohort nội bộ khớp **chính xác** mức nền của 805 bộ gen thuộc tám serovar khác, nhiều
phòng thí nghiệm khác, nhiều thập niên khác: quan sát 1, kỳ vọng 1,4. Nửa trước chạy gấp **mười
sáu lần**.

Vậy bất thường không phải ở cohort nội bộ. Nó ở **lô mẫu 2015 và 2016**, và giờ có một mức nền
ngoài cohort để đo nó. Đây là bằng chứng mạnh nhất trong cả mạch AH, và nó đến từ một dự đoán trượt.

---

## Đợt AL, 08/12/2026: danh mục sửa có khớp quá vào cohort đã dò ra nó không

Chốt trước ở `PREREGISTRATION_AL.md`. Năm dự đoán, **một trượt**: AL3, vì không đủ sức dò chứ không
phải vì bằng chứng ngược. Script `part_al.py`, `part_al2.py`.

### Chỗ hở lớn nhất còn lại, và nó không phải là một lỗ

Sản phẩm của dự án là danh mục sửa, dò trên cohort ngoài rồi chấm trên cohort ngoài. Phép bỏ một
serovar: với mỗi serovar, dò lại trên bảy serovar kia rồi chấm trên serovar bị bỏ.

| | ô sai gộp tám serovar | chỉ ô MIC đo thật |
|---|---|---|
| danh mục gốc | 598 | 348 |
| danh mục dò **không có** serovar bị chấm | **184** | 110 |
| danh mục dò trong mẫu (cái đang dùng) | 164 | 90 |

Phần cải thiện lấy lại được: **95,4 phần trăm** (414 trên 434 ô). AL2 đạt. Và cả tám serovar đều
không tệ hơn danh mục gốc, nên AL5 đạt.

Bốn dòng ấy ổn định: `blaHERA` khỏi AXO, `gyrA` khỏi CIP, `aph` khỏi GEN xuất hiện ở **8 trên 8**
lần bỏ serovar; `ant` vào GEN ở **7 trên 8**. AL1 đạt. Và không lần nào đề nghị một dòng mà phép dò
toàn bộ không đề nghị, nên AL4 đạt. Thủ tục dò này không bịa ra dòng mới khi đổi dữ liệu.

Phần lớn chỗ cải thiện là **báo nhầm**, không phải bỏ sót: 511 ô báo nhầm xuống 97, còn bỏ sót chỉ
từ 87 xuống 67. Đúng như phải thế, vì ba trong bốn dòng là bỏ bớt.

### Dòng `ant` vào GEN yếu ở cỡ mẫu, không yếu ở hướng

Lần duy nhất không đề nghị nó là lần bỏ Saintpaul. 24 bộ gen mang một mình `ant` và có nhãn GEN:
**19 Saintpaul, 17 kháng**; **5 Heidelberg, 4 kháng**. Hai serovar cùng hướng, nhưng bỏ Saintpaul
ra thì Heidelberg còn 5 bộ gen, dưới ngưỡng `N_MIN` bằng 10 của chính thủ tục. Vậy dòng này đúng
hướng ở cả hai serovar có nó, và chỉ thiếu cỡ mẫu khi mất Saintpaul. Bỏ Saintpaul làm số ô bỏ sót
của chính nó nhảy từ 15 lên 37.

### AL3 trượt vì không đủ sức dò, và nó chỉ ra một dòng thứ năm

Phép dò độc lập trên 1.167 bộ gen Typhimurium đề nghị **2** dòng, trùng **1** với bốn dòng kia. Em
đoán trùng ít nhất 2. Lý do nằm ngay trong bảng:

| dòng | số bộ gen nội bộ mang một mình họ ấy | ngưỡng cần |
|---|---|---|
| `aph` khỏi GEN | **92**, tỉ lệ kháng 0,000 | 10 |
| `gyrA` khỏi CIP | 6 | 10 |
| `ant` vào GEN | 3 | 10 |
| `blaHERA` khỏi AXO | 1 | 10 |

Ba trong bốn dòng **không đánh giá được** ở cohort nội bộ: không đủ bộ gen mang riêng họ ấy. Dòng
duy nhất đánh giá được, `aph` khỏi GEN, được xác nhận độc lập với 92 bộ gen và tỉ lệ kháng 0,000.
Nên AL3 trượt vì thiếu sức dò, không phải vì bằng chứng ngược, và em phải nói đúng thế.

### Một dòng thứ năm nên giao, và một thuốc nên cảnh báo

Phép dò nội bộ đề nghị thêm: **bỏ `qnr` khỏi `CIP`**. Giá của nó:

| | giữ `qnr` | bỏ `qnr` |
|---|---|---|
| cohort ngoài, 694 ô, 1 kháng | bỏ sót 0, báo nhầm **4** | bỏ sót 0, báo nhầm **0** |
| cohort nội bộ, 1.167 ô, 6 kháng | bỏ sót 0, báo nhầm **29** | bỏ sót 2, báo nhầm **1** |

Đổi 33 lần báo nhầm lấy 2 ô bỏ sót, ở cả hai cohort. **Khuyến nghị: nên bỏ**, khác hẳn với
`blaCARB` vào AUG mà em khuyên đừng thêm.

Nhưng chỗ đáng nói hơn là bản thân `CIP`. Luật bỏ sót **0** ô kháng ở cả hai cohort, mà báo nhầm 4
và 29. Kháng ciprofloxacin là do **đột biến** `gyrA` và `parC`, không do gene thu nhận, nên một
danh mục gene thu nhận ở đó gần như chỉ sinh báo nhầm. Bảy thuốc chính của dự án đều là thuốc gene
thu nhận; `CIP` và `NAL` thì không, và luật không nên dùng nguyên ở đó.

---

## Đợt AM, đêm thứ năm: sửa một lỗi của đợt AK, rồi lặp lại trên nửa nhãn bị loại oan

Chốt trước ở `PREREGISTRATION_AM.md`. Bảy dự đoán, **hai trượt** (AM1, AM6). Hai đường cài đặt độc
lập (`part_am.py` và `code/gr2_audit/recheck_am.py`, không nhìn bài nhau) và một trọng tài trùng
nhau ở mọi con số chốt trước.

### Lỗi

Đợt AK loại nhóm nhãn `kieu_hinh` với lý do 75,9 phần trăm là dự đoán của XGBoost. Đọc lại mã dựng
bảng (`code/gr2_reads/evidence_followup.py` dòng 16 tới 23, `code/gr2_residual/part_d.py` dòng 152)
thì `kieu_hinh` là ô đã có kiểu hình **do phòng thí nghiệm ghi**, còn `MIC` là ô chỉ có nồng độ đo,
em tự xếp lớp theo CLSI. Không ô nào trong bảng là nhãn máy; 75,9 phần trăm là tỉ lệ của bảng nhãn
cũ. Hai nửa là **hai tập bộ gen rời nhau** (không bộ gen nào có ô ở cả hai), và nửa `kieu_hinh`
không có bộ gen Saintpaul nào.

### Hai nửa và gộp (sáu thuốc, danh mục sửa)

| | `kieu_hinh` | `MIC` | gộp |
|---|---|---|---|
| ô kháng | 580 | 1.510 | 2.090 |
| ô luật bỏ sót | 20 | 33 | 53 |
| trong đó ở bộ gen trống họ gene | 8 (40,0%) | 17 (51,5%) | **25 (47,2%)** |
| tỉ lệ bỏ sót | 0,0345 | 0,0219 | **0,0254** |
| đặt các ô ấy sang một bên | 0,0210 | 0,0107 | **0,0136** |
| bộ gen có kháng | 244 | 805 | 1.049 |
| trong đó trống họ gene | 4 (1,64%) | 9 (1,12%) | 13 (1,24%) |

AUG chỉ có ở nửa `kieu_hinh`, báo riêng: 53 ô kháng, luật bỏ sót 1.

**AM1 trượt** (8 trên 20 = 40,0 phần trăm, cần từ một nửa). 20 ô bỏ sót đến từ 10 bộ gen; riêng bộ
gen Anatum 58712.82 (chỉ mang `dfrA`, kháng năm thuốc) góp 5 ô không tính là trống họ gene. Theo
luật đọc đã chốt: **phép lặp của đợt AK chỉ đúng cho nửa MIC**, và con số của cohort ngoài là cột
gộp, **47,2 phần trăm**, tức gần một nửa chứ không phải "từ một nửa". Hậu nghiệm: hai nửa không
khác nhau có ý nghĩa ở chỉ số nào (Fisher 0,57; 0,51; 0,12), nên chữ "khác nhau" ở đây là chữ của
luật đọc, không phải một phát hiện.

AM2 đạt (giảm 39,2 phần trăm, cần một phần ba). AM3, AM4 đạt (1,64 phần trăm, cao hơn 1,12; Fisher
p = 0,51, tức chỉ là chiều). AM7 đạt: 0 trên 20 ô bỏ sót thuộc bộ gen có bản ghi agar dilution.

**AM6 trượt sát:** p = 0,0127 (hoán vị chính xác 0,0118) trên 8 ô của 4 bộ gen. Bản chốt không định
nghĩa "ô không gene"; cả hai đường cùng dùng định nghĩa của `part_ak.py`. Nếu đếm mọi ô bỏ sót thì
p = 0,00008 và đạt. Em chấm theo cách đọc đã dùng ở đợt AK.

**AM5 đạt sát mép** (13 trên 1.049; 13 là số lớn nhất còn giữ 1 trên 128 trong khoảng Wilson). Nhưng
kiểm toán đêm nay cho thấy mẫu số "mỗi bộ gen có kháng" không chuyển được giữa hai cohort (đính chính
số 2 ở đầu tệp). AM5 được chấm đúng như đã chốt, và em không đọc nó thành "lô 2015 và 2016 gấp mười
lần mức nền".

### Bảng đợt AL với tên cột đúng (mười thuốc, ô sai cộng tám serovar)

| | danh mục gốc | dò không có serovar bị chấm | dò trong mẫu |
|---|---|---|---|
| mọi nhãn lab | 598 | 184 | 164 |
| chỉ ô `kieu_hinh` | 250 | 74 | 74 |
| chỉ ô suy từ MIC | 348 | 110 | 90 |

Cột mà đợt AL gọi "chỉ ô MIC đo thật" là "chỉ ô suy từ MIC"; cột kia là "mọi nhãn lab".

---

## Đợt AN, đêm thứ năm: nalidixic acid

Chốt trước ở `PREREGISTRATION_AN.md`. Mười dự đoán, **hai trượt** (AN4, AN10). Hai đường và trọng
tài trùng mọi con số.

### Phép thử chính không có thông tin, đúng như đã khai trước

Cổng G0 không kích: NAL được đo cả tám năm (năm 2020 có 0 trên 144 bộ gen kháng NAL, và cũng không
bộ nào mang `gyrA` hay `parC`). Trong 16 bộ gen trống họ gene có kháng (Z16), số bộ kháng NAL là
**k = 0**. Tỉ lệ kháng NAL của nhóm cho: 10 trên 102 ở 2015 và 2016, 16 trên 228 cả cohort; mức nền
4 trên 900. Tỉ số hợp lý 0,206 và 0,335. Theo luật đọc: **không tách được** mất plasmid với quần
thể khác, và k bằng 0 không được trích làm bằng chứng cho bên nào.

### Tiền đề của đợt không đứng ở cohort nội bộ

Em chốt rằng kháng NAL là đột biến nhiễm sắc thể. Trong 28 bộ gen nội bộ kháng NAL chỉ **8** mang
`gyrA` hoặc `parC`; **13** chỉ mang `qnr` hoặc `oqx` (12 trong 13 là `qnrB19`), 7 không mang gì.
`qnr` có thể nằm trên plasmid, nên nếu nó rơi cùng các gene khác thì tỉ số hợp lý của k bằng 0 có
thể lên tới 0,85. Lần này k bằng 0 nên không câu sai nào được viết; nhưng nếu k ra 2 thì luật đọc
đã viết "mất plasmid không thể là lời giải thích duy nhất" trên một tiền đề dữ liệu không đỡ. Ở
cohort ngoài thì tiền đề đúng: 46 trên 49 ô bắt đúng mang `gyrA` hoặc `parC`.

### AN4 trượt, và chỗ trượt lặp lại dấu thời kỳ ở một tập rời

| số mẫu | năm | vùng | kiểu hình | họ gene |
|---|---|---|---|---|
| 2015AM-0140 | 2015 | 5 | Nal | không |
| 2015AM-0759 | 2015 | 2 | Nal | không |
| 2015AM-2222 | 2015 | 4 | SSuNal | `aadA`, `sul` |
| 2015AM-2386 | 2015 | 9 | ACSSuTAuCxTioFoxNal | 5 họ |
| 2015AM-2741 | 2015 | 2 | Nal | không |
| 2016AM-0757 | 2016 | 3 | Nal | không |
| 2019AM-3235 | 2019 | 5 | Nal | `dfrA`, `sul` |

Em đoán 2 tới 4 trên 7 bộ gen kháng NAL trống gene thuộc 2015 và 2016; ra **6 trên 7** (kỳ vọng
2,72). Không bộ nào thuộc S20, không bộ nào liền số mẫu với S20. Hậu nghiệm: kiểu hình chỉ một chữ
`Nal` ở 2017 tới 2022 giải thích được bằng gene ở 6 trên 7 bộ gen, ở 2015 và 2016 thì **0 trên 4**
(Fisher 0,015). Tức hiện tượng "kiểu hình kháng mà bộ gen không có gì" của lô 2015 và 2016 chạm cả
NAL, ở những bộ gen mà mọi phép trước đều không đếm.

AN10 trượt: ngoài cohort chỉ 1 trên 5 ô NAL bỏ sót thuộc bộ gen trống họ gene.

### NAL chấm bằng ba luật (mô tả)

| | bắt đúng | bỏ sót | báo nhầm | F1 |
|---|---|---|---|---|
| nội bộ, như danh mục | 21 | 7 | 20 | 0,61 |
| nội bộ, chỉ `gyrA` và `parC` | 8 | 20 | 0 | 0,44 |
| ngoài, như danh mục | 49 | 5 | 6 | 0,90 |
| ngoài, chỉ `gyrA` và `parC` | 46 | 8 | 0 | 0,92 |

19 trên 20 ô báo nhầm nội bộ là bộ gen mang `qnr` mà không mang `gyrA` hay `parC`. Câu ở slide 7
deck 63 phải viết lại: danh mục của CIP và NAL không chỉ có gene thu nhận, và NAL không được gộp với
CIP.

---

## Đợt AO, đêm thứ năm: nhóm bất thường đi theo lô gửi, lô đo, hay lô giải trình tự

Chốt trước ở `PREREGISTRATION_AO.md`. Sáu dự đoán, **một trượt** (AO5). Hai đường trùng mọi con số
đếm; các p hoán vị lệch nhau chỉ vì thứ tự hàng dưới cùng một hạt.

- **AO1 đạt, mạnh hơn em đoán:** 763 trên 769 cặp liền số mẫu cùng vùng (99,2 phần trăm), so với
  13,6 phần trăm của cặp ngẫu nhiên cùng tiền tố, gấp 7,3 lần. Số mẫu chạy thành khối cùng vùng dài
  10 tới 20 số: **liền số mẫu là cùng lô gửi**.
- **AO2, AO4 đạt:** bốn chuỗi, mỗi chuỗi trọn một vùng, và bốn vùng khác nhau (6, 2, 5, 4).
- **AO3 đạt:** Z16 không dồn vùng (p = 0,32). 16 bộ gen chia mười vùng là số rất nhỏ, nên đây là
  "không thấy dồn", không phải "không dồn".
- **AO5 trượt:** thứ tự số mẫu và thứ tự BioSample không trùng nhau (Spearman 0,71 năm 2015, 0,20
  năm 2016).
- **AO6 đạt:** 9 trên 20 bộ gen S20 liền số mẫu với một bộ S20 khác, 0 trên 20 liền số BioSample.

Luật đọc nói: chuỗi là lô gửi của nhiều phòng khác nhau, nên hiện tượng xảy ra **sau khi mẫu tới nơi
nhận**; và dấu vết đi theo thứ tự số mẫu chứ không theo thứ tự đăng ký giải trình tự. Hai lưu ý của
trọng tài em phải ghi cùng: cửa sổ "lệch không quá 2" ở thứ tự BioSample gần như không có sức (kỳ
vọng 0,34 so với 1,23), nên chiều chỉ rõ ở thang mịn nhất; và nếu chủng lưu được hồi sinh để giải
trình tự **theo thứ tự số mẫu**, thì một sự cố ở bước ấy cũng chạy dọc số mẫu. Nên câu hỏi gửi đi
phải gồm cả hai: kết quả kháng sinh đồ được nhập theo lô thế nào, và chủng 2015, 2016 được lấy ra
khỏi tủ đông để giải trình tự theo thứ tự nào.

Hậu nghiệm, chưa kiểm: 2015AM-0168 (kiểu hình ST, mang `tet(A)`) đứng ngay trước chuỗi 2015AM-0169
tới 0171 (kháng AMP và TET, trống gene); 2016AM-2415 (kháng AMP, mang `blaTEM-1B`, giải trình tự
ngay) đứng ngay trước 2016AM-2416 và 2417 (kháng AMP, trống gene). Cột `WGS ID` khác `Specimen ID`
ở 3 trên 217 bộ gen năm 2015, 37 trên 237 năm 2016 và cả 713 bộ gen từ 2017, tức nó ghi thẳng ai
giải trình tự.

Danh sách gửi phòng giữ chủng, kèm vùng, số BioSample, độ trễ và chuỗi: `hoi_lab_bo_gen.csv` (nhóm A
là 16 bộ gen trống họ gene giữ 33 ô; nhóm B là năm bộ gen chỉ thiếu một gene, ghi riêng).

---

## Đợt AR, đêm thứ sáu: kiểu hình bất thường là kiểu gene của mẫu đứng cạnh

Chốt trước ở `PREREGISTRATION_AR.md`. Sáu dự đoán, **sáu đạt**, nhưng ba trong số ấy (AR1, AR4, AR6)
**không được đếm là phép thử mới**: hai giai thoại em đã khai trong bản chốt (2016AM-2416 và 2417 trùng
2016AM-2415) một mình đã cho p bằng 0,025 dưới phân bố rỗng chính, mà em không tính trước. Script
`part_ar.py`; đường tính thứ hai nằm trong `verify.py` (ghép bảng khác, bộ rút ngẫu nhiên khác).

### Bốn trên mười sáu bộ gen có một mẫu đứng cạnh trùng đúng kiểu gene

Với mỗi bộ gen Z16 (kháng mà không mang họ gene nào), em tìm trong các mẫu cùng tiền tố, số hiệu lệch
không quá 2, một mẫu có **kiểu gene** trên bảy thuốc trùng đúng **kiểu hình** bảy thuốc của nó.

| bộ gen Z16 | kiểu hình bảy thuốc | mẫu đứng cạnh | lệch số | cụm, Z16 và mẫu cạnh | khoảng cách accessory | MIC lệch |
|---|---|---|---|---|---|---|
| 2015AM-3013 | AMP CHL FIS TET | 2015AM-3012, 5 họ gene | 1 | 98 và 75 | 833 gene | **0 bậc ở cả bảy thuốc** |
| 2019AM-3554 | cả bảy thuốc | 2019AM-3555, 5 họ gene | 1 | 90 và 105 | 729 gene | 1 bậc |
| 2016AM-2416 | AMP | 2016AM-2415, `blaTEM-1B` | 1 | 90 và 90 | 316 gene | 1 bậc |
| 2016AM-2417 | AMP | 2016AM-2415 | 2 | 90 và 90 | 328 gene | 3 bậc |

| cửa sổ | T quan sát | trung bình rỗng, cùng tiền tố | p | trung bình rỗng, cùng tiền tố và vùng | p |
|---|---|---|---|---|---|
| lệch không quá 1 | 3 | 0,19 | 0,0008 | 0,32 | 0,0024 |
| lệch không quá 2 (chính) | **4** | **0,26** | **0,0002** | 0,46 | 0,0004 |
| lệch không quá 5 | 5 | 0,41 | 0,0001 | 0,79 | 0,0005 |

Chín thuốc (thêm STR và GEN): T vẫn 4, p = 0,0002. Trùng phủ (kiểu gene của mẫu cạnh chứa kiểu hình
của g) thì không nổi (5 so với 2,2, p = 0,052): cái nổi là **trùng đúng**. Chỉ dùng thông tin mới (bỏ
2416 và 2417): 2 trên 14 bộ gen trùng, trung bình rỗng 0,25, **p = 0,021**. Đường tính thứ hai (rút có
hoàn lại, hạt khác, 2.000 lần): trung bình rỗng 0,263, p = 0,0005.

- **AR2 đạt:** hai trên bốn bộ gen trùng có mẫu cạnh **khác dòng** (98 với 75, 90 với 105). Và không
  cặp nào là cùng chủng: khoảng cách 316 tới 833 gene, trong khi cùng chủng là không quá 10.
- **AR3 đạt:** 2015AM-3013 mang đúng vector MIC của 2015AM-3012 ở cả bảy thuốc. Một mình sự kiện ấy
  chỉ có p = 0,07 theo phân bố rỗng (hậu nghiệm); trùng kiểu gene **và** MIC trong vòng một bậc mỗi
  thuốc thì 3 bộ gen, trung bình rỗng 0,19, p = 0,0007 (hậu nghiệm).
- **AR5 đạt:** không có dấu đảo chiều. Năm mẫu cạnh có mang gene của Z16 không mẫu nào có ô báo nhầm
  (so với 2 trên 106 ở phần còn lại của 2015 và 2016), tức không có dấu kết quả bị dời một hàng.

### Đọc theo luật đã chốt

AR1, AR2, AR6 cùng đạt, nên luật đọc nói: với bốn bộ gen này, kiểu hình bất thường trùng kiểu gene
của một mẫu khác chủng đứng cạnh, kể cả khi đã trừ chung kiểu kháng của vùng, tức **lẫn trong chuỗi
xử lý mẫu theo lô**. Phép này **không** tách được bước đo kháng sinh đồ với bước giải trình tự. Một
chi tiết có ích: 2019AM-3554 được giải trình tự ngay (mã `PNUSAS`, độ trễ 0), nên với nó lời giải
thích "hồi sinh chủng để giải trình tự hồi cứu" không áp dụng.

Mất plasmid (cơ chế c) không giải thích được bốn ca này: một bộ gen thuộc cụm 98 không thể vì mất
plasmid mà mang đúng hồ sơ ACSSuT và đúng bảy MIC của một mẫu thuộc cụm 75 đứng cạnh nó.

Giới hạn em phải nói ra: 12 trên 16 bộ gen **không** có mẫu đứng cạnh trùng trong vòng 2 số (trong vòng
5 số thì thêm 2015AM-3587, trùng ba mẫu 3582 tới 3584 thuộc cụm 75, hậu nghiệm). Với ba phần tư nhóm
bất thường, nếu có mẫu cho thì nó không phải mẫu kề số trong cohort. Bốn bộ gen chỉ kháng NAL của
2015 và 2016 (đợt AN) không có mẫu cạnh nào mang gene quinolone.

Mô tả, không chấm: năm 2016, 0 trên 37 bộ gen giải trình tự ngay và 4 trên 200 bộ gen hồi cứu thuộc Z16.

Các cặp đã ghi vào `hoi_lab_bo_gen.csv` (cột `mau_cho_trong_2_so`, và cột hậu nghiệm trong vòng 5 số).

---

## Đợt AS, đêm thứ sáu: ciprofloxacin ba lớp

> **ĐÍNH CHÍNH THỨ HAI, viết đêm thứ sáu mươi sáu (13/12/2026 giờ thật), đợt GZ.** Bảng `n_qd` bên dưới
> in **`n_qd` từ 2 trở lên là 0 bộ gen** trên cả 1.514 bộ. Con số ấy **sai**, và sai vì bộ trích QRDR chứ
> không vì dữ liệu. `qrdr_extract.py` đọc residue bằng cách tìm chuỗi 8 residue ngay trước vị trí cần
> đọc; cửa sổ neo của `gyrA` 87 là residue 79 tới 86, **chứa vị trí 83**, và cửa sổ neo của `parC` 84 là
> residue 76 tới 83, **chứa vị trí 80**. Nên một đột biến ở vị trí trước **phá huỷ neo** của vị trí sau.
> Đo trên bảng cũ: **119 trên 119** bộ gen đột biến `gyrA` 83 mất `gyrA_87` và **73 trên 73** bộ gen đột
> biến `parC` 80 mất `parC_84`, không một ngoại lệ. Gọi lại SNP trên **cả chiều dài** protein so với
> chủng gốc LT2 cho **80 bộ gen mang hai đột biến `gyrA`** (S83F+D87N 36, S83F+D87Y 22, S83F+D87G 22),
> cộng các tổ hợp với `parC` S80I. Mục này đã ghi hậu nghiệm rằng 70 trên 87 bộ Kentucky mang S83F cùng
> S80I, nhưng không nối được điều đó với bảng `n_qd` của chính nó; đó là chỗ lẽ ra phải thấy lỗi. Mọi
> phân tích của dự án dùng `any_QRDR_mut` hay `n_qd` đều **đếm thiếu ở đúng nhóm kháng mạnh nhất**. Theo
> lệ, em không sửa số ở dưới. Số đúng và cách gọi lại ở `results/esm_qrdr_20270123/SUMMARY_VI.md`;
> đường tính lại độc lập trong `verify.py` (21 phép kiểm mới).

> **Đính chính của chính đêm nay, viết sau khi chạy đợt AU.** Ba bảng QRDR (`external_qrdr_residues.csv`,
> `external_qrdr.csv`, `external_qrdr_extended.csv`) được ghi ra sau khi khóa bộ gen bị đọc thành số thực:
> 263 khóa mất số 0 ở cuối và không ghép được với bảng nhãn, và 13 cặp khóa của bảng nhãn đụng nhau. Mục
> dưới (từ `part_as.py`) chạy với phép ghép lỗi ấy. Ghép lại theo giá trị số thực và bỏ hẳn các cặp đụng
> nhau (`part_as2.py`): tập chấm chính là **1.514** bộ gen (không phải 1.518); luật đếm khớp lớp MIC ở
> **1.509** (99,67 phần trăm); bảng `n_qd` bằng 0 là 1.495 S, **3** I; `n_qd` bằng 1 không đổi (1 S, 14 I, 1
> R); độ nhạy cho "không nhạy" là **15 trên 18 = 0,833**, có thêm bộ gen 28901.8380. Kết quả chấm của cả
> sáu dự đoán không đổi. Theo lệ, em không sửa số ở dưới.

Chốt trước ở `PREREGISTRATION_AS.md`. Sáu dự đoán, **hai trượt** (AS2, AS3). Bốn trong sáu (AS1, AS2,
AS4, AS5) phần lớn **suy được trước** từ bảng theo họ gene của đêm thứ năm mà em đã khai, nên chỉ AS3
và AS6 là phép thử mới. Script `part_as.py`; đường thứ hai trong `verify.py` dùng cột đột biến nhị phân
của `external_qrdr.csv` thay cho residue.

### Luật đếm yếu tố khớp lớp MIC ở 99,7 phần trăm

Tập chấm chính: 1.518 bộ gen có lớp MIC CIP và đủ bốn vị trí QRDR (1.482 trong cohort, 36 bị rơi).
`n_qd` = số đột biến QRDR cộng số họ gene quinolone trên plasmid.

| `n_qd` | S | I | R |
|---|---|---|---|
| 0 | 1.500 | 2 | 0 |
| 1 | 1 | 14 | 1 |
| từ 2 | 0 | 0 | 0 |

AS1 đạt (1.514 trên 1.518). AS4 đạt (1 trên 16 bộ gen một yếu tố là kháng). AS5 đạt (8 trên 9 bộ gen
một đột biến QRDR là không nhạy). AS6 đạt: một đột biến QRDR thì kháng NAL 9 trên 9, chỉ gene plasmid
thì 2 trên 7.

**AS2 trượt sát:** độ nhạy cho "không nhạy" là 15 trên 17 = 0,882 (cần 0,90). Theo luật đọc, em liệt
hai bộ gen ấy: Newport 28901.8326 (MIC 0,12) và Saintpaul 590.14817 (MIC 0,25), cả hai residue QRDR
kiểu dại, không gene plasmid, và **cả hai kháng NAL**, tức một cơ chế nằm ngoài bốn vị trí QRDR và ba
họ PMQR (`gyrB` hay bơm đẩy là hai ứng viên, chưa kiểm). Hai ô lệch còn lại nằm sát ngưỡng: một bộ gen
`gyrA` D87G ở MIC đúng 0,06, một bộ gen chỉ mang gene plasmid ở MIC đúng 1.

### AS3 trượt, và thực ra không chấm được: nhóm kháng bị đường ống dữ liệu đánh rơi

Tập chấm chính chỉ có **một** bộ gen kháng. 87 bộ gen kháng CIP theo chữ lab ghi (Kentucky ST198 76
bộ, Infantis ST32 8 bộ) không có MIC CIP nào (kết quả lab của chúng là đường kính vòng vô khuẩn, đo bằng
disk diffusion), 86 bộ không có chú giải thống nhất, và bảng QRDR **thiếu
vị trí `gyrA` 87 ở cả 87 bộ**, nên theo định nghĩa đã chốt chúng không chấm được. Hậu nghiệm, trên phần
residue còn có: 70 trên 87 bộ mang `gyrA` S83F cùng `parC` S80I, tức hai đột biến, đủ để luật đếm gọi
kháng; 6 bộ có một đột biến đã biết; 11 bộ không có dữ liệu. Bảng gene cũ `external_determ.csv` không
thấy họ quinolone nào ở 80 trên 87 bộ.

Một chi tiết của nhãn chữ: trong 370 bộ gen không có MIC mà có chữ lab ghi, 62 bộ mang đúng một yếu tố
mà được ghi **nhạy**. Đó là cùng hiện tượng với "`gyrA` một mình 0 trên 93 kháng" của đợt J: chữ lab
ghi theo ngưỡng cũ không tách trung gian.

### Đọc theo luật đã chốt

AS2 trượt, nên luật đọc nói có cơ chế CIP nằm ngoài bảng (hai bộ gen trên). Khuyến nghị số 4 đổi
thành: **dùng luật đếm** (không yếu tố là nhạy, một yếu tố là trung gian) cho mục tiêu "không nhạy" trên
nhãn MIC; **không** dùng danh mục nhị phân cho CIP; **không** dùng chữ lab ghi cho CIP. Mục tiêu "kháng"
chưa đánh giá được cho tới khi các bộ gen Kentucky và Infantis được chú giải lại (đủ `gyrA` 87, `parC`
84, gene plasmid) và có MIC.

Y văn (đã tự kiểm chứng, `gr2_audit_20261208/Y_VAN_VI.md`): McDermott và cộng sự 2016, trên 640 chủng
NARMS, ghi 17 trên 18 chủng có MIC CIP trung gian mang đúng một đột biến QRDR hoặc một gene `qnr`, và
mọi chủng có đột biến `gyrA` đều kháng NAL.

---

## Đợt AT, đêm thứ sáu: dò hai lượt, và `blaFOX`

Chốt trước ở `PREREGISTRATION_AT.md`. Bốn dự đoán, **một trượt** (AT2). AT4 gần như suy được trước
(em đã khai một ô AUG nội bộ mang `blaFOX`), nên không đếm là phép thử mới. Script `part_at.py`.

- **Dò hai lượt cứu được dòng `ant` vào GEN ở lần bỏ Saintpaul (AT1 đạt).** Sau lượt một (bỏ `aph`
  khỏi GEN), tập đơn của `ant` lên **39** khóa bộ gen, 36 kháng (AT2 trượt, cần 40): Heidelberg 11
  (8 chủng sau khi gộp bản trùng, 7 kháng), Infantis 4 (2 chủng, cả hai kháng), Saintpaul 24 (22 kháng).
  Trên nhãn suy từ MIC: 33 bộ gen, 31 kháng. Ở lần bỏ Saintpaul còn 15 bộ gen, 14 kháng, đủ ngưỡng.
- Bỏ từng serovar với dò hai lượt: ô sai gộp **164**, bằng đúng danh mục trong mẫu (dò một lượt là
  184), tức lấy lại 100 phần trăm. AT3 đạt: không lần nào đề nghị dòng lạ.
- **Thêm `blaFOX` vào AMP và AUG** bớt 3 ô bỏ sót (ngoài AMP 11 xuống 10, ngoài AUG 1 xuống 0, nội bộ
  AUG 5 xuống 4) và không thêm ô báo nhầm nào. Chỉ hai bộ gen mang `blaFOX`, cả hai kháng AMP, AUG,
  AXO, FOX. Đây là sửa cho nhất quán cơ chế, bằng chứng mỏng.

Hệ quả cho bản bàn giao: dòng `ant` không còn là "một serovar"; nó có Heidelberg và Infantis đỡ khi dò
hai lượt. Lời cảnh báo còn lại là nội bộ 0 trên 3, và một chuyện ngưỡng: trang NARMS hiện ghi ngưỡng
kháng gentamicin từ 8 mg/L, còn dự án xếp lớp MIC ngoài cohort theo 16. `ant(2'')-Ia` cho MIC quanh 8
tới 16 (20 trên 21 ô kháng ngoài cohort ở đúng 16), nên chọn ngưỡng nào cũng đổi nhãn của chính nhóm này.

---

## Đợt AU, đêm thứ sáu: hai bộ gen không nhạy ciprofloxacin mà QRDR kiểu dại

Chốt trước ở `PREREGISTRATION_AU.md`. Hai dự đoán, **một trượt** (AU1). Script `part_au.py`, dùng phép
ghép khóa đã sửa.

- **AU1 trượt:** hai bộ gen của đợt AS (Newport 28901.8326, Saintpaul 590.14817) không có khác biệt nào
  trong cửa sổ QRDR của `gyrB` hay `parE`, và cũng không có biến thể nào ở `gyrB`, `parE`, `marR`, `acrR`.
- **AU2 đạt:** trong nhóm bốn vị trí QRDR kiểu dại, không gene plasmid, 5 bộ gen kháng NAL theo MIC
  (Infantis 2, Newport, Saintpaul, Montevideo) đều **không** có đột biến QRDR mở rộng. Cả 4 bộ gen trong
  cohort có khác biệt trong cửa sổ QRDR của `gyrB` hay `parE` đều nhạy CIP và nhạy NAL.

Nên năm ca kháng NAL mà bốn vị trí QRDR kiểu dại vẫn chưa có lời giải thích trên dữ liệu đang có. Các
ứng viên còn lại (`ramR`, `soxR`, bơm đẩy khác, gene chưa chú giải, hay lỗi kiểu hình) đều không có cột
trong các bảng của dự án. Một lưu ý dữ liệu cho mọi phân tích cũ dùng ba bảng QRDR: nếu ghép theo khóa
chuỗi thì 263 bộ gen đã bị mất lặng lẽ.

## Đợt AV, đêm thứ bảy: danh mục dựng máy móc từ trường Subclass của NCBI

Chốt trước ở `PREREGISTRATION_AV.md`. Bốn dự đoán, không trượt cái nào, nhưng AV1 đã khai từ trước là
không phải phép thử mới. Script `part_av.py`; đường kiểm thứ hai ở khối "dem thu bay" của `verify.py`.

Bảng allele: hai cohort mang 114 allele. 79 lấy `Class` và `Subclass` thẳng từ ba tệp AMRFinderPlus có
trên máy, 11 đột biến điểm gán theo luật đã chốt, 15 gene gán theo gốc họ, 9 không gán được (`catB3`,
`catB11`, `oqxA`, `oqxB`, `aac(6')-Ib-cr5`, `lnu(F)` và ba biến thể `ramR`). Chỉ một allele bị ba tệp ghi
khác nhau: `aac(6')-Ib`, hai lần GENTAMICIN và một lần AMIKACIN/KANAMYCIN/TOBRAMYCIN; theo luật em lấy
giá trị xuất hiện nhiều hơn.

### Danh mục máy làm bằng danh mục sửa tay, trên cả hai cohort

Ô sai là bỏ sót cộng báo nhầm, gộp chín thuốc (mười thuốc trừ CIP):

| cohort | danh mục gốc | sửa | sửa cộng `blaFOX` | máy |
|---|---|---|---|---|
| ngoài (2.463 ô kháng) | 501 | 160 | 158 | **157** |
| nội bộ (962 ô kháng) | 173 | 83 | 82 | **82** |

- **AV2 đạt:** cohort ngoài, máy 157 so với 158, tức 0,994 lần. **AV3 đạt:** nội bộ 82 so với 82.
- **AV4 đạt:** máy ít hơn danh mục gốc 68,7 phần trăm ở cohort ngoài, và 82 so với 173 ở nội bộ.
- **AV1 đạt, nhưng không phải phép thử mới:** đúng như em khai trước, luật máy không tính `blaHER-3` cho
  AXO, không tính `aph(3'')-Ib` hay `aph(6)-Id` cho GEN, có tính `ant(2'')-Ia` cho GEN, có tính
  `blaFOX-5` cho AMP và AUG, và không tính `blaCARB-2` cho AUG.

Nghĩa là năm dòng sửa tay mà sáu đêm trước dò ra từ nhãn đều đã nằm sẵn trong trường `Subclass` do NCBI
tuyển chọn. Chúng không phải phát hiện từ dữ liệu; chúng là chỗ `FAM_DRUG` viết tay đi chệch khỏi một
bảng có sẵn. Mối lo "danh mục được dò rồi chấm trên cùng một cohort" vì thế không còn cần thiết nữa:
danh mục máy không nhìn một nhãn nào.

### Chỗ hai danh mục xử lý khác nhau

Toàn cohort chỉ có 104 ô đổi kết quả, và 94 trong số đó là CIP. Trên chín thuốc còn lại, 10 ô đổi:

| allele | bộ gen mang | khác ở đâu |
|---|---|---|
| `grdA` | 13 | máy tính cho GEN (NCBI ghi GENTAMICIN/PLAZOMICIN), `canon` không có họ này |
| `blaPSE` | 3 | máy tính cho AMP, danh mục họ không |
| `oqxA`, `oqxB` | 2 | danh mục sửa tính cho NAL, máy không gán được (hai allele này không có trong ba tệp) |
| `catB3`, `catB11` | 3 | danh mục sửa tính cho CHL, máy không gán được |
| `gyrB_E466D`, `gyrB_S464F` | 2 | máy tính cho NAL, `canon` không gộp `gyrB` vào NAL |
| `blaOXA-1` | 1 | máy tính cho AXO qua gốc họ `blaOXA` (gán sai: OXA-1 không phải cephalosporinase) |

Trong 10 ô ấy, máy đúng hơn ở 3 và sai hơn ở 7. Nên hai danh mục gần như không phân biệt được bằng số;
chúng chỉ khác nhau ở chỗ một bên viết tay và một bên đọc từ bảng.

### CIP là ngoại lệ, và nó không phải lỗi của danh mục máy

| cohort | gốc | sửa | máy |
|---|---|---|---|
| ngoài | 97 | 4 | 98 |
| nội bộ | 35 | 29 | 34 |

Danh mục máy tính mọi đột biến QRDR cho CIP, hệt như danh mục gốc, nên nó cũng gánh nguyên lỗi mà đợt AS
đã chỉ ra: nhãn CIP của cả hai cohort gộp trung gian vào nhạy, nên mọi bộ gen mang một đột biến `gyrA` bị
chấm là báo nhầm trong khi MIC của chúng thật sự cao hơn kiểu dại. 94 trong 98 ô sai của cohort ngoài là
bộ gen mang `gyrA_D87Y` và họ hàng. Lời đáp cho CIP vẫn là luật đếm của đợt AS, không phải một danh mục
nhị phân nào.

### Nhánh phụ không công bằng, nên không đọc

Chốt trước có một nhánh "bỏ các lời gọi có hậu tố". Khi chạy thì mọi đột biến điểm đều mang hậu tố
`POINT`, nên nhánh ấy bỏ luôn toàn bộ `gyrA` và `parC`: ô sai NAL ở cohort ngoài nhảy từ 11 lên 57. Đây
là lỗi thiết kế của nhánh phụ, không phải kết quả, nên em không đọc nó.

### Đọc theo luật đã chốt

Luật chốt trước: AV2 và AV3 đạt thì khuyến nghị đổi thành "lấy danh mục từ `Subclass` của NCBI ở mức
allele". Cả hai đạt, nên bản bàn giao đổi theo. Hai điều phải nói kèm: bảng luật từ Subclass sang thuốc
vẫn do em viết (nó "máy" ở chỗ không nhìn nhãn, không phải ở chỗ không có lựa chọn của người), và 9
allele không gán được thì luật máy bỏ sót hẳn, trong đó `oqx` và `catB` là mất mát thật.

## Đợt AW, đêm thứ bảy: luật tra gene trên chín thuốc chưa đêm nào chấm

Chốt trước ở `PREREGISTRATION_AW.md`. Bảy dự đoán, không trượt cái nào; AW6 đã khai trước là không phải
phép thử mới. Script `part_aw.py`. Đây là phép thử ngoài mẫu mạnh nhất dự án có: luật viết từ `Subclass`
trước khi đọc bất kỳ nhãn nào của chín thuốc này, và chín thuốc ấy chưa hề tham gia vào việc dò danh mục.

| thuốc | ô có nhãn | chữ | MIC | kháng | bỏ sót | báo nhầm | tỉ lệ bỏ sót | tỉ lệ báo nhầm | F1 |
|---|---|---|---|---|---|---|---|---|---|
| ceftiofur | 1.803 | 395 | 1.408 | 168 | 2 | 4 | 0,0119 | 0,0024 | 0,982 |
| cefotaxime | 299 | 299 | 0 | 19 | 0 | 1 | 0,0000 | 0,0036 | 0,974 |
| meropenem | 267 | 267 | 0 | 0 | 0 | 0 | không chấm | 0,0000 | không chấm |
| trimethoprim với sulfamethoxazole | 1.809 | 400 | 1.409 | 36 | 1 | 10 | 0,0278 | 0,0056 | 0,864 |
| trimethoprim | 299 | 299 | 0 | 10 | 0 | 5 | 0,0000 | 0,0173 | 0,800 |
| azithromycin | 1.342 | 646 | 696 | 3 | 0 | 7 | không chấm | 0,0052 | 0,462 |
| kanamycin | 584 | 323 | 261 | 27 | 2 | 3 | 0,0741 | 0,0054 | 0,909 |
| spectinomycin | 264 | 264 | 0 | 16 | 16 | 0 | 1,0000 | 0,0000 | 0,000 |
| streptomycin (không mới) | 1.438 | 706 | 732 | 608 | 33 | 56 | 0,0543 | 0,0675 | 0,928 |

- **AW1 đạt:** gộp tám thuốc (trừ streptomycin), 279 ô kháng và 6.388 ô nhạy, bỏ sót 21 ô (0,0753) và báo
  nhầm 30 ô (0,0047). Cả hai nằm trong ngưỡng đã chốt (0,08 và 0,03).
- **AW2 đạt:** ceftiofur bỏ sót 0,0119 và báo nhầm 0,0024. **AW3 đạt:** trimethoprim với sulfamethoxazole
  0,0278 và 0,0056. **AW4 đạt:** kanamycin 0,0741 và 0,0054.
- **AW5 đạt:** azithromycin chỉ có 3 ô kháng, dưới cổng 10 ô nên độ nhạy không chấm (cả ba đều được luật
  bắt). Cohort này gần như không có kháng azithromycin.
- **AW6 đạt, không phải phép thử mới:** streptomycin báo nhầm 0,0675, do `aadA1` một mình (41 ô).
- **AW7 đạt:** nội bộ chỉ có đúng một năm ghi chữ `Tio` (2015, 217 bộ gen, 9 mang chữ). Luật bắt đủ 9,
  không báo nhầm bộ nào. Cả 9 đều mang `blaCMY-2`.

### AW1 đạt nhưng con số bị một thuốc chi phối

16 trong 21 ô bỏ sót là spectinomycin, và đó là bỏ sót hệ thống: không allele nào trong 114 allele có chữ
SPECTINOMYCIN trong `Subclass`. NCBI xếp `aadA` là STREPTOMYCIN, nên luật "Subclass có SPECTINOMYCIN"
chẳng bắt được gì. 15 trong 16 ô ấy là Infantis, và đều mang `aadA1`. Nói cho đúng thì luật tra gene
**không có** luật cho spectinomycin, chứ không phải có mà kém.

Bỏ cả spectinomycin ra (hậu nghiệm, không chấm): bảy thuốc còn 263 ô kháng, bỏ sót 5 ô (0,0190) và báo
nhầm 30 ô (0,0049).

Một chỗ phải nói ngược lại: nếu bỏ 131 bản trùng BioSample trước khi chấm (hậu nghiệm), gộp tám thuốc
thành bỏ sót 20 trên 249, tức **0,0803**, vừa quá ngưỡng 0,08 mà em đã chốt. AW1 đạt trên cohort như nó
được giao, và trượt sát nút nếu đếm theo chủng. Em để cả hai con số ở đây.

### Báo nhầm nhóm theo allele, và nó chỉ vào bảng của NCBI chứ không vào luật

- `dfrA51` gây 6 trong 10 báo nhầm của trimethoprim với sulfamethoxazole; allele này được gán qua gốc họ
  `dfrA`, không có trong ba tệp.
- `dfrA14` gây cả 5 báo nhầm của trimethoprim, tất cả ở Infantis. Nếu luật đòi "có `dfr` **và** có `sul`"
  thì báo nhầm của SXT xuống 2 ô nhưng bỏ sót lên 2 ô (hậu nghiệm).
- `estX-3` gây 3 trong 7 báo nhầm azithromycin; nó được gán qua gốc họ `estX` với `Subclass` là TYLOSIN,
  tức luật "Class có MACROLIDE" bắt nó dù tylosin không phải azithromycin. Đây là một chỗ nên siết luật.
- `aph(3')-Ia` gây cả 3 báo nhầm kanamycin, đều ở Infantis.
- Hai ô bỏ sót kanamycin: một Montevideo mang `aac(6')-Ib4`. Nếu `aac(6')-Ib` lấy giá trị thiểu số
  AMIKACIN/KANAMYCIN/TOBRAMYCIN thay vì GENTAMICIN thì bỏ sót xuống 1 ô, báo nhầm không đổi (hậu nghiệm).
- Hai ô bỏ sót ceftiofur: một Infantis mang `blaCTX-M-65` nhưng cả `gyrA_D87Y` lẫn bảy allele khác, một
  Enteritidis **không mang allele AMR nào** ngoài `mdsA` và `mdsB`, hệt nhóm bất thường của đợt AM và AR.

### Đọc theo luật đã chốt

AW1 đạt, nên câu được phép nói là: luật tra gene dựng từ `Subclass` của NCBI, viết trước khi nhìn nhãn,
giữ được chất lượng trên bảy thuốc chưa từng dùng của cùng cohort này, với một lỗ hoàn toàn: spectinomycin
không có luật. Đây là một cohort và tám serovar, nên "khái quát" chỉ có nghĩa là sang thuốc khác, không
phải sang cohort khác. Chữ ghi của các phòng có thể theo ngưỡng khác NARMS; với bốn thuốc chỉ có chữ
(cefotaxime, trimethoprim, meropenem, spectinomycin) em không kiểm được ngưỡng của họ.

## Đợt AX, đêm thứ bảy: ngưỡng gentamicin 8 hay 16

Chốt trước ở `PREREGISTRATION_AX.md`. Bốn dự đoán, **một trượt** (AX3). Script `part_ax.py`.

Trước hết là một phép kiểm tái lập: xếp lại 1.413 ô nguồn MIC bằng ngưỡng cũ (nhạy đến 4, trung gian 8,
kháng từ 16) cho đúng từng ô nhãn mà bảng của dự án đang ghi, kể cả 34 ô bị bỏ vì trung gian. Nên bảng
nhãn hiện có đúng là ngưỡng cũ, không phải ngưỡng nào khác.

### Đổi sang ngưỡng NARMS hiện hành thì đổi 40 ô

| | kháng (mới) | nhạy (mới) | bỏ (mới) |
|---|---|---|---|
| kháng (cũ) | 208 | 0 | 0 |
| nhạy (cũ) | 0 | 1.165 | 6 |
| bỏ (cũ) | 34 | 0 | 0 |

- **AX3 trượt:** em đoán không quá 30 ô đổi sang kháng; thật ra là **34**. Toàn bộ 34 ô ấy là các ô MIC
  đúng 8 mg/L, trước đây xếp trung gian nên bị bỏ, giờ thành kháng. Thêm 6 ô MIC 4 mg/L từ nhạy thành bỏ.
  Cả cohort: cột GEN từ 2.056 ô có nhãn (266 kháng) lên 2.084 ô (300 kháng).
- Em đoán sai vì nhớ con số "20 trên 21 ô kháng ở đúng 16" của đợt AL và suy ra rằng ít bộ gen đậu ở mức
  8. Thực tế có 34 bộ gen ở mức 8, gần hết là `ant` (18) và `aac` (16).

### Phân bố MIC gentamicin theo họ mang

| họ mang | đến 0,25 | 0,5 | 1 | 2 | 4 | 8 | 16 | hơn 16 |
|---|---|---|---|---|---|---|---|---|
| `ant` | 1 | 0 | 0 | 1 | 0 | **18** | 27 | 4 |
| `aac` không `ant` | 0 | 4 | 0 | 5 | 6 | **16** | 36 | 136 |
| chỉ `aph` | 64 | 136 | 19 | 1 | 0 | 0 | 1 | 0 |
| không họ nào trong ba | 335 | 538 | 57 | 4 | 0 | 0 | 1 | 3 |

Bảng này tự nó là lời đáp cho điều treo của bản bàn giao: `aph` một mình cho MIC gentamicin tập trung ở
0,25 và 0,5, cách ngưỡng bốn tới sáu bậc pha loãng, dù chọn ngưỡng nào. `ant` thì đậu ngay trên ngưỡng
mới và rải quanh ngưỡng cũ.

### Hai dòng cần giao đều vững hơn, không yếu hơn

| | ngưỡng cũ | ngưỡng mới |
|---|---|---|
| tập đơn `ant`, dò một lượt | 24 bộ gen, 21 kháng (0,875) | 37 bộ gen, 34 kháng (0,919) |
| tập đơn `ant`, dò hai lượt | 39 bộ gen, 36 kháng (0,923) | 57 bộ gen, 54 kháng (0,947) |
| tập đơn `aph`, dò một lượt | 317 bộ gen, 16 kháng (0,050) | 322 bộ gen, 21 kháng (0,065) |
| tập đơn `aph`, sau lượt hai | 302 bộ gen, 1 kháng (0,003) | 302 bộ gen, 1 kháng (0,003) |

- **AX1 đạt:** với ngưỡng mới, thêm `ant` vào GEN vẫn được đề nghị, cả ở dò một lượt lẫn dò hai lượt, và
  tập đơn to hơn gấp rưỡi.
- **AX2 đạt:** bỏ `aph` khỏi GEN vẫn được đề nghị, tỉ lệ kháng tập đơn 0,065, xa ngưỡng 0,25.
- **AX4 đạt:** với danh mục sửa cộng `blaFOX`, cột GEN bỏ sót **8 ô ở cả hai ngưỡng**, không đổi một ô
  nào; báo nhầm xuống từ 39 còn 33 ô, vì 6 trong các ô báo nhầm cũ chính là các ô MIC 8 nay thành kháng.
  Danh mục máy của đợt AV cũng vậy: bỏ sót 7 ô ở cả hai ngưỡng, báo nhầm 39 xuống 33.

### Đọc theo luật đã chốt

Chọn ngưỡng nào thì hai dòng danh mục cũng không đổi, và chất lượng của luật chỉ tốt lên. Nên câu "thống
nhất ngưỡng gentamicin trước khi sửa cột GEN" của bản bàn giao đêm thứ sáu không còn là điều kiện chặn:
nó chỉ còn là việc phải làm cho đúng số liệu công bố. Hai điều không được nói: nhãn chữ do các phòng ghi
theo ngưỡng của chính họ nên đợt này không đụng tới 782 ô ấy, và cohort nội bộ không có MIC gentamicin
nên lời cảnh báo "nội bộ 0 trên 3 bộ gen mang `ant` có chữ `Gen`" vẫn nguyên như cũ.

## Đợt AZ, đêm thứ tám: 131 cặp BioSample trùng, và một phép thử tự hỏng

Chốt trước ở `PREREGISTRATION_AZ.md`. Sáu dự đoán, **một trượt** (AZ5), nhưng chuyện quan trọng hơn là
**ba dự đoán hóa ra không phải phép thử** (AZ1, AZ3, AZ4; AZ6 không chấm được). Script `part_az.py`.

### Chỗ em đã tưởng là bản lặp mà không phải

Em định dùng 131 BioSample có hai khóa làm bản lặp kỹ thuật, để đo xem chú giải và nhãn lặp lại tới
đâu. Chạy xong mới thấy **cả 131 cặp dùng chung một `asm_acc`**: hai khóa trỏ về **cùng một bản lắp
ráp**, chỉ khác mã taxon của BV-BRC (ví dụ `590.16884` với `115981.22`). Vậy nên bộ allele giống nhau
không phải vì chú giải lặp lại được, mà vì chúng là cùng một tệp đi qua cùng một lần chạy
AMRFinderPlus. AZ1 (131 trên 131 cặp giống hệt allele), AZ4 (0 cặp lệch quá 3 allele) và AZ3 (lệch nhãn
mà giống allele) đều **đúng một cách tự động**, và em không đếm chúng là phép thử.

Đây là lỗi của em ở khâu chốt trước: em có nhìn cấu trúc bảng trước khi viết, nhưng không nhìn cột
`asm_acc`, mà nó nằm ngay trong bảng ấy. Đúng cái bài học của đêm thứ năm, lặp lại ở một dạng mới: phải
kiểm xem câu trả lời đã nằm sẵn trên đĩa chưa, kể cả khi "câu trả lời" là *phép thử này không có thông
tin*.

### Phần còn lại thì có thông tin, và nó đo được sàn nhiễu của nhãn

Hai khóa của một cặp mang **hai bộ bản ghi phòng thí nghiệm khác nhau**, nên phần nhãn vẫn là một phép
so thật.

| | |
|---|---|
| ô so được (cả hai khóa có nhãn), 19 thuốc | 1.505 |
| ô lệch nhãn | **5** |
| tỉ lệ | **0,0033** |
| ô sai của luật máy trên chính 262 khóa ấy | 31 trên 3.438, tức 0,0090 |

- **AZ2 đạt:** tỉ lệ lệch nhãn 0,0033, dưới ngưỡng 0,02 em chốt.
- **AZ5 trượt, và trượt theo chiều tốt:** em đoán 35 phần trăm rằng sàn nhiễu lớn hơn sai số của luật.
  Thực ra nhỏ hơn gần ba lần. Nghĩa là sai số còn lại của luật **không** chìm trong nhiễu nhãn; nó là
  sai số thật và đáng đi tìm nguyên nhân. Đây là tin tốt cho mọi con số đã công bố.

Bốn trên năm ô lệch là **streptomycin**, và cả bốn đều là một khóa có chữ phòng ghi còn khóa kia có MIC
đo, hai nguồn cho hai kết luận ngược nhau trên cùng một mẫu. Ô thứ năm là tetracycline, hai bên cùng
nguồn mà vẫn ngược nhau. Vậy phần lớn cái sàn nhiễu nhỏ bé ấy là chuyện **chữ ghi so với MIC**, đúng
chỗ đợt AW đã cảnh báo.

### Một chi tiết phải đưa vào bản bàn giao

Nhãn của một cặp **không** nằm đủ ở cả hai khóa: 428 ô có nhãn chỉ ở một bên. Với amoxicillin cộng
clavulanate thì **cả 131 cặp** chỉ một khóa có nhãn, với ciprofloxacin là 130 trên 131.

Nên "bỏ bản trùng trước khi chia ngẫu nhiên", việc đang nằm ở mục 5 của danh sách còn treo, không được
làm bằng cách giữ khóa đầu: làm thế mất **258 ô nhãn**, giữ khóa sau mất 170 ô. Cách đúng là **gộp hai
bản ghi thành một chủng** rồi hợp nhãn, giữ đủ 428 ô.

## Đợt BA, đêm thứ tám: ô sai của luật dồn vào vài chục bộ gen, cả hai chiều

Chốt trước ở `PREREGISTRATION_BA.md`. Sáu dự đoán, **hai trượt** (BA3, BA4). Script `part_ba.py`. Mười
sáu thuốc: chín thuốc của đợt AV cộng bảy thuốc có luật của đợt AW; bỏ ciprofloxacin, spectinomycin và
meropenem theo đúng điều đã chốt.

23.540 ô có nhãn, 3.334 ô kháng, **102 ô bỏ sót** và **179 ô báo nhầm**.

### Ô bỏ sót không rải đều

| | thật | phân bố rỗng (phép sửa) | p |
|---|---|---|---|
| bộ gen có từ 3 ô bỏ sót | **9** | trung bình 0,03 | 0,0001 |
| cặp ô bỏ sót cùng một bộ gen | 176 | 4,4 | 0,0001 |
| bộ gen có từ 5 ô bỏ sót | 3 | 0,00 | |

- **BA1 đạt**, **BA2 đạt** (50 trên 102 ô bỏ sót nằm ở bộ gen trống allele), **BA5 đạt** (6 trên 9 bộ
  gen nhiều ô bỏ sót là bộ gen trống allele), **BA6 đạt** (rải trên sáu serovar, đông nhất là
  Enteritidis 3 trên 9).
- **BA4 trượt:** em đoán ít nhất 5 bộ gen có từ 5 ô bỏ sót, thực tế **3**.

Bộ gen đứng đầu là `58712.82`, một Anatum có nhãn ở 13 thuốc và **bỏ sót 8**, chỉ mang mỗi `dfrA51`.
Rồi `590.14838`, một Enteritidis kháng 6 thuốc mà **không mang allele kháng nào** (đây chính là một
trong hai ô bỏ sót ceftiofur của đợt AW).

Tách hai nhóm ra thì bức tranh rất rõ: 984 bộ gen trống allele có đúng 50 ô kháng, và **cả 50 đều là ô
bỏ sót** (tất nhiên, vì luật đoán âm khắp nơi). Các bộ gen có mang allele thì chỉ bỏ sót **52 trên
3.284** ô kháng, tức 1,58 phần trăm. Nên tỉ lệ bỏ sót còn lại của luật không phải một mức nền đều; nó
là hai dân số khác hẳn nhau chồng lên nhau.

### BA3 trượt: báo nhầm cũng dồn, và dồn mạnh hơn

Em đoán phép thử tương tự cho ô báo nhầm sẽ **không** có ý nghĩa, vì báo nhầm là chuyện của luật và của
từng thuốc. Sai: **12 bộ gen** có từ 3 ô báo nhầm, phân bố rỗng cho trung bình 1,86 với khoảng 95 phần
trăm tới 5, p 0,0001.

Và các bộ gen ấy có một hình rất dễ nhận: chúng mang **cả một bộ gene kháng đầy đủ** mà nhãn lại nhạy ở
mọi thuốc. `590.12893` Heidelberg mang `blaCMY-2`, `sul2`, `tet(A)` và báo nhầm 6 ô. `58712.78` Anatum
mang mười allele và báo nhầm 6 ô. Ba bộ gen Infantis `595.102`, `595.104`, `595.111` mang cùng một bộ
mười allele và mỗi bộ báo nhầm 4 ô.

Nên câu đúng mạnh hơn câu em chốt trước: **sai số còn lại của luật, ở cả hai chiều, là chuyện cấp mẫu
chứ không phải chuyện danh mục thiếu dòng.** Một đầu là mẫu kháng mà bộ gen trống, đầu kia là bộ gen vũ
trang mà mẫu nhạy. Cả hai đều là hình của một mẫu và một bộ gen không đi với nhau.

### Phép hoán vị em chốt trước là sai phép, em ghi lại ở đây

Phép chốt trước rải lại ô bỏ sót giữa các bộ gen **có nhãn kháng**. Nhưng một bộ gen trống allele thì bỏ
sót là chắc chắn, không phải ngẫu nhiên, nên phân bố rỗng ấy quá hẹp và p của nó không nói được điều em
muốn. Phép đúng phải điều kiện theo kiểu gene: với mỗi thuốc, chỉ xét các bộ gen mà **luật đoán âm**
(chỗ duy nhất ô bỏ sót có thể xảy ra), rồi rải lại các nhãn kháng trong số ấy. Tương tự, báo nhầm chỉ
rải trong các bộ gen mà luật đoán dương.

Em chấm các dự đoán theo đúng phép đã chốt, rồi chạy thêm phép đúng; cả hai cho cùng kết luận, và phép
đúng còn mạnh hơn cho báo nhầm (12 so với rỗng 1,86 thay vì so với 0,14). Con số đáng tin là con số của
phép sửa.

### Một danh sách cụ thể cho phòng thí nghiệm

`results/gr2_catalog_20261208/hoi_lab_ngoai_cohort.csv`: **21 bộ gen** của cohort ngoài, 9 bộ "kháng
nhiều thuốc mà không mang gene nào" và 12 bộ "mang đủ gene mà nhãn nhạy", kèm serovar, danh sách thuốc,
allele và câu hỏi cho từng loại. Đây là bản song song với `hoi_lab_bo_gen.csv` của cohort nội bộ, và
không bộ gen nào trong 9 bộ ấy nằm trong các cặp BioSample trùng của đợt AZ.

## Đợt BC, đêm thứ chín: bộ gen sai ở nhóm thuốc này thì sai ở nhóm thuốc kia

Chốt trước ở `PREREGISTRATION_BC.md`. Sáu dự đoán, **không trượt cái nào**; BC5 đã khai trước là không
phải phép thử mới. Script `part_bc.py`.

Đêm qua đợt BA kết luận ô sai dồn vào vài chục bộ gen, nhưng phép hoán vị chỉ nói chúng dồn, không nói
cái dồn ấy **đoán trước được**. Đợt này chia mười sáu thuốc làm hai nửa (nửa A là chín thuốc của đợt
AV, nửa B là bảy thuốc của đợt AW, hai nguồn nhãn khác nhau dựng ở hai đêm khác nhau), đếm sai ở nửa
này rồi hỏi nó có đoán được sai ở nửa kia không. Các bộ gen trống allele bị **bỏ ra khỏi phép thử
chính**, vì với chúng liên hệ là tự động.

### Bộ gen mang allele, bỏ sót

| | có bỏ sót ở nửa B | không |
|---|---|---|
| có bỏ sót ở nửa A | **4** | 10 |
| không | 7 | 577 |

Tỉ lệ bỏ sót ở nửa B là **0,2857** với nhóm đã sai ở nửa A, so với **0,0120** với nhóm chưa sai. Tỉ số
chênh **33,0**, p Fisher **0,00006**.

- **BC1 đạt**, **BC2 đạt** (tỉ số chênh 33 so với ngưỡng 3), **BC6 đạt** (chiều ngược cho đúng cùng con
  số, p 0,00006).
- **BC3 đạt, và mạnh hơn:** với ô báo nhầm, 25 bộ gen sai ở cả hai nửa trên 1.343 bộ xét, tỉ số chênh
  **15,4**, p dưới 0,00001.
- **BC4 đạt:** trong hồi quy logistic có chỉnh số ô kháng của nửa B và số allele mang, hệ số của "có bỏ
  sót ở nửa A" vẫn dương (+5,66) với p 0,00003 theo kiểm định tỉ số hợp lý. Nên liên hệ không phải chỉ
  là "bộ gen nào có nhiều nhãn hơn thì sai nhiều hơn".
- **BC5 đạt, không phải phép thử mới:** với nhóm trống allele, mọi ô kháng đều là ô bỏ sót ở cả hai
  nửa, đúng theo định nghĩa.
- Hậu nghiệm: bỏ streptomycin ra khỏi nửa B (nó giữ 608 trên 871 ô kháng của nửa ấy) thì liên hệ vẫn
  còn, p 0,00066.

Bốn bộ gen mang allele sai ở cả hai nửa: `590.12278` Infantis (bỏ sót AMP, AXO, ceftiofur, trimethoprim
với sulfamethoxazole), `590.12579` Anatum, `192955.369` Kentucky, `58712.82` Anatum (bộ bỏ sót 8 thuốc
của đêm qua).

### Đọc theo luật đã chốt

BC1 và BC3 đều đạt, nên câu của đêm qua giờ có một phép thử ngoài mẫu đỡ, không chỉ một phép hoán vị:
**sai số còn lại của luật là một tính chất của mẫu, và nó đoán trước được.** Một bộ gen sai ở chín
thuốc cũ có xác suất sai ở bảy thuốc mới cao gấp chừng hai mươi lần. Danh sách bộ gen đáng ngờ vì thế
là một công cụ sàng lọc dùng được, không chỉ một mô tả.

Hai điều phải nói kèm, đúng như đã chốt: nửa B bị streptomycin chi phối, và nhãn hai nửa đến từ hai
nguồn khác nhau nên liên hệ dương cũng có thể là dấu của một phòng thí nghiệm hay một lô mẫu.

## Đợt BD, đêm thứ chín: phép thử mẫu đứng cạnh của đợt AR **không** lặp lại ở cohort ngoài

Chốt trước ở `PREREGISTRATION_BD.md`. Sáu dự đoán, **hai trượt** (BD2, BD6). Script `part_bd.py`.

Đêm thứ sáu, đợt AR tìm thấy ở cohort nội bộ 4 trên 16 bộ gen bất thường có một mẫu đứng cạnh mang đúng
kiểu gene bằng kiểu hình của bộ bất thường, p 0,0002. Đó là phát hiện mạnh nhất dự án có về chuyện nhầm
mẫu. Đợt này thử lại ở cohort ngoài, dùng số hiệu BioSample làm trục đứng cạnh.

Nhóm bất thường của cohort ngoài là **28 bộ gen** trống allele mà có nhãn kháng, rải trên tám serovar và
mười hai năm.

| cửa sổ | trục số hiệu BioSample | trục khóa BV-BRC |
|---|---|---|
| 1 | 3 | 2 |
| **2 (cửa sổ chính)** | **3** | **2** |
| 5 | 4 | 3 |
| 10 | 4 | 3 |

- **BD1 đạt:** có 3 bộ gen trùng khớp ở cửa sổ 2.
- **BD2 trượt:** phân bố rỗng cho trung bình 1,13 và phân vị 97,5 là **3**, nên 3 không vượt. p 0,0925.
  Trục khóa BV-BRC cũng vậy: 2 so với phân vị 2, p 0,0971.
- **BD3 đạt** (3 trên 28, dưới một nửa), **BD4 đạt** (một cặp khác serovar và khác MLST), **BD5 đạt**
  (hai trục cùng hướng).
- **BD6 trượt:** em đoán nhóm dồn vào một năm; thực ra năm đông nhất là 2015 với 7 trên 28, tức 25 phần
  trăm. Nhóm này rải từ 1956 tới 2015.

### Vì sao phép thử yếu hơn, và một phần hậu nghiệm đáng đọc

Kiểu hình của nhóm bất thường ở cohort ngoài phần lớn chỉ **một thuốc**: 15 trên 28 bộ chỉ kháng một
thuốc, và kiểu gene tương ứng rất phổ biến trong cohort (44 bộ gen có đúng kiểu gene {STR}, 248 bộ có
đúng {TET}). Một trùng khớp ngẫu nhiên vì thế dễ xảy ra, và phân bố rỗng bị đẩy lên. Đợt AR dùng kiểu
hình trên bảy thuốc của NARMS nên mỗi kiểu hiếm hơn nhiều.

Hạn vào **6 bộ gen có kiểu hình từ 3 thuốc**, tức nhóm so được với đợt AR: **2 bộ trùng khớp**, phân bố
rỗng trung bình 0,24, **p 0,0120**. Hình giống hệt đợt AR (4 trên 16), và cặp đáng chú ý nhất là
`590.12900` Saintpaul với kiểu hình AMP, GEN, STR, TET đứng ngay cạnh `590.12899` Enteritidis mang đúng
bốn gene ấy, **khác serovar và khác MLST**, tức không thể là cùng một chủng mất plasmid.

Nhưng phần này là **hậu nghiệm**, em không chốt trước, nên nó không được tính là phép thử. Điều được
phép nói là: phép thử đã chốt **trượt**, và một phân tích hậu nghiệm gợi ý rằng nó trượt vì thiếu độ
đặc hiệu chứ không vì hiện tượng vắng mặt. Muốn biết chắc thì phải chốt trước phép hạn ấy rồi chạy ở
một cohort thứ ba.

## Đợt BE, đêm thứ mười: lặp lại đợt BC ở cohort nội bộ, và cohort nội bộ quá sạch để thử

Chốt trước ở `PREREGISTRATION_BE.md`. Bảy dự đoán, **bốn trượt** (BE1, BE2, BE3, BE4), một không chấm
được (BE5). Script `part_be.py`.

Luật của chính dự án, học từ đợt BD đêm qua: một phát hiện chỉ đáng tin khi nó đứng ở cohort thứ hai.
Đợt này thử phát hiện của đợt BC (bộ gen sai ở nhóm thuốc này thì sai ở nhóm thuốc kia, tỉ số chênh 33)
ở cohort nội bộ Typhimurium.

### Bảng 2 nhân 2 suy biến, và lý do rất rõ

| bộ gen mang allele, có ô kháng ở cả hai nửa | có bỏ sót ở nửa B | không |
|---|---|---|
| có bỏ sót ở nửa A | 0 | 4 |
| không | 0 | 179 |

Trong 183 bộ gen mang allele có ô kháng ở cả hai nửa, **không bộ nào** bỏ sót ở nửa B. Luật máy sai 45 ô
trên toàn cohort nội bộ, nhưng **38 trong 45** nằm ở bộ gen trống allele, và cả **17 ô bỏ sót của nửa B
đều ở bộ gen trống allele**, không một ô nào ở bộ gen mang allele. Nên không có gì để đoán.

- **BE1, BE2, BE4 trượt** vì bảng suy biến; **BE5 không chấm được** (tỉ số chênh là `nan`).
- **BE3 trượt sát:** với ô báo nhầm, tỉ số chênh 19,1 nhưng p Fisher 0,088, trên một bảng chỉ có 1 ô ở
  góc trùng. Hướng đúng, cỡ mẫu không đủ.
- **BE6 đạt:** chia phụ (bảy thuốc MIC đoán ba thuốc chữ) không đạt, đúng như em đoán, vì CIP, NAL, GEN
  chỉ có 6, 28 và 13 ô kháng.
- **BE7 đạt:** **84 phần trăm** ô bỏ sót nội bộ nằm ở bộ gen trống allele, cao hơn hẳn 49 phần trăm của
  cohort ngoài.

### Không có sức dò, chứ không phải không có hiệu ứng

Em tính thử: nếu **chỉ một** trong bốn bộ gen có bỏ sót ở nửa A mà cũng bỏ sót ở nửa B thì p Fisher đã
là 0,0219; hai bộ thì 0,00036. Nên phép thử có đủ sức để đạt nếu hiện tượng có mặt. Nó không đạt vì
**luật gần như không sai ở các bộ gen mang allele của cohort nội bộ**: 1.167 bộ gen Typhimurium, 252 bộ
mang allele, và trên bảy thuốc MIC chúng chỉ góp 7 ô bỏ sót.

### Đọc theo luật đã chốt

Luật chốt trước nói: BE1 trượt thì câu "sai số còn lại là tính chất của mẫu và đoán trước được" chỉ
đứng ở cohort ngoài. Em viết đúng như vậy, nhưng kèm lý do, vì lý do ở đây khác hẳn đợt BD: đợt BD
trượt vì phép thử thiếu độ đặc hiệu, còn đợt BE trượt vì **ở cohort này luật không sai đủ để có gì mà
đoán**. Đó không phải tin xấu cho luật; nó là tin xấu cho phép thử.

Một điều đọc được thêm: cohort nội bộ có 915 trên 1.167 bộ gen trống allele và 84 phần trăm ô bỏ sót
nằm ở đó, nên câu "hai dân số chồng lên nhau" của đêm thứ tám còn đúng mạnh hơn ở cohort nội bộ.

## Đợt BF, đêm thứ mười: sai số còn lại có nằm sát ngưỡng không, và một lỗi thiết kế của em

Chốt trước ở `PREREGISTRATION_BF.md`. Sáu dự đoán, **bốn trượt** (BF1, BF2, BF5, BF6). Script
`part_bf.py`.

11.092 ô nguồn MIC trên tám thuốc (1.733 ô kháng, 9.359 ô nhạy), 38 ô bỏ sót và 51 ô báo nhầm.

### BF3 đạt, và rất mạnh

| ô nhạy, khoảng cách tới ngưỡng kháng | số ô | báo nhầm | tỉ lệ |
|---|---|---|---|
| một bậc dưới ngưỡng | 11 | 5 | **0,4545** |
| hai bậc trở xuống | 9.348 | 46 | 0,0049 |

Một ô nhạy nằm ngay dưới ngưỡng bị luật gọi nhầm gần **một trăm lần** thường xuyên hơn một ô nhạy nằm
xa. Chỉ có 11 ô như thế trong cả cohort, nhưng hình thì không nhầm được.

### BF1, BF2 trượt, và chúng trượt vì em thiết kế sai

Tỉ lệ bỏ sót ở `d` bằng 0 là 0,0351 so với 0,0190 ở `d` từ 1, tức cao hơn nhưng không gấp đôi; và chỉ
29 phần trăm ô bỏ sót nằm ở `d` bằng 0, không phải một nửa.

Nhưng bảng theo thuốc cho thấy chỗ hỏng nằm ở chính định nghĩa của em: **dải pha loãng của mỗi thuốc
dừng ở một chỗ khác nhau so với ngưỡng**. Sulfisoxazole có 187 trên 187 ô kháng nằm đúng ở `d` bằng 0
(dải dừng ở 512, bằng đúng ngưỡng); ampicillin có 393 trên 394 ô kháng ở `d` bằng 1 (dải dừng ở 64, một
bậc trên ngưỡng). Nên "`d` bằng 0" không có nghĩa là "sát ngưỡng", mà là "dải đo của thuốc này dừng ở
đây". Gộp tám thuốc bằng `d` là gộp tám thước đo khác nhau.

**Bản sửa, hậu nghiệm:** với mỗi thuốc, so bậc kháng **thấp nhất quan sát được của chính thuốc ấy** với
các bậc cao hơn. Gộp bảy thuốc đo được cả hai bên: bỏ sót **6 trên 126** ở bậc thấp nhất (0,0476) so với
**27 trên 1.420** ở bậc cao hơn (0,0190), tức **gấp 2,50 lần**, và 5 trên 7 thuốc cùng hướng. Nếu em đã
chốt phép ấy thì BF1 đã đạt. Em không chốt, nên nó là hậu nghiệm và không tính.

- **BF4 đạt** (5 trên 7 thuốc cùng hướng, đo bằng định nghĩa đã chốt).
- **BF5 trượt:** sulfisoxazole có nhiều ô kháng ở `d` bằng 0 nhất (187), không phải gentamicin (65), và
  đó lại chính là biểu hiện của lỗi thiết kế trên.
- **BF6 trượt, theo chiều đáng chú ý:** ô bỏ sót ở bộ gen trống allele có `d` trung vị **1,0**, còn ở bộ
  gen mang allele là **1,5**. Em đoán nhóm trống allele kháng ở mức cao hơn; thực ra hai nhóm nằm cùng
  một khoảng, hơi thấp hơn nếu có. Nên nhóm trống allele **không** phải là nhóm kháng rất mạnh mà luật
  mù; chúng là những ô kháng bình thường ở một bộ gen không mang gì cả, đúng hình của chuyện nhầm mẫu.

### Hai hạn chế phải nói

25 trong 38 ô bỏ sót có dấu lớn hơn, nên MIC thật chỉ biết là "từ bậc sau trở lên": mọi khoảng cách ở
trên là chặn dưới. Và AUG với CIP không có ô nguồn MIC nào, nên đợt này không nói gì về hai thuốc ấy.

## Đợt BH, đêm thứ mười một: phép đo đã sửa của đợt BF, chốt trước rồi thử trên dữ liệu mới

Chốt trước ở `PREREGISTRATION_BH.md`. Sáu dự đoán, **bốn trượt** (BH1, BH4, BH5, BH6). Script
`part_bh.py`.

Deck 69 ghi rằng đêm nay phải chốt trước phép đo khoảng cách tới ngưỡng tính theo từng thuốc. Em chốt,
rồi chạy trên hai tập mà phép đo chưa hề chạm tới: MIC thô của cohort **nội bộ** và các thuốc **mới**
của đợt AW.

### Bảng NARMS công khai bị chặn trên, nên câu hỏi không hỏi được ở nội bộ

| thuốc | các giá trị MIC quan sát được | giá trị ở ô kháng | ngưỡng |
|---|---|---|---|
| AMP | 1, 2, 4, 32 | **chỉ 32** | 32 |
| AUG | 1, 2, 4, 8, 16, 32 | **chỉ 32** | 32 |
| CHL | 2, 4, 8, 16, 32 | **chỉ 32** | 32 |
| FIS | 16, 32, 64, 128, 256 | **chỉ 256** | 512 |
| FOX | 1, 2, 4, 8, 16, 32 | **chỉ 32** | 32 |
| AXO | 0,25 tới 64 | 4, 8, 16, 32, 64 | 4 |
| TET | 4, 8, 16, 32 | 16, 32 | 16 |

Năm trong bảy thuốc chỉ có **đúng một** bậc kháng, vì bảng công khai ghi giá trị đã bị chặn ở đỉnh dải
đo và không giữ dấu lớn hơn. Nên không có nhóm "bậc cao hơn" để so, và phép thử chỉ chạy được ở AXO và
TET với 6 ô. **BH1 trượt**, nhưng đây không phải kết quả âm: đây là câu hỏi không hỏi được trên bảng
này. (Một chi tiết đáng ghi cho mọi phân tích khác: ô kháng FIS ghi MIC 256 trong khi ngưỡng CLSI là
512, nên cột MIC của FIS không so thẳng với ngưỡng được.)

**BH5 và BH6 trượt kéo theo** từ cùng một chỗ: chỉ 2 thuốc đo được nên không thể có 4 thuốc cùng
hướng, và 27 trên 37 ô bỏ sót nội bộ nằm ở "bậc thấp nhất" chỉ vì bậc ấy là bậc duy nhất.

### Nơi câu hỏi hỏi được thì câu trả lời rất mạnh

| tập | bậc thấp nhất | bậc cao hơn | tỉ số |
|---|---|---|---|
| thuốc mới (chỉ streptomycin có hai nhóm) | 15 trên 33, tức 0,4545 | 10 trên 414, tức 0,0242 | **18,8** |
| gộp nội bộ và thuốc mới | | | **1,84** |
| cohort ngoài, ba thuốc đo được (đối chiếu) | 2 trên 19, tức 0,1053 | 19 trên 863, tức 0,0220 | 4,78 |

- **BH2 đạt** và **BH3 đạt**. Streptomycin một mình cho tỉ số 18,8: gần một nửa số chủng kháng ở bậc
  thấp nhất bị luật bỏ sót, so với 2 phần trăm ở các bậc cao hơn.
- **BH4 trượt:** chiều báo nhầm ở nội bộ không có gì (0,0015 so với 0,0014), lại vì cùng chuyện chặn
  dải.

Con số đối chiếu 4,78 ở cohort ngoài khác con số 2,50 mà đợt BF báo hậu nghiệm, vì hai định nghĩa khác
nhau ở chỗ xử lý dấu lớn hơn: đợt BF cộng một bậc cho ô có dấu `>`, đợt BH dùng MIC thô như đã chốt.
Định nghĩa của BH gộp ô `>32` với ô `=32`, nên nó bảo thủ hơn và ít thuốc đo được hơn.

### Đọc theo luật đã chốt

BH1 trượt và BH2 đạt, nên câu đúng là: **ở những thuốc mà dải đo phân giải được nhiều hơn một bậc
kháng, ô sát ngưỡng bị bỏ sót nhiều hơn hẳn**; ở phần lớn thuốc của NARMS thì dải đo không cho phép
hỏi câu ấy. Bản bàn giao phải nói rõ hạn chế này trước khi dẫn bất kỳ tỉ lệ bỏ sót nào.

## Đợt BI, đêm thứ mười một: 52 ô bỏ sót ở bộ gen mang allele thật ra là gì

Chốt trước ở `PREREGISTRATION_BI.md`. Sáu dự đoán, **một trượt** (BI6). Script `part_bi.py`.

| nhóm | số ô |
|---|---|
| 3, không có allele liên quan | **44** |
| 1, bộ gen mang allele cùng `Class` mà luật không tính | **8** |
| 2, allele không gán được | 0 |

- **BI1 đạt** (8 ô, dưới ngưỡng 10), **BI2 đạt**, **BI3 đạt** (42 trên 52 ô ở bậc kháng thấp nhất hoặc
  không có nguồn MIC), **BI4 đạt** (12 thuốc, đông nhất là streptomycin với 28,8 phần trăm), **BI5
  đạt** (16 ô nằm ở các bộ gen đã có tên trong `hoi_lab_ngoai_cohort.csv`).
- **BI6 trượt:** nhóm 1 bị `blaTEM-1` chiếm 5 trên 8 ô.

### Và nhóm 1 hóa ra không phải lỗ danh mục

Xem chi tiết tám ô ấy thì bảy trong số đó là luật **đúng về cơ chế**:

- Bốn ô AXO hoặc FOX ở các bộ gen mang `blaTEM-1`. TEM-1 là penicillinase phổ hẹp, nó **không** gây
  kháng cephalosporin, nên luật đúng khi không tính nó cho ceftriaxone hay cefoxitin.
- Một ô GEN ở bộ gen mang `aph(3')-Ia`, enzyme của kanamycin chứ không phải gentamicin.
- Hai ô KAN ở các bộ gen mang `aadA` và `aac(3)`, cũng không phải enzyme của kanamycin.

Chỉ **một** ô đáng xem lại: `590.16884` kháng kanamycin và mang `aac(6')-Ib4`. Đúng allele mà đợt AV
đã ghi là bị ba tệp của NCBI ghi hai kiểu, hai lần GENTAMICIN và một lần AMIKACIN KANAMYCIN
TOBRAMYCIN. Nếu lấy giá trị thiểu số thì ô này hết bỏ sót, đúng như đợt AW đã tính hậu nghiệm.

**Nên danh mục máy của đợt AV gần như đã vét hết phần làm được bằng danh mục**: trên 23.540 ô có nhãn,
phần còn lại mà một dòng danh mục mới có thể chữa là **một ô**, và nó phụ thuộc vào một chỗ mà chính
NCBI ghi không nhất quán.

## Đợt BJ, đêm thứ mười một: lắp ráp vụn và phiên bản chú giải

Chốt trước ở `PREREGISTRATION_BJ.md`. Sáu dự đoán, **hai trượt** (BJ1, BJ4). Script `part_bj.py`.

Trước khi tin hai lời giải thích đã có (nhầm mẫu, độ phân giải phép đo), phải loại lời giải thích tầm
thường nhất: bản lắp ráp vụn hoặc chú giải khác phiên bản.

### Lắp ráp vụn không giải thích được gì

- **BJ1 trượt, và trượt theo chiều ngược:** trong các bộ gen mang allele, bộ có lời gọi `PARTIAL` có
  tỉ lệ "có ít nhất một ô bỏ sót" là 0,0192, **thấp hơn** 0,0254 của bộ không có (tỉ số chênh 0,75,
  p 0,68). Em đoán vụn sẽ gây bỏ sót; nó không gây gì cả.
- **BJ2 và BJ3 đạt, và đây là phép quan trọng nhất của đợt.** Trong 984 bộ gen trống allele, 28 bộ có
  nhãn kháng, và **không bộ nào** trong 28 bộ ấy có `mdsA` hay `mdsB` bị gọi `PARTIAL` (cả nhóm có 10
  bộ như thế). Thiếu hẳn `mdsA` hoặc `mdsB`: 1 trên 28 so với 2 trên 956, p 0,083. Nên lời giải thích
  "bản lắp ráp đánh mất gene kháng" **bị loại**: các bộ gen ấy lắp ráp đủ tốt để gọi được hai bơm đẩy
  nhiễm sắc thể.
- **BJ6 đạt sát nút** (p 0,056): vụn không dự đoán được báo nhầm, dù hướng có nghiêng (0,1026 so với
  0,0696).

### BJ4 trượt, và đây là một chỗ dự án nên xử lý

| phiên bản AMRFinderPlus | bộ gen | có ô sai | tỉ lệ |
|---|---|---|---|
| 4.2.5 | 2.246 | 144 | 0,0641 |
| 4.2.7 | 272 | 29 | **0,1066** |

p Fisher 0,015. Và cơ sở dữ liệu refgene mới gọi **nhiều hơn 0,892 allele mỗi bộ gen** (2,968 so với
2,076; Mann Whitney p dưới 0,00001). **BJ5 đạt** chỉ vì ngưỡng em chốt là 1,0, sát quá.

Đọc đúng: phiên bản mới tìm thấy nhiều gene hơn, nên nó gây nhiều **báo nhầm** hơn. Lời cảnh báo em đã
chốt trước vẫn phải nói: phiên bản gắn với lô dữ liệu, nên đây có thể là khác biệt theo lô chứ không
theo phần mềm. Nhưng dù là gì thì dự án **đang trộn hai phiên bản chú giải trong cùng một bảng**, và
điều đó nên được sửa bằng cách chạy lại cho đồng nhất trước khi công bố.

### Đọc theo luật đã chốt

BJ2 và BJ3 đạt, nên lời giải thích kỹ thuật bị loại cho nhóm trống allele và danh sách 21 bộ gen gửi
phòng thí nghiệm giữ nguyên. BJ4 trượt, nên bản bàn giao thêm một dòng: chạy lại chú giải cho đồng
nhất một phiên bản.

## Đợt BL, đêm thứ mười hai: ở cohort ngoài, giữ lại một serovar, danh mục hơn mô hình rõ rệt

Chốt trước ở `PREREGISTRATION_BL.md`. Sáu dự đoán, **hai trượt** (BL2, BL5). Script `part_bl.py`.

Mọi phép so "mô hình với luật" của dự án trước đây chạy ở cohort nội bộ, một serovar. Đợt này chạy ở
cohort ngoài với **tám serovar**, cho mô hình **đúng cùng thông tin** mà luật có (ma trận 30 cột họ
gene), và giữ lại một serovar mỗi vòng. C chọn bằng CV chỉ trong bảy serovar huấn luyện.

| mốc, gộp tám vòng và chín thuốc | bỏ sót | báo nhầm | **ô sai** |
|---|---|---|---|
| danh mục máy (đợt AV) | 0,0260 | 0,0069 | **157** |
| danh mục sửa cộng `blaFOX` | 0,0264 | 0,0069 | 158 |
| mô hình L2, C chọn trung thực | 0,0702 | 0,0062 | 257 |
| mô hình L1, C chọn trung thực | 0,0743 | 0,0063 | 268 |
| danh mục gốc | 0,0353 | 0,0307 | 501 |

- **BL1 đạt:** danh mục máy 157 ô sai so với 257 của mô hình tốt nhất. Chênh **64 phần trăm**.
- **BL4 đạt:** mô hình vẫn hơn danh mục gốc (257 so với 501), nên học thì hơn một danh mục sai, chỉ
  không hơn một danh mục đúng.
- **BL6 đạt:** L1 và L2 chênh nhau 4 phần trăm, đúng như em đoán, vì chỉ có 30 cột nên chuyện thưa
  không còn quan trọng.
- **BL2 trượt:** em đoán mô hình đổi bỏ sót lấy báo nhầm. Không: mô hình bỏ sót **0,0702** so với
  **0,0260** của danh mục, gần gấp ba, trong khi báo nhầm gần như bằng nhau. Nó thua ở cả hai đầu, chỉ
  thua nhiều hơn ở đầu bỏ sót.
- **BL3 đạt:** có đúng một serovar mà mô hình hơn, là Anatum (27 so với 30).
- **BL5 trượt:** em đoán Anatum là serovar mô hình sai nhiều nhất; thực ra Anatum lại là serovar duy
  nhất mô hình **hơn** danh mục. Sai nhiều nhất theo tỉ lệ là Infantis (0,0375).

### Mô hình gãy ở đúng chỗ phải gãy

| serovar giữ lại | danh mục máy | mô hình L1 | mô hình L2 |
|---|---|---|---|
| Heidelberg | 16 | **87** | 73 |
| Infantis | 28 | **60** | 59 |
| Enteritidis | 32 | 34 | 36 |
| Anatum | 30 | **27** | 28 |
| Kentucky | 5 | 5 | 7 |

Mô hình sụp ở Heidelberg và Infantis, hai serovar mà bảy serovar huấn luyện không dạy đủ về cơ chế của
chúng. Danh mục thì không quan tâm serovar nào đứng ngoài: nó đọc gene.

### Đọc theo luật đã chốt

BL1 đạt, nên câu "luật tra gene hơn mô hình học" nay đứng ở **cả hai cohort**: nội bộ với không gian
accessory 4.073 cột, và cohort ngoài với tám serovar và cùng đúng đầu vào. Lời cảnh báo đã chốt phải
nói kèm: ma trận 30 cột **là đầu vào của chính luật**, nên đây là phép so "cùng thông tin", không phải
"mô hình với tất cả những gì bộ gen có"; và các serovar chia sẻ plasmid nên giữ lại một serovar không
phải giữ lại một quần thể độc lập.

## Đợt BO, đêm thứ mười ba: mức phạt thời kỳ ở cohort ngoài nhỏ hơn hẳn

Chốt trước ở `PREREGISTRATION_BO.md`. Sáu dự đoán, **hai trượt** (BO4, BO6). Script `part_bo.py`.

Cắt cohort ngoài ở **trung vị năm là 2013**: thời kỳ cũ 1.327 bộ gen, thời kỳ mới 1.136. Ma trận là 30
cột họ gene (cohort ngoài không có accessory), chín thuốc.

| | mức phạt, thời kỳ cũ | mức phạt, thời kỳ mới | bất đối xứng |
|---|---|---|---|
| mô hình L2 ở C bằng 1 | +0,0245 | +0,0307 | trừ 0,0062 |
| mô hình L1 chọn C | +0,0291 | +0,0219 | +0,0072 |
| mô hình L2 chọn C | +0,0239 | +0,0219 | +0,0020 |

- **BO1 đạt** (nhỏ nhất 0,0219) và **BO3 đạt**: mức phạt lớn nhất ở cohort ngoài là **0,0307**, nhỏ
  hơn hẳn +0,1186 của cohort nội bộ ở không gian accessory, và cùng cỡ với +0,0000 tới +0,0136 của
  không gian 30 cột nội bộ.
- **BO2 đạt:** danh mục máy ít ô sai hơn **mọi** mô hình ở **cả hai** thời kỳ: 122 so với 177 tới 180 ở
  thời kỳ cũ, 34 so với 39 tới 43 ở thời kỳ mới.
- **BO5 đạt:** bất đối xứng của L2 ở cohort ngoài là **âm** (trừ 0,0062), ngược dấu với cohort nội bộ,
  đúng như đợt BG đã cho thấy khi đổi cấu hình.
- **BO4 trượt sát:** tỉ lệ kháng chênh 0,0220 giữa hai thời kỳ ngoài, dưới ngưỡng 0,03 em chốt (0,1609
  so với 0,1389).
- **BO6 trượt sát:** tỉ lệ bỏ sót của danh mục máy chênh 0,0210 giữa hai thời kỳ, trên ngưỡng 0,02 em
  chốt (0,0327 so với 0,0117). Nên thời kỳ cũ của cohort ngoài cũng khó hơn, giống cohort nội bộ,
  nhưng chênh nhỏ hơn nhiều (nội bộ là 0,0702 so với 0,0177).

### Ghép với đợt BN thì câu chuyện thời kỳ khép lại

Mức phạt thời kỳ **lớn** chỉ xuất hiện ở đúng một chỗ: cohort nội bộ, không gian accessory nhiều chiều,
phạt L2. Đổi bất cứ thứ gì trong ba thứ ấy thì nó tụt xuống dưới 0,04: đổi sang L1 (đợt AY, +0,0218),
đổi sang không gian 30 cột (đợt BN, +0,0000), hay đổi sang cohort ngoài (đợt này, +0,0245 tới +0,0307).

## Đợt BP, đêm thứ mười ba: hai luật còn thiếu, và spectinomycin hóa ra hoàn hảo

Chốt trước ở `PREREGISTRATION_BP.md`. Sáu dự đoán, **một trượt** (BP4); BP2 đã khai trước là được
thông tin sẵn. Script `part_bp.py`.

**Luật v2** đổi đúng hai chỗ: thêm SPT cho allele có `Subclass` chứa STREPTOMYCIN và gốc họ là `aadA`
hoặc `ant(3'')` (bảy allele: `aadA1`, `aadA2`, `aadA5`, `aadA7`, `aadA12`, `aadA16`, `aadA22`), và
siết AZM còn `Subclass` chứa AZITHROMYCIN hoặc ERYTHROMYCIN (bỏ `estX-3`, vốn là TYLOSIN).

| thuốc | ô có nhãn | kháng | bỏ sót v1 | bỏ sót v2 | báo nhầm v1 | báo nhầm v2 |
|---|---|---|---|---|---|---|
| spectinomycin | 264 | 16 | **16** | **0** | 0 | **0** |
| azithromycin | 1.342 | 3 | 0 | 0 | 7 | **4** |

- **BP1 đạt tuyệt đối:** luật spectinomycin báo nhầm **0 ô** trên 248 ô nhạy. Trong 264 bộ gen có nhãn
  spectinomycin, **đúng 16 bộ mang `aadA` hoặc `ant(3'')`, và cả 16 là 16 bộ kháng**. Luật gọi đúng
  từng ô một.
- **BP2 đạt** (16 ô bỏ sót xuống 0), **BP3 đạt** (báo nhầm azithromycin 7 xuống 4, không thêm bỏ sót),
  **BP5 đạt** (8 trên 8 serovar giảm hoặc giữ nguyên; Infantis giảm 15 ô, Heidelberg 3, Kentucky 1),
  **BP6 đạt** (cột streptomycin không đổi một ô nào).
- **BP4 trượt vì định nghĩa của chính em:** tập "mười sáu thuốc" của đợt BA **không chứa**
  spectinomycin (nó bị loại vì khi ấy không có luật), nên trên tập ấy ô sai chỉ giảm 3. Tính cả
  spectinomycin thì giảm **19 ô**, từ 297 xuống 278.

### Phải nói kèm

Hai sửa này **do kết quả của đợt AW gợi ra**, nên phần lợi là chặn trên, không phải ước lượng không
thiên lệch. Phần có thông tin thật là chi phí báo nhầm, và nó bằng **không**: đó là chỗ em không thể
biết trước. Spectinomycin chỉ có nhãn chữ, không có ô nguồn MIC, nên không kiểm được ngưỡng của phòng
ghi.


---

## Đợt BX, đêm thứ mười sáu: chỗ lệch giữa hai phiên bản chú giải là lô, không phải phần mềm gọi thêm gene

Chốt trước ở `PREREGISTRATION_BX.md`. Bốn dự đoán, **hai trượt** (BX3, BX4). Kiểm nhất quán: ra lại đúng 144 trên
2.246 và 29 trên 272 bộ gen có ô sai của đợt BJ.

| serovar | 4.2.5: bộ gen, tỉ lệ có ô sai, allele trung bình | 4.2.7: bộ gen, tỉ lệ có ô sai, allele trung bình |
|---|---|---|
| Anatum | 328; 0,0732; 0,55 | 21; **0,2857**; 3,43 |
| Heidelberg | 267; 0,0562; 4,24 | 76; 0,1053; 4,50 |
| Infantis | 288; 0,1354; 2,72 | 43; 0,0930; 2,33 |
| Kentucky | 169; 0,0533; 2,30 | 81; 0,0617; 2,54 |
| Montevideo | 205; 0,0878; 1,38 | 14; **0,3571**; 1,43 |
| Newport | 329; 0,0122; 2,47 | 18; 0,0556; 1,33 |
| Saintpaul | 320; 0,0469; 2,81 | 18; 0; 2,28 |
| Enteritidis | 340; 0,0588; 0,54 | 1; 0; 1,00 |

- **BX1 đạt.** Phân tầng theo serovar, tỉ số chênh Mantel Haenszel **1,715** (thô 1,742).
- **BX2 đạt.** Báo nhầm chiếm 0,857 ô sai ở 4.2.7 (36 trên 42), 0,598 ở 4.2.5 (143 trên 239).
- **BX3 trượt.** Chỉ có **ba** allele chỉ của 4.2.7 (`mrx(A)` và hai đột biến lệch khung của `ramR`), mỗi allele một
  bộ gen; bỏ chúng đi tỉ lệ vẫn 0,1066.
- **BX4 trượt.** Trong cùng serovar, 4.2.7 chỉ mang thêm **0,198** allele mỗi bộ gen; con số 0,887 thô là do thành
  phần serovar.

**Đọc theo luật đã chốt, và vì sao em không giữ được nó.** Luật chốt trước nói BX1 đạt cộng BX3 trượt nghĩa là
"chênh nằm ở allele cả hai bản đều biết, tức độ nhạy gọi khác nhau; phải chú giải lại". Nhưng BX4 trượt rút mất tiền
đề ấy: trong cùng serovar bản mới chỉ gọi thêm 0,2 allele, quá ít để gánh một tỉ số chênh 1,7. Cách đọc em tin: nhãn
4.2.7 đánh dấu **một lô** mà kiểu hình trái với gene. Phần làm sau (`HẬU NGHIỆM` trong console): 36 ô báo nhầm nằm
trên 24 bộ gen, 13 ô là streptomycin, 10 trong số ấy do `aadA1`, vốn hay cho mức kháng streptomycin thấp dưới ngưỡng;
nên rất có thể đây là chuyện đo và ngưỡng của lô ấy. Danh sách ở `bx_bao_nham_4_2_7.csv`.

**Việc này đổi gì.** Việc treo số 13 (chú giải lại bằng một phiên bản) vẫn nên làm cho sạch, nhưng gần như chắc nó
**không** xóa được chỗ chênh. 24 bộ gen kia nên được hỏi cùng lúc với danh sách gửi phòng thí nghiệm.

---

## Đợt CB, đêm thứ mười bảy: khi đổi serovar, chuông kêu đúng ở hai serovar mô hình hỏng, nhưng phép Spearman không qua

Chốt trước ở `PREREGISTRATION_CB.md`. Ba dự đoán, **một trượt** (CB2).

| serovar giữ lại | bất đồng nền | bất đồng triển khai | tỉ số | mức phạt serovar |
|---|---|---|---|---|
| Infantis | 0,0013 | 0,0203 | **16,3** | **+0,0273** |
| Heidelberg | 0,0040 | 0,0127 | **3,2** | **+0,0119** |
| Anatum | 0,0023 | 0,0043 | 1,9 | −0,0004 |
| Newport | 0,0029 | 0,0024 | 0,8 | 0,0000 |
| Saintpaul | 0,0033 | 0,0015 | 0,5 | −0,0004 |
| Enteritidis | 0,0028 | 0,0009 | 0,3 | +0,0009 |
| Kentucky | 0,0030 | 0 | 0 | 0 |
| Montevideo | 0,0027 | 0 | 0 | 0 |

Gộp: tỉ số 1,941. Tổng ô sai: mô hình bỏ serovar 228, chia ngẫu nhiên 152, luật 160.

- **CB1 đạt** (1,941).
- **CB2 trượt:** Spearman 0,366. Sáu trên tám serovar có mức phạt bằng hoặc gần 0, nên thứ tự của chúng là nhiễu.
- **CB3 đạt:** Infantis vừa có mức phạt lớn nhất vừa có mức tăng bất đồng lớn nhất.

**Đọc.** Chuông mang sang được kiểu dịch chuyển serovar theo nghĩa quan trọng nhất: nó kêu to nhất đúng ở hai serovar mô hình hỏng
(Infantis gấp 16, Heidelberg gấp 3). Nhưng phép thống kê em chốt trước trượt, vì có quá ít thứ để xếp hạng, và Anatum kêu gấp 1,9
mà không có mức phạt nào, tức một lần kêu nhầm. Em ghi đúng như vậy, không đổi phép đo sau khi nhìn.


---

## Đợt CC, đêm thứ mười tám: với nhãn của bài báo, mô hình học thắng luật ở amoxicillin clavulanate

Chốt trước ở `PREREGISTRATION_CC.md`. Bốn dự đoán, **ba trượt** (CC2, CC3, CC4).

| năm thuốc gộp, 1.167 bộ gen | ca dương | luật: bỏ sót, báo nhầm | L1 accessory ở 0,5 | L1 30 họ ở 0,5 |
|---|---|---|---|---|
| nhãn dự án (chỉ R) | 519 | 22, 2 | 53, 11 | 30, 1 |
| nhãn bài báo (gộp trung gian) | 606 | 104, 2 | 69, 25 | 43, 6 |
| trong đó AUG, nhãn bài báo | 139 | **73, 0** | **7, 11** | **5, 5** |

- **CC1 đạt:** với nhãn bài báo luật bỏ sót 104 so với 22.
- **CC2 trượt, và vì phép so em chọn hỏng:** ở AUG luật chỉ gọi 66 bộ gen trong khi có 139 ca dương, nên ở ngân sách của luật mọi phương
  pháp đều bỏ sót ít nhất 73. Mô hình ra đúng 73.
- **CC3 trượt:** tổng lỗi ở 0,5, luật 106, L1 accessory 94.
- **CC4 trượt,** cũng vì ngân sách: 112,7 so với 104; ở 0,5 thì mô hình họ gene chỉ 43 bỏ sót và 6 báo nhầm.

**Đọc theo luật đã chốt, và vì sao em không giữ được nó.** Luật chốt nói CC2 và CC4 cùng trượt thì kết luận đứng với cả hai cách định nghĩa
nhãn. Nhưng hai phép ấy trượt vì thước đo suy biến, lỗi thiết kế của em: khi luật gọi ít hơn số ca dương thì phép so ở ngân sách của luật
không bao giờ cho mô hình thắng. Ở ngưỡng 0,5, cả hai mô hình thắng luật, gần như trọn nhờ AUG.

**Phần làm sau khi chấm, và một đoán sai nữa của em.** Em đoán ca trung gian AUG mang `blaTEM`: chỉ 2 trên 68. Thật ra **64 trên 68** mang
`blaCARB` (68 trên 73 ô luật bỏ sót), so với 5 bộ gen nhạy mang nó. Enzym CARB bị clavulanate ức chế nên cho mức trung gian, và danh mục
AUG cố ý không ánh xạ nó. Thêm `blaCARB` vào AUG thì với nhãn bài báo luật còn 36 bỏ sót và 7 báo nhầm, tổng 43, thấp hơn 49 và 94. Vậy mô
hình không học được thứ gì bảng tra không có; nó học `blaCARB` dưới một định nghĩa nhãn đếm cả trung gian. Phần này làm trên cùng dữ liệu,
nên phải kiểm ngoài mẫu (đêm sau, cohort ngoài).

---

## Đợt CE, đêm thứ mười tám: báo nhầm streptomycin là chuyện ngưỡng của nhãn chữ

Chốt trước ở `PREREGISTRATION_CE.md`. Ba dự đoán, **không trượt**.

1.438 bộ gen có nhãn streptomycin (732 từ MIC, 706 từ chữ); luật gọi kháng 631; báo nhầm 56, bỏ sót 33.

- **CE1 đạt:** 50 trên 56 ô báo nhầm (89 phần trăm) có nhãn từ chữ.
- **CE2 đạt:** trong 24 ô báo nhầm có MIC ghi được, 21 mang MIC 16 hoặc 32, riêng 32 là 18 ô.
- **CE3 đạt:** khi luật gọi kháng, nhãn chữ nói nhạy ở 24,6 phần trăm, nhãn MIC chỉ 1,4 phần trăm.

**Đọc.** Phòng thí nghiệm ghi "nhạy" cho những bộ gen có MIC 32, mức mà chính ngưỡng MIC của dự án gọi kháng: họ dùng một ngưỡng cao hơn.
Allele gây báo nhầm là `aadA1` (41), `aph(3'')-Ib` và `aph(6)-Id` (12 mỗi loại). Dòng `aadA` vào streptomycin đứng; nhãn chữ streptomycin thì
phải ghi kèm chuẩn và năm, và khi có cả chữ lẫn MIC nên ưu tiên MIC. 13 ô báo nhầm streptomycin của lô 4.2.7 (đợt BX) nằm trong chuyện này.

---

## Đợt CG, đêm thứ mười chín: sai số của luật dồn vào nhãn chữ ở cả chín thuốc chính, nhưng không mạnh bằng streptomycin

Chốt trước ở `PREREGISTRATION_CG.md`. Ba dự đoán, **một trượt** (CG1).

15.966 ô có nhãn (11.092 nhãn MIC, 4.874 nhãn chữ). Gộp chín thuốc: tỉ lệ báo nhầm khi luật gọi kháng 0,0563 ở nhãn chữ so với 0,0292 ở nhãn
MIC (gấp 1,93); tỉ lệ bỏ sót 0,0356 so với 0,0219 (gấp 1,63). Mạnh nhất ở gentamicin (22 trên 77 lời gọi kháng trên nhãn chữ là báo nhầm,
so với 17 trên 221 ở nhãn MIC) và chloramphenicol (7 trên 57 so với 1 trên 48); ngược chiều ở nalidixic acid.

- **CG1 trượt sát:** gấp 1,93, dưới ngưỡng gấp đôi.
- **CG2 đạt:** gấp 1,63.
- **CG3 đạt sát:** 5 trên 9 thuốc, trong đó cefoxitin gần như hòa (0,0370 so với 0,0367).

**Đọc.** Chuyện của streptomycin là chuyện chung theo hướng, không theo độ lớn: ô luật sai trên nhãn chữ nhiều gấp chừng hai lần trên nhãn MIC.
Một cách soát nhãn rẻ cho cohort ngoài: ô nào luật bất đồng với nhãn chữ thì tìm MIC trước khi tin nhãn.

---

## Đợt CI, đêm thứ mười chín: tính trung gian là kháng thì luật cũng thua ở cohort ngoài, và cũng vì AUG

Chốt trước ở `PREREGISTRATION_CI.md`. Ba dự đoán: **CI1 trượt**; **CI2 và CI3 rỗng do cách dựng**, không tính là phép thử.

Nhãn gộp trung gian dựng lại từ bảng thô (chữ phòng thí nghiệm trước, rồi MIC theo ngưỡng nhạy CLSI). Gộp chín thuốc: luật 207 bỏ sót và 95 báo
nhầm, tổng **302**; L1 trên 30 họ gene 170 và 81, tổng **251**. Với nhãn dự án: luật 157, mô hình 150. Chỗ chênh gần như trọn ở AUG: nhãn gộp
đưa vào 1.410 bộ gen có MIC AUG mà nhãn dự án không dùng, và luật bỏ sót **108 trên 270** ca dương, mô hình 53.

- **CI1 trượt.** Mô hình hơn luật với nhãn gộp trung gian ở cả cohort ngoài.
- **CI2 và CI3 rỗng, lỗi thiết kế của em.** Trên các ô có cả hai nhãn, hai nhãn trùng nhau theo cách dựng (chỉ ô trung gian là khác, và ô ấy vốn
  trống ở nhãn dự án), nên "0 ô đổi nhãn" và "bỏ sót không đổi" là chắc chắn từ trước. Em đếm chúng vào tổng nhưng không vào phép thử thật.

**Phần làm sau khi chấm.** 108 ca dương AUG luật bỏ sót: 93 có MIC 16 (trung gian), 15 có MIC 32; 93 mang `blaTEM`, 17 mang `blaHERA`, chỉ 1 mang
`blaCARB`; 83 là Saintpaul, 19 là Heidelberg. Nên ở cohort ngoài, ca trung gian AUG gắn với `blaTEM` (ở Saintpaul), còn ở cohort nội bộ gắn với
`blaCARB`. Nhưng `blaTEM` không phải dấu sạch ở đây: 199 bộ gen âm tính cũng mang nó.

**Đọc.** Sự phụ thuộc vào định nghĩa nhãn không riêng Typhimurium: ở cả hai cohort, tính trung gian là kháng thì AUG cần một luật khác (CARB hoặc
TEM cho mức trung gian), và danh mục cố ý không có luật ấy. Kết luận trung tâm phải luôn đi kèm định nghĩa nhãn.

## Đợt CJ, đêm thứ hai mươi: lời gọi chỉ dựa trên gene một phần thì hiếm; một đầu mối nhỏ ở gene cụt giữa contig (tiêu đề sửa trong đêm)

Chốt trước ở `PREREGISTRATION_CJ.md`. Một dự đoán, **CJ1 trượt**. Script `part_cj.py`, bảng `cj_hau_to.csv`.

Luật mức allele gọi kháng ở 3.446 ô có nhãn, chín thuốc, cả hai cohort. 36 ô chỉ dựa trên lời gọi có hậu tố một phần, và trong đó có **5 báo
nhầm** (0,1389), so với 125 trên 3.410 ô có lời gọi trọn (0,0367); tỉ số chênh 4,24, p Fisher 0,010 (mô tả, không phải dự đoán).

- **CJ1 trượt:** em đoán nhiều nhất 3 báo nhầm, thực tế 5.
- **Phần làm sau, tách theo hậu tố.** `PARTIAL_END_OF_CONTIG` (gene vắt qua đầu contig): 2 báo nhầm trên 32 ô (0,0625), gần mức chung. `PARTIAL`
  (gene cụt giữa contig): **3 trên 4** ô là báo nhầm, hai ô `sul2` cụt với sulfisoxazole và một ô `tet(B)` cụt với tetracycline; ô thứ tư, một
  `tet(B)` cụt khác, đúng là kháng. Hướng ấy khớp với cơ chế (gene bị cắt giữa chừng thường mất chức năng, gene chỉ bị bản lắp ráp cắt đôi thì
  không), nhưng bốn ô là quá ít để gọi là phát hiện, và em tách nhóm sau khi đã thấy kết quả.
- 28 trong 36 ô là `blaCMY` vắt đầu contig, và chúng gần như luôn kháng ở cả bốn thuốc beta lactam; một bộ gen ngoài (192955.103) kháng AMP, AUG, AXO
  mà nhãn FOX nhạy, nên ô báo nhầm FOX ấy giống chuyện ngưỡng cefoxitin hơn là gene hỏng.
- Sự thật đếm được trước khi chạy: không ô luật gọi kháng nào chỉ dựa trên `MISTRANSLATION` hay `HMM`, nên quy tắc A5 không đổi lời gọi nào.

**Đọc theo luật đã chốt (sửa trong đêm sau phản biện độc lập).** Luật đã chốt nói: CJ1 trượt thì báo các ô theo gene và đề xuất nhánh **bỏ mọi lời gọi
chỉ một phần, giữ `POINT`**. Trên chính dữ liệu này nhánh ấy bớt 5 báo nhầm nhưng thêm **31 bỏ sót** (31 trong 36 ô ấy là kháng thật), nên em không đề xuất
nó. Bản đầu của mục này đề xuất một nhánh hẹp hơn, chỉ bỏ `PARTIAL` giữa contig (bớt 3 báo nhầm, thêm 1 bỏ sót), và gắn nhãn "theo luật đã chốt"; sai,
nhánh hẹp ấy chọn sau khi thấy bốn ô. Nó chỉ là một đầu mối làm sau, chờ cohort thứ ba.
