# Chốt trước, đợt AM: sửa một lỗi của đợt AK, rồi lặp lại trên nửa nhãn đã bị loại oan (08/12/2026, đêm thứ năm)

## Lỗi em vừa tìm ra

Đợt AK (đêm thứ tư) loại toàn bộ nhóm nhãn `kieu_hinh` của cohort ngoài với lý do "75,9 phần trăm
nhóm ấy là dự đoán của một mô hình XGBoost". **Câu đó sai.** Em đã đọc lại mã dựng bảng:

- `code/gr1_reads/evidence_followup.py` dòng 16 tới 23: `external_labels_lab.csv` chỉ lấy bản ghi có
  `evidence` khác `Computational Method` và có chữ `Resistant` hoặc `Susceptible`. Tức là **kiểu
  hình do phòng thí nghiệm ghi**.
- `code/gr1_residual/part_d.py` dòng 152: `src = where(lab_ph.notna(), "kieu_hinh", where(ymic.notna(), "MIC", ""))`.
  Tức `kieu_hinh` = ô đã có kiểu hình lab ghi sẵn, `MIC` = ô chưa có chữ S hay R nhưng có nồng độ
  đo thật, em tự xếp lớp theo CLSI.

Con số 75,9 phần trăm của đính chính 29/11 là tỉ lệ ô **của bảng nhãn cũ**
(`seqgraph_data/external_labels.csv`) chỉ có nhãn máy. Bảng `external_labels_lab_plus_mic_clsi.csv`
**không chứa một nhãn máy nào**: cả hai nguồn đều là phòng thí nghiệm. Em đã gắn nhầm con số của
bảng này sang bảng kia.

Hậu quả: đợt AK không sai về số (nó chạy đúng trên nửa `MIC`), nhưng nó **bỏ oan một nửa cohort**
và mô tả sai cái nó bỏ. Sáu chỗ mang câu sai: `PREREGISTRATION_AK.md` dòng 13,
`PREREGISTRATION_AL.md` dòng 28, `SUMMARY_VI.md` dòng 483, `DEM_20261208_VI.md` dòng 208,
`part_ak.py` dòng 5, và slide 2 của deck 63 ở cả hai thứ tiếng. Em sẽ ghi đính chính lên đầu từng
tệp chứ không sửa lặng lẽ, sửa slide rồi gửi lại deck.

## Câu hỏi của đợt này

Nửa `kieu_hinh` (kiểu hình do lab ghi, 6.446 ô, gom từ nhiều phòng và nhiều phương pháp, kể cả
nhóm agar dilution) có cho cùng hiện tượng như nửa `MIC` không: ô luật bỏ sót dồn vào bộ gen trống
họ gene, và mức nền "kháng mà trống họ gene" quanh một phần trăm?

## Những gì em đã biết trước khi chạy

- Đêm 06/12, mục D2 (danh mục **gốc**, bảy thuốc chính): nửa `kieu_hinh` có 633 ô kháng, luật bỏ sót
  21 (0,033), báo nhầm 20; nửa `MIC` có 1.510 ô kháng, bỏ sót 33, báo nhầm 51.
- Đợt AK trên nửa `MIC`, sáu thuốc: 17 trên 33 ô bỏ sót (51,5 phần trăm) thuộc bộ gen trống họ gene;
  9 trên 805 bộ gen có kháng mang 0 họ (1,12 phần trăm).
- Em **chưa** đếm bộ gen trống họ gene nào trong nửa `kieu_hinh`, chưa biết 21 ô bỏ sót ấy thuộc
  bộ gen nào, serovar nào, năm nào.

## Định nghĩa, chốt trước khi chạy

- Bảng nhãn: `results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv`; nguồn từng ô:
  tệp `..._clsi_source.csv` cùng thư mục. Ma trận họ: 30 cột của
  `results/gr1_reannot_20261120/unified_family_amr.csv`, `cohort == external`. Tập bộ gen: giao của
  ba bảng như `K.load_external()` (2.518 bộ gen).
- **Nửa `kieu_hinh`** = ô có nguồn `kieu_hinh` và nhãn không rỗng. **Nửa `MIC`** = ô có nguồn `MIC`.
- Thuốc: sáu thuốc chung AMP, AXO, CHL, FIS, FOX, TET cho mọi con số gộp. AUG chỉ có ở nửa
  `kieu_hinh` nên báo riêng, không gộp.
- **Luật** = danh mục sửa 08/12 (bỏ `blaHERA` khỏi AXO, bỏ `gyrA` khỏi CIP, bỏ `aph` khỏi GEN, thêm
  `ant` vào GEN), suy bằng `K.revise(K.audit(X, Y, FAM_DRUG), FAM_DRUG)` trên cả cohort ngoài như
  mọi đợt trước.
- **Bộ gen trống họ gene** = tổng 30 cột bằng 0.
- **Bộ gen có kháng trong một nửa** = có ít nhất một ô kháng thuộc nửa ấy, trong sáu thuốc.
- **Tỉ lệ kháng của serovar** cho một ô = tỉ lệ kháng thuốc ấy trong cùng serovar, tính trên các ô
  cùng nửa nguồn, bỏ chính bộ gen đang xét.
- **Gộp** = cộng ô trên sáu thuốc rồi chia. Khoảng tin cậy Wilson 95 phần trăm.

## Dự đoán, viết trước khi chạy

**AM1.** Trên nửa `kieu_hinh`, từ một nửa số ô mà luật bỏ sót thuộc bộ gen trống họ gene. Tin chừng
60 phần trăm. *Dự đoán chính, bản sao của AK2.*

**AM2.** Đặt các ô ấy sang một bên thì tỉ lệ bỏ sót của luật trên nửa `kieu_hinh` giảm ít nhất một
phần ba. Tin chừng 60 phần trăm.

**AM3.** Trong các bộ gen có kháng của nửa `kieu_hinh`, tỉ lệ mang 0 họ gene nằm giữa 0,5 và 4 phần
trăm. Tin chừng 65 phần trăm.

**AM4.** Tỉ lệ ấy **cao hơn** 1,12 phần trăm của nửa `MIC`. Tin chừng 60 phần trăm. *Vì nửa này gom
từ nhiều phòng và nhiều phương pháp hơn, em đoán nó ồn hơn. Lần trước em đoán chiều của một mức nền
và sai sáu lần, nên em ghi rõ lý do để lần này chấm được.*

**AM5.** Gộp hai nửa lại, bảng mức nền của đợt AK vẫn đứng: tỉ lệ của lô nội bộ 2015 và 2016 (15
trên 120) gấp ít nhất năm lần mức nền gộp của cohort ngoài, và tỉ lệ nội bộ 2017 tới 2022 (1 trên
128) nằm trong khoảng Wilson 95 phần trăm của mức nền gộp. Tin chừng 75 phần trăm.

**AM6.** Trên nửa `kieu_hinh`, ô không gene nằm trong serovar có tỉ lệ kháng thuốc ấy thấp hơn ô có
gene, Mann Whitney một phía p dưới 0,01. Tin chừng 65 phần trăm.

**AM7.** Nhóm agar dilution không phải nơi dồn các ô bỏ sót: dưới một nửa số ô luật bỏ sót ở nửa
`kieu_hinh` thuộc bộ gen có bản ghi `Agar dilution` cho thuốc ấy
(`gr1_evidence_20261129/external_amr_raw.csv`, cột `laboratory_typing_method`). Tin chừng 60 phần
trăm.

## Phải báo dù kết quả thế nào

- Bảng hai nửa cạnh nhau: ô kháng, ô bỏ sót, ô bỏ sót thuộc bộ gen trống họ gene, tỉ lệ bỏ sót trước
  và sau khi đặt sang một bên, bộ gen có kháng, bộ gen có kháng mà trống họ gene.
- Bảng gộp cả hai nửa, cùng các cột ấy, vì đó mới là con số đúng của cohort ngoài.
- Bảng AL (bỏ từng serovar) với tên cột đúng: "mọi nhãn lab" và "chỉ ô suy từ MIC".
- Nếu hai nửa khác nhau rõ (AM1 hoặc AM3 trượt), em phải nói ra rằng phép lặp của đợt AK chỉ đúng
  cho nửa nhãn thuần hơn, chứ không được chọn nửa nào đẹp hơn.

## Không được nói

- Không được nói đợt AK "sai". Con số của nó đúng trên nửa nó chạy. Cái sai là lý do loại nửa kia
  và câu mô tả.
- Không được gọi nửa `MIC` là "đo thật" theo nghĩa nửa kia thì không. Cả hai đều là phòng thí
  nghiệm đo; khác nhau ở chỗ ai xếp lớp: lab tự ghi S hay R, hay em áp ngưỡng CLSI lên nồng độ.
