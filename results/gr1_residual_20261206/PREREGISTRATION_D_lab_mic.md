# Chốt trước, Phần D: nhãn đo thật của cohort ngoài có thể nhiều gấp mấy lần

Viết đêm 06/12/2026, sau Phần A và trong lúc Phần B đang chạy. Chỉ dùng tệp đã có trong máy:
`results/gr1_evidence_20261129/external_amr_raw.csv` (tải ngày 29/11).

## Vì sao có Phần D
Khi kiểm lại slide 10 của deck 54 (luật AUG trên cohort ngoài, trong đó có 305 bộ gen Saintpaul), em
thấy nó mâu thuẫn bề ngoài với câu của ngày 29/11 "Saintpaul không có một nhãn lab nào". Kiểm bảng
thô: Saintpaul có **4.614 bản ghi `Laboratory Method`, toàn bộ là broth dilution có MIC**, nhưng cột
`resistant_phenotype` trống ở cả 4.614 bản ghi. `judge_evidence.py` và `evidence_followup.py` chỉ giữ
bản ghi có `resistant_phenotype` là `Resistant` hoặc `Susceptible`, nên mọi MIC đo thật mà không kèm
chữ S hay R đều bị bỏ.

## Đã biết trước khi viết
1. Số bản ghi lab theo serovar và số có kiểu hình: Anatum 5.006 và 2.193; Enteritidis 5.052 và 1.538;
   Heidelberg 5.238 và 844; Infantis 3.229 và 1.773; Kentucky 6.062 và 2.539; Montevideo 1.732 và 311;
   Newport 2.303 và 1.220; Saintpaul 4.614 và 0. Tức khoảng 31 phần trăm bản ghi lab có kiểu hình.
2. Riêng AUG (từ deck 54): 1.451 bộ gen có MIC lab duy nhất; xếp theo CLSI ra 1.235 S, 82 I, 134 R;
   luật `blaCMY` bắt 120 trên 134 ca R, báo nhầm 2.
3. CHƯA xem MIC lab của bất kỳ thuốc nào khác, chưa xem bảng (dấu, giá trị) so với kiểu hình.

## D0. Học breakpoint từ chính dữ liệu, không lấy từ trí nhớ
- Dùng các bản ghi lab có **cả** MIC (mg/L) **và** kiểu hình S, I hoặc R, cho 10 thuốc của dự án
  (AMP, AUG, AXO, CHL, FIS, FOX, TET, CIP, NAL, GEN).
- Với mỗi thuốc: cận của MIC theo dấu (`=` thì bằng; `<=` thì không quá; `<` thì không quá một nửa;
  `>` thì từ gấp đôi; `>=` thì từ đó). `S_max` = giá trị lớn nhất mà bản ghi `=` hoặc `<=` được gọi
  S; `R_min` = cận dưới nhỏ nhất của bản ghi được gọi R. Nếu một giá trị có cả S lẫn R thì lấy theo
  đa số và ghi lại số bản ghi ngược.
- Xếp lớp: R nếu cận dưới từ `R_min`; S nếu cận trên không quá `S_max`; I nếu nằm hẳn giữa; còn lại
  bỏ (không xác định).
- **Điều kiện dùng:** trên chính các bản ghi có cả hai, lớp suy ra phải trùng kiểu hình ghi sẵn ở ít
  nhất 99 phần trăm bản ghi S và R. Thuốc nào không đạt thì **không** suy nhãn cho thuốc đó.
- Dự đoán: đạt ở ít nhất 8 trên 10 thuốc. Thuốc em ngờ nhất là CIP (breakpoint Salmonella đã đổi).

## D1. Độ phủ
Số bộ gen có nhãn đo thật (R hoặc S; I bỏ, như cách làm 29/11) theo thuốc và theo serovar, trước
(chỉ kiểu hình ghi sẵn) và sau (thêm nhãn suy từ MIC). Ô có cả hai nguồn thì giữ kiểu hình ghi sẵn.
- Dự đoán: tăng ít nhất gấp đôi ở ít nhất 5 trên 7 thuốc chính.

## D2. Luật tra catalog trên nhãn mới
Cùng luật và cùng ma trận họ gene mà `evidence_followup.py` dùng (`cohort.load("family")`,
`canon.FAM_DRUG`). Báo tỉ lệ bỏ sót và báo nhầm theo thuốc trên ba tập: (a) ô đã có nhãn lab từ
29/11; (b) ô **mới** có nhãn; (c) riêng Saintpaul.
- Dự đoán: trên tập (b), tỉ lệ bỏ sót trung bình 7 thuốc không quá 0,10 và báo nhầm không quá 0,03.
  FIS dùng ma trận đã vá `sul` nếu `cohort.load` trả về bản đó; nếu không thì báo FIS riêng.
- Nếu (b) tệ hơn (a) rõ rệt (bỏ sót gấp đôi trở lên) thì nhãn suy từ MIC đáng ngờ và không được gộp.

## D3. Nhãn máy so với nhãn đo mới
Trong các ô mới có nhãn: tỉ lệ nhãn máy (`external_labels_machine.csv`) trùng nhãn đo, theo thuốc.
- Dự đoán: CHL và GEN dưới 0,85, các thuốc khác từ 0,93 (lặp lại hình ảnh ngày 29/11).

## D4. Chạy lại đường cong mở rộng cohort trên nhãn đo đầy đủ (nếu mã chạy được trên máy này)
`code/gr1_reads/rerun_scaling_lab.py` chạy lại `run_scaling` của 18/11 với bảng nhãn lab. Em thay
bảng đó bằng bảng mở rộng, **không sửa mã gốc**, ghi sang thư mục mới.
- Ngày 29/11 chỉ còn 24 ô đủ lực, tối đa khoảng 557 bộ gen mỗi ô, và kết luận "thu thêm bộ gen là
  vô ích" bị ghi là không còn chỗ dựa.
- Dự đoán: số ô đủ lực tăng lên ít nhất 32. Về chiều của đường cong em **không** dự đoán.

## Không được nói
- Nhãn suy từ MIC là nhãn đo thật qua một phép xếp lớp do em dựng; nó không phải kiểu hình do phòng
  thí nghiệm ghi. Mọi bảng phải tách hai nguồn.
- Không gộp mức I vào R ở cohort ngoài.

---

## Ghi thêm trước khi chạy D4 (sau khi đã có D0 tới D3)
Đã thấy: D0 theo thuật toán chốt trước đạt 9 trên 10 thuốc nhưng học ra `S_max` bằng 16 cho AUG, CHL,
FOX và 8 cho GEN, vì có 6 bản ghi mức trung gian được người nộp ghi là Susceptible. Đó là lỗi của thuật
toán em viết (lấy giá trị S lớn nhất), không phải của dữ liệu. Biến thể CLSI khớp mọi bản ghi còn
lại; AUG trượt ngưỡng 0,99 ở biến thể CLSI (0,9854, 3 bản ghi lệch) nên **không** được suy nhãn.
- D4 dùng bảng nhãn biến thể CLSI (`external_labels_lab_plus_mic_clsi.csv`): bảo thủ hơn, AUG giữ
  430 nhãn cũ. Đây là lựa chọn làm sau khi thấy D0, ghi rõ để khỏi bị đọc như chốt trước.
- Chạy hai lần, mã `run_scaling.py` và `summarise.py` không sửa: (i) ma trận họ NDARO như 18/11 và
  29/11 (FIS vẫn mang lỗ hổng `sul`), cả hai không gian họ và thô; (ii) ma trận họ thống nhất của
  20/11 (`unified_family_amr.csv`, 2.518 bộ gen), chỉ không gian họ.
- Phép đọc giữ như 18/11: P1 (tất cả trừ 700 dưới 0,02), P2 (K 7 trừ K 1 từ 0,05 ở ngân sách 200),
  mô hình học trừ luật, P4. Thêm P1' của 29/11 (tất cả trừ 175) để so.
- Dự đoán duy nhất: số ô đủ lực từ 32 trở lên. Em không dự đoán chiều nào khác.
