# Đính chính cho `results/SUMMARY_20261129_VI.md` (viết 06/12/2026)

## 1. Mục 3, streptomycin nội bộ: báo nhầm 38 là sai, con số đúng là 7

Bảng mở đầu mục 3 ghi "dự đoán chính thức của NARMS bắt 124, bỏ sót 29, báo nhầm 38" trên 1.167 bộ
gen nội bộ. Token `S` của cột `Resistance Pattern` **không xuất hiện ở bộ gen nào** thuộc 2020, 2021,
2022 (0 trên 295), trong khi 31 bộ gen của ba năm đó mang gene STR và cột dự đoán chính thức của NARMS
vẫn ghi S cho chúng. Tức streptomycin ngừng được đo hoặc ngừng được báo từ 2020, và 31 bộ gen đó bị
tính thành báo nhầm.

| | cả 8 năm (như đã báo) | chỉ 2015 tới 2019 |
|---|---:|---:|
| n | 1.167 | 872 |
| bắt đúng | 124 | 124 |
| bỏ sót | 29 | 29 |
| báo nhầm | 38 | **7** |
| tỉ lệ báo nhầm | 0,0375 | **0,0097** |

Tỉ lệ kháng theo tổ hợp gene cũng đổi: `aph(3'')-Ib` cộng `aph(6)-Id` 0,773 thành **0,981** (51 trên
52); `aadA2` một mình 0,797 thành **0,981** (51 trên 52); `ant(3'')-Ia` 0,667 thành 0,857.

Hệ quả. (a) Câu "nội bộ thì luật hỏng cả hai chiều" phải rút lại ở chiều báo nhầm; nội bộ luật chỉ bỏ
sót. (b) Câu "nội bộ hai nhóm ngang nhau, 0,80 và 0,77" ở chốt trước S4 của `gr1_str_20261129` dựa
trên cùng lỗi; S4 vẫn đạt, nhưng lý do viết trong đó không còn đúng. (c) Mô hình hồi quy logistic 71
allele cho STR (bắt 92, bỏ sót 61, báo nhầm 29, deck 53 slide 9) huấn luyện với 295 bộ gen không đo
bị coi là nhạy, nên con số đó không dùng được và phải chạy lại trên 2015 tới 2019.

## 2. Mục 1, "Saintpaul không có một nhãn lab nào"

Đúng với cột `resistant_phenotype`, nhưng Saintpaul có **4.614 bản ghi `Laboratory Method`, toàn bộ
là broth dilution kèm MIC**, chỉ không kèm chữ S hay R. `judge_evidence.py` và `evidence_followup.py`
lọc `resistant_phenotype.isin(["Resistant","Susceptible"])` nên bỏ hết. Trên toàn cohort ngoài có
19.210 bản ghi như vậy, thuộc 1.656 bộ gen.

Xếp lớp theo CLSI (Phần D ngày 06/12), số bộ gen có nhãn đo thật:

| thuốc | như báo 29/11 | thêm MIC |
|---|---:|---:|
| AMP | 826 | 2.275 |
| CHL | 823 | 2.253 |
| TET | 823 | 2.264 |
| AXO | 505 | 1.954 |
| FOX | 494 | 1.933 |
| FIS | 423 | 1.761 |
| AUG | 430 | 430 (không đạt ngưỡng đối chiếu, giữ nguyên) |

Câu "số bộ gen có nhãn lab theo thuốc: AMP 826, CHL 823, ... AUG 430, FIS 423 (trên 2.675)" vì vậy
phải đọc là *số bộ gen có nhãn lab kèm chữ S hoặc R*. Tỉ lệ ô chỉ có nhãn máy: 75,9 phần trăm thành
**33,2 phần trăm**. Kết luận E1 (nhãn đang dùng lẫn dự đoán máy) **không đổi**, vì nhãn đang dùng vẫn
lấy từ cột kiểu hình; cái đổi là **có bao nhiêu nhãn đo thật để thay vào**.

## 3. Mục 1, E2: "máy trùng lab 0,677 ở CHL và 0,638 ở GEN"

Hai con số đó gần như toàn bộ đến từ các bộ gen có kiểu hình đo bằng **agar dilution** hoặc disk
diffusion. Trên nhãn suy từ MIC broth dilution của cùng cohort, máy trùng nhãn đo **0,9993 ở CHL** và
**0,973 ở GEN**. Chi tiết CHL theo serovar (ô máy gọi kháng mà lab gọi nhạy): Anatum 131 trên 181 ô
có kiểu hình, nhưng 0 trên 163 ô MIC; Enteritidis 77 so với 1; Infantis 32 so với 0; Newport 18 so
với 0. Luật tra gene đứng về phía lab ở cả hai tập.

Câu đúng: *mô hình của BV BRC lệch mạnh so với một nhóm khoảng 250 bộ gen có kiểu hình agar dilution
hoặc disk, và khớp gần như hoàn hảo với MIC broth dilution của cùng cohort.* Vì sao thì chưa biết.

## 4. Mục 4, đường cong mở rộng cohort

"Thu thêm bộ gen là vô ích không còn chỗ dựa: không đủ bộ gen có nhãn đo thật để đo" nay đo được. Với
nhãn mở rộng và chú giải thống nhất (34 ô đủ lực, tối đa 1.626 bộ gen huấn luyện): AP phẳng từ 175 bộ
gen (0,951 lên 0,954, P1 đạt), tỉ lệ bỏ sót cần khoảng 700 bộ gen (0,211 xuống 0,065) rồi đứng yên.
Xem `gr1_scaling_labmic_20261206/`.
