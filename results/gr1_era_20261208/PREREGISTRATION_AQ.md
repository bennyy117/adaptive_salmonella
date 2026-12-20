# Chốt trước, đợt AQ: lô Anatum năm 2016 là thời gian hay là một nguồn nộp khác (08/12/2026, đêm thứ năm)

## Chuyện gì đang treo

Đợt AG chia cohort ngoài theo năm trong từng serovar và đo được mức phạt 0,2109, gấp gần hai lần
nội bộ. Thủ phạm là một ô: Anatum kháng tetracycline 67,9 phần trăm ở nửa sớm và 0,77 phần trăm ở
nửa muộn, mà nửa muộn gần như toàn bộ gen của **riêng năm 2016** (128 bộ gen). Em đã gọi đó là
"dịch mức nền theo thời gian" và ghi điều treo số 2: hỏi về lô ấy.

Trước khi hỏi ai, có ba bảng trên máy chưa ai dùng cho câu này: `external_meta.csv` (cột `mlst`,
`geo`), và `gr1_evidence_20261129/external_amr_raw.csv` (bản ghi thô của BV-BRC: phương pháp đo,
hãng, chuẩn đo, năm của chuẩn, mã bài báo nguồn). Nếu 128 bộ gen ấy đến từ **một nguồn nộp** với
phương pháp và khung lấy mẫu riêng, thì cái đợt AG đo là "khác nguồn", không phải "khác thời".

## Những gì em đã biết trước khi chạy

- Đợt AG: Anatum mốc 2015, nửa sớm 215 bộ gen, nửa muộn 132; huấn luyện trên nửa muộn thì mô hình
  bỏ sót cả 146 ô kháng tetracycline của nửa sớm, luật bỏ sót 4.
- Cột `geo` có giá trị ở 1.042 trên 2.675 dòng: North America 734, Oceania 265, Europe 32, Asia 11.
- Bảng thô, cả cohort: `laboratory_typing_method` có Broth dilution 30.889, Agar dilution 3.445,
  Disk diffusion 2.482; `vendor` có Thermo Fisher 23.602, Trek 7.089, Bio-Rad 1.786; cột `source` có
  hai mã bài báo (6.255 và 155 bản ghi).
- Đêm 06/12 mục D3: Anatum có 129 bản ghi chloramphenicol đo bằng **agar dilution** ghi nhạy, ở
  những bộ gen mà mô hình của BV-BRC gọi kháng. Em ghi ra vì nó khiến em nghi lô 2016 chính là nhóm
  agar dilution, và nghi ấy là thứ em đang đem ra thử.
- Em **chưa** tách bất kỳ cột nào trong các cột trên theo năm hay theo nửa sớm, nửa muộn của Anatum.

## Định nghĩa, chốt trước khi chạy

- Anatum = `serovar == "Anatum"` trong tập của `K.load_external()`. `nam` = cột `year` của
  `external_meta.csv`.
- **Lô muộn L** = Anatum có `nam == 2016`. **Nhóm sớm E** = Anatum có `nam <= 2015`. Các bộ gen
  Anatum khác (từ 2017, hoặc thiếu năm) báo số đếm rồi để ngoài.
- **Bản ghi lab của tetracycline** = dòng của `external_amr_raw.csv` có `genome_id` thuộc Anatum,
  `antibiotic == "tetracycline"`, `evidence == "Laboratory Method"`.
- **Chữ ký nguồn** của một bộ gen = bộ bốn (`laboratory_typing_method`, `vendor`,
  `testing_standard`, `testing_standard_year`) của bản ghi lab tetracycline của nó; nếu có nhiều bản
  ghi khác nhau thì ghi `nhieu`. Báo thêm cột `source`.
- Luật = danh mục sửa 08/12. Ma trận họ: 30 cột, cohort ngoài.

## Dự đoán, viết trước khi chạy

**AQ1, phép chính.** Lô muộn là **một nguồn nộp**: từ 80 phần trăm bộ gen của L (trong số có bản ghi
lab tetracycline) mang cùng một chữ ký nguồn, và chữ ký ấy chiếm dưới 20 phần trăm bộ gen của E.
Tin chừng 55 phần trăm.

**AQ2.** Chữ ký đông nhất của L có phương pháp là `Agar dilution`. Tin chừng 45 phần trăm. *Đây là
cái nghi từ mục D3 đêm 06/12. Em để dưới 50 vì nhóm agar dilution ở D3 trải trên bốn serovar.*

**AQ3.** Trong các bộ gen của L có `geo`, từ 80 phần trăm cùng một giá trị, và giá trị ấy **khác**
giá trị đông nhất của E. Tin chừng 40 phần trăm. Chỉ chấm nếu L có từ 30 bộ gen có `geo`; nếu không
thì ghi "không đánh giá được".

**AQ4.** Kiểu MLST đông nhất của L **trùng** kiểu đông nhất của E, tức cùng dòng ở mức MLST. Tin
chừng 60 phần trăm.

**AQ5.** L nghèo gene AMR toàn diện chứ không riêng `tet`: từ 80 phần trăm bộ gen của L mang 0 họ
gene, trong khi ở E không quá 35 phần trăm. Tin chừng 70 phần trăm. *Nửa sau gần như biết trước, vì
E kháng tetracycline 67,9 phần trăm.*

**AQ6.** Trên L, luật và nhãn trùng nhau ở tetracycline từ 98 phần trăm số ô. Tin chừng 85 phần
trăm. *Tức mức kháng thấp của L có thật trong bộ gen, không phải lỗi nhãn.*

**AQ7, các serovar khác.** Trong sáu serovar còn lại của đợt AG, không serovar nào có một năm đơn lẻ
chiếm từ 30 phần trăm số bộ gen **và** mang một chữ ký nguồn riêng (từ 80 phần trăm bộ gen của năm
ấy cùng chữ ký, chữ ký ấy dưới 20 phần trăm ở các năm khác). Tin chừng 55 phần trăm. *Tức Anatum
2016 là ca cá biệt.*

## Luật đọc kết quả, chốt trước

- AQ1 đạt: mức phạt 0,2109 của đợt AG phải được gọi lại là **khác nguồn nộp**, không phải khác thời
  kỳ, và em sửa câu chữ ở deck 61 cùng bản tóm tắt. Điều treo số 2 đổi từ "hỏi về lô ấy" thành tên
  nguồn cụ thể.
- AQ1 trượt và AQ4 đạt: cùng dòng, nhiều nguồn, vẫn là dịch theo thời gian. Điều treo số 2 giữ nguyên.
- AQ6 trượt: nhãn của lô ấy có vấn đề, và đó là chuyện khác hẳn, phải mở riêng.

## Không được nói

- Chữ ký nguồn suy từ bốn cột metadata, không phải tên người nộp. Hai nguồn khác nhau có thể trùng
  chữ ký.
- `geo` trống ở hơn nửa cohort. Không được suy từ chỗ trống.
- Dù kết quả thế nào, luật tra gene không bị ảnh hưởng: nó bỏ sót 4 trên 146 ô ở đợt AG.
