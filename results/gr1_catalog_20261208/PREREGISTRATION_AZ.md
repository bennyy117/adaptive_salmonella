# Chốt trước, đợt AZ: 131 cặp BioSample trùng là bản lặp kỹ thuật, và sàn nhiễu của cả dự án (08/12/2026, đêm thứ tám)

## Chuyện gì đang treo

Cohort ngoài có 2.518 khóa nhưng chỉ 2.387 BioSample: 131 mẫu sinh học được nộp **hai lần** dưới hai
khóa bộ gen khác nhau. Từ đêm thứ năm tới giờ em chỉ coi đây là một phiền phức phải bỏ trước khi chia
ngẫu nhiên. Nhưng chúng là một thứ quý hơn thế nhiều: **bản lặp kỹ thuật**. Cùng một mẫu, hai lần lắp
ráp và chú giải độc lập, đôi khi hai bản ghi nhãn. Chúng cho ước lượng trực tiếp cái sàn nhiễu mà
không mô hình nào, không luật nào xuống dưới được, và dự án chưa bao giờ đo nó.

## Những gì em đã biết trước khi chạy

- 262 khóa thuộc 131 BioSample, đúng hai khóa mỗi BioSample, tất cả ở cohort ngoài.
- Hai khóa của một cặp thường khác tiền tố taxon (ví dụ `590.16884` với `115981.22`, `590.13018` với
  `611.74`), nên chúng là hai bản ghi BV-BRC riêng, không phải một bản ghi hai dòng.
- Trong bảng `external_meta.csv`: **1 cặp** khác serovar, **1 cặp** khác mlst, **11 cặp** khác năm,
  0 cặp khác vùng. Em đã đếm ba con số này trước khi chốt, nên chúng không phải kết quả của đợt.
- Em **chưa** so một bộ allele nào, một nhãn nào, hay một dự đoán nào giữa hai khóa của bất kỳ cặp nào.

## Định nghĩa, chốt trước khi chạy

**Cặp.** BioSample có đúng hai khóa trong `unified_raw_calls.csv` ở cohort ngoài.

**Bộ allele.** Cột `AMR_genotypes`, tách y như đợt AV (bỏ hậu tố sau dấu bằng, mọi lời gọi đều tính).
Hai khóa **khớp allele** nếu hai tập bằng nhau.

**Hàng ma trận họ.** `unified_family_amr.csv`, 30 cột họ, so từng cột.

**Nhãn.** Mười thuốc của bảng `external_labels_lab_plus_mic_clsi.csv` cộng chín thuốc mới của đợt AW
(`aw_nhan.csv`). Một **ô so được** là một cặp và một thuốc mà **cả hai** khóa có nhãn. Hai khóa
**lệch nhãn** nếu nhãn khác nhau.

**Dự đoán của luật.** Danh mục máy của đợt AV, cùng tập thuốc.

**Sàn nhiễu.** Tỉ lệ ô lệch nhãn trên tổng ô so được. So nó với tỉ lệ bỏ sót còn lại của luật trên
chính các thuốc ấy (đợt AV và AW: 157 ô sai trên 2.463 ô kháng, và 21 trên 279).

## Dự đoán, viết trước khi chạy

**AZ1.** Từ 100 trên 131 cặp có bộ allele giống hệt nhau. Tin chừng 60 phần trăm.

**AZ2.** Tỉ lệ ô lệch nhãn không quá 0,02. Tin chừng 55 phần trăm.

**AZ3.** Có ít nhất một cặp lệch nhãn ở một thuốc trong khi bộ allele giống hệt nhau, tức lệch đến từ
phía phòng thí nghiệm chứ không từ phía bộ gen. Tin chừng 65 phần trăm.

**AZ4.** Dưới 10 cặp lệch nhau quá 3 allele. Tin chừng 60 phần trăm.

**AZ5.** Tỉ lệ ô lệch nhãn **lớn hơn** tỉ lệ ô sai của luật máy trên cùng các thuốc ấy, tính trên
chính 262 khóa này. Nếu đạt thì phần lớn cái mà dự án gọi là "sai của luật" nằm dưới sàn nhiễu của
dữ liệu. Tin chừng 35 phần trăm.

**AZ6.** Trong số các cặp lệch allele, khác biệt hay gặp nhất là một allele lẻ, và trên một nửa số
allele lệch mang hậu tố `PARTIAL`, `PARTIAL_END_OF_CONTIG` hay `HMM` ở ít nhất một trong hai khóa.
Tin chừng 50 phần trăm.

## Luật đọc kết quả, chốt trước

- AZ2 đạt và AZ5 trượt: nhãn của cohort ngoài lặp lại tốt, và sai số của luật là sai số thật, không
  phải nhiễu. Đây là tin tốt cho mọi con số đã công bố.
- AZ2 trượt: mọi tỉ lệ bỏ sót dưới sàn ấy phải được đọc là "không phân biệt được với nhiễu", và câu
  đó phải vào bản bàn giao.

## Phải báo dù kết quả thế nào

- Bảng mỗi cặp lệch: hai khóa, serovar, allele chênh, thuốc lệch nhãn, nguồn nhãn của mỗi bên.
- Phân bố số allele chênh.
- Tỉ lệ lệch nhãn theo thuốc và theo nguồn nhãn (chữ hay MIC).
- Dự đoán của luật máy có lệch theo không, và lệch ở bao nhiêu ô.

## Không được nói

- 131 cặp là một mẫu nhỏ và không ngẫu nhiên (chúng là các mẫu bị nộp hai lần, có thể vì một lý do).
- Hai khóa cùng BioSample vẫn có thể là hai lần lắp ráp từ **cùng một** tệp read, nên đây là sàn
  dưới của nhiễu, không phải toàn bộ nhiễu đo lại từ đầu.
