# Đợt GZ: biểu diễn ESM-2 theo từng SNP cho kháng quinolone

> # ĐÍNH CHÍNH LỚN, viết 14/12/2026 sau đợt HA. Đọc trước khi đọc bất cứ điều gì bên dưới.
>
> **Đích MIC của đợt GZ bị nhiễm dự đoán của một mô hình.** Bảng `genome_amr` của BV-BRC trộn hai loại
> dòng: `evidence = Laboratory Method` (đo thật, có `laboratory_typing_method`, có dấu kiểm duyệt như
> `<=0.015`) và `evidence = Computational Method` với `computational_method = MIC XGBoost Model`
> (**dự đoán của mô hình**, viết bằng phân số nhị phân chính xác như `0.015625`). Tệp cache
> `data/string_pilot/bvbrc_current/raw_ast.json` mà đợt GZ đọc **không có cột `evidence`**, nên em đã lấy
> **trung vị của cả hai loại** làm đích. Kiểm trên API sống (40 bộ gen, 131 dòng): 80 dòng không có
> `laboratory_typing_method` đều là Computational Method, 51 dòng có đều là Laboratory Method, **tách
> hoàn hảo**. Đây là lỗi của riêng em; đường ống nhãn của chính dự án (`code/gr1_residual/part_d.py`)
> **lọc đúng** `evidence == "Laboratory Method"` và xử lý dấu kiểm duyệt tử tế, nên **đợt AS và các nhãn
> của dự án không bị ảnh hưởng**.
>
> **Hệ quả, kể hết:**
>
> | điều đã viết ở dưới | tình trạng |
> |---|---|
> | Toàn bộ bảng CV lồng nhau, và GZ1, GZ2, GZ3, GZ4, GZ7 | **RÚT.** Đích bị nhiễm. Với MIC đo thật chỉ còn **16** bộ gen mang đột biến QRDR, dưới ngưỡng rỗng 10 mỗi nhánh mà chính tiền đăng ký đặt ra, nên **không phải phép thử** |
> | "S83F+D87N+S80I CIP trung vị 24", và mọi giá trị CIP từ 8 trở lên | **RÚT.** MIC ciprofloxacin **đo thật** của cả cohort cao nhất là **1,0 mg/L**; mọi giá trị 8, 16, 24, 32 là **đầu ra của mô hình** |
> | Bảng "số lần tăng so với WT cùng serovar" (+4,0, +9,0, +10,58...) | **RÚT**, cùng lý do |
> | "874 trên 2.675 bộ gen có hai bản ghi MIC lệch nhau đúng một bậc" | **SỬA.** Đó không phải hai lần đo thật; đó là **mô hình XGBoost của BV-BRC lệch với phòng thí nghiệm**: khớp 62,3 phần trăm, lệch đúng một bậc ở 638 bộ gen, lệch tới 8 bậc ở một bộ |
> | Lỗi neo của bộ trích QRDR cũ (119 trên 119, 73 trên 73, thu hồi 80 bộ gen hai đột biến) | **ĐỨNG.** Không dính tới MIC |
> | GZ5, khoảng cách 3D (99,9 phần trăm từ 15 Å) | **ĐỨNG.** Không dính tới MIC |
> | GZ6, thay thế chứng kiến gặp ở bộ gen nhạy | **ĐỨNG.** Dùng nhãn S/R của chính dự án, vốn lọc đúng |
> | Infantis D87Y và S83Y là hai dòng vô tính (k-mer 2,18 lần, p 0,0005) | **ĐỨNG.** Không dính tới MIC |
>
> Số liệu và cách chạy lại: `ha_long_nhau_mic_phong.csv`, `code/gr1_esm/ha_chay_lai.py`,
> `code/gr1_esm/ha_kiem_nguon.py`. Kết luận mới của đợt HA nằm ở `SUMMARY_HA_VI.md`.

Tiền đăng ký `PREREGISTRATION_GZ.md`, viết 22:55 ngày 13/12/2026 (giờ thật, đã chạy `date`), chấm xong
23:05 cùng ngày. **Bảy dự đoán, ba đạt, bốn trượt.** Tin đã nêu dự báo khoảng 2,0 lần trượt, thực tế 4,
nên đêm này em **tự tin quá tay**.

## Câu một dòng

Ý tưởng của thầy chạy được đúng như mô tả, nhưng trên dữ liệu này nó **không thắng một luật đếm một
biến**: dưới phép đánh giá duy nhất mà nó có thể thắng, ESM-2 320 chiều cho RMSE 1,942 bậc log2 so với
**1,856 của luật đếm số đột biến**, và chỗ nó có vẻ thắng ở phép đánh giá kia hoá ra là **dấu vân tay của
dòng**, không phải thông tin của phép thay thế.

## 1. Hai lỗi dữ liệu tìm thấy khi mở, độc lập với mô hình

**(a) Bộ trích QRDR cũ mất vị trí thứ hai bất cứ khi nào vị trí thứ nhất đột biến.**
`code/seqgraph_pipeline/qrdr_extract.py` đọc residue bằng cách tìm chuỗi 8 residue ngay trước vị trí cần
đọc. Cửa sổ neo của `gyrA` 87 là residue 79 tới 86, **chứa vị trí 83**; cửa sổ neo của `parC` 84 là
residue 76 tới 83, **chứa vị trí 80**. Đo trên bảng cũ: **119 trên 119** bộ gen đột biến `gyrA` 83 mất
`gyrA_87`, **73 trên 73** bộ gen đột biến `parC` 80 mất `parC_84`, không một ngoại lệ.

Gọi lại trên cả chiều dài protein, so với chủng gốc LT2, thu hồi được **80 bộ gen mang hai đột biến
`gyrA`** mà bảng cũ không thấy:

| hồ sơ gyrA + parC | n | serovar chính | CIP trung vị |
|---|---:|---|---:|
| S83F+D87N+S80I | 34 | Kentucky 100 phần trăm | 24 |
| S83F+D87Y+S80I | 22 | Kentucky 100 phần trăm | 16 |
| S83F+D87G+S80I | 22 | Kentucky 100 phần trăm | 8 |
| D87Y | 101 | Infantis 79 phần trăm | 0,0625 |
| S83Y | 27 | Infantis 100 phần trăm | 0,25 |
| D87N | 22 | Enteritidis 95 phần trăm | 0,5 |
| S83F | 15 | Saintpaul 47 phần trăm | 0,5 |
| D87G | 7 | Enteritidis 57 phần trăm | 0,5 |

**Đây là đính chính cho đợt AS.** Bảng `n_qd` của đợt ấy in `n_qd` từ 2 trở lên là **0 bộ gen** trên cả
1.514 bộ; con số đúng là ít nhất 80. Đợt AS đã ghi hậu nghiệm rằng 70 trên 87 bộ Kentucky mang `gyrA`
S83F cùng `parC` S80I, nhưng không nối được chuyện đó với bảng `n_qd` của chính nó. Mọi phân tích dùng
`any_QRDR_mut` hay `n_qd` đều **đếm thiếu ở đúng nhóm kháng mạnh nhất**.

**(b) Hai nguồn bản ghi MIC lệch nhau đúng một bậc.** Mỗi bộ gen có 1 tới 4 bản ghi CIP. Sau khi quy mọi
giá trị về thang nhân đôi (0,015 và 0,015625 là **cùng một nồng độ ghi hai kiểu**), **874 trên 2.675** bộ
gen có các bản ghi không khớp, gần như luôn đúng một bậc pha loãng. Dữ liệu công khai không nói được đây
là hai lần đo thật hay hai cách ghi của một lần đo. Nếu là hai lần đo thật thì đây là ước lượng **độ lặp
lại của chính kháng sinh đồ trên chính cohort này**, thứ mà đêm 28 phải suy gián tiếp.

## 2. Vì sao dữ liệu này không kiểm được ý tưởng, đã khai trước khi chạy

- Số thay thế riêng biệt ở vị trí QRDR: **sáu**, cộng hai ca đơn lẻ.
- Liên hệ giữa hồ sơ thay thế và serovar: **Cramér V 0,637**. Ba hồ sơ triple là **Kentucky 100 phần
  trăm**, S83Y là **Infantis 100 phần trăm**.
- Tương phản trong Infantis (D87Y so với S83Y) **đã hỏng khi mở**: hai nhóm là **hai dòng vô tính khác
  nhau**, khoảng cách k-mer nhiễm sắc thể giữa nhóm gấp **2,18 lần** trong nhóm, hoán vị nhãn 2.000 lần
  cho **p = 0,0005**. Chênh lệch 2 bậc MIC giữa chúng không được quy cho thay thế.
- Tương phản trong Kentucky (ba thay thế ở vị trí 87 trên cùng nền S83F+S80I, n = 78) đủ đơn vị nhưng
  **chưa kiểm được dòng**: kho hồ sơ k-mer của đêm 40 phủ 0 trên 80 bộ gen ấy. Chỉ được đọc như mô tả.
- Sáu bộ gen kháng NAL mà QRDR kiểu dại và không gene PMQR: **n = 6, đã khai trước là không phải phép thử.**

## 3. Kết quả chính: CV lồng nhau

Đích là `log2` MIC ciprofloxacin, 252 bộ gen mang đột biến QRDR. Siêu tham số (ridge alpha, số chiều PCA)
chọn **bên trong từng fold huấn luyện**, không bao giờ nhìn fold bị giữ lại.

| đặc trưng | chiều | RMSE bỏ một thay thế | RMSE bỏ một serovar |
|---|---:|---:|---:|
| **B1 luật đếm** | **1** | **1,856** | 4,060 |
| B2 one-hot thay thế | 7 | 1,938 | 3,430 |
| V1_non ESM-2 (residue không đột biến) | 320 | 1,942 | **2,525** |
| B3 BLOSUM62 | 3 | 1,997 | 4,390 |
| V1_mut ESM-2 (residue đột biến) | 320 | 2,038 | 3,830 |
| B4 lý hoá | 4 | 3,611 | 3,973 |
| **B0 sàn hằng số** | **0** | **4,065** | **4,902** |

**Winner's curse, bắt được đúng lúc.** Lần chạy đầu để ridge alpha = 1 cho mọi thứ và ESM-2 thua cả ba
mốc. Quét alpha rồi lấy bản tốt nhất thì ESM-2 lên **1,626** và thắng. Nhưng chọn siêu tham số trên chính
tập đánh giá là đúng cái bẫy đã làm mất một kết luận ở thí nghiệm `graphfilter` đêm 15. Chạy lại bằng CV
lồng nhau: **1,942**, tức toàn bộ phần thắng ấy là ảo. Phải báo cả ba con số.

## 4. Chỗ ESM-2 có vẻ thắng là dòng, không phải thay thế

Ở phép bỏ một serovar, V1_non đạt 2,525 so với 3,430 của one-hot, hơn 0,905 bậc, và hơn sàn hằng số
4,902 rất xa nên **không phải chuyện co về trung bình**. Nhưng V1_non là trung bình trên các residue
**không** đột biến, tức nó mang cả đa hình theo dòng của protein. Bảng đa hình ngoài QRDR cho thấy đúng
thế:

| thay thế | Anatum | Enteritidis | Heidelberg | Infantis | Kentucky | Montevideo | Newport | Saintpaul | cách túi thuốc |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| gyrA A873V | 0 | 2 | 0 | 0 | **231** | 1 | 1 | 1 | 109 Å |
| gyrA D759E | 0 | 0 | 0 | 0 | 0 | **168** | 0 | 0 | 88 Å |
| parC H747P | **347** | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 59 Å |
| parC S255T | 0 | 341 | 2 | 2 | 0 | 0 | 163 | 2 | 28 Å |

`gyrA` A873V có ở 231 bộ Kentucky và gần như không ở đâu khác, mà Kentucky là nhóm MIC cao nhất
(trung bình log2 +3,76 so với −2,38 của phần còn lại). Nên V1_non đang đọc **nhãn dòng**, và chính tiêu
chí 3D của thầy nói rằng các thay thế ấy là chứng kiến: A873V cách túi gắn thuốc **109 Å**. Bản đọc chỉ
mang phép thay thế, V1_mut, cho **3,830**, tức **kém** one-hot.

## 5. Chấm bảy dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| GZ1 | trong phân phối ESM không hơn B2 quá 0,10 | 85 | **TRƯỢT** | hơn 0,905 (2,525 so với 3,430) |
| GZ2 | bỏ thay thế, ESM không hơn B3 quá 0,25 | 65 | ĐẠT | hơn 0,055 (1,942 so với 1,997) |
| GZ3 | độ rộng cửa sổ N đổi RMSE dưới 0,15 | 70 | **TRƯỢT** | biên độ 0,496 |
| GZ4 | V5 lân cận 3D không hơn V4 attention quá 0,10 | 60 | **TRƯỢT** | V5 hơn 0,173 (3,183 so với 3,356) |
| GZ5 | từ 80 phần trăm thay thế ngoài QRDR cách túi từ 15 Å | 70 | ĐẠT | 99,9 phần trăm, trung vị 59 Å |
| GZ6 | thay thế chứng kiến gặp ở bộ gen nhạy gấp từ 10 lần | 90 | **TRƯỢT** | T57S, S395N, A469S đều **9 lần** |
| GZ7 | không cách nào đạt RMSE dưới 1,0 bậc | 60 | ĐẠT | tốt nhất 1,856 |

**GZ6 trượt sát và em không được dời ngưỡng.** Ngưỡng 10 đặt trước khi mở dữ liệu; ba trong sáu thay thế
ra đúng 9. Nội dung không đổi (các thay thế ấy áp đảo ở bộ gen nhạy: T57S 1.233 nhạy so với 141 kháng),
nhưng con số không đạt bar đã đăng ký.

**GZ4 trượt theo chiều ủng hộ thầy.** Lân cận 3D **hơn** lân cận attention 0,173 bậc, đúng hướng thầy dự
đoán. Phải nói kèm: cả hai đều tệ hơn mọi mốc rẻ tiền, nên đây là so sánh giữa hai phương án đều không
dùng được.

## 6. Không được viết

- Không được viết rằng đợt này kiểm được ý tưởng của thầy: **sáu thay thế là quá ít**, và Cramér V 0,637
  nghĩa là thay thế với dòng không tách rời được trên dữ liệu này.
- Không được viết rằng ESM-2 tổng quát hoá sang dòng mới tốt hơn: phần hơn ấy truy về đa hình theo dòng
  cách túi thuốc 28 tới 109 Å.
- Không được viết rằng đợt này giải thích sáu bộ gen kháng NAL chưa rõ nguyên nhân: n = 6, đã khai là
  không phải phép thử. Hai trong sáu bộ (`28901.24543` Infantis, `590.14817` Saintpaul) **không có một
  thay đổi axit amin nào** trên cả bốn tiểu đơn vị topoisomerase, 2.864 residue giống hệt LT2.
- Không được gọi "chọn N axit amin có attention cao nhất" là phương pháp mới: ESM-2 **có sẵn**
  `predict_contacts` và `return_contacts=True`, dựa trên Rao và cộng sự ICLR 2021.

## 7. Điều đáng làm tiếp, nếu còn theo hướng này

Thứ chặn đợt này là **số thay thế**, không phải mô hình. Muốn kiểm ý tưởng của thầy cho ra ngô ra khoai
thì cần một bài toán có hàng chục tới hàng trăm thay thế riêng biệt trên cùng một protein, và có nhãn
định lượng. Ứng viên tự nhiên là **beta lactamase**: `blaTEM` và `blaCMY` có hàng trăm allele đã đặt tên,
mỗi allele là một tập thay thế trên cùng một khung, và dự án đã có cột allele. Ở đó phép bỏ một thay thế
mới có đủ đơn vị để nói điều gì.

## 8. Tệp

Mã: `code/gr1_esm/lay_topo.py` (lấy trình tự), `goi_snp.py` (gọi SNP cả chiều dài), `chay_gz.py` (năm
cách đọc, bốn mốc), `gz_long_nhau.py` (CV lồng nhau), `gz_san_hang_so.py` (sàn hằng số),
`gz_dau_van_dong.py` (kiểm dấu vân tay dòng), `gz_cong_bang.py` (quét siêu tham số, giữ lại làm bằng
chứng của winner's curse).

Dữ liệu: `topo_snp.csv` (SNP cả bốn protein, 2.641 bộ gen), `census_canon.csv`, `gz_ket_qua.csv`,
`gz_long_nhau.csv`, `gz_khoang_cach_3d.csv`, `tham_chieu_lt2.json`. Cấu trúc AlphaFold:
`data/alphafold_topo/AF-P37411.pdb` (GyrA, pLDDT 87,2), `AF-P26973.pdb` (ParC, pLDDT 93,2).
