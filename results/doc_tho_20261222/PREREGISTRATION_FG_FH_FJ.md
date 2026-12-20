# Chốt trước, đêm thứ ba mươi bốn (22/12/2026): gene còn trong đọc thô không, đợt FG, FH, FJ

## Câu hỏi

Kiểm tính mới chỉ ra rằng khẳng định duy nhất có thể đưa bài lên Q1 là phần giải phẫu chỗ lệch, và khẳng định trung tâm ("bộ gen bị bỏ sót thiếu DNA")
mới chỉ là suy luận từ thông số lắp ráp. Tài liệu NARMS cho biết thêm hai điều: phòng thí nghiệm bang **giải trình tự** rồi mới **gửi chủng** sang CDC để
làm kháng sinh đồ, và bản tải NARMS Now có cột **"Is Lost Resistance On Retest"**. Nghĩa là hai phép đo nằm trên hai canh cấy khác nhau ở hai nơi khác nhau.

Đêm nay hỏi câu phân định được: với mỗi ô mà luật bỏ sót, **gene kháng của thuốc ấy có nằm trong đọc thô không**.

- Nếu có, với độ phủ bình thường: bản lắp ráp hoặc bước gọi gene đã đánh rơi nó. Lỗi quy trình tin sinh học.
- Nếu không có: DNA đem giải trình tự thật sự không mang gene, hợp với mất yếu tố di động giữa hai canh cấy, nhầm mẫu, hoặc một cơ chế ngoài danh mục.
- Nếu có ở độ phủ thấp: quần thể lẫn lúc giải trình tự, tức dấu vết của việc đang mất plasmid.

## Đơn vị, kèm dòng chứng minh dữ liệu có đủ

- **38 ô bỏ sót trên 21 bộ gen** nội bộ (`danh_sach_bo_gen.csv`); 16 trong 21 bộ gen không mang một allele kháng nào trong bản lắp ráp.
- **10 bộ gen đối chứng dương**: luật gọi kháng đúng, bốc ngẫu nhiên hạt giống 2026, mỗi bộ một ô.
- **19 bộ gen đối chứng âm**: sinh đôi cùng tập allele của bộ gen bị bỏ sót, mang nhãn **không** kháng cho chính thuốc bị bỏ sót.
- Cả **50** bộ gen đều có đúng một lượt đọc Illumina cặp trên ENA (`ena_run.tsv`), tệp R1 từ 58 tới 577 MB.

## Định nghĩa, chốt trước khi chạy

- **Cơ sở gene**: NCBI AMRFinderPlus bản 2026-10-29.1, mọi gene loại AMR thuộc bốn lớp BETA-LACTAM, PHENICOL, SULFONAMIDE, TETRACYCLINE (465 họ), cộng
  mdsA và mdsB làm đối chứng một bản sao trên nhiễm sắc thể.
- **Đọc**: 800.000 đọc đầu của R1, lấy 100 base đầu, bỏ đọc có N; k-mer 31 chính tắc; một đọc **ủng hộ** một họ khi có từ 15 trong 70 k-mer rơi vào họ ấy.
- **Độ phủ tương đối** của họ f: (đọc ủng hộ f chia độ dài trung vị của f) chia (đọc ủng hộ mdsA và mdsB chia độ dài của chúng). Một gene một bản sao
  cho chừng 1.
- **Lớp của thuốc**: AMP, AUG, AXO, FOX thuộc BETA-LACTAM; CHL thuộc PHENICOL; FIS thuộc SULFONAMIDE; TET thuộc TETRACYCLINE.
- **Có mặt** trong đọc thô (cho một ô): có ít nhất một họ thuộc lớp của thuốc với độ phủ tương đối **từ 0,2** và **từ 10** đọc ủng hộ.
- **Vết**: không có mặt, nhưng có họ thuộc lớp ấy với độ phủ từ 0,01 tới dưới 0,2 và từ 3 đọc ủng hộ.
- **Vắng**: còn lại.
- **Chỉ có trong đọc thô** (đợt FJ): một cặp (bộ gen, họ) có mặt trong đọc thô theo nghĩa trên mà bản lắp ráp không gọi allele nào của họ ấy.

## Luật đọc

- Mọi tỉ lệ tính trên ô hoặc trên cặp (bộ gen, họ), không lấy trung bình của trung bình.
- Đối chứng là thước đo của dụng cụ: nếu đợt FH trượt nặng thì đợt FG không được đọc như bằng chứng.

## Luật rỗng

- FG3 không phải phép thử nếu không ô bỏ sót nào có gene có mặt trong đọc thô.
- FJ3 không phải phép thử nếu không có cặp nào chỉ có trong đọc thô.
- Bộ gen nào có dưới 50 đọc ủng hộ mdsA cộng mdsB thì bị loại khỏi mọi phép tính và được ghi tên.

## Dự đoán

**Đợt FG, phép thử chính trên 38 ô bỏ sót**

1. **FG1 (tin 70)**: **Dưới một phần tư** số ô bỏ sót có gene thuộc lớp của thuốc ấy có mặt trong đọc thô; tức đánh rơi khi lắp ráp chỉ giải thích phần nhỏ.
2. **FG2 (tin 65)**: Trong 16 bộ gen bị bỏ sót không mang allele nào, **nhiều nhất 2** bộ có bất kỳ gene nào của bốn lớp có mặt trong đọc thô.
3. **FG3 (tin 60)**: Mỗi ô có gene có mặt trong đọc thô thì họ gene tìm thấy là họ mà danh mục của dự án **có liệt kê** cho thuốc ấy.
4. **FG4 (tin 50)**: Độ phủ chuẩn (đọc ủng hộ mdsA và mdsB trên mỗi base) của các bộ gen bị bỏ sót có trung vị **trong vòng 20 phần trăm** của trung vị đối
   chứng, tức chúng không phải những lượt giải trình tự kém.

**Đợt FH, kiểm dụng cụ trên đối chứng**

5. **FH1 (tin 88)**: Cả **10** đối chứng dương có họ gene mà luật dùng ở độ phủ tương đối **từ 0,5**.
6. **FH2 (tin 80)**: **Không** đối chứng âm nào có gene thuộc lớp của thuốc ấy có mặt trong đọc thô.
7. **FH3 (tin 70)**: Cả **50** bộ gen có từ 50 đọc ủng hộ mdsA cộng mdsB.
8. **FH4 (tin 60)**: Ở mọi đối chứng dương, **mọi** họ thuộc bốn lớp mà bản lắp ráp gọi đều có mặt trong đọc thô.

**Đợt FJ, đánh rơi và vết trên cả 50 bộ gen**

9. **FJ1 (tin 65)**: Có **dưới 5** cặp (bộ gen, họ) chỉ có trong đọc thô, trên cả 50 bộ gen và bốn lớp.
10. **FJ2 (tin 60)**: **Mọi** họ thuộc bốn lớp mà bản lắp ráp gọi, trên cả 50 bộ gen, đều có mặt trong đọc thô.
11. **FJ3 (tin 55)**: Các cặp chỉ có trong đọc thô, nếu có, đều có độ phủ tương đối **dưới 1,0**.
12. **FJ4 (tin 40)**: Có **ít nhất một** ô bỏ sót mang **vết** của gene thuộc lớp của thuốc ấy, tức dấu hiệu quần thể lẫn.

## Không được nói gì

- Không được nói gene vắng trong đọc thô **chứng minh** mất plasmid. Vắng phù hợp với mất plasmid, nhầm mẫu, hay một cơ chế ngoài danh mục như nhau; đọc
  thô chỉ loại được giả thuyết đánh rơi khi lắp ráp.
- Không được nói kết quả đúng cho cohort ngoài; đêm nay chỉ chạy cohort nội bộ.
- Không được dùng 800.000 đọc đầu như một mẫu ngẫu nhiên về thời gian chạy máy; nó chỉ đủ ngẫu nhiên theo vị trí trên bộ gen.
