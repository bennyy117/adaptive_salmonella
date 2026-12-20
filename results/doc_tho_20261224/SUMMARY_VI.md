# Đêm thứ ba mươi sáu (24/12/2026): soát độc lập bản thảo, và đọc thô của mọi ô sai còn lại

Chốt trước: `PREREGISTRATION_FO.md` (ô báo nhầm của cả hai cohort), `PREREGISTRATION_FP.md` (ô bỏ sót ngoài ở bộ gen có mang gene khác). Cả hai viết
xong trước khi tải đọc thô của các bộ gen tương ứng.

**8 dự đoán, 8 phép thử thật, 6 sai**; độ tin trung bình 64,4 phần trăm dự báo 2,85 lần trượt. Đêm nay em tự tin quá.

## Kết quả chính, một đoạn

Giờ mọi ô sai của luật ở cả hai cohort đều đã được soi đọc thô, trừ 11 ô không có lượt đọc (`giai_phau_moi_o_sai.csv`, Hình 4). Ở chiều bỏ sót,
**74 trên 86 ô đã soi không có gene đã biết nào của lớp thuốc** trong DNA. Ở chiều báo nhầm, **66 trên 77 ô có gene của luật ở độ phủ một bản sao**,
nên chỗ sai nằm ở phía kiểu hình. Riêng cohort nội bộ có một hình ảnh mới: **7 trong 11 ô báo nhầm** mang gene ở độ phủ **12 tới 44 phần trăm** một
bản sao, ở ba bộ gen, tức một plasmid chỉ có ở một phần canh cấy đem giải trình tự. Pipeline của chính NARMS bỏ qua 6 trên 7 gene ấy, khớp với kiểu
hình nhạy (hậu nghiệm). Đó là dạng thứ hai của chỗ lệch giữa hai canh cấy, theo chiều ngược lại.

## Đợt FO: ô báo nhầm

| mức | nội bộ | ngoài |
|---|---|---|
| đủ (từ 0,5) | 4 | 62 |
| một phần (0,2 tới 0,5) | 3 | 3 |
| vết (0,01 tới 0,2) | 4 | 1 |

- **FO1 trượt** (tin 75): 66 trên 77 ô ở mức đủ, tức 0,857, dưới 0,90.
- **FO2 trượt** (tin 70): 5 ô ở mức vết.
- **FO3 đạt** (tin 60): trung vị độ phủ 0,952 so với 1,228 của đối chứng dương.
- **FO4 đạt** (tin 80): cả 23 ô AXO có blaHERA đều có blaHER ở mức đủ (thấp nhất 0,533), nên báo nhầm của blaHERA là chuyện danh mục.
- **FO5 trượt** (tin 55): chỉ 4 trên 11 ô nội bộ ở mức đủ.

Phần hậu nghiệm (`part_fo_hau_nghiem_console.txt`): ba bộ gen nội bộ là 2016AM-3081 (sul2 0,13 và tet(A) 0,12; NARMS ghi "No determinants
detected"), 2016AM-3206 (sul2 0,19 và tet(A) 0,13; NARMS chỉ ghi qnrB19) và 2017AM-0246 (tet(A) 0,44, sul1 0,40, blaTEM 0,27; NARMS ghi sul1 nhưng
không ghi tet(A) và blaTEM). Các gene trong cùng một bộ gen có độ phủ gần nhau, đúng hình một plasmid ở một phần quần thể. Hai trong ba bộ thuộc lô
hồi cứu 2016.

## Đợt FP: ô bỏ sót ngoài ở bộ gen có mang gene khác

27 ô phân tích được: **19 ô vắng** gene của lớp thuốc, 5 ô có gene của lớp mà danh mục không liệt cho thuốc ấy (blaFOX với AMP và AUG, một lỗ hổng có
lý; blaTEM với AXO, mà TEM-1 thường không giải thích được), 1 ô chỉ có vết, và **2 ô của một bộ gen Kentucky mang blaVIM** ở độ phủ 7,04 lần một bản
sao mà bản lắp ráp không gọi. Đó là ca đánh rơi duy nhất trong mọi ô đã soi, và với độ phủ cao như vậy em không tách được plasmid nhiều bản sao bị bỏ
khỏi bản lắp ráp với chuyện nhiễm một sinh vật khác trong mẫu.

- **FP1 trượt** (tin 50): 7 trên 27 ô có mặt.
- **FP2 trượt** (tin 65): 2 ô đánh rơi.
- **FP3 trượt** (tin 60): 1 ô chỉ có vết.

## Em đoán sai ở đâu

- **FO1, FO2, FO5:** em nghĩ báo nhầm gần như luôn là gene đủ bản sao. Ở cohort ngoài thì đúng (62 trên 66), ở cohort nội bộ thì không. Em đã không
  nghĩ tới chuyện một pipeline nhạy gọi được plasmid chỉ có ở một phần quần thể.
- **FP1:** em đoán bộ gen có mang gene khác thì ô bỏ sót sẽ chủ yếu là lỗ hổng danh mục; thực tế phần lớn vẫn là gene vắng.
- **FP2, FP3:** em đoán không có đánh rơi và không có vết; có một ca mỗi loại.

## Soát độc lập bản thảo: hai mươi chỗ sai hoặc nói quá, đã sửa hết

Em giao cho một agent riêng, không nhận kết luận của em, đối chiếu mọi con số của năm tệp bản thảo với tệp nguồn. Em kiểm lại từng điểm trước khi
sửa; gần như mọi điểm đều đúng. Những chỗ đáng kể:

- **Con số ROC 0,481 em gán cho GCN là sai.** Nó đến từ hồi quy logistic L1 trên các họ gene (đợt DM), trên mọi ô luật gọi âm, với 41 ô kháng. GCN
  chỉ được so ở ngân sách gọi của luật, trên năm thuốc, và chọn trùng bộ gen với luật trong vòng một hai bộ.
- **"9 trên 17" phải là 9 trên 16** bộ gen trống allele: con số 17 của đêm 34 gồm một bộ gen có mang allele.
- **Làm tròn sai:** 61,5 và 50,9 phải là 61,4 và 50,8 phần trăm.
- **Phép thử mẫu đứng cạnh (AR):** p 0,0002 không được dùng làm con số chính vì hai trong bốn trùng khớp đã thấy trước khi chốt; con số đúng mức là 2
  trên 14, p 0,021.
- **Phép thử dòng 0,07** chạy trên 11 bộ gen kháng từ hai lớp theo định nghĩa sáu lớp của ngày 06/12, không phải trên 16 bộ gen nhóm A.
- **"Giải trình tự sau khi đo" phải là "sau khi thu"**, và "hồi sinh từ tủ đông" là suy đoán chưa kiểm, nay ghi vào phần giới hạn.
- **Phần giới hạn bỏ mất một cách đọc:** vắng mọi gene đã biết trong đọc thô cũng hợp với một cơ chế nằm ngoài cơ sở dữ liệu.
- **Ở cohort ngoài:** phép thử chính trong cùng năm (FM1) không phải phép thử; chỉ có một bộ gen hồi cứu (2014) và một bộ giải trình tự ngay rơi vào
  các năm có cả hai kiểu; 86 phần trăm bộ gen hồi cứu thu trước 2015; hai bộ gen bỏ sót trống allele không phân tích được chứ không phải một; và câu
  về đối chứng âm bị viết ngược nghĩa.
- **"71 trên 100 ô sai" ở cohort ngoài** chỉ đúng với bộ gen có mang allele; trên toàn cohort là 71 trên 125 (Bảng 1).
- **Hình 3** từng trộn định nghĩa cũ của 06/12 với định nghĩa mới. Nay cả hai cohort dùng cùng định nghĩa: nội bộ 15 trên 416 bộ gen hồi cứu so với 1
  trên 751 bộ gen giải trình tự ngay (báo nhầm 2 trên 416 so với 5 trên 751), `part_theo_lo_console.txt`.

Deck 95 cũng có hai câu dính lỗi ("sau khi đo", và 0,07 gán cho "bộ gen như vậy"); em đã sửa và dựng lại.

## Thêm cho bản thảo

- **Bảng 1** (`ban_thao_q1/bang_1.csv`): nội bộ 8.078 ô có nhãn, 49 ô sai (0,61 phần trăm); ngoài 12.071 ô, 125 ô sai (1,04 phần trăm), trong đó 54 bỏ
  sót và 71 báo nhầm. Cohort ngoài gộp trung gian vào kháng.
- **Lô 2015 tới 2016 mang phần lớn ô bỏ sót nội bộ:** luật bỏ sót 29 trên 413 ô kháng (7,0 phần trăm) ở 2015 và 2016, so với 9 trên 508 (1,8 phần
  trăm) ở 2017 tới 2022.
- **Giới hạn phát hiện vết:** ở độ sâu trung vị, một gene dài 1 kb có ở chừng 2 phần trăm tế bào sẽ để lại ba đọc ủng hộ (5,7 phần trăm ở bộ gen yếu
  nhất).
- **Tài liệu tham khảo:** tác giả của McDermott 2016, Neuert 2018 và Doyle 2020 đã được kiểm qua tra cứu web.
- **Bảng phụ lục S1:** mọi lượt đọc đã soi, kèm BioSample và mã lượt đọc (`ban_thao_q1/phu_luc_S1_luot_doc.csv`).

## Điều em phải khai

- **Lần chạy đầu của đợt FO hỏng vì lỗi của em:** em thêm "https://" vào địa chỉ tệp đọc trong khi hàm tải đã tự thêm, nên bốn tiến trình kẹt ở bước tra
  tên miền hai mươi phút mà không báo lỗi. Em dừng chúng, sửa danh sách, chạy lại; không có kết quả nào từ lần chạy hỏng.
- Lúc kiểm định dạng tệp kết quả, em in dòng đầu của một tệp kết quả FO; dòng ấy là họ blaEC với 0 đọc, không phải họ của luật.

## Tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **1.006 phép kiểm** và in `TAT CA KHOP` (`verify_console.txt` trong thư mục này). Khối mới tính
lại mức của từng ô báo nhầm và trạng thái từng ô của đợt FP bằng bảng dài và phép ghép, cùng tổng số ô của bảng giải phẫu.

## Phép soát độc lập thứ hai, trên toàn bản thảo

Sau khi ghép bản thảo đầy đủ (`ban_thao_q1/BAN_THAO_DAY_DU_EN.md`), em cho một agent khác soát lại toàn bộ. Nó tìm thêm chừng mười bốn chỗ, em kiểm
và sửa hết. Đáng kể nhất:

- **Chuyện plasmid ở một phần quần thể bị viết quá tay.** Chính bản chốt FO đã ghi rằng độ phủ dưới một bản sao không tách được quần thể lẫn với
  nhiễm mẫu, và luật đọc đòi từ một phần năm ô ở mức vết hoặc vắng mới được coi là một nguồn chung; thực tế chỉ 5 trên 77 ô ở mức vết, không ô nào
  vắng. Nay bản thảo viết "hợp với plasmid ở một phần canh cấy hoặc với nhiễm mẫu, hậu nghiệm, chỉ ở ba bộ gen". Deck 96 sửa theo.
- **Phép 2 trên 14 của đợt AR là hậu nghiệm**, không có trong bản chốt AR; bản thảo nay ghi cả p 0,0002 (kèm lý do không tính là phép thử mới) và
  2 trên 14 (hậu nghiệm).
- **Câu "không gene nào bị bản lắp ráp đánh rơi" mâu thuẫn với ca blaVIM**; nay là "chỉ một bộ gen", kèm khả năng nhiễm mẫu.
- **Phạm vi:** 84,5 phần trăm là của cohort ngoài; 29.906 cặp là nội bộ; phép thử dòng (11 bộ gen sáu lớp) và phép thử lô (16 bộ gen) là hai tập khác
  nhau; con số 0,481 chỉ trên ba thuốc, huấn luyện nội bộ, thử ngoài; GCN công bố gốc chỉ trùng 44 trên 98.
- **Nhãn:** 50,8 phần trăm là kết quả chốt trước (EO1), còn 61,4 phần trăm là hậu nghiệm; phần tách MLST của đợt FN là hậu nghiệm.
- **Bảng số liệu của Hình 2 bị cắt khóa bộ gen** (58712.80 thành 58712.8) vì đọc khóa như số; đã sửa bằng cách đọc dạng chuỗi. Đây đúng là bẫy dữ liệu
  đã ghi trong bộ nhớ.
- **Cặp sinh đôi lệch nhãn không độc lập** (gợi ý của phép soát, kiểm hậu nghiệm, `part_c3_doc_lap_console.txt`): 29.906 cặp nội bộ chỉ đến từ **42 bộ
  gen ở phía ít hơn** của nhóm sinh đôi. Với 34 trong 42 bộ ấy, ngay cả sinh đôi **gần nhất** mang nhãn kia cũng cách từ hai lần nhân đôi; ngoại lệ chủ
  yếu là sulfisoxazole (8 trên 10 bộ có một sinh đôi cách trong vòng một lần nhân đôi). Mô hình nhiễu một bậc chỉ cho kỳ vọng tối đa 0,35 bộ gen như vậy (ở p 0,15), nên khẳng định C3 vẫn đứng ở mức bộ gen; bản thảo nay ghi
  rõ cả hai mức.
