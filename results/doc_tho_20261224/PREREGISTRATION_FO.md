# Chốt trước đợt FO (đêm thứ ba mươi sáu, 24/12/2026): ô báo nhầm có gene thật trong DNA đã giải trình tự không

Viết sau khi chọn ô (`danh_sach_fo.csv`, `ena_run_fo.tsv`) và **trước** khi tải bất kỳ đọc thô nào của các bộ gen này. Mã chấm
`code/gr1_era/part_fo.py` viết sau tệp này và không được đổi định nghĩa.

## Vì sao hỏi

Đêm 34 hỏi chiều bỏ sót: gene vắng trong đọc thô. Chiều ngược lại, báo nhầm (luật gọi kháng, nhãn nhạy), chiếm 71 trên 100 ô sai ở cohort ngoài
và chưa được soi ở mức đọc thô. Có bốn cách sinh ra một ô báo nhầm, và đọc thô tách được hai cặp:

- gene có đủ trong canh cấy đem giải trình tự, nhưng không cho kháng ở breakpoint (chuyện danh mục hay sinh học), hoặc canh cấy đem đo không có
  nó (chuyện canh cấy, chiều ngược của đêm 34): cả hai cho **độ phủ như một bản sao**;
- gene chỉ có ở một phần quần thể của canh cấy đem giải trình tự (lẫn chủng) hoặc lọt vào bản lắp ráp do nhiễm: cả hai cho **vết hoặc vắng**.

## Đơn vị có tồn tại không

82 ô báo nhầm: 11 ô nội bộ trên 7 bộ gen (danh mục soát trên cohort ngoài), 71 ô ngoài trên 51 bộ gen (danh mục soát trên cohort nội bộ). 53
trên 58 bộ gen có lượt đọc Illumina trên ENA.

## Định nghĩa

- Cách đếm đọc giữ nguyên đêm 34 (`doc_tho_kmer.py`, cơ sở NCBI 2026-10-29.1, k bằng 31, 15 trên 70 k-mer, 800.000 đọc đầu hoặc cả lượt nếu
  ngắn hơn, nhận lượt bị cắt khi có từ 300.000 đọc dùng được). Loại bộ gen có dưới 50 đọc ủng hộ mdsA cộng mdsB.
- **Độ phủ của ô** = độ phủ tương đối lớn nhất trên các họ NCBI ứng với các họ của luật mà bộ gen mang cho thuốc ấy (`ho_trong_luat`), qua phép
  đổi tên của đêm 34 (blaPSE là blaCARB, blaHER là blaHERA, tet, sul, cat, cmlA, floR gộp theo tiền tố).
- **Đủ**: độ phủ từ 0,5. **Một phần**: 0,2 tới dưới 0,5 với từ 10 đọc. **Vết**: 0,01 tới dưới 0,2 với từ 3 đọc. **Vắng**: còn lại.
- **Đối chứng**: 19 ô đối chứng dương của đêm 34 (10 nội bộ, 9 ngoài), độ phủ họ của luật từ 0,53 tới 2,61.

## Dự đoán

| mã | dự đoán | độ tin |
|---|---|---|
| FO1 | từ 90 phần trăm ô báo nhầm phân tích được ở mức **đủ** | 75 |
| FO2 | không ô báo nhầm nào ở mức **vết** hoặc **vắng** | 70 |
| FO3 | trung vị độ phủ của ô báo nhầm nằm trong khoảng 0,5 tới 2 lần trung vị của 19 ô đối chứng dương | 60 |
| FO4 | mọi ô AXO ngoài có blaHERA trong luật đều có blaHER ở mức **đủ** | 80 |
| FO5 | mọi ô báo nhầm nội bộ phân tích được ở mức **đủ** | 55 |

**Luật rỗng:** FO1 tới FO3 không phải phép thử nếu có dưới 20 ô phân tích được; FO4 nếu dưới 5 ô AXO có blaHERA phân tích được; FO5 nếu dưới
5 ô nội bộ phân tích được.

**Cách đọc:** FO1 và FO2 cùng đạt thì báo nhầm **không** phải đồ tạo tác của lắp ráp hay quần thể lẫn: gene có trong canh cấy đem giải trình tự,
và chỗ sai nằm ở phía kiểu hình (danh mục, sinh học, hoặc canh cấy đem đo). Nếu từ một phần năm ô ở mức vết hoặc vắng thì một phần báo nhầm
đến từ chính DNA đem giải trình tự, và phải ghi vào bài như một nguồn thứ hai của chỗ lệch giữa hai canh cấy.

## Điều không được nói

- Không được nói FO tách được "gene không cho kháng" với "canh cấy đem đo không có gene": cả hai cho độ phủ đủ.
- Không được đổi ngưỡng, cách đổi tên họ, hay tập đối chứng sau khi thấy kết quả.
