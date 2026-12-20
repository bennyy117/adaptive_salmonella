# Tiền đăng ký đợt GY, đêm thứ sáu mươi ba: khoảng tin cậy cho phần đóng góp hai tới ba phần trăm

Viết **12:54 giờ máy ngày 21/01/2027** (giờ dự án; đồng hồ thật 22:54 ngày 12/12/2026), **trước khi** chạy bất kỳ phép bootstrap nào.
Không tải gì thêm.

## Vì sao đêm này

Con số "khoảng 2 tới 3 phần trăm số bản ghi công khai có ô sai" là con số **giới hạn quy mô** của cả bài: nó là câu bài dùng để tự nói rằng
cơ chế này là **một phần** của phần dư, không phải phần dư. Nhưng bài đang phải viết kèm "no interval", và chính bài tự khai chỗ ấy ở phần
Giới hạn. Kiểm toán độc lập toàn bài (`SOAT_LAN_11_VI.md`, mục D5) xếp đây là một trong năm thứ người phản biện gần như chắc sẽ đòi, và nói
đúng rằng dữ liệu trên đĩa đủ để bootstrap.

Một con số không có khoảng tin thì người phản biện không biết nó là "2 tới 3" hay "0 tới 8".

## Dữ liệu và định nghĩa, chốt trước

- Nguồn duy nhất: `results/csdl_sai_goi_20270108/gl_ket_qua_ban_ghi.csv`, 2.807 bản ghi, cột `nhom` (`trai` hoặc `doi_chung`), `du` (có bảng
  thuốc đủ năm trong bảy thuốc), `co_o_sai`, `bioproject`. Phép so của đêm 51 dùng 180 bản ghi trái và 756 bản ghi khớp trong số đó.
- **Phần đóng góp** (population attributable fraction) theo đúng công thức đêm 51 đã dùng: `PAF = p * (RR - 1) / (1 + p * (RR - 1))`, với
  `RR` là tỉ số **tỉ lệ** (không phải tỉ số chênh) giữa hai nhóm, và `p` là tỉ lệ bản ghi trái trong quần thể.
- Ba giá trị `p` đã công bố, giữ nguyên cả ba: **0,0311** (quần thể ngoài cohort phân giải được, 407 trên 13.080), **0,0285** (cả cơ sở dữ
  liệu phân giải được, 426 trên 14.933), **0,0431** (có trọng số theo khả năng có bảng thuốc). Em báo khoảng cho cả ba.
- **Bootstrap:** 20.000 lần, lấy lại mẫu **theo bản ghi** trong từng nhóm riêng (180 và 756), giữ nguyên cỡ mỗi nhóm. Khoảng là phân vị 2,5
  và 97,5 phần trăm. Hạt giống 20270121, ghi trong mã.
- **Bootstrap thứ hai, theo dự án:** lấy lại mẫu **theo BioProject** (cluster bootstrap) thay vì theo bản ghi, vì đêm 61 đã cho thấy hiệu ứng
  không đồng nhất giữa các dự án nên bản ghi trong cùng dự án không độc lập. Cùng 20.000 lần.
- `p` được coi là **hằng số đã biết**, không bootstrap, vì nó đến từ một phép đếm trên cả cơ sở dữ liệu chứ không từ mẫu này. Em sẽ nói rõ
  điều ấy khi báo.

## Dự đoán, chốt trước khi chạy

| Mã | Dự đoán | Độ tin |
|---|---|---|
| GY1 | Với cả ba giá trị `p`, khoảng tin 95 phần trăm của phần đóng góp **không chứa 0** (bootstrap theo bản ghi) | 70 |
| GY2 | Với `p` bằng 0,0285, biên **trên** của khoảng không vượt **0,06** (tức bài vẫn được nói "một phần nhỏ") | 65 |
| GY3 | Khoảng của bootstrap **theo dự án** **rộng hơn** khoảng theo bản ghi, ở cả ba giá trị `p` | 75 |
| GY4 | Khoảng theo dự án, với `p` bằng 0,0285, **có** chứa 0 | 55 |

**Luật rỗng:** không có; dữ liệu đã đủ và đã trên đĩa. Nếu số dự án có cả hai nhóm dưới 5 thì GY3 và GY4 không phải phép thử.

## Cách đọc, chốt trước

- **GY1 đạt và GY2 đạt:** bài được viết "2 tới 3 phần trăm (khoảng 95 phần trăm từ ... tới ...)" và bỏ chữ "no interval" ở Giới hạn. Câu
  giới hạn quy mô mạnh hơn, không yếu hơn, vì nó có biên trên.
- **GY2 trượt** (biên trên vượt 0,06): bài **không** được nói "một phần nhỏ" mà phải nói "một phần, với biên trên tới X phần trăm".
- **GY4 đạt** (khoảng theo dự án chứa 0): đây là kết quả quan trọng nhất có thể xảy ra đêm nay, và bài **phải** báo nó cạnh con số điểm. Nó
  có nghĩa là khi tính tới chuyện hiệu ứng dồn vào vài dự án, dữ liệu công khai **không** loại trừ được phần đóng góp bằng không. Khi ấy câu
  đúng là: "phần đóng góp ước lượng 2 tới 3 phần trăm, nhưng một khoảng tin tôn trọng cấu trúc dự án chứa cả không".
- Dù kết quả nào, **không** được bỏ chữ "ước lượng thô" và **không** được bỏ câu đã có rằng con số này tính từ luật gene mức lớp thuốc của
  đợt GL, thô hơn danh mục dùng cho tỉ lệ sai của chính bài.

## Không được nói, kể cả nếu số liệu đẹp

- Không gọi phần đóng góp là "tỉ lệ ca do cơ chế này gây ra": nó là một ước lượng quan sát, không phải phép đo nhân quả.
- Không dùng khoảng tin của bootstrap theo bản ghi làm khoảng chính nếu GY3 và GY4 cho thấy cấu trúc dự án làm nó rộng ra: khoảng trung thực
  là khoảng rộng hơn.
- Không coi `p` là có sai số bằng không trong câu chữ; phải nói nó được giữ cố định.

## Khai thêm

- Em đã thấy ba con số điểm (0,0217, 0,0200, 0,0299) từ `part_gl_hau_nghiem2_console.txt` và tỉ số tỉ lệ 1,714. Nên **không** dự đoán nào ở
  trên nói về giá trị điểm; cả bốn chỉ nói về **khoảng**, thứ chưa hề tính.
- Mã: `code/gr1_era/part_gy.py`. Đường kiểm thứ hai thêm vào `code/gr1_catalog/verify.py` sau khi chấm.
