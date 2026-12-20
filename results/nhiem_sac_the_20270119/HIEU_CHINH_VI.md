# Hiệu chuẩn phép dựng lại locus nhiễm sắc thể, chạy xong 00:36 ngày 13/12/2026 (giờ thật)

Tệp này ghi lại phần hiệu chuẩn của đợt GW, chạy **trước** khi khoá ngưỡng trong `PREREGISTRATION_GW.md` và **trước** khi chạm vào bất kỳ
lượt nào của cohort. Console: `gw_hieu_chinh_console.txt`.

## Phép đo

`code/gr1_era/doc_tho_locus.py` dựng lại trình tự bảy cửa sổ nhiễm sắc thể từ đọc thô, không lưu đọc xuống đĩa:

| Cửa sổ | Gene trong đó | Vai trò |
|---|---|---|
| `ram` | `ramR`, `ramA` | ức chế và hoạt hoá bơm AcrAB-TolC |
| `acr` | `acrR` | ức chế bơm |
| `mar` | `marR`, `marA` | ức chế và hoạt hoá |
| `sox` | `soxR`, `soxS` | cảm biến và hoạt hoá |
| `ompF`, `ompC`, `ompD` | ba porin | đường thuốc vào tế bào |

K-mer 21, **chỉ giữ k-mer xuất hiện đúng một lần trong toàn bộ LT2** (cả nhiễm sắc thể lẫn plasmid), nên đọc từ gene họ hàng không bị kéo
nhầm. Mỗi đọc được định vị bằng đường chéo có nhiều k-mer trùng nhất; đọc có hai đường chéo gần nhau là bằng chứng indel; phần đuôi dài mà
sai khác trên 30 phần trăm là bằng chứng điểm gãy.

## Một lỗi toạ độ phải ghi lại

Lần đầu em lấy toạ độ CDS thẳng từ trường `start` và `end` của `genome_feature` (BV-BRC, bộ gen 99287.12). **Sai**: trường ấy lệch 1 tới 3
base tuỳ gene, nên chín trên mười gene dịch ra không có mã mở đầu và có mã dừng giữa chừng — và lần chạy đầu tiên trên một bộ gen Kentucky
cho hàng loạt "mất mã mở đầu" và "mã dừng sớm" giả.

Cách sửa: lấy **chính trình tự CDS** qua `/api/feature_sequence` (md5 nằm trong `genome_feature`) rồi tìm khớp đúng chuỗi trong LT2. Sau khi
sửa, cả mười CDS đều kiểm được: mã mở đầu hợp lệ (`ramR` là GTG, `marR` là TTG, tám gene còn lại ATG), **không** mã dừng giữa, mã dừng đúng ở
cuối. Hai gene không có tên trong trường `gene` (`ramR` chỉ ghi "Transcriptional regulator, AcrR family", `ramA` ghi "Transcriptional
activator RamA") phải tìm theo khoảng toạ độ chứ không theo tên.

## Độ nhạy: ba trên ba

Ba bộ gen công khai mà chú giải AMRFinderPlus (do BV-BRC chạy) đã ghi sẵn một thay đổi ở `ramR`. **Không bộ nào nằm trong 41 bộ gen bỏ sót**,
nên dùng làm hiệu chuẩn thì không rò rỉ.

| Bộ gen | Lượt | Chú giải ghi | Phép của em tìm được | Số đọc đỡ |
|---|---|---|---|---|
| GCA_015919205.1, Typhimurium | SRR13123675 | `ramR_T50P` | thay axit amin **T50P** | độ sâu 26 |
| 192955.92, Kentucky | SRR2567119 | `ramR_L74RfsTer9` | lệch khung **+1 quanh codon 74** | 9 đọc |
| 28901.814 | SRR5573072 | `ramR_T57HfsTer89` | lệch khung **−1 quanh codon 56** | 26 đọc |

Ca thứ ba lệch một codon so với chú giải, đúng khoảng sai quy ước khi đánh số chỗ bắt đầu lệch khung.

## Độ đặc hiệu: sạch ở cùng serovar, nhiễu ở serovar khác

Đây là phần quyết định thiết kế của đợt.

- **Cùng serovar với tham chiếu** (GCA_015919205.1 là Typhimurium, như LT2): **không một dương tính giả nào**. Mười gene đều "không mất chức
  năng", không một SNP điều hoà nào, không một sự kiện nào đạt ngưỡng, và chỉ một thay đổi axit amin trong toàn bộ bảy cửa sổ — đúng cái thật.
- **Khác serovar**: Kentucky cho điểm gãy ở `ompC` (codon 152 và 162, 10 tới 13 đọc) và `ompD` (codon 60 và 70); bộ 28901.814 cho một indel 12
  base và hai indel 3 base ở `ompD`, một điểm gãy `ompC`, và một danh sách dài thay đổi axit amin ở `ompD`. Đó là **phân kỳ thật giữa serovar**
  so với LT2, không phải mất chức năng.

**Hệ quả, chốt vào tiền đăng ký:** đợt GW chỉ chạy trên **cohort nội bộ, toàn Typhimurium** (17 bộ gen bỏ sót, 19 sinh đôi không kháng, 10 đối
chứng dương). Giới hạn này do hiệu chuẩn quyết định, không phải chọn sau khi thấy kết quả.

## Một điều nữa hiệu chuẩn dạy

Lượt Kentucky chỉ đọc được 230.867 đọc trong số 600.000 yêu cầu (luồng kết thúc sớm), và ở độ sâu 11 tới 16 thì cửa sổ khởi động `ompF` tụt
xuống chỉ 4,5 phần trăm vị trí đạt độ sâu 4. Nên tiền đăng ký đặt **sàn chất lượng**: một gene chỉ được tính khi độ sâu trung vị từ 10 trở lên
và từ 90 phần trăm chiều dài CDS đạt độ sâu 4.
