# Đối chiếu catalog sau khôi phục query, 07/11/2026

Đã hoàn tất bước khôi phục query và mapping STRING. Chốt bước chú giải dưới đây trước khi xem các hit AMR của 304 feature mới. Đây là pilot chú giải bằng trình tự, không sử dụng phenotype, không huấn luyện GCN và không thay kết quả mô hình cũ.

## Nguồn và cấu hình

Tải mới toàn bộ AMRProt.fa và ReferenceGeneCatalog.txt từ cơ sở AMRFinderPlus chính thức. Không dùng tệp `.part` cũ. Phiên bản tại preflight là **2026-10-29.1**, database format 4.2.0. Ưu tiên URL release cụ thể; ghi SHA256 và phiên bản trước/sau tải để khóa snapshot. Protein FASTA dự kiến khoảng 4,7 MB, giới hạn từng tệp dưới 25 MB. Raw data, database DIAMOND và hit nằm riêng trong vùng local.

Chạy DIAMOND very-sensitive, E-value ≤1e-10, max targets 25, max HSP 1, hai luồng. Chỉ xem hit đạt identity ≥95%, coverage query và subject ≥90% là ứng viên homolog. Giữ các ngưỡng dù kết quả âm tính. Gán loại từ metadata catalog (AMR, STRESS, VIRULENCE), không gộp stress/metal/virulence thành kháng kháng sinh.

Các hàng chỉ có thông tin point mutation, subtype POINT/POINT_DISRUPT hoặc phân loại tương tự không được gọi là gene AMR từ việc có homolog. Phân tích này không kiểm tra biến thể vị trí đặc hiệu. Nếu nhiều hit có bitscore ít nhất 95% hit tốt nhất nhưng khác gene family hoặc khác loại, giữ mơ hồ. Nếu chỉ khác allele cùng family thì chỉ ghi mức family, không tự gọi allele. Chỉ ghi exact protein match khi so trực tiếp chuỗi query và reference giống hệt, không dựa vào pident làm tròn.

Tải thêm các bảng mutation, susceptible/disruption và suppress của cùng release. Reference chỉ dùng cho point mutation/disruption hoặc bị suppress cho Salmonella được giữ riêng trong audit, không gộp thành ứng viên gene AMR. Các loại STRESS và VIRULENCE cũng được báo riêng.

Đối với một feature có nhiều sequence đại diện, mọi sequence phải có homolog cùng family và loại mới được ghi là feature candidate đồng thuận. Giữ riêng trường hợp thiếu hit hoặc không đồng thuận. Homology không xác nhận biểu hiện, chức năng hoặc kiểu hình kháng thuốc.

## Đối chứng

Thêm một positive control là protein đầu tiên theo accession trong catalog thuộc loại AMR không phải POINT, dài ít nhất 30 aa. Kiểm tra khôi phục đúng chuỗi reference trong kết quả tìm kiếm.

Xáo vị trí amino acid của từng query một lần bằng seed 20261107, giữ độ dài và thành phần amino acid. Lưu query xáo và SHA256, kể cả trường hợp chuỗi không đổi. Chạy cùng điều kiện. Nếu đối chứng xáo có homolog vượt ngưỡng, ghi cảnh báo specificity và không tự điều chỉnh ngưỡng để loại nó.

## Giới hạn

Đây là DIAMOND đối chiếu protein catalog. **Không gọi là đã chạy executable AMRFinderPlus**, vốn dùng thêm thuật toán, HMM và quy tắc curated/taxon. Không tuyên bố đã hoàn thành bước AMR/VFDB của GR1. Phân tích chỉ áp dụng 304 feature vừa lấy được query, không đại diện toàn bộ 18.125 gene. Mọi kết quả đều lưu lại, kể cả không có homolog loại AMR.

Nguồn: [AMRFinderPlus database](https://github.com/ncbi/amr/wiki/AMRFinderPlus-database), [phương pháp AMRFinderPlus](https://github.com/ncbi/amr/wiki/Methods).
