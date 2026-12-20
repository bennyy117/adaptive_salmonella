# Pilot truy nguồn locus tag, chốt trước khi mở rộng truy vấn

Preflight cho thấy tìm `GXP82_000609` trong protein trả về 0, nhưng trong nuccore có bản ghi 1821385477. Liên kết nuccore → assembly dẫn đến GCA_011357145.1, thuộc đúng cohort gốc và có gene này hiện diện theo ma trận. Chưa từ đó khẳng định đã lấy đúng trình tự; cần kiểm tra GFF và FASTA của chính assembly.

## Mẫu pilot cố định

Giữ GXP82_000609 là positive control của đường truy xuất, ghi riêng vì đã xem metadata. Chọn thêm 12 feature thuộc nhóm `no_query_sequence`, có mặt trong sáu genome nguồn và khớp dạng locus tag viết hoa. Sắp xếp feature theo thứ tự từ điển, lấy feature đầu tiên của mỗi tiền tố locus tag khác nhau, rồi lấy 12 tiền tố đầu tiên. Không thay feature khi gặp lỗi, không chọn theo nhãn, điểm readout hoặc kết quả homology.

## Điều kiện truy nguồn

Tra exact term bằng ESearch nuccore, giới hạn tối đa 5 kết quả. Dùng ELink sang assembly và ESummary để lấy GenBank accession. Chỉ tải khi có đúng một GenBank assembly phiên bản cụ thể nằm trong cohort và feature được gọi hiện diện ở chính genome đó. Không tự nâng phiên bản assembly hoặc lấy genome ngoài cohort. Sau khi tải, locus tag mục tiêu phải khớp literal với CDS/gene trong GFF và protein_id phải có trong FASTA; nếu không thì không chấp nhận bằng kết quả tìm kiếm.

Lưu toàn bộ JSON tìm kiếm/liên kết/tóm tắt, URL, thời điểm và SHA256. Tối đa khoảng 1,8 request E-utilities mỗi giây, tuần tự, hai lần thử khi lỗi tạm thời. Response 0, response rỗng hoặc lỗi API không có nghĩa gene không tồn tại.

## Trích query từ nguồn bổ sung

Sau khi xác nhận archive nguồn, có thể dùng tất cả protein trong archive để tìm thêm feature chưa có query theo các quy tắc literal, hiện diện và chống va chạm ở PLAN.md. Việc mở rộng này chỉ dùng genotype. Giữ sáu nguồn cũ để so sánh và tái tạo query cũ.

Mọi query/hit mới là đầu vào ứng viên thử nghiệm. Chưa thay graph hoặc chạy dự đoán GCN chính. Khôi phục trình tự đại diện của một cluster không phải là gọi allele/đột biến cho từng isolate.
