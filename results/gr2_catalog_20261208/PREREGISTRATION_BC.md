# Chốt trước, đợt BC: bộ gen sai ở nhóm thuốc này có sai ở nhóm thuốc kia không (08/12/2026, đêm thứ chín)

## Chuyện gì đang treo

Đêm qua đợt BA kết luận rằng ô sai còn lại của luật là **chuyện cấp mẫu**, vì chúng dồn vào vài chục bộ
gen chứ không rải đều. Nhưng phép hoán vị chỉ nói rằng chúng dồn; nó không nói rằng cái dồn ấy là một
tính chất **của bộ gen** có thể đoán trước. Một phép thử thật phải chia tập thuốc làm hai, đếm sai ở
nửa này, rồi hỏi nó có đoán được sai ở nửa kia không. Nửa cũ và nửa mới của dự án là một chỗ chia sẵn
và sòng phẳng: chín thuốc cũ dùng bảng nhãn của đợt AV, bảy thuốc mới dùng bảng nhãn dựng ở đợt AW, hai
nguồn nhãn khác nhau, hai đêm khác nhau.

Phần quan trọng là phải **bỏ các bộ gen trống allele ra**. Với chúng, luật đoán âm ở mọi thuốc, nên sai
ở nửa này kéo theo sai ở nửa kia một cách tự động. Câu hỏi thật chỉ có nghĩa với các bộ gen **có mang
allele**.

## Những gì em đã biết trước khi chạy

- Đợt BA: 102 ô bỏ sót, trong đó **64 ở nửa cũ** và **38 ở nửa mới**; 65 bộ gen có ít nhất một ô bỏ
  sót, trong đó 28 bộ trống allele (chúng giữ 50 ô) và 37 bộ có mang allele (giữ 52 ô). 179 ô báo
  nhầm, 12 bộ gen có từ 3 ô.
- Em **chưa** lập một bảng chéo nào giữa nửa cũ và nửa mới, cho bỏ sót hay báo nhầm.

## Định nghĩa, chốt trước khi chạy

**Hai nửa.** Nửa A = chín thuốc của đợt AV (AMP, AUG, AXO, CHL, FIS, FOX, TET, NAL, GEN). Nửa B = bảy
thuốc có luật của đợt AW (ceftiofur, cefotaxime, trimethoprim với sulfamethoxazole, trimethoprim,
azithromycin, kanamycin, streptomycin). Đúng tập của đợt BA, không đổi.

**Tập xét.** Bộ gen cohort ngoài **có mang ít nhất một allele** ngoài `mdsA` và `mdsB`, và có ít nhất
một ô kháng ở nửa A **và** ít nhất một ô kháng ở nửa B. Nhóm trống allele chấm riêng, chỉ để minh họa,
không vào phép thử chính.

**Phép thử chính.** Bảng 2 nhân 2: bộ gen có ít nhất một ô bỏ sót ở nửa A hay không, nhân với có ít
nhất một ô bỏ sót ở nửa B hay không. Fisher hai phía, cùng tỉ số chênh và khoảng tin cậy.

**Phép thử thứ hai.** Cùng bảng cho ô **báo nhầm**, với tập xét là các bộ gen có ít nhất một ô nhạy ở
cả hai nửa.

**Chỉnh theo cơ hội.** Vì số ô kháng mỗi bộ gen khác nhau, em báo thêm một phép hồi quy logistic đơn:
có bỏ sót ở nửa B, giải thích bởi (có bỏ sót ở nửa A) cộng log số ô kháng ở nửa B cộng log số allele
mang. Báo hệ số và p của biến đầu.

**Chiều ngược.** Làm lại với vai trò hai nửa đổi chỗ, để chắc kết quả không phụ thuộc chiều.

## Dự đoán, viết trước khi chạy

**BC1, phép chính.** Trong các bộ gen mang allele, bộ có ít nhất một ô bỏ sót ở nửa A có tỉ lệ bỏ sót ở
nửa B **cao hơn** bộ không có, với p Fisher dưới 0,05. Tin chừng 65 phần trăm.

**BC2.** Tỉ số chênh của phép thử chính từ 3 trở lên. Tin chừng 50 phần trăm.

**BC3.** Điều tương tự đúng cho ô báo nhầm, p dưới 0,05. Tin chừng 55 phần trăm.

**BC4.** Trong hồi quy có chỉnh số ô kháng và số allele, hệ số của "có bỏ sót ở nửa A" vẫn dương với p
dưới 0,05. Tin chừng 55 phần trăm.

**BC5 (không phải phép thử mới).** Với nhóm **trống allele**, liên hệ giữa hai nửa là tuyệt đối: mọi ô
kháng đều là ô bỏ sót ở cả hai nửa. Tin chừng 95 phần trăm.

**BC6.** Chiều ngược (nửa B đoán nửa A) cũng cho p dưới 0,05. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- BC1 và BC3 đạt: câu "sai số còn lại là chuyện cấp mẫu" có một phép thử ngoài mẫu đỡ, không chỉ một
  phép hoán vị, và danh sách bộ gen đáng ngờ là một công cụ sàng lọc dùng được.
- BC1 trượt: phép hoán vị của đợt BA chỉ đo được rằng ô sai dồn, chứ không cho phép nói "bộ gen này
  đáng ngờ"; và câu trong bản bàn giao phải hẹp lại đúng như thế.

## Phải báo dù kết quả thế nào

- Bảng 2 nhân 2 đầy đủ cho cả hai chiều và cả hai loại sai, kèm số bộ gen trong từng ô.
- Danh sách bộ gen mang allele sai ở cả hai nửa, kèm thuốc và allele.
- Cùng các con số cho nhóm trống allele, tách riêng.

## Không được nói

- Nửa B bị streptomycin chi phối (608 trên 871 ô kháng, 33 trên 38 ô bỏ sót), nên phép thử này phần
  lớn là "sai ở chín thuốc cũ có đoán được sai ở streptomycin không".
- Nhãn hai nửa đến từ hai nguồn khác nhau, nên một liên hệ dương cũng có thể là dấu của một phòng thí
  nghiệm hay một lô mẫu, chứ không nhất thiết là của một chủng.
