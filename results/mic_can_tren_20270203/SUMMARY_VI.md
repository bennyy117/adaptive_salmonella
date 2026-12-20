# Ghi chú mẫu số, viết 10:56 ngày 14/12/2026

Bảng dưới ghi độ phổ biến kháng thuốc của amoxicillin clavulanic acid là **9,1%**. Con số ấy lấy mẫu
số là cả đoàn hệ, 1.677 bộ gen. Nhưng chỉ **1.615** bộ gen có số đo cho thuốc này, nên độ phổ biến
trong số bộ gen **được đo** là **9,4%** (152 trên 1.615).

Bốn thuốc còn lại không bị ảnh hưởng vì số bộ gen được đo của chúng bằng đúng cỡ đoàn hệ: nalidixic
1,4%, chloramphenicol 3,9%, cefoxitin 7,9%, gentamicin 15,3%.

Hình chính của bản thảo thứ hai (`results/ban_thao_2_mic/hinh_1.png`) dùng mẫu số **theo từng thuốc**,
vì đó mới là "tỉ lệ kháng trong số bộ gen được xét nghiệm thuốc ấy". Chênh lệch là 0,35 điểm phần
trăm và không đổi bậc thang.

---

# Đợt HO: một cận trên có bảo đảm, an toàn khi kháng thuốc đủ phổ biến và vô dụng khi nó hiếm

Tiền đăng ký `PREREGISTRATION_HO.md` (06:18 ngày 14/12/2026, giờ thật đã chạy `date`). Chấm xong 06:43
cùng ngày. **Sáu dự đoán: ba đạt, ba trượt.**

## Câu một dòng

Cận trên một phía gọi **84,9%** bộ gen là chắc nhạy với tỉ lệ gọi sai dưới 3,5%, nhưng tỉ lệ ca **thật
sự kháng** bị bỏ sót chạy từ **1,4%** ở amoxicillin clavulanate tới **100%** ở nalidixic acid, và nó bám
đúng theo chuyện kháng thuốc có phổ biến hay không.

## 1. Đổi hình dạng, không đổi mô hình

Đợt HN cho thấy thước đo theo khoảng gần như rỗng: tập hai phía hay chạm trần lưới nên mọi quan sát chặn
trên đều được tính là phủ, 96,8% một cách tầm thường. Lỗi ấy nằm ở **hình dạng** của tập.

Nên đợt này trả về **một cận trên** `U`: mức nhỏ nhất mà mô hình tin MIC vượt qua với xác suất không quá
alpha. Cận trên không thể thoả tầm thường; nếu nó bằng mức cao nhất thì nó **vô dụng**, và chuyện vô dụng
ấy đếm được. Mô hình, cách hiệu chuẩn chéo theo dòng, mức danh nghĩa đều giữ nguyên.

## 2. Một lỗi đảo chiều, và vì sao nó không phải phát hiện

Lần chạy đầu cho độ phủ trung bình **0,610** trong khi cấu trúc phải bảo đảm 0,90. Đó là **mâu thuẫn
toán học**, không phải kết quả, nên em suy lại trên giấy chứ không dò số.

Em đã lấy điểm lệch là khối xác suất ở mức **trên** quan sát rồi lấy phân vị trên. Làm thế thì bảo đảm
quay ngược chiều: nó cho `P(mức thật >= U)`, không phải `P(mức thật <= U)`. Suy đúng thì
`U = max{L : F(L-1) <= q}`, nên `mức thật j <= U` khi và chỉ khi `F(j-1) <= q`, tức **điểm lệch phải là
khối xác suất ở mức dưới**. Sửa rồi chạy lại thì độ phủ trung bình thành **0,9029**.

Tệp của lần chạy sai giữ ở `ho_theo_o_LOI_DAO_CHIEU.csv`. Lý do sửa là suy luận độc lập với dữ liệu, nên
đây không phải chỉnh cho vừa số.

## 3. Kết quả

| thuốc | độ phủ | tỉ lệ vô dụng | tỉ lệ xếp chắc nhạy | gọi sai trong nhóm chắc | **ca kháng bị bỏ sót** | số ca kháng |
|---|---:|---:|---:|---:|---:|---:|
| nalidixic acid | 0,855 | 0,000 | 1,000 | 0,014 | **1,000** | 23 |
| chloramphenicol | 0,906 | 0,017 | 0,982 | 0,035 | **0,563** | 66 |
| cefoxitin | 0,925 | 0,069 | 0,913 | 0,009 | 0,023 | 132 |
| amoxicillin/clavulanic acid | 0,984 | 0,089 | 0,729 | 0,007 | **0,014** | 152 |
| gentamicin | 0,939 | 0,157 | 0,810 | 0,004 | **0,016** | 256 |
| ciprofloxacin | 0,954 | 0,002 | 0,658 | 0,021 | không tính được | 2 |
| sulfisoxazole | 0,932 | 0,148 | 0,852 | 0,000 | không tính được | 0 |
| azithromycin | 0,903 | 0,000 | không có ngưỡng | | | 0 |
| ceftiofur | 0,820 | 0,069 | không có ngưỡng | | | 0 |
| streptomycin | 0,809 | **0,458** | không có ngưỡng | | | 0 |

## 4. Chấm sáu dự đoán

| mã | dự đoán | tin | kết quả | số thật |
|---|---|---:|---|---|
| HO1 | độ phủ trong 0,03 quanh 0,90, từ 6 trên 10 | 60 | **TRƯỢT** | 3 trên 10, nhưng **trung bình 0,9029** |
| HO2 | tỉ lệ vô dụng dưới 0,30, từ 6 trên 10 | 55 | **ĐẠT** | 9 trên 10, trung bình 0,101 |
| HO3 | nalidixic, độ phủ ca kháng từ 0,70 | 50 | **TRƯỢT** | **0,000** |
| HO4 | trong nhóm chắc nhạy, gọi sai không quá 0,05, từ 5 trên 7 | 65 | **ĐẠT** | 7 trên 7 |
| HO5 | tỉ lệ xếp chắc nhạy từ 0,60, từ 4 trên 7 | 60 | **ĐẠT** | 7 trên 7, trung bình 0,849 |
| HO6 | chéo theo dòng hơn conformal chuẩn, từ 6 trên 10 | 55 | **TRƯỢT** | 4 trên 10 |

Sáu phép thử thật, tin đặt trước dự báo 2,55 lần trượt, trượt 3. Hiệu chuẩn sát, sau khi em hạ tin xuống
vì đêm nay tự tin quá mức.

## 5. HO4 đạt, nhưng ở hai thuốc nó đạt một cách RỖNG

Đây là chỗ quan trọng nhất của đợt, và phải nói thẳng.

HO4 đo tỉ lệ **gọi sai** trong nhóm chắc nhạy, và nó đạt 7 trên 7. Nhưng ở nalidixic acid, phương pháp
gọi **toàn bộ 1.677** bộ gen là chắc nhạy, sai 23 ca, mà tổng số ca kháng cũng đúng **23**. Tức tỉ lệ sai
chỉ 1,37% **vì kháng thuốc quá hiếm**, còn thực chất nó bỏ sót **100%** ca kháng.

Con số đúng để đọc là tỉ lệ **ca thật sự kháng bị gọi là nhạy**, và nó chia đôi rất rõ:

| thuốc | tỉ lệ kháng trong đoàn hệ | ca kháng bị bỏ sót |
|---|---:|---:|
| nalidixic acid | 1,4% | **100,0%** |
| chloramphenicol | 3,9% | **56,25%** |
| cefoxitin | 7,9% | 2,3% |
| amoxicillin/clavulanic acid | 9,1% | 1,4% |
| gentamicin | 15,3% | 1,6% |

**Phương pháp an toàn khi kháng thuốc đủ phổ biến để học, và hỏng hoàn toàn khi nó hiếm.** Ranh giới
trong dữ liệu này nằm đâu đó giữa 3,9% và 7,9%. Ghi rõ: cách đọc theo tỉ lệ phổ biến là **hậu nghiệm**,
nhưng nó là một phép **đo** trên năm thuốc, không phải tương quan uốn cho vừa số.

## 6. HO6 trượt: lợi thế của đợt HK không chuyển sang được

Chéo theo dòng chỉ hơn conformal chuẩn ở **4 trên 10** thuốc với cận trên, trong khi với tập hai phía nó
hơn ở 8 trên 10 (đợt HK) và 7 trên 10 (đợt HN). Nên lợi thế ấy **gắn với hình dạng tập hai phía**, không
phải một tính chất chung của cách hiệu chuẩn.

## 7. Không được viết

- Không được trích HO4 mà không kèm tỉ lệ ca kháng bị bỏ sót. Ở hai thuốc nó đạt một cách rỗng.
- Không được nói phương pháp dùng được trên lâm sàng nói chung. Nó dùng được **ở thuốc có kháng thuốc đủ
  phổ biến**, và ở nalidixic acid nó bỏ sót tất cả.
- Không được báo độ phủ mà không báo tỉ lệ vô dụng. Streptomycin vô dụng ở 45,8% số ca.
- Không được nói chéo theo dòng tốt hơn nói chung: HO6 trượt.
- Mục 5 là cách đọc **hậu nghiệm**, dù dựa trên phép đo.
