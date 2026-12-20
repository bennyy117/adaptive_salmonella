# Chốt trước, đợt CE: báo nhầm streptomycin có phải chuyện ngưỡng không (08/12/2026, đêm thứ mười tám)

## Chuyện gì đang treo

Đợt BX (phần làm sau): trong lô chú giải 4.2.7, 13 trên 36 ô báo nhầm là streptomycin, 10 do `aadA1`. `aadA` thường cho mức kháng
streptomycin thấp, quanh 16 tới 32 mg/L. Nhãn streptomycin của đợt AW lấy **chữ phòng thí nghiệm ghi** trước, chỉ khi không có chữ mới
xếp từ MIC theo ngưỡng nhạy đến 16, kháng từ 32. Một phòng thí nghiệm dùng ngưỡng cũ cao hơn (kháng từ 64) sẽ ghi "nhạy" cho MIC 32,
và luật gọi kháng ở đó thành báo nhầm.

## Những gì em đã biết trước khi chạy

- Cách dựng nhãn của `part_aw.py` ở trên.
- Bảng thô có 6.910 bản ghi streptomycin; phương pháp, chuẩn, năm chuẩn và giá trị MIC có ở một phần bản ghi.
- Em **chưa** đếm báo nhầm streptomycin theo nguồn nhãn hay theo MIC ghi được.

## Định nghĩa, chốt trước khi chạy

- Cohort ngoài, nhãn streptomycin `aw_nhan.csv`, luật là danh mục máy mức allele (`av_bang_allele.csv`).
- **Báo nhầm:** bộ gen luật gọi kháng mà nhãn nhạy. **Nguồn nhãn:** "chữ" nếu bộ gen có bản ghi phòng thí nghiệm ghi kiểu hình, "MIC" nếu
  không, đúng thứ tự của `part_aw.py`.
- **MIC ghi được:** mọi bản ghi phòng thí nghiệm, đơn vị mg/L, của bộ gen ấy, không kể dấu.

## Dự đoán, viết trước khi chạy

**CE1.** Trong các ô báo nhầm streptomycin, **ít nhất 60 phần trăm** có nhãn từ chữ. Tin chừng 60 phần trăm.

**CE2.** Trong các ô báo nhầm có MIC ghi được, **ít nhất 60 phần trăm** có một MIC đúng 16 hoặc 32 mg/L. Tin chừng 55 phần trăm.

**CE3.** Trong các bộ gen mà luật gọi kháng streptomycin, tỉ phần nhãn nhạy ở nhóm nhãn từ chữ **ít nhất gấp đôi** ở nhóm nhãn từ MIC.
Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- CE1 và CE2 đạt: báo nhầm streptomycin phần lớn là chuyện ngưỡng của nhãn, không phải lỗi của danh mục; dòng `aadA` vào streptomycin
  đứng, và nhãn chữ streptomycin cần ghi chuẩn và năm.
- Cả hai trượt: báo nhầm có nguồn khác, và phải xem lại dòng `aadA`.

## Không được nói

- Bảng thô thiếu chuẩn và năm ở phần lớn bản ghi, nên không đọc thẳng được ngưỡng mà từng phòng thí nghiệm đã dùng.
