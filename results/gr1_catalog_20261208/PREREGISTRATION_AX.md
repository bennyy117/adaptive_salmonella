# Chốt trước, đợt AX: ngưỡng gentamicin 8 hay 16 (08/12/2026, đêm thứ bảy)

## Chuyện gì đang treo

Bảng nhãn ngoài cohort của dự án xếp lớp MIC gentamicin theo ngưỡng cũ (nhạy đến 4, trung gian 8, kháng
từ 16). Trang NARMS hiện ghi nhạy đến 2, trung gian 4, kháng từ 8. `ant(2'')-Ia` cho MIC quanh 8 tới 16
(20 trên 21 ô kháng ngoài cohort của tập đơn `ant` ở đúng 16, đợt AL). Bản bàn giao đêm thứ sáu ghi "thống
nhất ngưỡng gentamicin trước khi sửa cột GEN". Đợt này đo xem đổi ngưỡng thì đổi những gì.

## Những gì em đã biết trước khi chạy

- Gentamicin: 2.091 bộ gen có bản ghi lab, 1.680 có MIC đơn vị mg/L. Ở ngưỡng cũ: tập đơn `aph` 317 bộ
  gen, 16 kháng; tập đơn `ant` (dò một lượt) 24 bộ gen, 21 kháng, sau lượt hai 39 bộ gen, 36 kháng.
- Em **chưa** đếm có bao nhiêu ô MIC đúng 8 hay đúng 4.

## Định nghĩa

- Chỉ đổi các ô có nguồn `MIC` trong `external_labels_lab_plus_mic_clsi_source.csv`; ô có chữ lab ghi giữ
  nguyên. Xếp lại lớp từ bản ghi MIC gentamicin (`Laboratory Method`, mg/L) theo hai bộ ngưỡng: **cũ**
  (S đến 4, I 8, R từ 16) và **mới** (S đến 2, I 4, R từ 8). Trung gian bỏ.
- Phép dò như đợt J (`K.audit` từ danh mục gốc, ngưỡng không đổi) và dò hai lượt như đợt AT, chạy với bảng
  nhãn GEN mới.

## Dự đoán

**AX1.** Với ngưỡng mới, dòng `ant` vào GEN vẫn được đề nghị trên toàn bộ cohort (tỉ lệ kháng tập đơn từ
0,75). Tin chừng 80 phần trăm.

**AX2.** Với ngưỡng mới, dòng bỏ `aph` khỏi GEN vẫn được đề nghị (tỉ lệ kháng tập đơn không quá 0,25). Tin
chừng 85 phần trăm.

**AX3.** Số ô MIC gentamicin đổi từ nhạy hoặc bỏ sang kháng không quá 30. Tin chừng 55 phần trăm.

**AX4.** Với danh mục sửa cộng `blaFOX`, số ô bỏ sót GEN ở cohort ngoài đổi không quá 5 ô giữa hai ngưỡng.
Tin chừng 60 phần trăm.

## Phải báo

- Phân bố MIC gentamicin của các bộ gen có nguồn `MIC`, và theo họ mang (`ant`, `aac`, `aph`, không họ nào).
- Bảng ô đổi lớp giữa hai ngưỡng.
- Tập đơn của `ant`, `aac`, `aph` dưới hai ngưỡng.

## Không được nói

- Nhãn chữ do lab ghi theo ngưỡng của chính họ; đợt này không đụng tới chúng.
- Nội bộ không có MIC gentamicin; đợt này không nói gì về 0 trên 3 ở nội bộ.
