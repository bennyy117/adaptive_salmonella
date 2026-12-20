# Đợt HAN: chấm lại Hình 5A và các phép chữa phía mô hình bằng nhãn kháng đúng theo CLSI

Viết 21:19 ngày 14/12/2026, đêm 91. Chốt trước ở `PREREGISTRATION_HAN.md`, viết 20:58, trước khi tính
bất kỳ kết quả nhãn đúng nào; không sửa sau khi chạy. Mọi con số dưới đây được `verify_han.py` tính lại
độc lập (mục Kiểm chứng ở cuối).

**Kết quả đầu dòng.** Hình 5A **đứng được** khi sửa nhãn: thứ tự bốn phép chữa theo tỉ số bề rộng và
theo giá đều giữ nguyên, Pearson từ 0,993 xuống **0,965**, Spearman vẫn 0,800 với đúng cặp đảo cũ. Nhưng
**một điểm đổi hẳn nghĩa**: giá của tăng cường gradient tăng từ 0,053 lên **0,229**, gấp hơn bốn lần,
gần bằng giá của gộp chéo dòng cộng trọng số (0,275). Lý do: dưới nhãn đúng, tăng cường **bỏ sót
sulfisoxazole kháng mà mô hình tuyến tính bắt được** (0,1086 so với 0,0136), nên phần giảm bỏ sót của nó
co từ 0,0540 xuống 0,0124. Câu "tăng cường không nới tập mà rẻ, chỉ sau trọng số cân bằng" không còn
đúng theo nghĩa rẻ; nó vẫn đứng thứ hai về giá nhưng sát thứ ba. Lợi bỏ sót của MLP ở đợt HAI **đứng
vững** khi sửa nhãn.

## Cổng: chạy lại phải lặp lại đúng số cũ

| cổng | nội dung | kết quả |
|---|---|---|
| G1 | chạy lại HAB và HAA với nhãn cũ, 51 ô có ngưỡng, các cột vô dụng, dám quyết, bỏ sót | trùng hẳn cả hai dòng |
| G2 | chạy lại HY với nhãn cũ, mọi cột, 51 ô | trùng hẳn |

Nên mọi chênh lệch dưới đây là của **nhãn**, không phải của cách chạy lại.

## Đếm trước (chỉ đếm nhãn)

631 ca kháng theo quy ước thành **868** theo nhãn đúng (sulfisoxazole thêm 227, cefoxitin thêm 10). Ô có
tỉ lệ bỏ sót xác định (ít nhất 5 ca kháng) từ 23 lên **29**; đợt HY có thêm sulfisoxazole vào nhóm thuốc
đủ 20 ca kháng (5 thành 6 thuốc).

## Tăng cường (HAB) và bỏ tỉ lệ odds (HAA)

Gộp đúng kiểu hai đợt gốc: bản không lọc, 51 ô có ngưỡng.

| | quy ước | nhãn đúng |
|---|---|---|
| bỏ sót, nền tuyến tính | 0,1080 | 0,0808 |
| bỏ sót, tăng cường | 0,0540 | 0,0684 |
| bỏ sót, bỏ tỉ lệ odds | 0,0331 | 0,0274 |
| dám quyết: nền, tăng cường, bỏ tỉ lệ odds | 0,8577, 0,8549, 0,8070 | không đổi |
| giá tăng cường | 0,053 | **0,229** |
| giá bỏ tỉ lệ odds | 0,677 | **0,948** |

Tỉ lệ dám gọi chắc nhạy không phụ thuộc nhãn nên đứng yên; chỉ mẫu số của giá đổi. Theo thuốc, nhãn đúng
chỉ đổi hai chỗ: cefoxitin (nền 0,0229 thành 0,0214) và **sulfisoxazole**, nơi trước đây không có ca kháng
nào nên tỉ lệ bỏ sót không xác định. Giờ nó có: nền tuyến tính 0,0136, bỏ tỉ lệ odds 0,0136, **tăng
cường 0,1086**. Phần thắng ở chloramphenicol (0,5625 xuống 0,0469) vẫn nguyên, nhưng bị phần thua mới ở
sulfisoxazole ăn gần hết.

## Đợt HY: trọng số cân bằng lớp và gộp chéo dòng cộng trọng số

Ở HY nhãn còn đi vào **hàm mục tiêu** của nhánh cân bằng lớp, nên phải khớp lại chứ không chỉ chấm lại.
Dưới quy ước cũ sulfisoxazole không có ca kháng nào, nên cân bằng lớp ở thuốc ấy là phép không làm gì.

- Bỏ sót trung bình theo thuốc của nền: 0,3308 thành 0,2777 (sáu thuốc thay vì năm).
- Trọng số cân bằng lớp: giá **0,027 giữ nguyên** (0,02738 thành 0,02740), tỉ số bề rộng 1,067 thành
  1,066. Phần giảm bỏ sót co từ 0,2931 xuống 0,2441 nhưng phần dám quyết mất cũng co theo đúng tỉ lệ.
- Gộp chéo dòng cộng trọng số: giá 0,237 thành **0,275**, tỉ số bề rộng 1,247 không đổi.

## Hình 5A, nhãn đúng

| phép chữa | tỉ số bề rộng cũ | nhãn đúng | giá cũ | nhãn đúng |
|---|---|---|---|---|
| tăng cường gradient | 1,011 | 1,011 | 0,053 | **0,229** |
| trọng số cân bằng lớp | 1,067 | 1,066 | 0,027 | **0,027** |
| gộp chéo dòng cộng trọng số | 1,247 | 1,247 | 0,237 | **0,275** |
| bỏ tỉ lệ odds | 1,922 | 1,922 | 0,677 | **0,948** |

Pearson r **0,965** (p 0,035), Spearman rho **0,800** (cặp đảo vẫn là tăng cường với trọng số cân bằng).
Đường mới: giá bằng 0,920 nhân tỉ số bề rộng trừ 0,837 (cũ 0,712 và 0,686). Một phép chữa không nới tập
giờ được dự báo tốn 0,083 thay vì 0,027.

Đọc theo quy tắc đã chốt: thứ tự giá giữ nguyên và Pearson vẫn từ 0,90 trở lên, nên **Hình 5A đứng nguyên
ý nghĩa, chỉ thay bốn con số**. Nhưng có một điều bảng không tự nói: hai phép chữa gần như không nới tập
(1,011 và 1,066) giờ chênh nhau về giá **8,4 lần** (0,229 so với 0,027), trong khi trước là 2 lần. Quan hệ
độ lớn đứng được chủ yếu nhờ điểm bỏ tỉ lệ odds ở đầu kia; ở đầu rẻ, tỉ số bề rộng gần 1 không còn hứa
hẹn giá rẻ.

## Bốn nhánh của HAI dưới nhãn đúng (đã biết từ HAI, không chấm)

| | lin | mlp | gcn | xao | don |
|---|---|---|---|---|---|
| bỏ sót P1, quy ước | 0,1080 | 0,0505 | 0,1341 | 0,2247 | 0,0418 |
| bỏ sót P1, nhãn đúng | 0,0808 | 0,0398 | 0,1505 | 0,1928 | 0,1007 |
| dám quyết P1 | 0,8577 | 0,8650 | 0,8713 | 0,8936 | 0,8928 |
| bỏ sót P2, quy ước | 0,0348 | 0,0279 | 0,0540 | 0,1080 | 0,0209 |
| bỏ sót P2, nhãn đúng | 0,0274 | 0,0224 | 0,0684 | 0,0933 | 0,0348 |
| dám quyết P2 | 0,7739 | 0,7846 | 0,7901 | 0,7835 | 0,8120 |

**Lợi của MLP đứng vững** dưới cả hai cách hiệu chuẩn: P1 0,0808 xuống 0,0398, P2 0,0274 xuống 0,0224,
và dám quyết vẫn tăng, nên "giá" P1 của nó âm (−0,177 theo nhãn đúng, −0,126 theo quy ước). Lợi của don
**đảo chiều** (P1 0,1007 so với 0,0808), như đã ghi ở HAI. GCN tệ hơn tuyến tính dưới cả hai nhãn.

## Chấm dự đoán

| mã | tin | dự đoán | kết quả |
|---|---|---|---|
| HAN1 | 85 | tăng cường vẫn giảm bỏ sót theo nhãn đúng | **đạt** |
| HAN2 | 70 | giá tăng cường tăng lên trên 0,053 | **đạt** |
| HAN3 | 90 | bỏ tỉ lệ odds vẫn giảm bỏ sót | **đạt** |
| HAN4 | 70 | giá bỏ tỉ lệ odds tăng lên trên 0,677 | **đạt** |
| HAN5 | 80 | thứ tự theo tỉ số bề rộng giữ nguyên | **đạt** |
| HAN6 | 45 | thứ tự theo giá giữ nguyên | **đạt** |
| HAN7 | 65 | Pearson từ 0,90 trở lên | **đạt** |
| HAN8 | 55 | trọng số cân bằng vẫn rẻ nhất | **đạt** |
| HAN9 | 60 | giá trọng số cân bằng tăng lên trên 0,027 | **trượt** |
| HAN10 | 50 | giá gộp chéo dòng trong 0,10 quanh 0,237 | **đạt** |

Chín đạt, một trượt. Dự báo tổng số sai là 3,30, thực tế 1: em đặt độ tin quá thấp, đúng mẫu hình đã ghi
cho các đợt kiểm lại (dự đoán tính chất của dữ liệu dễ hơn dự đoán ý tưởng mới của chính mình).

**HAN9 chấm trượt dù theo chữ thì đạt.** Ngưỡng 0,027 em viết là số cũ **đã làm tròn**; số cũ thật là
0,02738, tức đã trên ngưỡng ngay cả khi không có gì đổi. Số mới là 0,02740. Quy tắc dựng từ đêm 32 nói
đúng trường hợp này: dự đoán "tăng lên trên" lấy số cũ làm tròn làm ngưỡng thì chấm trượt khi số mới bằng
số cũ ở cùng độ chính xác. `cham_han.txt` in cả hai cách đọc. Đây là lần thứ hai lỗi đặt ngưỡng này
xuất hiện; lần sau ngưỡng phải ghi số cũ đủ chữ số kèm một biên.

## Nghĩa là gì cho bản thảo

1. **Hình 5A**: thay bốn điểm bằng (1,011; 0,229), (1,066; 0,027), (1,247; 0,275), (1,922; 0,948). Pearson
   0,965, rho 0,800, đường 0,920 và 0,837. Câu "a repair that does not widen the sets at all is predicted
   to cost 0.027" phải thành 0,083.
2. **Đoạn về tăng cường** phải viết lại: dưới nhãn đúng nó hạ bỏ sót từ 0,0808 xuống 0,0684 chứ không
   "halves 0.108 to 0.054", và giá 0,229 chứ không 0,053. Chloramphenicol vẫn đúng (0,5625 xuống 0,0469),
   nhưng phải thêm rằng tăng cường bỏ sót 0,1086 ca sulfisoxazole kháng so với 0,0136 của tuyến tính.
3. **Câu "second only to class weighting"** vẫn đúng về thứ hạng, nhưng "cheap" thì không: nó giờ sát
   gộp chéo dòng cộng trọng số.
4. **Bỏ tỉ lệ odds**: 0,108 xuống 0,033 thành 0,0808 xuống 0,0274; giá 0,677 thành 0,948.
5. **Hình 5B** (quét trọng số lớp) **chưa chấm lại** trong đợt này; trọng số lớp dùng nhãn trong hàm mục
   tiêu, nên nó cần khớp lại như HY.

## Tệp

- `PREREGISTRATION_HAN.md`; `cham_han.txt`; `han_so_bao_cao.json`; `ledger_rows.csv`.
- `han_cu_va_dung.csv`: **bảng số cũ và số nhãn đúng** cạnh nhau, mọi đại lượng.
- `han_theo_o.csv` (51 ô, ba nhánh, cả hai nhãn) và `han_du_doan_phan*.npz` (ma trận xác suất, điểm lệch).
- `hy_quy_uoc.csv`, `hy_kiem_duyet.csv`, `hy_kiem_duyet_theo_thuoc.csv`, `hy_*_du_doan_phan*.npz`.
- Mã: `code/gr1_mic/han_chay.py`, `han_hy.py`, `han_cham.py`, `han_so_cai.py`.

## Kiểm chứng

`verify_han.py` viết lại nhãn kháng, phân vị conformal thường và có trọng số, cận trên, điểm lệch, tỉ số
mật độ và cách gộp của từng đợt gốc, rồi tính lại từ các mảng đã lưu **từng ô** của cả ba nhánh HAB/HAA và
cả bốn nhánh HY dưới hai nhãn, hai cổng, mọi con số trong `han_so_bao_cao.json`, phép chấm, sổ cái, và
dựng lại nguyên văn các dòng bảng và câu chứa số trong tệp này. Kết quả ở `verify_han.txt`.
