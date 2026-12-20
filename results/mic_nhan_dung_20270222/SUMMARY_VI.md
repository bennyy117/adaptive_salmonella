# Đợt HAM: chạy lại HO, HS, HY với nhãn kháng đúng theo CLSI

**Trả lời một dòng.** Sửa nhãn làm dịch chuyển phần lớn con số đầu bài của ba đợt: bỏ sót trung bình theo thuốc 0,323 xuống 0,271, ma trận hai nhân hai 0,331 / 0,038 / 0,147 / 0,028 xuống 0,278 / 0,034 / 0,124 / 0,025, giá trên đơn vị của hiệu chuẩn 0,237 lên 0,275 và tỉ số hai giá 8,7 lên 10,0. Nhưng không kết luận nào trong mười kết luận đã chốt trước bị lật. Đa số dịch chuyển là pha loãng: sulfisoxazole, nay có 227 ca kháng, vào mọi trung bình với bỏ sót gần 0. Mô hình đã học vùng "> 256" từ chính quan sát kiểm duyệt, nên đổi nhãn chủ yếu chỉ đổi mẫu số.

## Đã làm gì, theo thứ tự

1. Phép đếm khả thi, `ham_kha_thi.py`, giờ tệp 20:58:55, không khớp mô hình. Chỉ hai thuốc đổi nhãn, và chỉ theo một chiều: sulfisoxazole từ 0 lên 227 ca kháng (phổ biến 0,1451), cefoxitin từ 132 lên 142. Không bộ gen nào lật từ kháng sang không kháng. Tổng ca kháng trên tập ô của HO và HS từ 631 lên 868.
2. `PREREGISTRATION_HAM.md`, viết từ 21:02 đến 21:03, trước mọi lần khớp. Gồm 17 phép thử có xác suất, mười kết luận K1 đến K10 kèm quy tắc "lật", quy tắc rỗng và quy tắc đọc Đ1 đến Đ6.
3. Ba bản sao `ham_ho.py`, `ham_hs.py`, `ham_hy.py`. `diff` với bản gốc chỉ cho thấy một dòng nhãn, một dòng import, thư mục ra và lời đầu tệp. Cả ba chạy song song từ 21:03:51, mỗi tiến trình 3 luồng. HO xong lúc 21:17, HY lúc 21:23, HS lúc 21:30. Thứ tự ưu tiên HY, HS, HO trong chỉ thị không cần dùng đến, vì cả ba xong trước hạn.
4. `ham_cham.py` chấm. Nó chép đúng phép gộp của `cham_ho.py`, `cham_hs.py`, `cham_hy.py`, `hinh_bai2.py` và `hinh5_bai2.py`, rồi chạy cùng một hàm trên tệp theo ô CŨ và MỚI.

## Kiểm tái lập, trước khi đọc bất kỳ con số nào

- **Đ1, tái lập.** Ở mọi thuốc không đổi nhãn, mọi cột theo ô của lần chạy lại bằng tệp cũ, sai khác lớn nhất 0. Đó là 64 trên 80 ô của HO, 64 trên 80 ô của HS và 35 trên 51 ô của HY. Vậy lần chạy lại là phép đổi nhãn thuần, không có sàn nhiễu.
- **Đ2, phần không dùng nhãn.** Các cột không dùng nhãn giống hệt ở cả 80, 80 và 51 ô, kể cả cefoxitin và sulfisoxazole.
- **Đ3, phép gộp.** Tính lại 49 con số cũ từ tệp theo ô cũ, cả 49 khớp số bản thảo in, sai không quá một đơn vị ở chữ số cuối. Ba bảng theo thuốc mới của tôi cũng khớp tuyệt đối với bảng do chính `cham_ho.py`, `cham_hs.py`, `cham_hy.py` gốc sinh ra trên tệp mới (sai khác 0, không lệch NaN).

## Bảng cũ đối mới, mọi con số bản thảo trích

Cột "cũ" là số tính lại từ tệp theo ô cũ, cột "đúng" là số trên nhãn đúng. Cả hai in ở đúng độ chính xác bản thảo in. "Dịch chuyển" theo quy tắc Đ4: số làm tròn tới độ chính xác ấy có đổi không. Bảng này sinh tự động từ `ham_cu_moi.csv` bằng `ham_bang_md.py`. Tệp CSV có thêm 49 dòng không trích, như các tỉ lệ chắc theo nhánh và các số theo thuốc của HS.

| mã | con số | cũ | đúng | dịch chuyển | vì sao |
|---|---|---|---|---|---|
| HO.1 | do phu trung binh | 0,9029 | 0,9029 | khong doi | không dùng nhãn |
| HO.1 | ti le chac nhay trung binh | 0,849 | 0,849 | khong doi | không dùng nhãn |
| HO.1 | vo dung trung binh | 0,101 | 0,101 | khong doi | không dùng nhãn |
| HO.2 | bo sot amoxicillin/clavulanic acid | 0,014 | 0,014 | khong doi | nhãn thuốc này không đổi |
| HO.2 | bo sot cefoxitin | 0,023 | 0,021 | co | thêm 9 ca kháng ở ô đủ 5 ca, không ca nào bị gọi chắc nhạy |
| HO.2 | bo sot chloramphenicol | 0,5625 | 0,5625 | khong doi | nhãn thuốc này không đổi |
| HO.2 | bo sot gentamicin | 0,016 | 0,016 | khong doi | nhãn thuốc này không đổi |
| HO.2 | bo sot nalidixic acid | 1,000 | 1,000 | khong doi | nhãn thuốc này không đổi |
| HO.2 | bo sot sulfisoxazole |  | 0,0136 | moi | sulfisoxazole nay có ca kháng |
| HO.2 | pho bien amoxicillin/clavulanic acid | 0,094 | 0,094 | khong doi | nhãn thuốc này không đổi |
| HO.2 | pho bien cefoxitin | 0,079 | 0,085 | co | 10 ca '> 16' thành kháng |
| HO.2 | pho bien chloramphenicol | 0,039 | 0,039 | khong doi | nhãn thuốc này không đổi |
| HO.2 | pho bien gentamicin | 0,153 | 0,153 | khong doi | nhãn thuốc này không đổi |
| HO.2 | pho bien nalidixic acid | 0,014 | 0,014 | khong doi | nhãn thuốc này không đổi |
| HO.2 | pho bien sulfisoxazole |  | 0,1451 | moi | sulfisoxazole nay có ca kháng |
| HO.3 | bo sot gop theo bo gen | 0,103 | 0,078 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HO.3 | bo sot trung binh theo thuoc | 0,323 | 0,271 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HO.3 | ca khang tren tap o | 631 | 868 | co | sulfisoxazole thêm 227 ca kháng, cefoxitin thêm 10 |
| HO.3 | so thuoc co bo sot | 5 | 6 | co | sulfisoxazole thêm 227 ca kháng, cefoxitin thêm 10 |
| HS.0 | so thuoc trong tap du | 5 | 6 | co | sulfisoxazole thêm 227 ca kháng, cefoxitin thêm 10 |
| HS.1 | bo sot A | 0,323 | 0,271 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.1 | bo sot B | 0,039 | 0,035 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.1 | bo sot D | 0,085 | 0,073 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.1 | bo sot E | 0,0297 | 0,0269 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.2 | loi goi mat cua chot chan A - D | 0,029 | 0,046 | co | chốt chặn nay bật ở sulfisoxazole (0,8523 xuống 0,7960) và lấy thêm lời gọi cefoxitin (0,8872 xuống 0,8162) |
| HS.2 | ti le chac B | 0,878 | 0,874 | co | pha loãng: sulfisoxazole vào với tỉ lệ chắc 0,8523 |
| HS.2 | ti le chac D | 0,858 | 0,836 | co | chốt chặn nay bật ở sulfisoxazole (0,8523 xuống 0,7960) và lấy thêm lời gọi cefoxitin (0,8872 xuống 0,8162) |
| HS.3 | Hinh 2 bo sot A | 0,3230 | 0,2712 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.3 | Hinh 2 bo sot E | 0,0297 | 0,0269 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HS.3 | Hinh 2 dam quyet A | 0,8868 | 0,8811 | co | pha loãng: sulfisoxazole vào với tỉ lệ chắc 0,8523 |
| HS.3 | Hinh 2 dam quyet E | 0,8560 | 0,8342 | co | chốt chặn nay bật ở sulfisoxazole (0,8523 xuống 0,7960) và lấy thêm lời gọi cefoxitin (0,8872 xuống 0,8162) |
| HS.4 | chloramphenicol bo sot D | 0,000 | 0,000 | khong doi | nhãn thuốc này không đổi |
| HS.4 | nalidixic acid bo sot D | 0,389 | 0,389 | khong doi | nhãn thuốc này không đổi |
| HY.0 | so thuoc tap B | 5 | 6 | co | sulfisoxazole thêm 227 ca kháng, cefoxitin thêm 10 |
| HY.1 | do phu 00 | 0,843 | 0,843 | khong doi | không dùng nhãn |
| HY.1 | do phu 01 | 0,842 | 0,842 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.1 | do phu 10 | 0,917 | 0,917 | khong doi | không dùng nhãn |
| HY.1 | do phu 11 | 0,919 | 0,918 | co | trọng số lớp thật ở sulfisoxazole (trước là 0,5 đều) |
| HY.2 | bo sot 00 | 0,331 | 0,278 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.2 | bo sot 01 | 0,038 | 0,034 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.2 | bo sot 10 | 0,147 | 0,124 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.2 | bo sot 11 | 0,028 | 0,025 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.3 | loi goi mat 01 | 0,0080 | 0,0067 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.3 | loi goi mat 10 | 0,0437 | 0,0424 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.3 | loi goi mat 11 | 0,053 | 0,053 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.4 | so muc 00 | 2,15 | 2,15 | khong doi | không dùng nhãn |
| HY.4 | so muc 10 | 2,68 | 2,68 | khong doi | không dùng nhãn |
| HY.4 | so muc them 11 - 00 | 0,78 | 0,78 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.5 | DONG cheo len bo sot | -0,0967 | -0,0812 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.5 | DONG len do phu | 0,0754 | 0,0749 | co | trọng số lớp thật ở sulfisoxazole (trước là 0,5 đều) |
| HY.5 | LOP cheo len do phu | 0,0005 | -0,0001 | co | trọng số lớp thật ở sulfisoxazole (trước là 0,5 đều) |
| HY.5 | LOP len bo sot | -0,2059 | -0,1715 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.5 | tuong tac len bo sot | 0,1746 | 0,1453 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.6 | thuoc dat danh nghia 00 | 1 | 1 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.6 | thuoc dat danh nghia 11 | 6 | 6 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.6 | ti so bo sot 00 / 11 | 12 | 11 | co | pha loãng: sulfisoxazole vào trung bình với bỏ sót gần 0 |
| HY.7 | gia 01 | 0,027 | 0,027 | khong doi | đổi nhỏ hơn độ chính xác in |
| HY.7 | gia 10 | 0,237 | 0,275 | co | gộp chéo dòng lấy 0,0358 lời gọi sulfisoxazole, chỉ tránh 0,0045 bỏ sót |
| HY.7 | ti so be rong 01 | 1,067 | 1,066 | co | trọng số lớp thật ở sulfisoxazole (trước là 0,5 đều) |
| HY.7 | ti so be rong 10 | 1,247 | 1,247 | khong doi | không dùng nhãn |
| HY.7 | ti so gia 10 / 01 | 8,7 | 10,0 | co | gộp chéo dòng lấy 0,0358 lời gọi sulfisoxazole, chỉ tránh 0,0045 bỏ sót |
| H5.1 | Hinh 5A do doc (tron nhan) | 0,712 | 0,707 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A he so tu do (tron nhan) | -0,686 | -0,669 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A Pearson p (tron nhan) | 0,007 | 0,014 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A Spearman p (tron nhan) | 0,200 | 0,200 | khong doi | đổi nhỏ hơn độ chính xác in |
| H5.1 | Hinh 5A r bo mot diem nho nhat (tron nhan) | 0,942 | 0,950 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A r bo mot diem lon nhat (tron nhan) | 0,999 | 0,996 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A Pearson r (tron nhan) | 0,993 | 0,986 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |
| H5.1 | Hinh 5A Spearman rho (tron nhan) | 0,800 | 0,800 | khong doi | đổi nhỏ hơn độ chính xác in |
| H5.1 | Hinh 5A duong thang tai ti so 1 (tron nhan) | 0,027 | 0,038 | co | điểm gộp chéo dòng đổi giá (0,237 lên 0,275); hai điểm của đợt khác giữ nhãn cũ |

## Đọc bảng: bốn cơ chế dịch chuyển (quy tắc Đ5)

1. **Pha loãng.** Sulfisoxazole vào mọi trung bình theo thuốc với bỏ sót gần 0. Ở HO là 0,0136. Ở HS là 0,0136 ở cả năm nhánh. Ở HY là 0,0136 / 0,0136 / 0,0090 / 0,0090. Mọi trung bình bỏ sót vì vậy giảm, nhiều nhất khoảng một phần sáu, còn thứ tự giữa các nhánh giữ nguyên.
2. **Mẫu số cefoxitin.** Mười bộ gen "> 16" thành kháng, chín trong số đó ở ô đủ 5 ca kháng. Không bộ gen nào trong chín bị gọi chắc nhạy, ở bất kỳ nhánh nào. Tỉ lệ cefoxitin vì vậy GIẢM, ở HO từ 0,0229 xuống 0,0214. Số ca bỏ sót vẫn là 3, đều ở Heidelberg (2) và Newport (1) như cũ.
3. **Mô hình có trọng số đổi.** Trọng số lớp của sulfisoxazole trước là 0,5 cho mọi bộ gen, nay là trọng số cân bằng thật. Ở nhánh 11 của HY, độ phủ sulfisoxazole từ 0,9256 xuống 0,9164, kéo trung bình 0,919 xuống 0,918. Tỉ lệ chắc sulfisoxazole ở nhánh 11 từ 0,8165 xuống 0,7992. Ở nhánh 01 của HY (chia đôi) và nhánh B của HS (gộp chéo dòng, không trọng số mật độ), lời gọi sulfisoxazole không đổi (0,8523).
4. **Chốt chặn.** Bộ phân loại của chốt chặn học từ nhãn. Nay nó bật ở sulfisoxazole (tỉ lệ chắc 0,8523 xuống 0,7960), và ở cefoxitin nó lấy thêm hẳn lời gọi (0,8872 xuống 0,8162). Có lẽ vì mười bộ gen "> 16" rời nhóm không kháng nên ngưỡng 95 phần trăm đặc hiệu, tính trên nhóm ấy, hạ xuống; tôi chưa kiểm cơ chế này. Giá lời gọi của chốt chặn vì vậy từ 0,029 lên 0,046. Khoảng cách tỉ lệ chắc giữa trọng số lớp và chốt chặn RỘNG RA, từ 0,0209 lên 0,0386. Đây là điều tôi không lường trước ở cefoxitin.

Giá trên đơn vị của hiệu chuẩn (Hình 5A) tăng vì một lý do cụ thể. Gộp chéo dòng lấy của sulfisoxazole 0,0358 lời gọi mà chỉ tránh được 0,0045 bỏ sót. Vì vậy giá 10 từ 0,237 lên 0,275, còn giá 01 giữ 0,027: trọng số lớp không đổi lời gọi lẫn bỏ sót của sulfisoxazole ở nhánh chia đôi, nên nó không góp gì vào tử lẫn mẫu. Tỉ số hai giá từ 8,7 lên 10,0.

## Kết luận bản thảo: không cái nào lật

| | kết luận | quy tắc lật | nhãn đúng |
|---|---|---|---|
| K1 | bậc thang Hình 1 | thuốc phổ biến ≥ 0,05 mà bỏ sót ≥ 0,10, hoặc nal và chlor không còn đứng đầu | giữ; sulfisoxazole (0,1451) bỏ sót 0,0136; cao nhất ở nhóm phổ biến là cefoxitin 0,0214 |
| K2 | cách gộp che thất bại | trung bình theo thuốc < 2 lần số gộp | giữ; 0,271 so với 0,078, gấp 3,46 lần (cũ 3,14) |
| K3 | trọng số lớp hơn chốt chặn ở bỏ sót | B ≥ D | giữ; 0,035 so với 0,073 |
| K4 | trọng số lớp rẻ hơn chốt chặn | chắc B ≤ chắc D | giữ, rộng ra; 0,874 so với 0,836 |
| K5 | hai cách cùng nhau tốt nhất | E không thấp nhất | giữ; 0,0269 |
| K6 | tách bạch một phía | HY1 hoặc HY4 trượt | giữ; 7 trên 7 thuốc, tác động chéo −0,0001 so với chính +0,0749 |
| K7 | mục tiêu rẻ hơn hiệu chuẩn nhiều lần | tỉ số giá < 3 | giữ, mạnh hơn; 10,0 |
| K8 | dưới cộng tính | tương tác ≤ 0 | giữ; +0,1453 |
| K9 | ô 11 tốt nhất ở cả hai kết cục | HY6 trượt | giữ; độ phủ 11 là 0,918 so với 10 là 0,917, bỏ sót 11 là 0,025 thấp nhất |
| K10 | cả hai sửa chữa đáng làm | bỏ sót 00/11 < 5 lần, hoặc mất > 0,10 lời gọi | giữ; 11,1 lần, mất 0,053 |

Có một câu bản thảo KHÔNG nằm trong K1 đến K10 mà không còn đúng như đang viết. Đường thẳng của Hình 5A tại tỉ số bề rộng 1 từ 0,027 lên 0,038, nên câu "a repair that does not widen the sets at all is predicted to cost 0.027, the cheapest of the four" phải sửa: giá dự báo 0,038 nay cao hơn giá rẻ nhất quan sát được là 0,027. Hai trong bốn điểm của Hình 5A (gradient boosting 0,053 và relaxed proportional odds 0,677) đến từ các đợt không chạy lại, nên mọi số của đường thẳng ở đây là phép so trộn nhãn (Đ6).

## Chấm dự đoán: 17 phép thử, 1 trượt, dự báo 4,35

| mã | xác suất | kết quả | số |
|---|---|---|---|
| HAM1 | 80 | đạt | sulfisoxazole bỏ sót 0,0136 ở phổ biến 0,1451; cao nhất ở nhóm phổ biến ≥ 0,05 là 0,0214 |
| HAM2 | 60 | **trượt** | cefoxitin 0,0229 xuống 0,0214, không tăng |
| HAM3 | 80 | đạt | 0,271 và 0,078, tỉ số 3,46 |
| HAM4 | 95 | đạt | bảy số không đổi ở bốn chữ số |
| HAM5 | 75 | đạt | A, B, D, E đều giảm; thứ tự E < B < D < A giữ |
| HAM6 | 70 | đạt | 0,874 so với 0,836; khoảng cách 0,0209 lên 0,0386 |
| HAM7 | 75 | đạt | 00 và 10 không đổi; 01 không đổi; 11 giảm 0,0011 |
| HAM8 | 70 | đạt | 0,278 / 0,034 / 0,124 / 0,025, cả bốn trong khoảng |
| HAM9 | 90 | đạt | HY1 7 trên 7; HY4: tác động chéo −0,0001, dưới một phần ba tác động chính |
| HAM10 | 65 | đạt | độ phủ 11 hơn 10 0,0011; bỏ sót 11 thấp nhất |
| HAM11 | 80 | đạt | tương tác +0,1453; tác động chéo của hiệu chuẩn lên bỏ sót −0,0812 |
| HAM12 | 60 | đạt | giá 01 0,027; tỉ số bề rộng 01 1,066 |
| HAM13 | 70 | đạt | giá 10 0,275; tỉ số bề rộng 10 1,247 |
| HAM14 | 55 | đạt | tỉ số giá 10,0 |
| HAM14b | 90 | đạt | 10,0 ≥ 5 |
| HAM15 | 80 | đạt | 1 trên 7 và 6 trên 7 |
| HAM16 | 70 | đạt | không kết luận nào lật |

Một lần trượt so với 4,35 lần dự báo: tôi đã quá dè dặt. Lập luận "mô hình kiểm duyệt đã học vùng > 256, nên đổi nhãn chỉ đổi mẫu số" đúng hơn mức tôi dám đặt cược. HAM2 trượt vì tôi đã nghĩ các bộ gen "> 16" của cefoxitin giống bộ gen không kháng. Thực ra chúng giống bộ gen kháng: ở HO, mô hình đặt cả mười trên ngưỡng nhạy.

## Dự đoán cũ, chấm lại trên nhãn đúng (mô tả)

Cả mười tám dự đoán cũ ra đúng kết quả cũ: HO1 đến HO6 (trượt, đạt, trượt, đạt, đạt, trượt), HS1 đến HS6 (trượt bốn, HS5 đạt, HS6 không phải phép thử), HY1 đến HY6 (đạt, đạt, trượt, đạt, trượt, đạt). Biên đổi mà kết quả thì không. HS1 từ 3 trên 5 thành 3 trên 6, vì sulfisoxazole không giảm bỏ sót (0,0136 ở cả A lẫn B). HS5 từ +0,0556 xuống +0,0463. HY2 từ 4 trên 5 thành 4 trên 6. Lọc suy biến của HY bỏ đúng 6 ô như cũ; ô Newport của sulfisoxazole, nơi tỉ lệ chắc cũ chỉ 0,5147, vẫn ở lại.

## Sulfisoxazole và cefoxitin, chi tiết

- **HO, sulfisoxazole.** Bỏ sót 3 trên 221 ca kháng ở sáu ô được tính (Heidelberg 2 trên 77, Saintpaul 1 trên 61). Ô Enteritidis có 3 ca kháng và mất cả 3. Ô ấy đứng ngoài tỉ lệ vì dưới 5 ca, đúng như quy tắc gốc, nhưng nó lặp lại đúng hình mẫu của nalidixic acid: kháng hiếm trong một dòng thì bị bỏ sót. Tính theo bộ gen trên cả tám ô là 6 trên 227.
- **HO, cefoxitin.** Vẫn 3 ca bỏ sót trên các ô được tính, Heidelberg 2 trên 35 và Newport 1 trên 37, đúng ba ca cũ. Ô Enteritidis: 1 trên 2, trước là 1 trên 1.
- **HY, sulfisoxazole theo nhánh** (00, 01, 10, 11): độ phủ 0,9137 / 0,9045 / 0,9238 / 0,9164; bỏ sót 0,0136 / 0,0136 / 0,0090 / 0,0090; tỉ lệ chắc 0,8523 / 0,8523 / 0,8165 / 0,7992.
- **So với HAH.** Đợt HAH đo pipeline khuyến nghị (mô đun `bo_du_doan_mic.py`) trên nhãn đúng: sulfisoxazole bỏ sót 5 trên 227 theo bộ gen trên cả tám ô, tỉ lệ chắc 0,8165. Nhánh 11 của HY cho 2 trên 221 ở sáu ô được tính và tỉ lệ chắc 0,7992. Khác biệt về bỏ sót có thể phần lớn do cách gộp: HAH đếm cả hai ô dưới 5 ca, nơi riêng HO đã mất 3 ca ở Enteritidis. Khác biệt về tỉ lệ chắc thì không phải: mô đun dựng lưới pha loãng từ riêng dữ liệu huấn luyện và ước lượng tỉ số mật độ với hạt riêng, còn HY dùng lưới của toàn thuốc và hạt 4. Hai cách là họ hàng gần chứ không phải một nhánh. Chỉ thị viết trước của tôi gọi chúng là "gần"; trên sulfisoxazole, tỉ lệ chắc của chúng lệch nhau như vừa nêu.

## Gợi ý sửa bản thảo (phiên điều phối quyết định; tôi không sửa tệp chung)

Mọi số dưới đây có trong bảng trên và trong `ham_cu_moi.csv`. Số dòng chỉ cho `KET_QUA_EN.md`; các bản `KET_QUA_GON_EN.md`, `BAN_NOP_GHEP_EN.md`, `BAN_LUAN_EN.md`, `TOM_TAT_BAI_EN.md`, `HINH_BANG_EN.md` và `THU_GUI_TOA_SOAN_EN.md` lặp lại cùng các câu.

- Bậc thang, dòng 106 đến 110: "…nalidixic acid, 1.4 percent resistant, misses 100 percent; chloramphenicol, 3.9 percent, misses 56.25 percent; cefoxitin, 8.5 percent, misses 2.1 percent; amoxicillin-clavulanic acid, 9.4 percent, 1.4 percent; sulfisoxazole, 14.5 percent, 1.4 percent; gentamicin, 15.3 percent, 1.6 percent." Chú thích Hình 1 đổi "The five drugs shown" thành "The six drugs shown"; nên dựng lại Hình 1 từ `hinh_1_data_nhan_dung.csv`.
- Cách gộp, dòng 112 đến 114: "Averaging over drugs, one vote each, gives 27.1 percent. Pooling all resistant genomes gives 7.8 percent, a 3.5-fold difference, because gentamicin contributes 255 resistant genomes, sulfisoxazole 221 and nalidixic acid 18."
- Chốt chặn, dòng 133 đến 135: "…cuts the missed-resistant rate from 0.271 to 0.073 on average, chloramphenicol from 0.5625 to 0.000 and nalidixic acid from 1.000 to 0.389, for 4.6 percentage points of confident calls."
- Mục tiêu, dòng 144 đến 146: "…cuts the missed-resistant rate from 0.271 to **0.035**, against 0.073 for the decision-layer guard. It is also *cheaper*: 0.874 of genomes still receive a confident call, against 0.836 under the guard. The two combined reach 0.0269." Nên dựng lại Hình 2 từ `hinh_2_data_nhan_dung.csv`.
- Bảng hai nhân hai, dòng 240 và 241: "coverage 0.843, missed 0.278 | coverage 0.842, missed 0.034" và "coverage 0.917, missed 0.124 | coverage **0.918**, missed **0.025**".
- Dòng 243 và 244: "its cross-effect is **−0.0001** against a main effect of +0.0749 for the calibration factor, about a tenth of one percent."
- Dòng 246 đến 250: "it cuts it from 0.278 to 0.124 … widens sets from 2.15 to 2.68 levels and gives up 0.0424 of confident calls; the objective repair gives up 0.0067. Per unit of missed-resistant reduction, the objective repair is **10.0 times cheaper**." Mọi chỗ khác ghi "8.7 times" đổi thành "10.0 times".
- Dòng 255: "an interaction of +0.1453".
- Dòng 261 đến 263: "moves coverage from 0.843 to 0.918, taking drugs at nominal from one of seven to six of seven, and the missed-resistant rate from 0.278 to 0.025, an elevenfold reduction. The price is 5.3 percentage points of confident calls and 0.78 of a dilution level in width."
- Bảng giá, dòng 341: "pooled cross-lineage plus weights | the calibration layer | 0.275". KHÔNG sửa số 0,237 ở dòng 361: đó là một hệ số tương quan của họ gen mới, trùng số một cách tình cờ.
- Hình 5A, trong `BAN_LUAN_EN.md` và `KET_QUA_GON_EN.md`: "width ratios 1.011, 1.066, 1.247 and 1.922 against costs 0.053, 0.027, 0.275 and 0.677, … Pearson r 0.986, p 0.014, … r between 0.950 and 0.996. The fitted line is cost equal to 0.707 times the width ratio minus 0.669 … a repair that does not widen the sets at all is predicted to cost 0.038." Bỏ cụm "the cheapest of the four". Spearman rho vẫn 0,800, p 0,200. Nên dựng lại Hình 5A từ `hinh_5A_data_nhan_dung.csv`. Hai điểm gradient boosting và relaxed proportional odds vẫn là số nhãn cũ.
- Các câu không đổi vì không dùng nhãn: độ phủ 0,9029, vô dụng 0,101, 84,9 phần trăm chắc nhạy.
- Dòng 80 đến 82, số đếm trên bảy thuốc: "restricting any measure to exact MIC readings removes 80.1 percent of resistant genomes: of 868 resistant genomes, 173 have an exact reading. Chloramphenicol keeps 2 of 66, nalidixic acid 4 of 23, ciprofloxacin 2 of 2, and sulfisoxazole 0 of 227." Cả 237 ca mới đều là quan sát kiểm duyệt phải, nên số đọc chính xác vẫn 173; `verify_ham.py` đếm lại từ dữ liệu thô.

## Lỗi của chính tôi

1. HAM2 trượt, như nói ở trên.
2. Quá dè dặt: 1 trượt so với 4,35.
3. **Dòng thêm sau chốt trước.** Tôi thêm vào bảng ba dòng HS trước 21:17, khi chưa lần chạy lại nào xong: giá lời gọi của chốt chặn, chloramphenicol 0,000, nalidixic acid 0,389. Sau khi có kết quả HY và HS, tôi thêm các số đường thẳng của Hình 5A và số ca kháng theo thuốc (255, 221, 18), vì thấy bản thảo trích chúng. Đó là dòng bảng, không phải dự đoán, và không cái nào được chấm. Cột "vì sao" viết sau khi đọc kết quả.
4. Chỉ thị viết trước gọi pipeline của HAH là "gần với nhánh 11 của HY". Trên sulfisoxazole, tỉ lệ chắc của hai bên lệch nhau (0,8165 so với 0,7992), vì hai cách dựng khác nhau như nói ở trên.

## Giới hạn

- Chỉ ba đợt được chạy lại. Các số khác của bản thảo cũng dựa vào nhãn mà chưa chạy lại: pipeline HAE (14 trên 631), luật kết hợp gen "8 of 631 … 17 of 9,999", hai điểm Hình 5A của gradient boosting và relaxed proportional odds, đợt quét trọng số (Hình 5B), Mondrian HU, và bộ phân loại của HQ (0,968; 0,858).
- Quy tắc gốc "ít nhất 5 ca kháng mỗi ô" giữ ô Enteritidis của sulfisoxazole ngoài mọi tỉ lệ, nên việc nó mất cả 3 ca kháng không hiện trong bất kỳ con số đầu bài nào.
- Một lần chạy trên một bộ chia; không có khoảng tin cậy, giống ba đợt gốc.

## Tệp

Trong `results/mic_nhan_dung_20270222/`:
- `PREREGISTRATION_HAM.md` (chốt trước)
- `kha_thi_ham.txt` cùng ba tệp `kha_thi_*.csv` (đếm khả thi)
- `ho_theo_o.csv`, `hs_theo_o.csv`, `hy_theo_o.csv` (theo ô, nhãn đúng)
- `chay_ho.log`, `chay_hs.log`, `chay_hy.log` (nhật ký chạy)
- `cham_ham.txt`, `ham_cham.csv`, `ham_ket_luan.csv`, `ham_tai_lap.csv` (chấm)
- `ham_cu_moi.csv` (bảng cũ đối mới đầy đủ, 119 dòng) và `bang_cu_moi.md` (bảng in ở trên)
- `ho_theo_thuoc_ham.csv`, `hs_theo_thuoc_ham.csv`, `hy_theo_thuoc_ham.csv`, cùng ba bảng trùng tên gốc do các tệp chấm gốc sinh ra
- `hinh_1_data_nhan_dung.csv`, `hinh_2_data_nhan_dung.csv`, `hinh_5A_data_nhan_dung.csv` (số cho ba hình)
- `cham_ho_goc_nhan_dung.txt`, `cham_hs_goc_nhan_dung.txt`, `cham_hy_goc_nhan_dung.txt` (chấm cũ chạy lại trên nhãn đúng)
- `ledger_rows.csv` (17 dòng, round HAM, night 91)
- `so_trich_tom_tat.csv` (số trích trong bản này)
- `verify_ham.py` và `verify_ham.txt`

Mã trong `code/gr1_mic/`: `ham_kha_thi.py`, `ham_ho.py`, `ham_hs.py`, `ham_hy.py`, `ham_cham.py`, `ham_bang_md.py`, `ham_so_cai.py`.

## Kiểm

`verify_ham.py` tính lại độc lập, không nhập `ham_cham.py`: nhãn từ dữ liệu thô, 119 dòng bảng cũ đối mới, 17 kết quả dự đoán và sổ cái, 133 số trích trong bản này, 70 dòng bảng in ở trên, và khớp lại từ đầu hai ô (HY sulfisoxazole Heidelberg nhánh 00 và 01; HO sulfisoxazole Saintpaul), sai khác 0. Lần đầu nó bắt một lỗi của tôi: số bỏ sót sulfisoxazole tránh được khi gộp chéo dòng là 0,0045 (1 trên 221), không phải 0,0046 như tôi đã trừ từ hai số làm tròn; đã sửa. Để chứng minh nó biết trượt, tôi cài ba lỗi vào bản sao lưu (một số trong `ham_cu_moi.csv`, một ô bảng trong bản này, một kết quả trong sổ cái); nó báo đủ ba chỗ lệch, rồi ba tệp được trả lại nguyên byte.

Bản cuối ghi lúc 21:40 ngày 14/12/2026; lần chạy `verify_ham.py` cuối cùng ngay sau đó ghi vào `verify_ham.txt`.
