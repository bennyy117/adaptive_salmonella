# Tiền đăng ký đêm thứ sáu mươi: nhìn lại 74 ô bỏ sót ở mức protein, nơi một gene họ hàng xa vẫn hiện ra

Viết 12/12/2026 lúc 12:29 giờ máy (`date` in ngay trên dòng này), **trước khi** chạy phép đọc thô mức protein trên bất kỳ lượt chạy nào của cohort.

## Vì sao đêm này là phép thử mạnh nhất còn lại

Luận điểm trung tâm của bài: ở 74 trên 86 ô bỏ sót soi được, **gene của lớp thuốc vắng trong chính ADN đã giải trình tự**. Phép đo ấy dùng k-mer 31 trên
nucleotide, nên nó chỉ thấy gene giống tham chiếu khoảng 95 phần trăm trở lên ở mức nucleotide. Một **biến thể xa** (ví dụ 80 phần trăm giống ở mức axit
amin, tức khoảng 85 tới 90 phần trăm ở mức nucleotide) gần như **vô hình** với nó. Đêm 58 hỏi câu này bằng chú giải CARD trên **bản lắp ráp**, nhưng bản
lắp ráp cũng do một đường ống dựa trên tham chiếu sinh ra, nên lập luận vẫn vòng quanh. Đọc thô thì không.

Em đã viết một phép tìm ở mức protein (`code/gr1_era/doc_tho_protein.py`): dịch sáu khung đọc của mỗi đọc, đếm số 7-mer axit amin khớp vào từng họ gene
của bốn lớp. Ở 80 phần trăm đồng nhất axit amin, một 7-mer còn khớp với xác suất khoảng 0,21, nên một đọc 100 base vẫn cho trung bình vài lần khớp, trong
khi phép k-mer nucleotide thì không. Hiệu chuẩn trước khi khoá ngưỡng (console ở phần dưới của tệp này): trên 600.000 đọc ngẫu nhiên hoàn toàn, ngưỡng 4
lần khớp cho **5 đọc** ủng hộ bất kỳ họ nào, ngưỡng 3 cho 107. Em khoá **ngưỡng 4** và không đổi nữa.

## Định nghĩa

Tập chính: **74 ô bỏ sót** loại "gene vắng trong đọc thô" của `results/doc_tho_20261224/giai_phau_moi_o_sai.csv` (41 bộ gen, 34 ô nội bộ và 40 ô ngoài),
mỗi bộ gen có một lượt chạy trong `results/ban_thao_q1/phu_luc_S1_luot_doc.csv`. Đối chứng: 20 bộ gen nhóm `dung_khang` (kháng và gọi đúng) và 32 bộ gen
nhóm `sinh_doi_khong_khang` của cùng bảng ấy.

Với mỗi lượt chạy: lấy tối đa 600.000 đọc đầu, đếm theo mô tả trên. **Neo một bản sao**: mdsA cộng mdsB, cần ít nhất 50 đọc ủng hộ, nếu không thì bộ gen
ấy bị loại khỏi mọi phép thử. **Có tín hiệu protein cho một lớp thuốc** nghĩa là có ít nhất một họ gene của lớp ấy đạt từ 4 lần khớp ở ít nhất **15 đọc**
(cùng ngưỡng số đọc mà phép nucleotide của bài dùng). **Lớp của ô bỏ sót** theo luật của bài: AMP, AUG, AXO, FOX là BETA-LACTAM; CHL là PHENICOL; FIS là
SULFONAMIDE; TET là TETRACYCLINE.

| Mã | Dự đoán | Tin |
|---|---|---|
| GU1 | Phép đo chạy được: ít nhất 85 phần trăm lượt chạy đạt neo mdsAB từ 50 đọc | 80 |
| GU2 | Ở ít nhất 85 phần trăm trong 74 ô, phép protein **cũng không** thấy họ gene nào của lớp thuốc ấy | 65 |
| GU3 | Số ô mà phép protein thấy tín hiệu còn phép nucleotide thì không, nhiều nhất là 7 (tức dưới 10 phần trăm) | 55 |
| GU4 | Ở đối chứng `dung_khang`, phép protein thấy đúng lớp thuốc ở ít nhất 85 phần trăm số bộ gen (phép kiểm công cụ trên chiều dương) | 75 |

Quy tắc rỗng: GU2 và GU3 cần ít nhất 50 ô có neo đạt; GU4 cần ít nhất 15 bộ gen `dung_khang` có neo đạt. Thiếu thì không phải phép thử.

Quy tắc đọc: GU2 và GU3 đạt thì câu "gene vắng trong ADN đã giải trình tự" đứng vững ở mức protein, tức nó không phải hệ quả của việc phép đo chỉ nhìn
được gene gần giống tham chiếu, và bài được nói thế. GU3 trượt thì một phần các ô bỏ sót là **biến thể xa của gene đã biết**, bài phải báo con số ấy và
hạ luận điểm xuống đúng mức. GU4 trượt thì phép protein không đủ nhạy và GU2 với GU3 không đọc được.

## Điều không được nói

Phép protein vẫn chỉ thấy họ hàng của gene **đã có trong AMRFinderPlus**; nó không thấy một họ gene hoàn toàn mới, nên không đêm nào trong dự án này bác
được giả thuyết "cơ chế chưa ai mô tả". 7-mer axit amin khớp không chứng minh gene còn hoạt động. Ngưỡng 15 đọc là để so sánh được với phép nucleotide,
không phải vì nó tối ưu.

## Console hiệu chuẩn, chạy trước khi khoá ngưỡng và trước khi chạm vào lượt chạy nào của cohort

```
nap csdl protein: 1.3 s | ho 465 | 7-mer doc nhat 204928
626 doc gia (blaTEM va mdsA, do phu 30, khong dot bien): blaTEM 258 doc ung ho, mdsA 368, moi ho khac 0
600.000 doc ngau nhien hoan toan:
  nguong 2: doc ung ho bat ky ho 1844 | ho nhieu nhat 252 doc
  nguong 3: doc ung ho bat ky ho 107  | ho nhieu nhat 15 doc
  nguong 4: doc ung ho bat ky ho 5    | ho nhieu nhat 1 doc
  nguong 5: doc ung ho bat ky ho 0    | ho nhieu nhat 0 doc
```
