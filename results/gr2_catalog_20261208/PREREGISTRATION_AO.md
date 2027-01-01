# Chốt trước, đợt AO: nhóm bất thường đi theo lô gửi mẫu, lô đo, hay lô giải trình tự (08/12/2026, đêm thứ năm)

## Chuyện gì đang treo

Điều treo số 1 của bản bàn giao là "hỏi phòng giữ chủng về 17 bộ gen". Nhưng em chưa nói được
**hỏi ai**. Chuỗi mẫu đi qua ba chỗ: phòng thí nghiệm bang gửi chủng, nơi nhận rồi đo kháng sinh
đồ, và nơi giải trình tự (với lô 2015 và 2016 thì muộn hơn 2 tới 3 năm). Bảng `source_samples.csv`
có ba cột mà chưa phép kiểm nào dùng chung với nhau:

- `Region Name`: 10 vùng, vùng của nơi **gửi** chủng.
- `Specimen ID`: dạng `2015AM-0169`, số hiệu trong năm, em đoán là thứ tự **nhận và đo**.
- số BioSample (`NCBI Accession Number`, `s.samn`), thứ tự **đăng ký giải trình tự**.

Đêm 06/12 đã thấy nhóm bất thường đi thành chuỗi số mẫu liền nhau (9 trên 20, kỳ vọng 1,1). Chưa ai
hỏi: các chuỗi ấy có cùng vùng không, các bộ gen bất thường có dồn về vài vùng không, và chúng liền
nhau theo thứ tự đo hay theo thứ tự giải trình tự.

## Những gì em đã biết trước khi chạy

- Bốn chuỗi liền số mẫu ghi ở đêm 06/12: `2015AM-0169` tới `0171`, `0361` và `0362`, `2016AM-1391`
  tới `1393`, `2416` và `2417`. Trong 8 cặp liền nhau, 3 cặp là họ hàng gần, 5 cặp là chủng khác hẳn.
- Số bộ gen mỗi vùng của cả cohort (đã in khi rà cột): vùng 4 có 223, vùng 5 có 187, vùng 3 có 164,
  vùng 6 có 148, vùng 7 có 106, vùng 2 có 88, vùng 9 có 79, vùng 8 có 69, vùng 1 có 66, vùng 10 có 37.
- 1.163 số mẫu có tiền tố dạng `AM`, 4 số mẫu dạng `K`.
- Em **chưa** nhìn vùng của bất kỳ bộ gen bất thường nào, chưa so số BioSample với số mẫu.
  `part_a_posthoc.py` dòng 82 có in cột vùng trong một bảng, nhưng em không đọc tệp console ấy trong
  phiên này và bản tóm tắt 06/12 không nhắc gì tới vùng.

## Định nghĩa, chốt trước khi chạy

- `tien_to`, `so` = hai nhóm của biểu thức `^(\d{4}[A-Z]+)-(\d+)` trên `Specimen ID`. Chỉ dùng tiền
  tố dạng `AM` cho các phép liền số.
- **Liền số mẫu** = cùng `tien_to`, `|so_a - so_b| <= 2`. **Liền BioSample** = `|samn_a - samn_b| <= 2`.
- **S20** = 20 bộ gen có `nFN > 0` trong `C.genome_table(s)`. **Z16** = bộ gen kháng ít nhất một
  trong bảy thuốc chính và mang 0 trên 30 họ. Z16 là tập chính (định nghĩa sạch nhất), S20 là tập phụ.
- **Chuỗi** = thành phần liên thông của đồ thị "liền số mẫu" trên S20, từ 2 bộ gen trở lên.
- **Nền của phép hoán vị**: trong từng `tien_to`, rút ngẫu nhiên đúng số bộ gen ấy **trong các bộ
  gen mang 0 họ gene** (vì đêm 06/12 mục A16 đã cho thấy nhóm bất thường rơi lên chủng nhạy như rút
  ngẫu nhiên từ chủng nhạy). 10.000 lần, hạt 20261209. Nhánh phụ: rút trong mọi bộ gen của năm.
- **Thống kê dồn vùng** = chi bình phương Pearson của số đếm theo vùng so với kỳ vọng từ nền.
  Báo thêm vùng đông nhất và số bộ gen của nó.

## Dự đoán, viết trước khi chạy

**AO1, liền số là cùng lô gửi.** Trong các cặp bộ gen liền số mẫu của cả cohort, tỉ lệ cùng vùng
gấp ít nhất ba lần tỉ lệ cùng vùng của cặp ngẫu nhiên cùng `tien_to`. Tin chừng 80 phần trăm. *Nếu
trượt thì số mẫu không phải thứ tự nhận theo lô gửi, và AO2 tới AO4 mất nghĩa.*

**AO2.** Mỗi chuỗi của S20 nằm trọn trong một vùng. Tin chừng 75 phần trăm.

**AO3, phép chính.** Z16 **không** dồn vùng: p hoán vị trên 0,05. Tin chừng 60 phần trăm. *Em
nghiêng về chuyện xảy ra ở nơi nhận và đo, không phải ở một phòng gửi cụ thể. Nếu p dưới 0,05 thì
em phải gọi tên vùng và nói rằng câu hỏi nên gửi tới các phòng của vùng ấy.*

**AO4.** Các chuỗi của S20 đến từ ít nhất ba vùng khác nhau. Tin chừng 60 phần trăm.

**AO5, hai thứ tự có tách được không.** Trong từng năm 2015 và 2016, tương quan hạng Spearman giữa
số mẫu và số BioSample từ 0,90 trở lên, tức hai thứ tự gần như trùng nhau và **không** tách được
lô đo với lô giải trình tự. Tin chừng 60 phần trăm.

**AO6, chỉ chấm nếu AO5 trượt.** Nhóm S20 liền nhau theo số mẫu mạnh hơn theo số BioSample: số bộ
gen S20 có một bộ gen S20 khác liền số mẫu lớn hơn số bộ gen S20 có một bộ gen S20 khác liền
BioSample. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- AO1 đạt, AO2 đạt, AO3 đạt (không dồn vùng), AO4 đạt: các chuỗi là lô gửi, nhưng của **nhiều**
  vùng. Hiện tượng lặp lại ở các lô gửi của các phòng khác nhau, nên nó xảy ra **sau** khi mẫu tới
  nơi nhận. Câu hỏi gửi cho nơi nhận và đo.
- AO3 trượt (dồn vùng): hiện tượng theo phòng gửi. Câu hỏi gửi cho các phòng của vùng ấy.
- AO5 trượt và AO6 có chiều rõ: nói được bước nào (đo hay giải trình tự) mang dấu vết lô.
- Mọi trường hợp khác: nói thẳng là không tách được, kèm bảng.

## Phải báo dù kết quả thế nào

- Bảng 20 bộ gen của S20: số mẫu, vùng, năm, số BioSample, độ trễ, thuộc chuỗi nào, thuộc Z16 không.
- Bảng số bộ gen theo vùng: cả cohort, riêng 2015 và 2016, các bộ gen 0 họ gene, Z16, S20.
- Hai thống kê liền số (số mẫu, BioSample) với p hoán vị của từng cái.

## Không được nói

- Vùng là vùng hành chính gồm nhiều bang, không phải một phòng thí nghiệm. "Dồn về vùng 4" không
  có nghĩa là "phòng X làm sai".
- Em đoán `Specimen ID` là thứ tự nhận; AO1 chỉ kiểm gián tiếp điều đó.
- 16 và 20 bộ gen chia cho 10 vùng là số rất nhỏ. Không đạt ngưỡng không có nghĩa là không dồn.
