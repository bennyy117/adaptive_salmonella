# Chốt trước đợt HAH: kiểm soát rủi ro conformal cho chính lỗi lâm sàng

Viết 19:08 ngày 14/12/2026, đêm 91. Phép đếm khả thi chạy lúc 19:05 (`kha_thi_hah.txt`,
`kha_thi_hah.csv`, mã `code/gr1_mic/hah_kha_thi.py`), chỉ đếm, chưa khớp mô hình nào. **Chưa có con
số kết quả nào của đợt này khi viết tệp này.** KHÔNG sửa tệp này sau khi có bất kỳ kết quả nào; nếu
thấy lỗ hổng trước khi có kết quả thì sửa ngay trong tệp, ghi giờ và lý do.

## Câu hỏi

Đường ống của bài hiện bảo đảm **độ phủ**: cận trên một phía chứa MIC thật với xác suất 0,90. Cái
phòng xét nghiệm báo cáo lại là **lỗi rất nghiêm trọng** (VME): một bộ gen thật sự kháng mà bị gọi
chắc nhạy. Đợt này thay bảo đảm độ phủ bằng bảo đảm trên chính lỗi ấy, bằng **kiểm soát rủi ro
conformal** (Angelopoulos, Bates, Fisch, Lei và Schuster, ICLR 2024), theo từng thuốc, bỏ một serovar.

Ba câu phải trả lời:

1. VME thực tế trên dòng giữ lại có nằm ở hoặc dưới mức đặt ra không, ở alpha 0,05 và 0,10?
2. Hiệu chuẩn gộp chéo dòng có thắng chia đôi chuẩn cho **rủi ro**, như nó đã thắng cho độ phủ không?
3. Mỗi biến thể tốn bao nhiêu tỉ lệ dám quyết và bao nhiêu bề rộng, đặt cạnh Hình 5 (tỉ lệ bề rộng và
   giá mỗi đơn vị bỏ sót tránh được)?

## Quyết định là một ngưỡng trên khối xác suất, nên tham số hoá rất tự nhiên

Đường ống hiện tại gọi chắc nhạy khi cận trên `U = max{L : F(L-1) <= q}` nằm tại hoặc dưới mức nhạy
`s` (mức lớn nhất của lưới không vượt điểm gãy S của CLSI). Vì `F(L-1)` không giảm theo `L`, ta có
**`U <= s` khi và chỉ khi `F(s) > q`**, với `F(s)` là khối xác suất mô hình đặt tại hoặc dưới mức
nhạy. Vậy đường ống hiện tại **đã là** một ngưỡng trên `m = F(s)`, và `q` được chọn bằng độ phủ.

Đợt này giữ nguyên họ quyết định ấy và chỉ đổi cách chọn ngưỡng:

- gọi chắc nhạy khi `m_i > lambda` (cộng dung sai `1e-12` y như `chay_ho.can_tren`);
- mất mát `L_i(lambda) = 1{i kháng và m_i > lambda}`, không tăng theo `lambda`, bằng 0 ở `lambda = 1`;
- `lambda_hat = inf{lambda trong [0, 1] : (n/(n+1)) R_hat_n(lambda) + 1/(n+1) <= alpha}`, với B = 1.

Tính đóng: gọi `c = floor(alpha (n+1) - 1)` là số ca hiệu chuẩn tối đa được phép bị bỏ sót. Nếu
`c < 0` thì **không khả thi**, `lambda_hat = 1` và nhánh **không gọi chắc nhạy ca nào** trong ô ấy
(nó tự kiềm chế, đó là hành vi đúng của phương pháp). Nếu không thì `lambda_hat` là giá trị lớn thứ
`c+1` của `m` trong các ca **kháng** của tập hiệu chuẩn, hoặc 0 nếu có không quá `c` ca kháng.

Cận trên tương ứng là `U_i(lambda_hat)`, nên mọi nhánh, kể cả nhánh rủi ro, đều có một tập một phía
`{mức <= U_i}` và đo được bề rộng.

Hai biến thể:

- **biên** (`crc_bien`): `n` là mọi bộ gen hiệu chuẩn, kiểm soát P(kháng và bị bỏ sót).
- **theo lớp** (`crc_lop`): `n` là các bộ gen **kháng** của tập hiệu chuẩn, kiểm soát
  P(bị bỏ sót | kháng), tức VME mà phòng xét nghiệm báo cáo. Khả thi khi `n >= 19` ở alpha 0,05 và
  `n >= 9` ở alpha 0,10.

## Vì sao kiểm soát rủi ro CÓ THỂ khác Mondrian theo nhãn (đợt HU), và vì sao có thể không

Đợt HU: Mondrian nhị phân theo nhãn để **nguyên** tỉ lệ bỏ sót trên cả năm thuốc, tới chữ số cuối,
vì ca bị bỏ sót là ca mô hình tự tin mà sai. Ba lý do kiểm soát rủi ro có thể khác:

1. **Điểm lệch khác.** Mondrian lấy phân vị của điểm độ phủ `F(j-1)`, khối dưới **mức thật**. Một ca
   kháng có cận trên dừng ở mức trung gian hay ở 32 khi MIC thật là 64 thì "không phủ" mà **vô hại**
   về lâm sàng: nó không bị gọi nhạy. Phân vị Mondrian bị kéo bởi những ca vô hại ấy. Ở đây mất mát
   **chính là** biến cố bỏ sót, `m = F(s) > lambda`, nên ngưỡng được đặt bởi đúng những ca bị bỏ sót.
   Hơn nữa, với cách lấy ngưỡng theo mức của HU, ranh giới S với I được canh bởi ngưỡng của lớp
   **nhạy** (mức `s+1` là mức không kháng ở năm trong bảy thuốc), nên lớp kháng gần như không chạm
   tới quyết định gọi nhạy. Ở đây chỉ có một ngưỡng và nó được đặt bởi ca kháng.
2. **Tập hiệu chuẩn lớn hơn nhiều.** HU hiệu chuẩn chỉ trên quan sát đo chính xác, mà bỏ quan sát kiểm
   duyệt thì mất 72,6% số ca kháng; lớp kháng thường dưới 19 ca nên rơi về ngưỡng biên. Mất mát ở
   đây tính được trên quan sát kiểm duyệt, nên tập hiệu chuẩn theo lớp dùng mọi ca kháng. Phép đếm
   khả thi: gộp chéo dòng có 31 tới 255 ca kháng mỗi ô ở bốn thuốc lớn.
3. **Số hạng hữu hạn mẫu đòi nhiều hơn.** Ở alpha 0,05 với 20 ca kháng, `c = 0`: không được bỏ sót
   **ca hiệu chuẩn nào**, nên `lambda_hat` phải vượt mọi ca kháng tự tin mà sai trong tập hiệu chuẩn.
   Đó là cách duy nhất một lớp hiệu chuẩn chạm được ca tự tin mà sai: đẩy ngưỡng lên trên nó, trả giá
   bằng mọi ca nhạy có `m` thấp hơn.

Vì sao có thể **không** khác: nếu ca kháng bị bỏ sót ở dòng giữ lại có `m` cao hơn **mọi** ca kháng
hiệu chuẩn, không `lambda < 1` nào bắt được chúng. Và ca kháng thiếu cơ chế (đợt HAE: 46 trên 631)
có vectơ đặc trưng giống hệt nhiều ca nhạy, nên bắt chúng nghĩa là bỏ luôn lời gọi cho cả nhóm ca
nhạy cùng hồ sơ gene. Gộp chéo dòng là cách duy nhất đưa những ca "lạ dòng" như vậy vào tập hiệu chuẩn.

## Thiết kế, và chỗ nào em đổi so với bản phác, kèm lý do

**Thuốc.** Bảy thuốc của bài có điểm gãy CLSI (giao của chỉ mục `hi_theo_thuoc.csv` với
`chay_hc.CLSI`): amoxicillin/clavulanic acid, chloramphenicol, sulfisoxazole, cefoxitin,
ciprofloxacin, nalidixic acid, gentamicin. Theo nhãn chính, sulfisoxazole có **0** ca kháng nên không
có ô nào (tập huấn luyện không có hai lớp); ciprofloxacin có **2** ca kháng nên nhánh theo lớp **không
bao giờ khả thi** (cần ít nhất 9). Cả hai được in ra và loại khỏi các phép thử theo lớp.

**Ô.** Thuốc nhân serovar giữ lại, đúng quy tắc đợt HAE: từ 20 bộ gen thử (mọi kiểu đọc), từ 120 bộ gen
huấn luyện, tập huấn luyện có cả hai lớp. Theo nhãn chính có **48 ô**, sáu thuốc nhân tám serovar.
*Lý do:* để nhánh khuyến nghị dựng lại đúng con số 0,0222 và 0,7504 của đợt HAE, từng ô một.

**Nhãn kháng, nhãn chính.** `t >= log2(R)` với `t` là log2 giá trị ghi, y như mọi đợt trước.
*Phép đếm khả thi tìm ra một chỗ hỏng của quy ước này:* với quan sát ghi "> v", MIC thật ít nhất là 2v,
nên khi `2v = R` thì ca ấy **kháng** theo CLSI mà quy ước gọi là không kháng. Có **227** ca như vậy ở
sulfisoxazole ("> 256", R = 512) và **10** ở cefoxitin ("> 16", R = 32). Không có ca kiểm duyệt trái
nào nằm trên điểm gãy R. Em **giữ quy ước làm nhãn chính** để mọi con số so được với đợt trước, và chạy
nhãn tôn trọng kiểm duyệt làm **phân tích phụ, mô tả**, xem dưới.

**Mô hình nền.** Mô hình thứ tự có kiểm duyệt, hợp lý nhân trọng số cân bằng lớp
(`mo_hinh_thu_tu_w.fit_w`, `trong_so_can_bang` tính **bên trong** tập được khớp), lambda phạt 1. Lưới
mức `chay_hi.luoi` trên toàn bộ dữ liệu của thuốc, như `chay_ho` và `quet_trong_so`.

**Hai cách dựng tập hiệu chuẩn.**

- **chia** (chia đôi chuẩn): rút ngẫu nhiên max(40, 25%) của **mọi** bộ gen huấn luyện, hạt giống MD5
  của "thuốc|serovar". Mô hình khớp trên phần còn lại (cần từ 80 bộ gen, từ 2 mức, đủ hai lớp).
  *Đổi so với bài:* bài rút 25% của quan sát **đo chính xác**. Ở đây rút trên mọi quan sát, vì mất mát
  tính được trên quan sát kiểm duyệt và tập thử gồm cả quan sát kiểm duyệt; và vì vậy nhánh độ phủ và
  nhánh rủi ro **dùng chung một mô hình** trong mỗi ô, chỉ khác ngưỡng. Nhánh độ phủ lấy điểm `F(j-1)`
  trên các quan sát đo chính xác **nằm trong** tập hiệu chuẩn ấy (cần từ 20).
- **gop** (gộp chéo dòng): với mỗi serovar huấn luyện `tt` có từ 10 bộ gen, khớp mô hình trên dữ liệu
  bỏ cả serovar giữ lại lẫn `tt` (cần từ 80 bộ gen, từ 2 mức), chấm **mọi** bộ gen của `tt`, rồi gộp.
  Mô hình triển khai khớp trên mọi serovar huấn luyện. Nhánh độ phủ dùng điểm `F(j-1)` của quan sát đo
  chính xác ở các dòng có từ 10 quan sát như thế (cần tổng từ 40).

**Mười bốn nhánh** (cộng hai nhánh mô tả):

| nhánh | mô hình | hiệu chuẩn | ngưỡng |
|---|---|---|---|
| `nen` | không trọng số | chia | độ phủ, alpha 0,10 (nền chưa chữa) |
| `khuyen_nghi` | `BoDuDoanMIC(alpha=0.10)` nguyên bản: trọng số lớp, gộp chéo dòng, tỉ số hợp lý | | độ phủ 0,10 |
| `phu_chia_10`, `phu_chia_05` | trọng số lớp | chia | độ phủ, alpha 0,10 và 0,05 |
| `phu_gop_10`, `phu_gop_05` | trọng số lớp | gop | độ phủ, alpha 0,10 và 0,05 |
| `crc_bien_chia_10`, `crc_bien_chia_05` | trọng số lớp | chia | rủi ro biên |
| `crc_bien_gop_10`, `crc_bien_gop_05` | trọng số lớp | gop | rủi ro biên |
| `crc_lop_chia_10`, `crc_lop_chia_05` | trọng số lớp | chia | rủi ro theo lớp |
| `crc_lop_gop_10`, `crc_lop_gop_05` | trọng số lớp | gop | rủi ro theo lớp |
| *mô tả:* `crc_lop_chia_015`, `crc_lop_gop_015` | trọng số lớp | chia, gop | rủi ro theo lớp, alpha 0,015 |

*Lý do thêm các nhánh độ phủ cùng mô hình:* để tách "kiểm soát rủi ro" khỏi "hạ alpha của độ phủ".
Độ phủ ở alpha đã kéo theo P(kháng và bỏ sót) <= alpha (bỏ sót một ca kháng thì cận trên nằm dưới mức
thật), nên câu hỏi thật là biến thể theo lớp có làm được gì mà độ phủ không làm được.
*Lý do có nhánh alpha 0,015 (mô tả, không chấm):* ngưỡng VME hay được nêu cho thiết bị kháng sinh đồ
là khoảng 1,5 phần trăm (cần đối chiếu hướng dẫn AST của FDA trước khi trích); alpha 0,05 và 0,10 cao
hơn nhiều so với mức ấy.
*Lý do chạy lại `khuyen_nghi` thay vì đọc tệp HAE:* tệp HAE chỉ lưu lời gọi, không lưu cận trên, nên
không đo được bề rộng. Chạy lại đúng mã ấy, và đòi khớp từng lời gọi (quy tắc đọc Đ1).

**Đại lượng**, trên một tập ô, gộp theo bộ gen thử (mọi kiểu đọc):

- `vme` = số ca kháng bị gọi chắc nhạy / số ca kháng. Đây là "tỉ lệ bỏ sót" của bài.
- `rr` = số ca kháng bị gọi chắc nhạy / số bộ gen thử, tức rủi ro biên.
- `chac` = tỉ lệ bộ gen thử bị gọi chắc nhạy, tức "dám quyết" của bài.
- `rong` = bề rộng **một phía** trung bình: số mức của lưới toàn thuốc nằm tại hoặc dưới cận trên.
- `ti_so_rong` = `rong` nhánh / `rong` của `nen` trên cùng tập ô.
- `gia` = (`chac` của `nen` trừ `chac` nhánh) / (`vme` của `nen` trừ `vme` nhánh), tức giá mỗi đơn vị
  bỏ sót tránh được, như Hình 5. Chỉ định nghĩa khi `vme` giảm ít nhất 0,005.

**Tập ô:**

- `O_tat_ca`: các ô mà **cả 14 nhánh** đều có kết quả. Ô nào rơi ra phải in.
- `O_kha_thi(nhánh)`: các ô mà nhánh rủi ro theo lớp ấy khả thi (`c >= 0`).
- `O_ca_hai(alpha)`: các ô khả thi cho **cả** `crc_lop_chia` lẫn `crc_lop_gop` ở alpha ấy.

Phép đếm khả thi cho biết: ở alpha 0,05, chia khả thi ở 24 trên 48 ô (509 ca kháng thử), gộp ở 38
(611); ở alpha 0,10, chia 32 (584), gộp 40 (629).

## Dự đoán, mỗi cái một độ tin

Sổ cái: mười hai đợt gần nhất của vòng cung này được hiệu chuẩn tốt (67 dự đoán, tin trung bình 55,8,
đúng 61,2).

- **HAH1** (tin 85) Biến thể **biên** vô dụng về lâm sàng: trên `O_tat_ca`, cả `crc_bien_chia_10` lẫn
  `crc_bien_gop_10` có `vme` **trên 0,30**. Lý do: với thuốc có độ phổ biến kháng dưới alpha, rủi ro
  biên được thoả chỉ nhờ độ phổ biến, nên `lambda_hat = 0` và mọi bộ gen bị gọi nhạy.
- **HAH2** (tin 65) `crc_lop_gop_10` giữ được mức: `vme` trên `O_kha_thi` của nó, gộp mọi thuốc,
  **không quá 0,10**.
- **HAH3** (tin 55) `crc_lop_gop_05` giữ được mức: `vme` trên `O_kha_thi` của nó **không quá 0,05**.
- **HAH4** (tin 60) Gộp chéo dòng **an toàn hơn** chia đôi cho rủi ro ở alpha 0,10: trên
  `O_ca_hai(0,10)`, `vme` của `crc_lop_chia_10` **lớn hơn** của `crc_lop_gop_10`.
- **HAH5** (tin 55) Như HAH4, ở alpha 0,05, trên `O_ca_hai(0,05)`.
- **HAH6** (tin 70) Khác Mondrian: trên `O_kha_thi(crc_lop_gop_05)`, số ca kháng bị bỏ sót của
  `crc_lop_gop_05` **khác** của `phu_gop_10` (cùng mô hình, cùng tập gộp) ở **ít nhất 3 trong 4**
  thuốc có từ 50 ca kháng (amox clav, cefoxitin, chloramphenicol, gentamicin).
- **HAH7** (tin 60) Tiêu chí trung tâm của bài đúng cho cả họ nhánh này: trên `O_tat_ca`, giữa các
  nhánh có `gia` định nghĩa được (trừ `nen` và hai nhánh mô tả), tương quan hạng Spearman giữa
  `ti_so_rong` và `gia` **từ 0,6 trở lên**.
- **HAH8** (tin 60) Ở ba thuốc có từ 100 ca kháng (amox clav, cefoxitin, gentamicin), trên
  `O_kha_thi(crc_lop_gop_05)` của chúng, `crc_lop_gop_05` **dám quyết nhiều hơn** `khuyen_nghi`.
  Lý do: đường ống khuyến nghị chỉ bỏ sót khoảng 0,02 mà mức cho phép là 0,05, nên phép kiểm soát rủi
  ro **tiêu phần dư** ấy thành lời gọi.
- **HAH9** (tin 70) Ở nalidixic acid, trên `O_kha_thi(crc_lop_gop_10)`, `crc_lop_gop_10` **dám quyết
  ít hơn** `khuyen_nghi`. Lý do: chỉ 13 tới 23 ca kháng hiệu chuẩn nên `c` là 0 hoặc 1, và chỉ cần
  một hai ca tự tin mà sai là ngưỡng bị đẩy lên gần 1.
- **HAH10** (tin 65) Bảo đảm **biên** vỡ vì độ phổ biến dịch chuyển giữa các dòng: ở alpha 0,05,
  `crc_bien_gop_05` có `rr` (gộp theo bộ gen trên các ô `O_tat_ca` của thuốc ấy) **trên 0,05** ở ít
  nhất một thuốc.

Tổng số lần sai dự báo: 0,15 + 0,35 + 0,45 + 0,40 + 0,45 + 0,30 + 0,40 + 0,40 + 0,30 + 0,35 =
**3,55** trên 10.

## Quy tắc rỗng

- Một `vme` theo từng thuốc chỉ là phép thử khi tập ô của nó có **từ 20 ca kháng thử**.
- HAH2, HAH3: `O_kha_thi` phải có **từ 3 thuốc** và **từ 100 ca kháng thử**; dưới đó in "không phải
  phép thử".
- HAH4, HAH5: `O_ca_hai` phải có **từ 100 ca kháng thử**.
- HAH6: một thuốc chỉ được tính khi `O_kha_thi(crc_lop_gop_05)` của nó có **từ 20 ca kháng thử**; cần
  từ 3 thuốc tính được, không thì không phải phép thử. Nếu chỉ 3 thuốc tính được thì cần cả 3.
- HAH7: cần **từ 5 nhánh** có `gia` định nghĩa được.
- HAH8: cần cả ba thuốc có `O_kha_thi(crc_lop_gop_05)` không rỗng và tổng **từ 1.000 bộ gen thử**.
- HAH9: nalidixic acid cần `O_kha_thi(crc_lop_gop_10)` **từ 500 bộ gen thử**.
- HAH10: chỉ tính các thuốc có **từ 50 ca kháng thử** trên `O_tat_ca`.
- Ciprofloxacin và sulfisoxazole bị loại khỏi mọi phép thử theo lớp và phải in ra lý do.

## Quy tắc đọc

- **Đ1, nhất quán, phải qua trước khi đọc bất cứ số nào:** `khuyen_nghi` chạy lại phải trùng **từng
  lời gọi** với `hae_theo_ca.csv` (nhánh `co_trong_so`): 0 chỗ lệch trên 9.999 quan sát, 14 ca bỏ sót
  trên 631, dám quyết 0,7504. Lệch thì dừng và chẩn đoán.
- **Đ2, nhất quán:** trong mọi ô khả thi, `(n/(n+1)) R_hat(lambda_hat) + 1/(n+1) <= alpha` phải đúng,
  và phải **sai** ngay dưới `lambda_hat` (tính nhỏ nhất); và đẳng thức `can_tren(P, x) <= s` khi và
  chỉ khi `F(s) > x + 1e-12` phải đúng cho mọi bộ gen thử ở mọi nhánh. In số chỗ vi phạm; khác 0 thì
  nghi cài đặt trước khi tin kết quả.
- **Đ3, nhất quán:** `vme` của `nen` trên `O_tat_ca` phải nằm trong **0,25 tới 0,40** (đợt HY cho
  0,3308 trên 51 ô, HS cho 0,323 trên 80 ô). Ngoài khoảng thì nghi cài đặt.
- **Đ4:** nếu HAH2 hoặc HAH3 trượt, in ba ô đóng góp nhiều ca bỏ sót nhất, và với mỗi ca bỏ sót, `m`
  của nó so với `lambda_hat` và so với `m` lớn nhất của ca kháng hiệu chuẩn, để phân biệt "tự tin mà
  sai vượt mọi ca hiệu chuẩn" với "ngưỡng quá thấp".
- **Đ5:** ô không khả thi thì nhánh theo lớp **không gọi ca nào**, và điều đó tính vào `O_tat_ca` như
  hành vi thật của phương pháp. Mọi con số giá phải in **cả hai**: trên `O_tat_ca` và trên ô khả thi.
- **Đ6:** chỉ được nói "gộp chéo dòng cứu được kiểm soát rủi ro như đã cứu độ phủ" khi HAH4 và HAH5
  cùng đạt **và** `vme` của nhánh gộp không quá alpha ở cả hai alpha trên `O_ca_hai`. Nếu nhánh chia
  cũng không quá alpha ở cả hai alpha thì phải nói thẳng: **với rủi ro, chia đôi đã đủ hợp lệ**, khác
  với độ phủ.
- **Đ7, chống lỗi người thắng cuộc:** in bảng đầy đủ theo thuốc cho mọi nhánh, dù dự đoán đạt hay trượt.
- **Đ8:** nếu HAH6 trượt, kiểm soát rủi ro đụng cùng bức tường với Mondrian; khi ấy in, với các ca bị
  bỏ sót, tỉ lệ ca có `m` cao hơn mọi ca kháng hiệu chuẩn.
- **Đ9:** bề rộng ở đây là **một phía**, không phải bề rộng hai phía của Hình 5. Đợt này in tỉ số bề
  rộng một phía của `khuyen_nghi` làm mốc, và **không** khẳng định đường thẳng của Hình 5 chuyển sang
  thang này.
- **Đ10:** mỗi `vme` gộp kèm giá trị p nhị thức một phía cho giả thuyết `vme <= alpha`, coi bộ gen độc
  lập (nên **đánh giá thấp** độ bất định, vì bộ gen tụ theo ô). Dự đoán chấm trên ước lượng điểm.
- **Đ11:** kiểm soát rủi ro bảo đảm **kỳ vọng**, không bảo đảm từng lần. Dù hợp lệ hoàn toàn, `vme`
  gộp vẫn dao động quanh một giá trị ngay dưới alpha, nên một lần vượt nhẹ chưa phải bằng chứng vỡ.
  Phải đọc HAH2 và HAH3 cùng với Đ10.

## Phân tích phụ, mô tả, không chấm

- **Nhãn tôn trọng kiểm duyệt** cho cefoxitin (thêm 10 ca kháng) và sulfisoxazole (227 ca kháng, nên
  thuốc này lần đầu vào được phép thử): chạy `khuyen_nghi`, `phu_gop_10` và bốn nhánh `crc_lop` với
  nhãn ấy (trọng số lớp cũng tính theo nhãn ấy), in `vme`, `chac`, `rong`.
- **alpha 0,015** cho `crc_lop_chia` và `crc_lop_gop`, trên nhãn chính.

## Tệp sẽ ghi

`hah_hieu_chuan.csv` (mỗi bộ gen hiệu chuẩn: `m`, nhãn, điểm độ phủ), `hah_thu.csv` (mỗi bộ gen thử:
hàm phân phối tích luỹ của từng mô hình, cận trên và lời gọi của `khuyen_nghi`), `hah_theo_o.csv`,
`hah_theo_thuoc.csv`, `hah_tong.csv`, `cham_hah.txt`, `verify_hah.py`, `ledger_rows.csv`,
`SUMMARY_VI.md`.
