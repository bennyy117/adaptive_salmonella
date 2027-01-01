# Đợt HAH: bảo đảm trên chính lỗi rất nghiêm trọng không giữ được khi bỏ một dòng, và cho nhiều lỗi ấy hơn đường ống của bài

Đêm 91, ngày 14/12/2026. Chốt trước ở `PREREGISTRATION_HAH.md`, viết lúc 19:08 (tệp ghi 19:09), trước
mọi lần khớp mô hình, không sửa sau khi chạy. Khớp mô hình 19:11 tới 19:29, chấm 19:29, viết tệp này
từ 19:34, bản cuối ghi giờ ở dòng cuối tệp.

## Câu một dòng

**Kiểm soát rủi ro conformal trên lỗi rất nghiêm trọng (VME) không giữ được mức 0,10 hay 0,05 khi bỏ một
serovar, và nó cho VME cao hơn đường ống của bài.** Biến thể theo lớp với hiệu chuẩn gộp chéo dòng cho VME
thực tế **0,1558** khi đặt mức 0,10 và **0,1178** khi đặt mức 0,05. Đường ống khuyến nghị của bài, vốn
không hứa gì về VME, cho **0,0222** trên cùng các bộ gen.

Lý do đo được, và nó là phần đáng giữ: **phép kiểm soát rủi ro tiêu hết khoảng an toàn mà ngưỡng độ phủ
tình cờ có, và chính khoảng ấy là thứ đang che đường ống khỏi dịch chuyển dòng.**

## Câu hỏi 1: VME thực tế có nằm ở hay dưới mức đặt ra không? Không, ở cả bốn nhánh theo lớp

Gộp theo bộ gen, trên các ô mà nhánh khả thi (từ 19 ca kháng hiệu chuẩn ở mức 0,05, từ 9 ở mức 0,10):

| nhánh | mức | ô khả thi | ca kháng thử | bị bỏ sót | VME thực tế |
|---|---|---|---|---|---|
| theo lớp, gộp chéo dòng | 0,10 | 40 | 629 | 98 | **0,1558** |
| theo lớp, gộp chéo dòng | 0,05 | 38 | 611 | 72 | **0,1178** |
| theo lớp, chia đôi | 0,10 | 32 | 584 | 78 | **0,1336** |
| theo lớp, chia đôi | 0,05 | 24 | 509 | 41 | **0,0806** |

Theo từng thuốc, nhánh gộp ở mức 0,05: amox clav **0,0329** (5 trên 152) và chloramphenicol **0,0455**
(3 trên 66) giữ được mức; cefoxitin **0,2424** (32 trên 132) và gentamicin **0,1250** (32 trên 256)
vỡ; nalidixic acid chỉ có 5 ca kháng thử ở ô khả thi, không đọc được.

**Chỗ vỡ tập trung ở hai ô.** Ở cefoxitin khi giữ lại Heidelberg, nhánh gộp mức 0,05 bỏ sót **30 trên
33** ca kháng: ngưỡng của nó là **0,0402**, tức gọi chắc nhạy hễ mô hình cho hơn 4 phần trăm xác suất
nằm ở mức nhạy, và nó gọi chắc nhạy 338 trên 342 bộ gen của serovar ấy. Ngưỡng độ phủ trên cùng mô hình,
cùng tập gộp, là **0,6436**, và bỏ sót **0** ca. Ở gentamicin khi giữ lại Saintpaul, nhánh ấy bỏ sót
**25 trên 78** (ngưỡng 0,2104), nhánh mức 0,10 bỏ sót 34, còn nhánh độ phủ bỏ sót **2**. Hai ô ấy chiếm
30 và 25 trong 72 ca bỏ sót của nhánh.

**Rủi ro trên tập hiệu chuẩn so với trên tập thử**, nhánh gộp mức 0,05, tại chính ngưỡng đã chọn:

| thuốc | VME trên tập hiệu chuẩn | VME trên dòng giữ lại |
|---|---|---|
| amox clav | 0,0329 | 0,0329 |
| chloramphenicol | 0,0043 | 0,0455 |
| gentamicin | 0,0379 | 0,1250 |
| cefoxitin | 0,0271 | **0,2424** |

Ở amox clav bảo đảm chuyển sang dòng mới y nguyên. Ở cefoxitin nó vỡ gần chín lần.

**Ca bị bỏ sót ở đây không phải ca tự tin mà sai.** Ở ba ô tệ nhất, không ca bỏ sót nào có `m` (khối xác
suất tại hoặc dưới mức nhạy) cao hơn ca kháng hiệu chuẩn cao nhất; ca kháng Heidelberg ở cefoxitin có
`m` từ 0,065 tới 0,23, tức mô hình **không chắc**, chứ không tự tin sai. Gộp cả nhánh: chỉ **5 trên 72**
ca bỏ sót có `m` vượt mọi ca kháng hiệu chuẩn, trong khi với nhánh độ phủ (trên cả 48 ô) là **7 trên
17**. Nghĩa là gần nửa số ca nhánh độ phủ bỏ sót thuộc loại không ngưỡng hiệu chuẩn nào cứu được, còn
gần hết số ca phép kiểm soát rủi ro bỏ sót thuộc một loại mới: ca mô hình còn lưỡng lự mà ngưỡng đã hạ
xuống dưới chúng.

Cơ chế, nói thẳng: mất mát chỉ phạt ca kháng bị gọi nhạy, nên gọi nhạy một ca nhạy là **miễn phí**, và
`lambda_hat` bị đẩy xuống thấp nhất mà ca kháng hiệu chuẩn còn cho phép. Ca kháng của các dòng khác thì
dễ: ở ô cefoxitin giữ Heidelberg, ngưỡng 0,0402 đã đủ để không quá **4** trong **99** ca kháng hiệu chuẩn
vượt nó. Ca kháng của dòng giữ lại thì khó hơn một bậc. Ngưỡng độ phủ đặt ở giữa dải `m` (trung vị
0,6976 ở cefoxitin) vì nó được chọn bởi mọi bộ gen, phần lớn là nhạy; khoảng cách từ đó xuống chỗ ca
kháng nằm là khoảng an toàn mà bài **chưa bao giờ hứa**, và nó là thứ đỡ đòn dịch chuyển dòng.

## Câu hỏi 2: gộp chéo dòng có thắng chia đôi như đã thắng cho độ phủ không? Không

Trên các ô khả thi cho **cả hai** cách:

| mức | ô | ca kháng thử | VME chia đôi | VME gộp | dám quyết chia đôi | dám quyết gộp |
|---|---|---|---|---|---|---|
| 0,10 | 32 | 584 | 0,1336 (78) | **0,1644** (96) | 0,9170 | 0,8818 |
| 0,05 | 24 | 509 | 0,0806 (41) | 0,0766 (39) | 0,5515 | **0,8426** |

Ở mức 0,10 gộp **tệ hơn**; ở mức 0,05 hai cách **hoà** (cách nhau 2 ca trên 509). Cả hai vượt mức ở cả
hai mức. Theo quy tắc đọc Đ6, em **không được** nói gộp cứu được kiểm soát rủi ro; và vì chia đôi cũng
vượt, câu đúng là **không cách nào hợp lệ**. Gộp mua được **lời gọi** chứ không mua được **tính hợp
lệ**: tập hiệu chuẩn lớn gấp khoảng bốn lần nên số hạng hữu hạn mẫu nhẹ hơn, và ở mức 0,05 nó dám quyết
0,8426 so với 0,5515.

Vì sao gộp cứu được độ phủ mà không cứu được rủi ro, **cách đọc của em, chưa kiểm**: điểm độ phủ được
chọn trên mọi bộ gen, nên một dòng khó chỉ là một phần nhỏ của tập gộp; còn rủi ro theo lớp chỉ dùng ca
kháng, và ca kháng tụ ở vài dòng. Khi giữ lại đúng dòng mang nhiều ca kháng khó (Heidelberg ở cefoxitin,
Saintpaul ở gentamicin), tập gộp mất chính phần đại diện cho loại ca ấy.

## Câu hỏi 3: mỗi biến thể tốn bao nhiêu

**Biến thể biên vô dụng về lâm sàng**, đúng như dự đoán. Ở mức 0,10 nó bỏ sót **0,7908** (chia đôi) và
**0,8621** (gộp) số ca kháng, gọi chắc nhạy 0,9865 và 0,9909 số bộ gen; ở mức 0,05 là 0,5277 và 0,4564.
Với thuốc có độ phổ biến kháng dưới mức đặt ra, rủi ro biên được thoả chỉ nhờ độ phổ biến, nên ngưỡng về
0 và mọi bộ gen bị gọi nhạy. Và ngay bảo đảm biên của chính nó cũng vỡ ở cefoxitin (rủi ro biên 0,0525
ở mức 0,05), vì độ phổ biến kháng dịch chuyển giữa các dòng.

**Biến thể theo lớp bị đường ống khuyến nghị trội ở cả hai trục.** Trên cả 48 ô, tính cả những ô nó
không khả thi và tự kiềm chế (ciprofloxacin chỉ có 2 ca kháng nên không bao giờ khả thi), nhánh gộp
mức 0,05 có VME **0,1141** và dám quyết **0,6006**, so với **0,0222** và **0,7504**. Riêng trên 38 ô nó
khả thi: VME 0,1178 so với 0,0196, dám quyết 0,7644 so với 0,8070; và còn **tệ hơn nền chưa chữa** trên
cùng các ô ấy (VME 0,0966, dám quyết 0,8844).

Hai điều đúng như dự đoán mà đọc lên lại thành chuyện xấu:

- Ở ba thuốc nhiều ca kháng, nhánh gộp mức 0,05 **dám quyết nhiều hơn** (0,8500 so với 0,7397), đúng
  như HAH8 dự đoán, vì nó tiêu phần dư giữa 0,02 và 0,05. Nhưng VME của nó là **0,1278** so với
  **0,0167**. Phần dư ấy không có thật trên dòng mới.
- Ở nalidixic acid, với 13 tới 23 ca kháng hiệu chuẩn, ngưỡng bị đẩy lên gần 1 và dám quyết sụp từ
  0,9296 xuống **0,3655** (HAH9). VME từ 0,1739 xuống 0,0435, tức 1 trên 23 ca so với 4.

**Đặt cạnh Hình 5.** Bề rộng ở đây là **một phía** (số mức lưới tại hoặc dưới cận trên), gộp theo bộ gen,
không phải bề rộng hai phía của Hình 5, và cách gộp cũng khác, nên **độ lớn không cùng thang** (quy tắc
đọc Đ9). Trên 48 ô, so với nền chưa chữa:

| nhánh | tỉ số bề rộng | VME | dám quyết | giá mỗi đơn vị bỏ sót tránh được |
|---|---|---|---|---|
| độ phủ, gộp, 0,10 | 1,0307 | 0,0269 | 0,8558 | 0,1593 |
| độ phủ, chia đôi, 0,10 | 1,0375 | 0,0380 | 0,8539 | 0,2022 |
| độ phủ, chia đôi, 0,05 | 1,2136 | 0,0285 | 0,7825 | 0,9329 |
| độ phủ, gộp, 0,05 | 1,2302 | 0,0238 | 0,7615 | 1,0989 |
| khuyến nghị của bài | 1,2621 | 0,0222 | 0,7504 | 1,1911 |
| rủi ro theo lớp, gộp, 0,05 | 1,3305 | 0,1141 | 0,6006 | **28,46** |
| rủi ro theo lớp, chia đôi, 0,05 | 1,8675 | 0,0650 | 0,2618 | **10,39** |
| rủi ro theo lớp, gộp, 0,10 | 1,1773 | 0,1553 | 0,6681 | không định nghĩa: VME **tăng** |
| rủi ro theo lớp, chia đôi, 0,10 | 1,2895 | 0,1236 | 0,6202 | không định nghĩa: VME đứng yên |

Nền chưa chữa: VME 0,1236, dám quyết 0,8712. Tiêu chí trung tâm của bài đứng vững **theo hạng**:
Spearman **0,964** trên bảy nhánh có giá (HAH7 đạt). Nhưng hai nhánh rủi ro nằm **rất xa** về độ lớn:
chúng nới tập (kiềm chế ở ô không khả thi, nâng ngưỡng ở nalidixic) mà gần như không mua được VME nào,
nên giá mỗi đơn vị nổ ra 10 tới 28. Hai nhánh mức 0,10 thì không mua được gì: VME đứng yên hoặc tăng.

## Khác Mondrian theo nhãn không? Có, nhưng theo chiều sai

Đợt HU: Mondrian để nguyên số ca bỏ sót tới chữ số cuối. Ở đây, so với nhánh độ phủ trên cùng mô hình và
cùng tập gộp, phép kiểm soát rủi ro mức 0,05 **đổi** số ca bỏ sót ở 3 trên 4 thuốc lớn (HAH6 đạt): amox
clav 3 thành 5, cefoxitin 2 thành **32**, gentamicin 5 thành **32**. Lý do em nêu trong chốt trước là
đúng: ngưỡng giờ được đặt bởi đúng biến cố bỏ sót, nên di ngưỡng là chạm ca kháng. Nhưng nó chạm theo
chiều **thêm** ca bỏ sót.

Chloramphenicol là chỗ bức tường cũ hiện lại. Ba ca bỏ sót đều ở Heidelberg, cùng giá trị `m` **0,8539**,
trong khi ca kháng hiệu chuẩn cao nhất của ô ấy chỉ có **0,0583**. Chúng tự tin mà sai, và không ngưỡng
nào dưới 0,85 cứu được: ngưỡng độ phủ (**0,4296**) lẫn ngưỡng rủi ro (**0,0398**) đều bỏ sót đúng ba ca
ấy. Ở các ô khác của thuốc này phép kiểm soát rủi ro lại **nâng** ngưỡng (trung vị 0,8179 so với 0,4640
của độ phủ), và cũng không đổi được gì.

Câu của đợt HU, "lớp hiệu chuẩn phân phối lại mức dè dặt, nó không tạo ra khả năng phân biệt", nay có
thêm một vế: **một lớp hiệu chuẩn nhắm thẳng vào lỗi lâm sàng sẽ phân phối mức dè dặt RA KHỎI ca kháng
lưỡng lự**, vì mất mát của nó được thoả rẻ trên những dòng mà ca kháng dễ.

## Mức 0,015, mô tả, không chấm

Ngưỡng VME hay được nêu cho thiết bị kháng sinh đồ là khoảng 1,5 phần trăm (cần đối chiếu hướng dẫn AST
của FDA trước khi trích). Nhánh gộp ở mức 0,015 khả thi ở **28** ô (540 ca kháng thử) và **giữ được
mức**: VME **0,0130** (7 trên 540). Nhưng nó dám quyết **0,5437** so với 0,7784 của đường ống khuyến
nghị trên cùng các ô (VME 0,0167 của đường ống); riêng amox clav xuống **0,2520** trên cả tám ô. Nhánh
chia đôi chỉ khả thi ở **2** ô.

Vì sao mức 0,015 giữ được còn 0,05 thì không: ở mức ấy chỉ được bỏ sót 0 tới 2 ca hiệu chuẩn, nên ngưỡng
nằm ở đỉnh dải `m` của ca kháng hiệu chuẩn, cao hơn chỗ ca kháng lưỡng lự của dòng giữ lại. Tức nó mua
lại đúng khoảng an toàn kia, lần này **trả tiền công khai**. Đây là đọc sau khi thấy số, chưa phải phép
thử.

## Phân tích phụ, mô tả: nhãn kháng tôn trọng kiểm duyệt

Phép đếm khả thi tìm ra chỗ hỏng của quy ước nhãn `t >= log2(R)` mà mọi đợt trước dùng: ca ghi "> v"
có MIC thật ít nhất 2v, nên khi 2v = R thì ca ấy kháng theo CLSI mà quy ước gọi là không kháng. Có
**227** ca như vậy ở sulfisoxazole ("> 256", R = 512) và **10** ở cefoxitin ("> 16", R = 32). Theo quy
ước, sulfisoxazole có **0** ca kháng và cefoxitin 132; theo CLSI là **227** và **142**.

Với nhãn đúng, sulfisoxazole lần đầu vào được phép thử, và đường ống khuyến nghị làm **tốt** trên nó:
VME **0,0220** (5 trên 227), dám quyết 0,8165. Cefoxitin: 0,0141 (2 trên 142). Mẫu hình của đợt này lặp
lại y hệt: nhánh rủi ro theo lớp, gộp, mức 0,05 cho VME **0,1542** ở sulfisoxazole (35 trên 227) và
**0,2394** ở cefoxitin (34 trên 142).

**Hệ quả cho bản thảo, phiên điều phối quyết:** mọi chỗ bản thảo dựa trên việc sulfisoxazole không có ca
kháng nào (ví dụ câu "the six drugs that carry both a CLSI resistant breakpoint and at least one resistant
isolate" trong Phương pháp, và con số 631 ca kháng) đứng trên quy ước nhãn, không đứng trên CLSI. Theo
CLSI thì bảy thuốc có ca kháng, và đường ống làm tốt trên thuốc thứ bảy.

## Chấm

| | nội dung | tin | kết quả |
|---|---|---|---|
| HAH1 | biến thể biên có VME trên 0,30 ở cả hai cách, mức 0,10 | 85 | **ĐẠT**, 0,7908 và 0,8621 |
| HAH2 | theo lớp, gộp, mức 0,10 giữ được mức | 65 | **TRƯỢT**, 0,1558 |
| HAH3 | theo lớp, gộp, mức 0,05 giữ được mức | 55 | **TRƯỢT**, 0,1178 |
| HAH4 | chia đôi có VME cao hơn gộp, mức 0,10 | 60 | **TRƯỢT**, 0,1336 so với 0,1644 |
| HAH5 | chia đôi có VME cao hơn gộp, mức 0,05 | 55 | **ĐẠT**, sát nút: 0,0806 so với 0,0766 |
| HAH6 | khác Mondrian: số ca bỏ sót đổi ở từ 3 trên 4 thuốc | 70 | **ĐẠT**, 3 trên 4, nhưng theo chiều thêm |
| HAH7 | Spearman giữa tỉ số bề rộng và giá từ 0,6 | 60 | **ĐẠT**, 0,964 |
| HAH8 | ba thuốc lớn: rủi ro mức 0,05 dám quyết nhiều hơn khuyến nghị | 60 | **ĐẠT**, 0,8500 so với 0,7397, với VME 0,1278 |
| HAH9 | nalidixic: rủi ro mức 0,10 dám quyết ít hơn khuyến nghị | 70 | **ĐẠT**, 0,3655 so với 0,9296 |
| HAH10 | bảo đảm biên vỡ ở ít nhất một thuốc, mức 0,05 | 65 | **ĐẠT**, cefoxitin 0,0525 |

Mười phép thử thật, **sai 3**. Dự báo 3,55 lần sai, nên độ tin cậy đã nêu khớp với kết quả.

Hai chữ "đạt" cần nói kèm. HAH5 đạt nhờ **2 ca** trên 509, nên đó là hoà chứ không phải thắng. HAH8 đạt
đúng **vì** chính cái làm HAH2 và HAH3 trượt: phần dư em dự đoán sẽ được tiêu thành lời gọi đúng là đã
được tiêu, chỉ có điều nó không có thật trên dòng mới.

## Quy tắc đọc

- **Đ1, qua.** Đường ống khuyến nghị chạy lại trùng **từng lời gọi** với đợt HAE: 0 chỗ lệch trên 9.999
  quan sát, 14 ca bỏ sót trên 631, VME 0,0222, dám quyết 0,7504.
- **Đ2, qua.** 0 vi phạm ràng buộc hiệu chuẩn; 0 chỗ lệch giữa cận trên và lời gọi trên mọi bộ gen thử ở
  mọi nhánh.
- **Đ3 báo, và đó là lỗi trong chốt trước của em, không phải lỗi cài đặt.** Nền chưa chữa cho VME 0,1236
  gộp theo bộ gen, ngoài khoảng 0,25 tới 0,40. Chẩn đoán: hai con số em lấy làm mốc, 0,3308 của HY và
  0,323 của HS, là **trung bình tỉ lệ theo thuốc** (`cham_hy.py` lấy `B.bo_sot_00.mean()`, `cham_hs.py`
  lấy `du.bo_sot_A.mean()`), còn Đ3 của đợt này gộp theo bộ gen. Tính cùng cách với HY, nền cho
  **0,3322**, nằm trong khoảng và cách 0,3308 của HY 0,0014. Theo từng thuốc nó cũng khớp nền của đợt
  HU: chloramphenicol 0,5758 so với 0,5625, nalidixic 1,0000 so với 1,0000. Không dự đoán nào dùng
  trung bình theo thuốc, nên điều này không đổi việc chấm.
- **Đ4** in ba ô tệ nhất ở `cham_hah.txt`; kết luận ở câu hỏi 1: ngưỡng quá thấp, không phải tự tin
  mà sai.
- **Đ6:** không cách nào hợp lệ, xem câu hỏi 2.
- **Đ10, Đ11:** giá trị p nhị thức cho hai nhánh gộp đều dưới 0,0001, nhưng phép ấy coi bộ gen độc lập
  trong khi chúng tụ theo ô, và phần vượt dồn vào hai ô. Câu đúng là "bảo đảm vỡ ở những dòng cụ thể",
  không phải "vượt đều một chút". Em **không** báo VME sau khi bỏ hai ô ấy, vì đó không phải phép đã chốt.

## Lỗi của em trong đợt này

1. Đ3 so hai cách gộp khác nhau, như trên.
2. Chốt trước ghi phép đếm khả thi chạy lúc 19:05; tệp `kha_thi_hah.csv` ghi 19:02. Em viết giờ mà không
   chạy `date` trước. Thứ tự (đếm, rồi chốt trước, rồi khớp mô hình) không đổi: chốt trước 19:09, lần
   khớp đầu tiên 19:11.

## Điều đợt này không nói

- Chỉ thử ngưỡng trên `F(s)`, tức đúng họ quyết định của đường ống hiện tại. Mất mát gộp cả lỗi lớn
  (gọi kháng một ca nhạy) hay một họ ngưỡng khác có thể cư xử khác.
- **Không** thử kiểm soát rủi ro chịu được dịch chuyển dòng, ví dụ đòi ràng buộc đúng **bên trong từng
  dòng hiệu chuẩn** rồi lấy ngưỡng lớn nhất, hay kiểm soát rủi ro có trọng số dưới dịch chuyển hiệp biến.
  Đó là bước tự nhiên tiếp theo, và phải chốt trước riêng.
- Tám dòng, một cơ sở dữ liệu. Bảo đảm của phương pháp là về **kỳ vọng** dưới tính hoán đổi được, và bỏ
  một dòng là vi phạm tính ấy **có chủ ý**; phép thử ở đây là xem nó vỡ đến đâu, không phải xem định lý
  có sai không.

## Gợi ý cho bản thảo, phiên điều phối quyết

- Một kết quả âm có đối chứng, đủ sạch để vào mục Giới hạn hoặc Bàn luận: *Replacing the coverage
  guarantee with conformal risk control on the very major error itself does not survive lineage shift.
  Calibrated on resistant genomes only, it realised a very major error rate of 0.156 at a target of 0.10
  and 0.118 at 0.05, against 0.022 for the recommended pipeline on the same genomes. Because the risk
  loss makes susceptible calls free, the threshold falls to the edge set by other lineages' resistant
  genomes, and in two held-out lineages most resistant genomes lay beyond that edge.*
- Câu ấy cũng cho bài một lý lẽ mà nó chưa có: **vì sao nên giữ bảo đảm độ phủ thay vì bảo đảm trên
  lỗi lâm sàng**. Khoảng an toàn của ngưỡng độ phủ là có thật và đo được.
- Chuyện nhãn sulfisoxazole và cefoxitin, như trên.

## Tệp

- `PREREGISTRATION_HAH.md`; `kha_thi_hah.csv`, `kha_thi_hah.txt` (phép đếm khả thi).
- `hah_thu.csv` (mỗi bộ gen thử: hàm phân phối tích luỹ dưới ba mô hình, cận trên và lời gọi của đường
  ống khuyến nghị), `hah_hieu_chuan.csv` (mỗi bộ gen hiệu chuẩn: `m`, nhãn, điểm độ phủ), `hah_luoi.csv`;
  và ba tệp `_kiem_duyet` cho phân tích phụ.
- `hah_theo_o.csv` (mỗi ô nhân mỗi nhánh), `hah_theo_thuoc.csv`, `hah_tong.csv`,
  `hah_hieu_chuan_so_thu.csv`, `hah_theo_o_kiem_duyet.csv`, `hah_phu_kiem_duyet.csv`.
- `cham_hah.txt`, `hah_cham.csv`, `ledger_rows.csv`.
- `verify_hah.py`: tính lại độc lập mọi con số, kể cả mọi con số trích trong tệp này
  (`so_trich_tom_tat.csv`), và khớp lại hai mô hình từ đầu. In `TAT CA KHOP`.
- Mã: `code/gr2_mic/hah_kha_thi.py`, `hah_chay.py`, `hah_cham.py`, `hah_so_cai.py`.

Bản cuối ghi lúc 19:40 ngày 14/12/2026, sau khi `verify_hah.py` in `TAT CA KHOP` lúc 19:40 (`verify_hah.txt`).
