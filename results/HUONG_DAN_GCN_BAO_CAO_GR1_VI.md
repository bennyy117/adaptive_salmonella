# Viết phần GCN của báo cáo GR1 thế nào cho đúng (08/12/2026, bổ sung 09 tới 28/12/2026 ở cuối tệp)

> **Hiệu chỉnh ngày 21/12/2026, sau khi kiểm tính mới** (`results/tinh_moi_20261221/DANH_GIA_TINH_MOI_VI.md`). Phép hậu kiểm sinh đôi mà các mục từ đêm
> 24 trở đi gọi là "bản giao" **không mới về mục đích và bị thực hành chuẩn áp đảo**: bài NARMS gốc (McDermott 2016) đã đo lại cả giải trình tự lẫn kháng
> sinh đồ ở **mọi** ô kiểu gen gọi khác kiểu hình. Theo đúng chỉ số của dự án, cách ấy bắt trọn ô sai với giá 1,0, còn phép hậu kiểm bắt 6 trên 15 (giá 3,8)
> ở nội bộ và 21 trên 100 (giá 12,6) ở ngoài. Mọi câu bên dưới khuyến nghị phép hậu kiểm như một sản phẩm phải đọc kèm hiệu chỉnh này. Phần giải phẫu chỗ
> lệch (đêm 26, 28, 29, 31, 33) không bị ảnh hưởng và nay là lõi có thể mới của dự án.

Tệp này gom, cho riêng phần GCN của GR1 trên dữ liệu Salmonella, những câu có bằng chứng đứng sau, kèm con số và nơi tra, và những câu không nên viết. Mọi con số
tra được trong tệp nguồn ghi bên cạnh; các con số của dự án tháng 11 nằm trong `results/gr1_gcn/`, của các đêm tháng 12 trong `results/gr1_era_20261208/`.

## Nên nói, theo thứ tự một người đọc cần

1. **Mô hình là gì.** Kiến trúc GCN của GR1 (GCN 3 tới 128, GCN 128 tới 128, gộp trung bình, đầu phân loại), chuyển sang dữ liệu Salmonella của bài báo. Bài báo
   cho dữ liệu, không cho mô hình. Đồ thị là đồ thị con STRING suy từ gene accessory có mặt, ánh xạ được 812 trên 18.125 cột vào 810 protein. Nút chỉ có ba đặc
   trưng (bậc, điểm STRING trung bình, độ dài protein), không có định danh: đó là thiết kế GR1. Không gene kháng thu nhận nào là nút: đó là hệ quả của việc bước
   lọc AMR và VFDB của GR1 không làm được trên dữ liệu này (`results/gr1_gcn/SUMMARY_VI.md`; đợt BW).

2. **Lần chạy đã công bố có đầu ra sụp.** 36 tới 41 trên 64 đơn vị ẩn của đầu phân loại chết trên toàn cohort; ở AXO, CHL, FOX xác suất cao nhất của cả cohort
   dưới 0,5, nên ba mô hình ấy không gọi kháng được bộ gen nào; F1 trung bình ở 0,5 là 0,0942 (`readout_20261114/SUMMARY_VI.md`, `collapse_measurements.json`).
   Mọi con số của lần chạy ấy (diện tích ROC trung bình 0,758) phải được đọc như con số của một mô hình hỏng.

3. **Một sửa nhỏ chữa được phần lớn.** Chuẩn hóa vector sau phép gộp (256 tham số) đưa diện tích ROC tập kiểm lên 0,8969 và F1 lên 0,6767, đánh giá một lượt; ổn
   định qua hai hạt trên validation (`readout_20261114`). Mô hình đã chữa xếp đúng trong dòng (0,661 so với 0,397; đợt CN).

4. **Đồ thị STRING không mang thêm thông tin đo được.** Ở hai readout của `readout_20261114` (ba moment, có trọng số), bỏ toàn bộ 19.461 cạnh chỉ làm AP validation giảm 0,013; trong 50 lần hoán vị cạnh
   bảo toàn bậc, không lần nào tệ hơn đồ thị thật (`graphfilter_20261115`). Giới hạn chính là độ phủ đầu vào: dùng toàn bộ 18.125 cột gene nâng AP ở cả năm thuốc.

5. **Thông tin còn thiếu là gene kháng.** Thêm định danh nút (CF) cho diện tích ROC trung bình 0,866, kém bản chuẩn hóa (0,897); thêm cả 30 họ gene kháng làm
   nút có định danh (CL) cho 0,969, trong dòng 0,918 (đợt CF, CL). Một hồi quy L1 chỉ trên 30 họ gene, cùng split và nhãn, đạt 0,965; thêm hiện diện 810 protein
   không thêm gì (0,962; đợt CO). Nên phần thắng là thông tin, không phải kiến trúc.

6. **So với bảng tra gene ở cùng ngân sách gọi kháng.** Trên 234 bộ gen tập kiểm mỗi thuốc, 103 ca kháng gộp, bảng tra bỏ sót 5; lần chạy đã công bố 59; bản chuẩn
   hóa 36; bản có định danh 36; bản có họ gene **5** (đợt BV, CQ). Ca bản chuẩn hóa bỏ sót nằm trong dòng gần như toàn nhạy (trung vị tỉ lệ kháng của dòng 0,040 so với 0,598): nó mù ở ca kháng
   lạc dòng (đợt CS).

7. **Nhánh hồi quy MIC.** Một bảng tra MIC theo tổ hợp allele đạt essential agreement 0,980 trên 234 bộ gen tập kiểm, GCN hồi quy 0,780, còn dưới mức sàn
   hằng số 0,884 (`gr1_newgap_20261206`, 06/12). Một bộ đoán hai mức từ bảng tra có R bình phương 0,75 tới 0,94, GCN hồi quy 0,23 tới 0,40 (đợt CR). MIC nhóm
   kháng phần lớn là đỉnh dải đo bị chặn.

8. **Thời gian huấn luyện.** Lần chạy đã công bố dừng ở 200 epoch khi BCE validation vẫn giảm ở bốn trên năm thuốc. Huấn luyện tới khi hội tụ (đến 1.000 epoch)
   đưa diện tích ROC trung bình từ 0,758 lên 0,799, nhưng đơn vị chết không sống lại (AMP vẫn 41 trên 64) và mô hình vẫn xếp ngược trong dòng (0,424) (đợt CM).
   Nên nói: lần chạy đã công bố vừa chưa hội tụ vừa sụp; sửa đúng là chuẩn hóa readout. Hạt thứ hai và nhánh hồi quy chạy lâu hơn: xem deck 80 khi có.

## Không nên viết

- "GCN học được cơ chế kháng thuốc": đồ thị không chứa gene kháng thu nhận nào.
- "Cấu trúc tương tác protein STRING giúp dự đoán": bỏ cạnh hay hoán vị cạnh không làm tệ đi.
- "GCN chỉ nhận ra dòng và xếp ngược bên trong dòng" như một tính chất của kiến trúc: đó là lần chạy đã sụp; bản đã chữa xếp đúng trong dòng.
- "GCN của bài báo": đó là GCN của GR1.
- Con số 0,758 mà không nói đầu ra đã sụp.

## Nên báo kèm mọi bảng so sánh

- Định nghĩa nhãn: nhãn của GCN gộp trung gian vào kháng ở AUG, CHL, FOX; kết luận "bảng tra hơn mô hình" đổi ở AUG khi gộp trung gian (đợt CC, CI).
- Một split, một hạt cho hầu hết các con số; split ngẫu nhiên không chứng minh tổng quát hóa sang dòng mới (`lineage_20261116`).

## Một câu trong kịch bản thuyết trình nên sửa

`KICH_BAN_THUYET_TRINH_tieng_viet.md`, slide 9: "chỉ cần khoảng 50 mẫu của dòng mới để chỉnh lại ngưỡng, tỉ lệ bỏ sót giảm từ 0,90 xuống 0,26". Con số ấy là của
riêng FIS, với chú giải `sul` cũ (`NEWGAP_THRESHOLD_TRANSFER.md`, 29/09). Cùng tệp ấy, phần hiệu chỉnh trung thực: giảm bỏ sót có ý nghĩa chỉ ở FIS (1 trên 7 thuốc),
ở AXO còn làm F1 tụt từ 0,94 xuống 0,69, và theo từng ô serovar với thuốc thì p 0,068. Đêm thứ năm đã rút câu "vài chục nhãn là đủ". Câu nên nói: "ở FIS, chỉnh
ngưỡng bằng chừng 50 mẫu giảm mạnh bỏ sót; ở các thuốc khác không có lợi, và ở AXO còn có hại."

## Bổ sung sau đêm thứ hai mươi hai (09/12/2026)

Năm chỗ dưới đây **thay hoặc siết** các mục ở trên; mục cũ giữ nguyên chữ, đọc kèm chỗ này.

9. **Mục 5 và 6 phải nói hẹp hơn: mô hình có họ gene là một bản dựng lại của bảng tra, từng bộ gen.** Ở đúng ngân sách gọi kháng của luật, tập mô hình gọi
   trùng khít tập luật gọi, **98 trên 98** bộ gen ở cả năm thuốc, và hai tập bỏ sót giống nhau hoàn toàn, cùng 5 ca. Không bộ gen nào chỉ một bên gọi (đợt CY).
   Con số 98 trên 98 là của hạt 42; qua tám tổ hợp mô hình nhân hạt đã chạy, chồng nằm trong khoảng **96 tới 98 trên 98**, nên viết là "dựng lại trong
   phạm vi một hai bộ gen".
   Vậy không được trình nó như một đường độc lập hay "một mô hình trùng ý với danh mục"; nó dựng lại chính danh mục. Bản không có họ gene (CF) là mô hình duy
   nhất bù được cho luật: nó bắt một bộ gen AUG mà luật bỏ sót, giá 32 lần gọi thêm.

10. **Bỏ hết 810 nút protein và mọi cạnh STRING chỉ mất 0,008** (0,969 còn 0,961; trong dòng 0,918 còn 0,896; ngân sách vẫn bỏ sót 5 trên 103; đợt CX). Lý do
    nằm trong mã: nút họ gene chỉ có tự vòng nên chưa từng chạm vào đồ thị protein. **Đợt DF chạy lại bản đầy đủ trên hai phép chia khác: chỗ hơn ấy là
    cộng 0,0243 ở chia 2026093 và **âm** 0,0066 ở chia 2026094**, tức nó đổi dấu. Mục 4 vì thế siết thêm một bậc: đồ thị protein nằm trong dao động của
    phép chia, và báo cáo không được ghi công cho nó.

11. **Biên độ phải báo là biên độ phép chia, không phải biên độ hạt.** Rút lại năm phép chia cùng cỡ, phân tầng theo nhãn, hạt mô hình giữ 42: trung bình trải
    từ 0,934 tới 0,982, biên độ **0,0486**, trong khi biên độ ba hạt của cùng mô hình là **0,0005**; ô FOX đổi 0,1372; và phép chia đã công bố không phải phép
    chia tốt nhất trong sáu (đợt DC). Mọi con số GCN nên làm tròn hai chữ số thập phân hoặc kèm biên độ phép chia.

12. **Ngoài cohort, mô hình hỏng ở họ cơ chế hiếm trong tập huấn luyện.** Trong 515 ca kháng AMP ngoài cohort mang họ danh mục, 44 ca có điểm dưới 0,5, và
    chúng mang `blaHERA` (22 ca, **1** bộ gen huấn luyện) và `blaCTX M` (21 ca, **2** bộ gen), còn nhóm điểm cao mang `blaTEM` (328 ca, 33 bộ gen) và `blaCMY`
    (164 ca, 45); CHL lặp lại với `cmlA` và `cat` so với `floR` (đợt DE, phần làm sau, `part_de_hiem.py`). Bảng tra không có khái niệm gene hiếm nên bắt hết.
    Đó là lời giải thích phải viết vào báo cáo. **Và đã thử được cách chữa (đợt DI):** huấn luyện trên bảy serovar của chính cohort ngoài, nơi mang các họ
    hiếm ấy, đưa AMP về 12,0 ca bỏ sót so với 11 của luật (từ 60,0) và số ca mang họ hiếm điểm dưới 0,5 từ 43 xuống 14. Nên câu đúng cho báo cáo là: lỗi ở
    **cohort huấn luyện**, không ở kiến trúc. CHL không theo (6 lên 26, dồn ở Infantis) vì mô hình học cả **băng gene**: `floR` đi cùng `blaCMY` ở bảy
    serovar huấn luyện (0,867) mà ở Infantis chỉ 0,378.

12b. **Một cách đọc em đã rút trong chính đêm ấy: điểm tụt khi bộ gen mang thêm gene kháng.** Trên bộ gen kháng của cohort ngoài, tương quan
    Spearman giữa số họ gene mang và điểm là âm 0,595 tới âm 0,954, p gần 0 ở cả năm thuốc; điểm AMP trung bình đi từ 0,999 ở ba họ xuống 0,416 ở mười họ (đợt
    DE). Phép gộp trung bình chia cho số nút nên đó là hệ quả số học, ngược chiều sinh học. Nội bộ gần như không thấy vì 78,5 phần trăm bộ gen không mang họ nào.
    **Đổi sang gộp tổng không chữa được:** ngoài cohort diện tích ROC tụt từ 0,983 xuống 0,953 và bỏ sót tăng từ 88 lên 135 (đợt DG). Nên báo cáo phải nêu lỗi
    và **không** đưa ra phép chữa. Nhưng **tương quan ấy không phải nguyên nhân của chỗ cắt hỏng**: giữ một họ cơ chế rồi cộng thêm tới 29 họ ngoài danh mục
    thì điểm gần như không đổi (AMP 1,0000 còn 0,9977), nên tương quan nằm trong vùng bão hòa. Lý do thật ở mục 12. Tổ hợp họ gene chưa từng thấy giải thích
    một phần nhỏ (bỏ sót 0,102 so với 0,057, gấp 1,78 lần; đợt DH).

13. **Hai con số triển khai nên đứng cạnh nhau.** (a) Mô hình cần chừng **bốn trăm** bộ gen có nhãn để vào trong vòng 0,01 của bản đủ 816, còn bảng tra cần 0
    nhãn; ở năm mươi bộ gen mô hình sụp xuống 0,692 (đợt CZ). (b) Ở cohort thứ hai, 2.518 bộ gen tám serovar, **xếp hạng qua được mà chỗ cắt thì không**: diện
    tích ROC trung bình 0,983, cao hơn nội bộ, nhưng ở ngân sách của luật mô hình bỏ sót 88 so với 24 của luật, dồn ở AMP (60 so với 11); biên độ theo serovar
    0,413 (đợt DA, và đợt DA2 cho con số ngoài mẫu 85,0).

### Thêm vào mục "Không nên viết"

- "Mô hình có họ gene là một đường độc lập trùng ý với bảng tra": nó gọi đúng cùng bộ gen và bỏ sót đúng cùng ca (đợt CY).
- "Nút protein góp một chút" mà không kèm biên độ phép chia: chỗ góp 0,008 nhỏ hơn biên độ phép chia 0,0486 (đợt CX, DC).
- "Gộp tổng chữa được lỗi pha loãng": nó làm tệ hơn ở cohort ngoài (đợt DG).
- "Mô hình tổng quát hóa sang serovar khác" trần: diện tích ROC thì có, chỗ cắt thì không (đợt DA).

## Bổ sung sau đêm thứ hai mươi ba (10/12/2026)

14. **Bảng tra là trần, không chỉ là một mốc mạnh** (đợt DM). Ở nhóm luật gọi âm, huấn luyện L1 trên cohort nội bộ và kiểm trên cohort ngoài cho diện tích
    ROC **0,481** (dưới may rủi) và bắt được **0 trên 41** ca kháng ở ngân sách. Câu cho báo cáo: trên 30 họ gene này không còn gì cho một mô hình nhặt
    thêm; muốn vượt thì phải đổi **đầu vào**, không phải đổi mô hình.

15. **Danh mục vững qua phép lấy mẫu lại** (đợt DJ). Rút lại cohort ngoài 1.000 lần và dựng lại danh mục mỗi lần: luật trên cohort nội bộ bỏ sót 38 và báo
    nhầm 11 ở **mọi** lần rút, biên độ bằng không ở bảy thuốc chính. Chỗ không vững (biên độ 12 và 19 khi tính cả mười thuốc) nằm trọn ở CIP, NAL, GEN. Nên
    báo cáo được phép trích con số của luật mà không cần biên độ danh mục, **với điều kiện** chỉ nói về bảy thuốc chính.

16. **Đính chính mục 12 và chuyện CHL ở Infantis** (đợt DK). Câu "mô hình học cả băng gene" của đêm trước **sai**: bộ gen chỉ mang `floR` cho 1,0000 và
    thêm `blaCMY` cũng 1,0000. Chỗ hỏng là một **tương tác hai họ**: `floR` cộng `tet` cộng `aac` cho 0,0001, bỏ một trong hai họ ấy ra thì lại 0,999. Lý
    do: trong bảy serovar huấn luyện, `tet` cộng `aac` có ở 150 bộ gen mà chỉ 6 kháng CHL, còn chỉ **ba** bộ gen mang đủ cả ba họ để dạy ngược lại.

17. **Một phép chữa có hiệu lực, và nó là cuộc đổi** (đợt DL). Bỏ mỗi họ gene với xác suất 0,3 khi huấn luyện, không dùng danh mục: CHL ở Infantis từ 0,579
    lên **0,973** và CHL gộp từ 26,0 xuống 12,0, nhưng AMP từ 12,0 lên 19,0. Báo cáo nên nêu cả hai chiều, và nói rằng gộp lại 31,0 vẫn xa 13 của luật.

## Bổ sung sau đêm thứ hai mươi tư (11/12/2026)

18. **Mức allele không phải bậc đầu vào kế tiếp** (đợt DQ, DR). Ở nhóm luật họ gene gọi nhạy, 42 cột allele cho diện tích ROC **0,455**, còn kém 30 cột họ
    (0,481), và vẫn bắt được **0 trên 41** ca kháng. GCN với 42 nút allele thay cho 30 nút họ gene: hai trên ba hạt đúng bằng bản cũ, hạt thứ ba sập ở AXO,
    nên trung bình 0,9368 và biên độ ba hạt 0,0248 so với 0,0005. Báo cáo nên nói rõ rằng tăng độ phân giải từ vựng đã được thử và không được gì.

19. **Phần sai còn lại của bảng tra phần lớn là nhãn, không phải sinh học** (đợt DO, DP, DT). Hai bộ gen cùng serovar và cùng đúng tập allele lệch nhãn
    0,0099 số cặp (sàn kỹ thuật của đợt AZ là 0,0033), và toàn bộ phần dôi nằm ở nhóm **không mang gene nào**: nhóm có mang gene lệch đúng 0,0036. 81,5
    phần trăm ca luật bỏ sót ngoài cohort có một bộ gen giống hệt mang nhãn khác. Bỏ những ô ấy ra thì luật đi từ 38 ca bỏ sót nội bộ xuống **2** trên 859
    ca kháng, và trên tập kiểm ở ngân sách gọi kháng cả luật lẫn mô hình về **0**.

20. **Thứ nên giao là một phép kiểm, không phải một mô hình** (đợt DS). Đánh dấu ô mà bộ gen của nó có một bản giống hệt mang kết quả khác cho cùng thuốc,
    rồi đo lại: ngoài cohort bật 21,7 phần trăm số ô và bắt 81,5 phần trăm ca luật bỏ sót, độ chính xác 0,0199. Nó **không** bắt được báo nhầm (16,7 phần
    trăm), nên phải mô tả đúng là cờ cho bỏ sót, và nó cần chính nhãn của ô ấy nên là hậu kiểm chứ không phải dự đoán.

## Bổ sung sau đêm thứ hai mươi lăm (12/12/2026)

21. **Con số của luật trích được mà không cần biên độ ngưỡng** (đợt DU). Đổi cả bốn ngưỡng của phép soát danh mục qua 81 tổ hợp vẫn cho đúng 38 ô bỏ sót và
    11 ô báo nhầm ở cohort nội bộ, ở từng tổ hợp một, và chỉ rút ra hai danh mục khác nhau. Cùng với đợt DJ (1.000 lần rút lại mẫu, biên độ bằng không),
    đây là hai phép soát độ bền độc lập. Điều kiện duy nhất: chỉ nói về bảy thuốc chính.

22. **Phép hậu kiểm nên giao kèm giá và kèm phạm vi** (đợt DV, DW). Chạy ở bản hạn chế, chỉ bộ gen có mang gene kháng, tra vào kho của **chính phòng xét
    nghiệm**: chừng **19** lần đo lại cho mỗi ô sai lấy lại được ở cohort ngoài và **5** ở cohort nội bộ. Tra sang kho của cohort khác thì bản hạn chế chỉ
    còn bắt 13,8 phần trăm, vì phần lớn chỗ ghép chéo là hai bộ gen cùng không mang gì. **Đừng** xếp hạng ô bị bật theo tỉ lệ nhãn thiểu số trong nhóm:
    cách ấy lấy lại 5,8 phần trăm khi đo một phần tư, tệ hơn ngẫu nhiên.

23. **Bảng điểm vận hành nên trích từ bản đã lọc** (đợt DX). Sau khi bỏ những ô mà một bộ gen giống hệt phản bác nhãn, không thuốc nào ở cohort nội bộ còn
    khoảng tỉ lệ bỏ sót không chứa 0; ở cohort ngoài, rộng nhất là AUG (0,0000 tới 0,0625) và bỏ sót mỗi nghìn bộ gen nằm trong khoảng 0,0 tới 2,3 ô tùy
    thuốc. Bootstrap theo bộ gen không tính chuyện bộ gen cùng dòng không độc lập, nên các khoảng ấy là chặn dưới.

## Bổ sung sau đêm thứ hai mươi sáu và hai mươi bảy (13 và 14/12/2026)

24. **Điều treo số 26 đóng được: bậc đầu vào kế tiếp là bản lắp ráp** (đợt EA). Mỗi bộ gen luật bỏ sót ngắn hơn trung vị nhóm sinh đôi cùng kiểu gen của
    chính nó **10.230 bp** và ít hơn **12** contig; 16 trên 20 ngắn hơn, Wilcoxon một phía p 0,0148. Chiều của contig loại bỏ cách đọc "lắp ráp vỡ che mất
    gene". Dữ liệu đang có không đi xa hơn được chỗ nói ra điều ấy, và cohort ngoài không có thông số lắp ráp.

25. **Có một dấu hiệu không cần nhãn, và nó không đáng dùng** (đợt EB, EC, ED). Số contig tách được nhóm bỏ sót ở diện tích ROC 0,761, và 0,866 nếu chỉ
    xét bộ gen không mang gene nào; tín hiệu sống qua cả cách đọc "yếu tố di động" lẫn cách đọc "lô giải trình tự" (0,774 và 0,785 tính riêng trong 2015
    và 2016). Gộp chín đặc trưng cho 0,7510, cao hơn hẳn phân vị 95 của hoán vị 0,6201 nhưng không hơn một mình số contig. Ở cùng ngân sách 48 ô đo lại,
    nó bắt 2 ô sai còn phép hậu kiểm bắt 9.

26. **Quy trình đã chạy thử theo thứ tự thời gian** (đợt EE tới EH). Cờ chuyển tiếp, chỉ dùng kho các năm trước, bắt **14 trên 16** ca bỏ sót, đúng bằng
    bản hồi cứu trên cùng tập ô và **rẻ hơn** (207,1 so với 262,3 lần đo lại mỗi ô sai). Chạy cả quy trình bảy năm trên bộ gen có mang gene: **23** lần đo
    lại trên 1.379 ô, ô sai từ **15 xuống 9**, ba năm kết thúc sạch. Soát lại danh mục hằng năm bằng kho cho 17 ô sai so với 16 của danh mục cố định, nên
    **giao danh mục một lần**. Con số sau khi đo lại là chặn dưới vì giả định đo lại ra nhãn đúng.

## Bổ sung sau đêm thứ hai mươi tám (15/12/2026)

27. **Nhãn dự án là một ngưỡng đặt trên MIC, lệch đúng hai ô.** Trong 32 giá trị MIC của bảy lưới nội bộ, chỉ một giá trị mang cả hai nhãn: FIS ở 256,
    nơi 207 bộ gen được gọi kháng và 2 bộ gen được gọi không kháng, và không tách được theo năm. Nếu báo cáo cần một câu về chất lượng nhãn thì đây là
    câu kiểm được: hai ô ấy nên hỏi lại người giữ hồ sơ.

28. **Sinh đôi lệch nhãn không phải nhiễu ở sát vạch, và không có ngoại lệ nào.** Trung vị khoảng cách là **ba bậc** trên thang MIC, và chỉ **0,14**
    phần trăm số cặp kề nhau (cohort ngoài: 0,40 phần trăm trên 2.970 cặp, tám serovar). Không thuốc nào có trung vị dưới hai. **Chú ý khi dựng lưới:**
    phải dùng mọi bộ gen có MIC, không chỉ bộ gen có nhãn, vì dự án bỏ ô trung gian nên AUG, CHL, FOX mất bậc 16 và TET mất bậc 8; dựng sai thì CHL trông
    như ngoại lệ với 55 phần trăm cặp kề nhau. Cộng với đêm thứ hai mươi sáu, cách đọc còn lại là chủng đem đo không phải chủng đã giải trình tự.

29. **Đừng thay phép hậu kiểm bằng cờ MIC sát vạch.** Cờ ấy đánh dấu 42,1 phần trăm số ô để bắt 33 ô sai (giá 103,2) trong khi cờ sinh đôi đánh dấu 48 ô
    bắt 9 ô sai (giá 5,3); rút cờ MIC xuống đúng 48 ô thì nó bắt trung bình 0,47 ô sai. Nguyên nhân là NARMS kiểm duyệt thang, nên "sát vạch" ôm 83,6
    phần trăm số ô ở TET.

30. **Ô luật bỏ sót là ô kháng mạnh.** Ở hai thuốc duy nhất mà lưới MIC còn nhiều hơn một giá trị mang nhãn kháng, 0 trên 10 ô bỏ sót nằm ở vạch và 9
    trên 10 nằm ở đỉnh thang. Không được viết rằng luật chỉ hỏng ở ca kháng yếu.

31. **Điều kiện serovar trong định nghĩa sinh đôi đáng giữ, nhưng vừa phải.** Bỏ nó làm tỉ lệ cặp lệch nhãn tăng từ 0,00862 lên 0,00983, tức hơn 14 phần
    trăm tương đối, trong khi số cặp phải xét tăng thêm 538.627.

## Bổ sung sau đêm thứ hai mươi chín (16/12/2026)

32. **Báo cáo bắt buộc phải ghi chính sách trung gian.** Mọi con số của dự án đo dưới chính sách **vứt** ô trung gian của cohort nội bộ. Nếu người đọc
    dùng chính sách **gộp** (cohort ngoài và bài báo dùng cho AUG, CHL, FOX) thì luật sai **1,65** phần trăm thay vì 0,61, vì **86 trên 91** ô trung gian
    bị gọi nhầm, trong đó AUG đóng 68 ô.

33. **Dải trung gian là dải nhạy về kiểu gen.** Luật gọi kháng 0,0549 số ô trung gian, so với 0,9595 ở ô kháng và 0,0010 ở ô không kháng. Cả 68 ô trung
    gian của AUG không mang một gene AUG nào. Không được viết rằng ô trung gian là "kháng nhẹ" theo nghĩa kiểu gen.

34. **Nhiễu một bậc pha loãng có thật, và nằm đúng ở dải bị vứt.** Cặp sinh đôi lệch nhãn có một bên trung gian kề nhau trên thang MIC ở **0,6145** (TET
    0,9901), so với **0,0014** của cặp mà hai bên đều có nhãn. Khi viết mục 28, phải viết cả hai vế, nếu không câu "lệch nhãn không phải nhiễu đo" sẽ bị
    hiểu rộng hơn mức dữ liệu cho phép.

35. **Dải trung gian gánh một nửa sự bất ổn của nhãn.** Cặp có trung gian chiếm 0,78 phần trăm số cặp nhưng 50,9 phần trăm số cặp lệch ba lớp; bỏ dải ấy
    làm tỉ lệ lệch giảm 50,5 phần trăm tương đối. Việc cohort nội bộ vứt dải này là một phép lọc có tác dụng thật, không phải thủ tục hình thức.

36. **Quy trình giao sống qua cả hai chính sách.** Dưới chính sách gộp, bảy năm: 66 ô sai trước, 54 lần đo lại, 36 ô sai còn lại, cắt 45,5 phần trăm với
    giá 1,8 lần đo lại mỗi ô sai. Rẻ hơn tính trên mỗi ô nhưng tốn gấp đôi tổng ngân sách. Soát lại danh mục trên nhãn gộp nội bộ kéo danh mục rộng ra,
    thêm (AUG, blaCARB), (AUG, floR), (AXO, blaHERA).

## Bổ sung sau đêm thứ ba mươi (17/12/2026)

37. **Bản giao phải trích cả hai cặp số.** Cohort nội bộ, một serovar, bảy năm: ô sai từ 15 xuống 9 với 23 lần đo lại trên 1.379 ô. Cohort ngoài, tám
    serovar, 24 năm được chấm: ô sai từ 100 xuống 79 với 265 lần đo lại trên 7.742 ô, tức cắt 21 phần trăm và giá 12,6. Trích một cặp mà giấu cặp kia là
    nói quá.

38. **Nói rõ phép hậu kiểm là phép kiểm cho loại lỗi nào.** Nó lấy lại 58,6 phần trăm ô mà luật **bỏ sót** và chỉ 5,6 phần trăm ô **báo nhầm**. Ô báo
    nhầm không để lại dấu vết sinh đôi, vì bộ gen của nó đúng là mang gene ấy. Khi mang danh mục sang quần thể mới, tỉ lệ báo nhầm lớn lên (71 phần trăm
    ở cohort ngoài so với 22 phần trăm ở nội bộ) nên hiệu quả của phép hậu kiểm giảm theo.

39. **Khi chấm luật ở một cohort, danh mục phải soát ở cohort kia.** Mọi con số ngoài của các đêm trước dùng danh mục soát trên chính cohort ngoài, tức
    chấm một luật trên dữ liệu đã dạy nó. Giá của việc làm cho đúng là 100 ô sai thay vì 77. Nếu báo cáo trích con số ngoài, phải ghi rõ danh mục soát ở
    đâu.

40. **Giữ điều kiện serovar trong định nghĩa sinh đôi.** Ở phép đo trên ô theo thời gian, bỏ nó làm số ô phải đo lại đi từ 265 lên 348 và lấy lại được
    đúng không ô sai nào.

41. **Soát lại danh mục hằng năm chỉ đáng ở kho lớn và nhiều serovar.** Ở cohort nội bộ một serovar thì nó làm xấu đi (17 so với 16 ô sai); ở kho ngoài
    tám serovar thì nó giúp (94 so với 100), và toàn bộ phần hơn đến từ đúng một cặp, (AXO, blaHERA), mà bản sửa danh mục cũng đã loại.

## Bổ sung sau đêm thứ ba mươi mốt (18/12/2026)

42. **Viết rõ rằng quy trình không có gì cho ô báo nhầm.** Nó lấy lại chừng ba trên năm ô bỏ sót và gần như không chạm tới ô báo nhầm, và đêm thứ ba
    mươi mốt cho thấy đó không phải thiếu sót của thiết kế mà là giới hạn của dữ liệu: **84,5** phần trăm ô báo nhầm nằm trên bộ gen mà serovar và tập
    allele của nó chưa từng có trong kho (ô bỏ sót chỉ 41,4 phần trăm). Mọi công cụ ở đây đều cần kho có bằng chứng.

43. **Ô báo nhầm tập trung vào vài họ gene.** Ba cặp đứng đầu chiếm 63,4 phần trăm số ô báo nhầm ngoài: (AXO, blaHERA) 23 ô, (FIS, sul) 12 ô, (TET, tet)
    10 ô. 98,6 phần trăm số ô ấy mang đúng một họ gene của thuốc, nên không phải chuyện nhiều cơ chế chồng nhau. (AXO, blaHERA) cũng là cặp duy nhất mà
    phép soát hằng năm trên kho ngoài tự bỏ đi.

44. **Hai cách sửa đã thử và đều hỏng.** Danh mục riêng theo serovar, học từ quá khứ của chính serovar ấy, đưa 100 ô sai xuống 98. Một cờ "gene yếu"
    (họ gene thường đi cùng nhãn không kháng trong kho cùng serovar) nổ đúng hai lần trên 7.742 ô. Cả hai hỏng vì cùng một lý do ở mục 42.

45. **Cần gạt duy nhất còn lại là thu hẹp danh mục**, và việc ấy đổi ô báo nhầm lấy ô bỏ sót. Nếu báo cáo đề nghị bỏ một họ gene thì phải kèm con số cho
    cả hai chiều ở cả hai cohort.

## Bổ sung sau đêm thứ ba mươi hai (19/12/2026)

46. **Câu cuối của bản giao về danh mục: soát trên chính quần thể sẽ áp dụng, nếu có nhãn của quần thể ấy.** Soát ngay tại chỗ đưa quy trình từ 79 xuống
    **56** ô sai còn lại ở cohort ngoài, tốt hơn 29 phần trăm. Nếu không có nhãn của quần thể đích thì dùng danh mục nền và chấp nhận ô báo nhầm.

47. **Không được đem phép thu hẹp danh mục của cohort này sang cohort kia.** Cohort ngoài muốn bỏ (AXO, blaHERA), đáng 23 ô và không tốn ô bỏ sót nào;
    cohort nội bộ muốn bỏ (AMP, blaHERA), đáng 1 ô. Hai tập không giao nhau, và đem tập nội bộ ra ngoài làm ô sai đi từ 100 lên 117, vì ngoài ấy blaHERA
    thật sự gánh kháng AMP cho 17 bộ gen. Cùng một họ gene làm việc khác nhau ở hai quần thể.

48. **Phép hậu kiểm không đổi khi danh mục đổi.** Cờ sinh đôi không đọc danh mục, nên ngân sách đo lại giữ nguyên 265 ô và số ô sai bắt được giữ nguyên
    21 ở cả ba danh mục đã thử. Mọi thay đổi của tỉ lệ cắt đến từ mẫu số, không từ phép kiểm.

49. **Trong hai mươi cặp của danh mục, chỉ một cặp bỏ đi là có lãi.** Mười chín cặp còn lại hoặc trung tính hoặc gây hại, và bỏ cặp duy nhất của FIS hay
    TET sẽ tắt hẳn thuốc ấy (thêm lần lượt 237 và 836 ô bỏ sót). Danh mục hiện tại không thừa.

## Bổ sung sau đêm thứ ba mươi ba (20/12/2026)

50. **Đừng hứa một con số cỡ mẫu.** Câu "cần bao nhiêu bộ gen có nhãn thì soát tại chỗ mới ăn" không có câu trả lời chung. Nó bằng độ hiếm của họ gene
    trong quần thể của người dùng: phép soát đòi từ 10 bộ gen mang họ ấy **một mình**, nên cỡ cần tỉ lệ nghịch với tần suất. Ở cohort ngoài, với họ gene
    duy nhất đáng bỏ, mẫu ngẫu nhiên cần 1.200 bộ để ăn một nửa số lần và 1.500 để ăn chín phần mười.

51. **Cách lấy mẫu đổi con số ấy gấp sáu lần.** Mẫu tích từ cũ tới mới cỡ 800 ăn mọi lần, vì 23 bộ gen mang blaHERA một mình nằm ở các năm 2006 tới 2012
    (17 bộ trước 2009) và ở Saintpaul với Heidelberg. Mẫu 200 bộ của riêng Saintpaul thỉnh thoảng ăn, trong khi 200 bộ ngẫu nhiên không bao giờ. Mẫu hẹp
    **thắng** mẫu rộng khi thứ cần bắt nằm đúng trong chỗ hẹp ấy.

52. **Ngưỡng mười là một vách đá, không phải một đường dốc.** Trên một phép chia đôi mà kho soát chỉ có 9 bộ gen đơn, phép soát không đổi **một ô nào**
    ở mọi cỡ mẫu; trên bảy phép chia khác có từ 10 bộ, nó bỏ được họ gene ấy và cắt trung vị ô sai từ 53 xuống 42,5. Khi báo cáo một phép soát âm tính,
    phải kèm `n_don` để người đọc biết phép soát có cơ hội nói gì không.

53. **Nói rõ phần nào của danh mục phép soát nhìn thấy.** Ở cohort ngoài, 11 trên 20 cặp là soát được, 9 cặp không soát được ở bất kỳ cỡ mẫu nào. Với
    chín cặp ấy, từ đúng là **không biết**, không phải đúng.

## Bổ sung sau đêm thứ ba mươi tư (22/12/2026)

54. **Kháng bị bỏ sót ở bộ gen không mang gene kháng không phải lỗi tin sinh học.** Đọc thô cho thấy gene của lớp thuốc vắng trong chính DNA đã giải trình
    tự ở 34 trên 38 ô nội bộ và 21 trên 21 ô ngoài; không ô nào là do lắp ráp hay chú giải đánh rơi. Khi viết, phải dùng chữ "vắng trong DNA đã giải trình
    tự", không dùng chữ "chứng minh mất plasmid": vắng gene phù hợp với mất plasmid, nhầm mẫu hay hai chủng khác nhau như nhau.

55. **Ghi rõ quy trình hai canh cấy của NARMS** (giải trình tự ở bang, đo kháng sinh đồ ở CDC) và cột "Is Lost Resistance On Retest" của NARMS Now, và
    ghi rõ rằng bản dữ liệu của dự án không có cột ấy.

56. **Dấu hiệu "ngắn hơn sinh đôi" chỉ được viết như quan sát khám phá.** Gộp thì không lặp lại ở cohort ngoài (âm 350 bp, p 0,26); chỉ nhóm không mang
    allele là ngắn hơn ở cả hai cohort, và phép tách ấy nghĩ ra sau khi thấy dữ liệu.

57. **Có thể kèm mô hình nhiễu cho khẳng định C3**: nhiễu ±1 bậc chỉ sinh ra 2,6 tới 17,6 phần trăm cặp lệch cách nhau từ hai lần nhân đôi, trong khi quan
    sát là 99,93 phần trăm.

## Bổ sung sau đêm thứ ba mươi lăm (23/12/2026)

58. **Phần cơ chế phải gồm cả bằng chứng cũ**: dòng (A3, chốt trước), lô hồi cứu 2015 tới 2016 (A6, chiều đã biết trước), chuỗi số mẫu (A9, hậu
    nghiệm), mẫu đứng cạnh (AR chốt trước; BD ngoài trượt), ô bỏ sót kháng mạnh (EK). Mỗi cái phải ghi kèm trạng thái chốt trước hay hậu nghiệm.

59. **Không được viết chuyện lô như một quy luật chung của giải trình tự hồi cứu.** Ở cohort ngoài, nhóm bất thường và cả báo nhầm đều dồn vào chủng
    cũ, nên không tách được độ trễ với tuổi của chủng.

60. **Kết quả dòng ở cohort ngoài phải nói kèm độ mỏng**: π bằng 0,00 đứng chủ yếu trên hai bộ gen Newport ST118; MLST không phân biệt được dòng ở
    phần lớn serovar.

## Bổ sung sau đêm thứ ba mươi sáu (24/12/2026)

61. **Con số ROC 0,481 là của hồi quy logistic L1 trên các họ gene**, không phải của GCN; GCN chỉ được so ở ngân sách gọi của luật, trên năm thuốc.

62. **Phép thử mẫu đứng cạnh phải dẫn bằng 2 trên 14, p 0,021**, không bằng p 0,0002, vì hai trong bốn trùng khớp đã thấy trước khi chốt.

63. **Báo nhầm không phải lúc nào cũng là gene đủ bản sao**: ở cohort nội bộ, 7 trong 11 ô báo nhầm là plasmid chỉ có ở một phần canh cấy. Khi viết,
    nên đề nghị báo độ phủ của từng gene so với gene một bản sao.

64. **Trước mọi bản tổng hợp, cho một agent độc lập soát số liệu với tệp nguồn**; đêm 36 cho thấy bản nháp của em sai chừng hai mươi chỗ.

## Bổ sung sau đêm thứ ba mươi bảy (25/12/2026)

65. **Chỉ mức vết mới là dấu riêng của báo nhầm**; mức một phần (0,35 tới 0,48) cũng có ở lời gọi đúng. Khi viết về gene dưới mức một bản sao phải nêu
    tỉ lệ nền 10 trên 190.

66. **Phép đếm đọc lạ chỉ loại được chuyện nhiễm một loài khác**, không loại được chuyện lẫn một chủng Salmonella khác.

## Bổ sung sau đêm thứ ba mươi chín (27/12/2026)

67. **Kết quả dòng ở cohort ngoài nay dùng hồ sơ k-mer nhiễm sắc thể (C26)**, không dùng MLST nữa; phải ghi rõ vì sao bỏ plasmid khỏi phép so.

68. **Không có dấu mất plasmid khi lưu trữ (C27)**: được viết là "đi cùng", vì lô hồi cứu trùng với thời kỳ và nơi giải trình tự.

69. **Ca 590.12900 là ví dụ nhầm mẫu ở mức serovar**, phát hiện hậu nghiệm; khoảng 3 phần trăm bản ghi thường cũng lệch serovar, nên phải nói kèm tỉ lệ nền.

## Bổ sung sau đêm thứ bốn mươi (28/12/2026)

70. **Bản ghi lệch serovar là bằng chứng độc lập với kiểu hình (C28)**: khi viết phải nêu quy tắc đã chốt (5 trên 83) trước, quy tắc đa số hậu nghiệm
    (11 trên 83, 27 trên 125 ô sai) sau, và nói rõ quy tắc đã chốt bị che khi hai bản ghi lệch đứng cạnh nhau.

71. **Ca tráo bộ gen 590.12899 và 590.12900 là suy luận**, chưa có xác nhận của phòng thí nghiệm.

72. **Không được viết "báo nhầm là chuyện danh mục" một cách chung chung**: một phần báo nhầm ngoài nằm ở bản ghi lệch serovar.

## Bổ sung sau đêm thứ bốn mươi mốt (29/12/2026)

73. **Chuỗi xoay 13 lượt chạy (C29)**: viết hai dự đoán đã chốt (FW1, FW2 đạt, FW3 trượt) trước, rồi mới tới phần hậu nghiệm (13 trên 13). Không được
    viết "đọc bị lệch": dữ liệu công khai không phân biệt được đọc lệch hay bảng metadata lệch.

74. **Không được viết "không phải *Salmonella*"** cho bộ gen dưới 100.000 k-mer LT2: đó là **ngoài phân loài enterica** (phân loài IIIa, ST869).

75. **MLST (C30)**: nêu FX4 trượt và lý do (ST của serovar ngoài bảng); không viết MLST "xác nhận" liên hệ với ô sai.

76. **Khuyến nghị kiểm được**: so serovar hoặc ST suy từ bộ gen với serovar ghi; phép ấy bắt được 12 trên 13 lượt của lô bị xoay.

## Bổ sung sau đêm thứ bốn mươi hai (30/12/2026)

77. **Phép xoay đứng trên ba đường (C29)**: serovar, đọc thô (GB), kháng sinh đồ (GC). Khi viết GC phải nói lần chấm đầu có lỗi mã và đã giữ bản lỗi.

78. **Không được viết phép xoay là cơ chế chung của bản ghi lệch (C31)**: 22 bản ghi lệch khác không khớp lượt liền kề hơn cơ hội.

## Bổ sung sau đêm thứ bốn mươi bốn (01/01/2027)

79. **Hai kiểu lỗi bản ghi (C32)**: bản ghi lệch serovar có thể chỉ là nhãn đặt nhầm (gene vẫn khớp kháng sinh đồ của chính bản ghi). Không được viết mọi
    bản ghi lệch serovar là "bộ gen không phải chủng đem đo".

80. **GD1 tới GD4 là không phải phép thử** (phủ MLST dưới ngưỡng đã chốt); số liệu quét chỉ được trình bày như mô tả, sáu cặp tráo là hậu nghiệm.

## Bổ sung sau đêm thứ bốn mươi bảy (04/01/2027)

81. **Lệch bộ gen lặp lại (C33)**: có thể viết lệch bộ gen là một kiểu lỗi lặp lại trong dữ liệu công khai, với hai ca giải thích ô sai cụ thể của cohort.
    Phải nói các ứng viên được chọn hậu nghiệm từ phép quét, chỉ phép kiểm bằng kháng sinh đồ là chốt trước, và chưa có xác nhận phòng thí nghiệm.

82. **Lỗi đọc ST dạng số trơn ở đêm 46** phải được khai cùng kết quả: phép tính lại độc lập đã bắt được, kết quả đã chấm lại.

## Bổ sung sau đêm thứ bốn mươi tám (05/01/2027)

83. **Đợt GI đạt theo chữ nhưng không mang thông tin**: phải viết kèm đối chứng hậu nghiệm 18 trên 26; không được nói bảy ô bỏ sót còn lại đã được giải thích.

84. **Giờ trong tiền đăng ký**: giờ ghi trong văn bản từ đêm 41 là ước lượng muộn một tới hai giờ; trích giờ tạo tệp (`ban_thao_q1/THOI_GIAN_TIEN_DANG_KY_VI.md`).

## Bổ sung sau đêm thứ bốn mươi chín (06/01/2027)

85. **Bảy ô bỏ sót trống allele còn lại của cohort ngoài vẫn chưa có lời giải thích**: đổi bộ gen gần (trong năm lượt) không giải thích chúng (GJ2 trượt).
    Chỉ hai trong 13 có lời giải thích ứng viên (590.12900 trong bộ xoay, 590.12643 đổi với láng giềng).

86. **Bản để nộp là `BAN_THAO_GON_EN.md`**; mọi sửa từ nay phải làm ở cả tệp `_GON_` lẫn tệp đầy đủ, rồi ghép lại cả hai.


87. **Cỡ của cơ chế phải đi kèm mọi câu khẳng định nó**: ngoài cohort, bản ghi trái serovar chỉ có ô sai gấp **1,92** lần đối chứng (không phải gấp bảy
    như trong cohort ngoài của bài), và ước lượng thô cho phần đóng góp vào số bản ghi công khai có ô sai là **khoảng 2 phần trăm**. Không được viết
    hay nói như thể cơ chế này giải thích phần lớn tàn dư.

88. **GL1 trượt dù có ý nghĩa thống kê**: ngưỡng gấp đôi đặt trước khi mở dữ liệu, kết quả 1,92 với p 0,0017. Phải báo là trượt, kèm cả hai con số; không
    được đổi ngưỡng sau khi thấy kết quả.

89. **Chiều của GM4 không được đọc**: trường nguồn phân lập của BV-BRC gần như hằng số trong mỗi dự án, nên phép so ấy là so giữa các dự án. Nói "thiếu
    siêu dữ liệu đi kèm trái serovar" theo chiều nào cũng sai.

90. **Khớp với chú giải BV-BRC là khớp, không phải đúng**: 3.666 trên 3.668 ô lớp trên 917 bộ gen, bốn lớp, một nguồn gene mắc phải (NDARO). Không được
    gọi BV-BRC là chân lý, cũng không được mở rộng câu ấy ra ngoài bốn lớp hay ra các bộ gen khác.

91. **Chú giải kháng thuốc của BV-BRC trộn ba nguồn**: CARD và PATRIC là resistome rộng (bơm tống, gene điều hoà) có ở gần như mọi bộ gen; chỉ NDARO so
    được với phép gọi gene mắc phải. So cả ba nguồn sẽ tạo ra bất đồng giả.

92. **Một nguyên nhân mới của ô bỏ sót, đã xác nhận từ bên ngoài**: gene bị cắt ở mép contig (sul1 ở 0,442 tỉ lệ k-mer trong hai bộ gen DT104). Đây là
    lỗi lắp ráp, không phải lỗi siêu dữ liệu, và nằm ở nhóm đối chứng khớp serovar.

93. **Phần lớn bản ghi trái serovar là nhãn sai, không phải lệch bộ gen**: trên 575 ô phân biệt, bộ gen hợp kiểu hình của chính bản ghi 478 lần và hợp
    hàng xóm 97 lần. Không được nói hay viết ngược lại. Phần bị đặt nhầm bộ gen là thiểu số, dày gấp 4,48 lần đối chứng (16,9 so với 4,3 phần trăm).

94. **Tỉ số chênh không phải "nhiều gấp bao nhiêu lần"**: đêm 51 là tỉ số chênh 1,92 nhưng tỉ số tỉ lệ 1,71. Khi nói "gấp bao nhiêu lần" phải dùng tỉ số
    tỉ lệ; khi nói "tỉ số chênh" phải gọi đúng tên. Phép kiểm toán lần chín bắt được lỗi này ở ba chỗ.

95. **p lớn không phải bằng chứng không có hiệu ứng**: GM1 có p 0,43 nên chỉ được viết "không phát hiện được xu thế", không được viết "phẳng"; nhất là khi
    tỉ lệ từng năm chạy từ 0,17 tới 5,91 phần trăm.

96. **Mọi câu "chênh N lần giữa các dự án" phải kèm điều kiện cỡ dự án**: con số ba mươi lần chỉ đúng khi bỏ dự án dưới 200 bản ghi và bỏ dự án có 0 phần
    trăm. Dự án nhỏ có ca 6 trên 7. Cách viết đúng: nêu biên độ trong các dự án từ 200 bản ghi và nói thêm dự án nhỏ còn cao hơn.

97. **Liên hệ ngoài cohort dựa vào một dự án**: bỏ thêm PRJNA183848 thì GL2 biến mất (1,15, p 0,35). Mọi câu về tính chung của liên hệ phải kèm câu này.

98. **Một ổ không làm đổi tỉ lệ sai của cả dự án**: PRJNA183848 có tỉ lệ ô sai 12,9 phần trăm (bình thường) trong khi 14 trên 27 bản ghi trái của nó có ô
    sai. Đừng dùng tỉ lệ mức dự án để tìm ổ.

99. **Đọc lại quy tắc đọc sau khi chấm, trước khi viết**: hai lần kiểm toán liên tiếp bắt được cùng một lỗi, là viết câu mạnh hơn mức quy tắc đọc đã
    đăng ký cho phép (GL1 trượt mà vẫn viết "generalizes beyond our cohorts"; GP1 trượt mà vẫn gọi PRJNA183848 là ổ). Quy tắc đọc là ràng buộc, không
    phải gợi ý.

100. **Phép kiểm hai bước: độ đặc hiệu cao, độ phủ thấp.** Trên hai dự án độc lập, không bản ghi khớp serovar nào trong 200 bản ghi hợp một bản ghi gần
    đó ở mọi ô phân biệt (0 trên 100 ở PRJNA183848, 0 trên 100 ở PRJNA183847). Nhưng bước ấy chỉ giải thích 8 trên 27 bản ghi trái ở dự án đầu và 2 trên
    21 ở dự án sau. Phải nói cả hai mặt.

101. **Trước khi viết "chưa mở" trong một tiền đăng ký, tìm mã của đối tượng trong mọi console cũ.** Đêm 57 viết rằng PRJNA183847 chưa ai mở, trong khi
    console đêm 51 đã in 7 trên 18 bản ghi trái của nó có ô sai. Một lệnh `grep` trên `results/` trước khi viết sẽ bắt được.
