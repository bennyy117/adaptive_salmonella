# Thư mục bản thảo thứ hai: đọc theo thứ tự này

> **Cập nhật 27/12/2026 (thống nhất hoàn chỉnh toàn bản thảo).** Toàn bộ văn bản nộp (`TOM_TAT_BAI_EN.md`, `KET_QUA_GON_EN.md` — **13 mục**, `BAN_LUAN_EN.md`, `PHUONG_PHAP_EN.md`, `HINH_BANG_EN.md`, `THU_GUI_TOA_SOAN_EN.md`), bảng 1 (`bang_1.csv`) và bản ghép (`BAN_NOP_GHEP_EN.md`) đã được đồng bộ hoàn toàn sang **nhãn kháng khoảng CLSI** (gộp đầy đủ các đợt `HAG`–`HAR`, pilot `WL`, `HAS` 135 ô & Mondrian 6 thuốc, và `HAT` mở rộng đặc trưng mức allele & danh mục trong mô hình). Sổ cái tích luỹ hiện có **993 phép thử thật (682 đạt, 311 sai)**; toàn bộ bản thảo qua bộ kiểm toán nhất quán tự động `code/gr2_mic/soat_ban_thao_2.py` (`0` lỗi). Cấu hình khuyến nghị vẫn là **ghép quy tắc danh mục allele với đường ống tuyến tính 30 họ** (`13/868` bỏ sót trong cohort, `41/2.172` trên 10 serovar mới); phương án `C + quy tắc` (7 cột danh mục trong mô hình + chốt chặn tầng quyết định) được báo cáo như điểm vận hành sắc hơn (`42/2.172` ở `0,711` gọi chắc).
>
> *(Ghi chú cũ tối 14/12/2026 về đợt HAJ/HAK giữ nguyên bên dưới để theo dõi lịch sử.)*
>
> **Cập nhật tối 14/12/2026, đọc trước.** Cấu hình khuyến nghị của bài **đã đổi**: nay là **ghép quy tắc
> gene với đường ống**, chỉ gọi nhạy khi cả hai cùng nói nhạy. Bỏ sót 8 trên 631 ca kháng (1,3%) thay vì
> 14 (2,2%), mất 17 lời gọi chắc trên 9.999, trội đường ống một mình ở cả sáu thuốc và cả tám dòng giữ
> lại, và vẫn giữ bảo đảm conformal vì nó chỉ rút bớt lời gọi. Kèm theo là một **sửa sai**: chiều nay
> nhánh đối chứng và mục cơ chế dùng một bản đồ thuốc mà dự án đã đính chính từ 08/12; với danh mục
> allele đúng, quy tắc gene mạnh hơn hẳn và **đường ống một mình không đáng giá** so với nó (178 xét
> nghiệm mỗi ca kháng bắt thêm). Chi tiết ở `results/mic_sua_danh_muc_20270221/SUMMARY_VI.md`, slide
> `128_ghep_quy_tac_vi.pptx`.

Viết 11:28 ngày 14/12/2026. Tệp tiếng Anh là bản nháp để nộp; tệp tiếng Việt là để anh đọc nhanh.
Mọi con số trong bản nháp tiếng Anh đều truy được về một tệp trong `results/` và đã được
`code/gr2_catalog/verify.py` tính lại độc lập.

**Đây là bài THỨ HAI, khác hẳn bài ở `results/ban_thao_q1/`.** Bài một là bài phân tích phần dư và đã
đóng sau 13 lần soát. Bài này là bài phương pháp, hỏi: khi một mô hình dự đoán MIC trả về một tập mức
pha loãng, tập ấy có đáng tin không, và tin được ở đâu.

1. `KHUNG_VI.md` — **đọc trước tiên**. Bài nói gì, luận điểm trung tâm, bảng 21 khẳng định kèm tệp
   nguồn và trạng thái, tài liệu liên quan, mốc so sánh của ngành, và việc còn thiếu.
2. `TOM_TAT_BAI_EN.md` — tên bài, tóm tắt nộp bài (đúng 250 chữ), đoạn tầm quan trọng, câu về dữ liệu.
3. `KET_QUA_GON_EN.md` — **bản Kết quả để nộp**, 8 mục, 2.400 chữ. Mọi con số bê nguyên từ bản dài,
   đã kiểm bằng phép so tập số: không con nào trong bản gọn mà vắng ở bản dài.
4. `KET_QUA_EN.md` — bản Kết quả dài, 22 mục, theo đúng thứ tự từng đợt. Giữ làm **vết soát**: nó
   cho biết con số nào đến từ đợt nào, điều mà bản gọn cố tình giấu đi cho dễ đọc.
5. `PHUONG_PHAP_EN.md` — phần Phương pháp, gồm cả mô tả bốn biến thể mô hình đã thử và đạo hàm của
   phần tăng cường. Không phụ thuộc kết quả nào.
6. `BAN_LUAN_EN.md` — Mở đầu, Bàn luận, Giới hạn.
7. `bang_1.csv` — Bảng 1, tóm tắt theo từng thuốc.
8. `hinh_1.png` — bậc thang: tỉ lệ ca kháng bị gọi là chắc nhạy, theo độ phổ biến kháng thuốc.
9. `hinh_2.png` — đánh đổi: bỏ sót so với tỉ lệ dám quyết, bốn cách chữa.
10. `hinh_3.png` — hai ô: độ phủ gần như phẳng theo số dòng huấn luyện, còn tỉ lệ tập phủ trọn lưới
    giảm đơn điệu từ 0,375 xuống 0,073.
11. `hinh_4.png` — giai thừa hai nhân hai. Mũi tên **dọc** là đổi hàm mục tiêu (bỏ sót tụt mạnh, độ
    phủ đứng yên); mũi tên **ngang** là đổi hiệu chuẩn (độ phủ sang phải, bỏ sót tụt ít hơn).
12. `HINH_BANG_EN.md` — chú thích Bảng 1, Bảng 2 và sáu hình, tiếng Anh, sẵn để dán vào bản nộp.
13. `THU_GUI_TOA_SOAN_EN.md` — thư gửi toà soạn. Các chỗ trong ngoặc vuông (tên, đơn vị, tạp chí,
    người phản biện đề xuất, kho mã) cần anh quyết.
14. `hinh_5.png` cộng `hinh_5_data.csv` — **hình cho luận điểm trung tâm**, trước nay bài không có.
    Hai bảng: bảng A là bốn phép chữa, bảng B là **cùng một phép chữa quét theo độ mạnh**. Bảng B xếp
    hạng **hoàn hảo** (rho 1,000) trong khi bảng A có một cặp đảo (0,800), nên quan hệ ấy là tính chất
    của cơ chế chứ không phải trùng hợp. Bảng B còn cho thấy **cấu hình bài đang khuyến nghị hơi quá
    tay**: nửa trọng số cân bằng cho cùng tỉ lệ bỏ sót mà nới tập ít hơn gần mười lần.
15. `bang_2.csv` cộng `vi_du_dung_thu.csv` — **ví dụ dùng thử**, thứ bài trước nay không có. Chạy
    đúng đường ống khuyến nghị trên hai dòng giữ lại và in ra từng bộ gene một. Một ô **không sai ca
    nào** (chloramphenicol với Newport, 80 ca), một ô **bỏ sót đúng một ca** (nalidixic với Infantis,
    128 ca). Ca bị bỏ sót ấy không mang `gyrA` trong khi cả chín ca bị gắn cờ đều mang, và nó còn
    hoang dại ở cả bốn vị trí QRDR, nên cơ chế kháng của nó nằm ngoài không gian đặc trưng.
16. `hinh_6.png` cộng `hinh_6_data.csv` — **phép chữa với tới được ai**. Trọng số lớp cắt 75 phần
    trăm số ca bỏ sót ở nhóm mang cơ chế và 10 phần trăm ở nhóm thiếu cơ chế. Đây là câu trả lời sắc
    nhất bài có cho "vậy phải làm gì tiếp". Mô tả, không phải phép thử.
17. `SOAT_DOI_NGHICH_VI.md` — biên bản tự soát đối nghịch bản thảo, mười ba chỗ sai đã sửa.
18. `PHAN_BIEN_DU_KIEN_VI.md` — mười hai câu phản biện dự kiến và bài đang trả lời tới đâu, kèm **ba
    chỗ yếu thật** xếp theo mức nghiêm trọng. Đọc cái này trước khi nộp.

Mỗi hình kèm một tệp số liệu `hinh_N_data.csv`. Vẽ bằng `code/gr2_mic/hinh_bai2.py`, chạy bằng Python
của Anaconda vì chỉ nó có matplotlib. Bảng 1 dựng bằng `code/gr2_mic/bang_1_bai2.py`.

Tệp có đuôi `_LOI_RO_TRONG_SO` là bản cũ giữ lại để đối chiếu, sinh ra trước khi em vá một chỗ rò
trong cách tính trọng số lớp. Không dùng chúng.

## Độ dài bản nộp

Đo 13:16 ngày 14/12/2026, sau khi thêm đợt HAB, không tính tiêu đề mục:

| phần | số chữ (17:05 ngày 14/12) |
|---|---|
| Tóm tắt, tầm quan trọng, dữ liệu | 531 |
| Mở đầu, Bàn luận, Giới hạn | 4.057 |
| Kết quả, bản gọn | 5.035 |
| Phương pháp | 2.332 |
| Chú thích hình và bảng | 1.305 |
| **tổng** | **13.260** |

**Con số đáng nhìn là 9.288, không phải 13.260.** Phần lớn tạp chí không tính Phương pháp và chú thích
hình vào giới hạn. Mức ấy **vượt trần** của những tạp chí đặt 6.000 hay 8.000, và còn vừa với
*Microbial Genomics* hay *mSystems*, vốn không đặt trần cứng.

Sáng nay bài là 7.306 chữ tổng. Một ngày chạy các đợt HAC tới HAF, phép quét trọng số, **ba lượt tự
soát ra hai mươi ba chỗ sai**, mục ví dụ dùng thử và **nhánh đối chứng theo thực hành chuẩn** đưa nó
lên 13.260. Bản Kết quả dài (5.233 chữ) không tính vào, nó là vết soát.

## Bảng 1

`bang_1.csv`, dựng bằng `code/gr2_mic/bang_1_bai2.py`. Mỗi thuốc một dòng: số bộ gen, số mức lưới,
tỉ lệ kiểm duyệt, độ phổ biến kháng thuốc, độ đồng thuận thiết yếu, độ phủ của chia đôi chuẩn và của
cách tốt nhất, số mức, rồi tỉ lệ bỏ sót trước và sau khi đổi hàm mục tiêu.

Bảng này một mình đã nói được vì sao mười thuốc không gộp chung được: tỉ lệ kiểm duyệt chạy từ
**0,3% tới 80,1%**, độ phổ biến kháng thuốc từ **0,1% tới 15,3%**, và cột bỏ sót chạy từ 1,000 xuống
0,111 ở nalidixic acid trong khi gentamicin đứng yên ở 0,016 vì nó vốn đã không có chỗ cải thiện.

## Bản cài đặt tham chiếu

`code/gr2_mic/bo_du_doan_mic.py` gom ba mảnh của phương pháp được khuyến nghị thành **một giao diện**
cho người khác dùng lại:

```
bo = BoDuDoanMIC(alpha=0.10).fit(X, t, sign, dong, khang)
tap  = bo.tap_du_doan(X_te)          # tập mức pha loãng, hai phía
can  = bo.can_tren(X_te)             # cận trên một phía
nhay = bo.goi_chac_nhay(X_te, smax)  # có dám gọi là nhạy không
```

Ba mảnh bật tắt riêng được (`can_bang`, `cheo_dong`, `trong_so`), nên bảng giai thừa của đợt HY dựng
lại được bằng chính giao diện này. Nếu không đưa nhãn kháng thì `can_bang` tự tắt và báo lại qua
`.da_can_bang`; nếu không có dòng nào đủ điều kiện thì nó lui về chia đôi chuẩn và báo qua
`.da_cheo_dong`.

Đã chạy thử trên dữ liệu thật: chloramphenicol giữ Kentucky cho độ phủ **0,9351** trên quan sát đo
chính xác, 2,273 mức, 91,0% dám gọi nhạy.

Và đã dựng lại bảng giai thừa bằng chính giao diện này, trên chloramphenicol:

| nhánh | bỏ sót | dám quyết |
|---|---|---|
| không mảnh nào | 0,4571 | 0,9305 |
| chỉ hàm mục tiêu | 0,1429 | 0,7930 |
| chỉ hiệu chuẩn | 0,0000 | 0,7559 |
| cả hai | 0,0000 | 0,7559 |

Con số không trùng đợt HY vì đây là một thuốc và cách chia fold khác chút, nhưng **mẫu hình trùng**,
kể cả chuyện hiệu chuẩn mua bằng dè dặt: nó đưa bỏ sót về 0 nhưng tốn nhiều dám quyết hơn hàm mục
tiêu (0,7559 so với 0,7930).

## Điều cần nhớ khi đọc

Luận điểm trung tâm, bản đã sửa sau đợt HAB: **phép chữa nào làm tập rộng ra thì nó mua bằng dè dặt;
phép nào không nới tập thì nó mua bằng phân biệt.** Lớp hiệu chuẩn luôn rơi về phía dè dặt vì nới tập
là cách duy nhất nó có, nên tên bài vẫn đúng; nhưng tiêu chí thì rộng hơn chỗ nằm của phép chữa, vì
hai phép cùng sửa ở **mô hình** mà một mua dè dặt còn một mua phân biệt.

Tỉ lệ bề rộng **đoán được giá**, bốn phép chữa 1,011 / 1,067 / 1,247 / 1,922 so với 0,053 / 0,027 /
0,237 / 0,677. Theo **độ lớn** thì chặt (r 0,993) nhưng theo **xếp hạng** thì có một cặp đảo (rho
0,800), và cặp đảo ấy là hai phép chữa gần như hoà nhau về bề rộng. Quan hệ ấy còn đúng **bên trong**
một phép chữa, nơi xếp hạng **hoàn hảo** (rho 1,000 trên 107 ô, đã chốt trước). Mọi thứ còn lại là
bằng chứng cho câu ấy, kể cả, và nhất là, các kết quả âm.

Năm trong hai mươi mốt khẳng định là kết quả **âm có đối chứng**, và đó là phần làm bài đáng tin: hiệu
chuẩn trên một dòng (M2), conformal thích ứng (M4), thước đo tính cả kiểm duyệt (M6), không đoán
trước được chỗ vỡ (M11), và Mondrian theo nhãn thật không chuyển được (M14).

## Đã soát số, lần hai 12:57 ngày 14/12/2026

Soát lần hai, sau khi gộp phần Kết quả, bằng **phép so tập số** giữa bản dài và bản gọn (trích mọi
chuỗi dạng `\d+\.\d{2,4}` rồi lấy hiệu hai chiều). Kết quả:

- **Không con số nào** có trong bản gọn mà vắng ở bản dài, tức việc gộp không bịa ra gì.
- **23 con số bị bỏ** khi gộp, và hai trong số đó là mất thật, đã bổ sung lại: việc bỏ tỉ lệ odds
  **làm mô hình yếu đi** (0,7935, tức câu trả lời cho phản biện), và cả phát hiện về thứ quyết định
  độ rộng (rho 0,770 trong dòng so với 0,491 giữa các dòng).
- Cũng soát Tóm tắt với Kết quả: mọi con số trong Tóm tắt đều có trong Kết quả. Và soát Bàn luận với
  Kết quả: ba chỗ lệch cách làm tròn đã thống nhất, một con số (0,68 điểm phần trăm của chuyện bậc
  thống kê thứ tự) **chỉ có trong Giới hạn mà chưa hề có trong Kết quả**, đã bổ sung chỗ đo nó.

## Đã soát số lần một, 11:33 ngày 14/12/2026

Soát mọi con số của bản nháp tiếng Anh về tệp nguồn. Kết quả: **một lỗi thật**.

Cặp "Kentucky ở nalidixic acid từ **0,465** lên **0,918**" **trộn hai đợt**: 0,465 là của đợt HI
(fold 3 của `hi_theo_fold.csv`), 0,918 là của đợt HK. Nền của chính đợt HK cho ô ấy là **0,4816**.
Đã sửa bản thảo về 0,482, đã gắn đính chính vào đầu tóm tắt HK và vào `BAT_DAU_O_DAY_VI.md`.

Đã kiểm và **khớp**: mọi con số của HI (10 trên 10 trong vòng 0,03; 9 trên 10 tụt; trung bình am
0,0331; nalidixic am 0,1393; 8 trên 10 hẹp hơn), HJ (4 so với 8 trên 10; tản 1,73 lần; ciprofloxacin
5,39), HL ([1, 1366, 1]; 2 trên 9; 0,425 lên 0,759; rộng 1,8 lần; 0 trên 10), HM (2.026 và 416, tức
72,6% trên bảy thuốc của bài; chloramphenicol 2 trên 66; sulfisoxazole 0 trên 0), HN (96,8%; 7 trên 7; nalidixic 0,278), HO
(0,9029; vô dụng 0,1009; chắc nhạy 0,8493), HP (chloramphenicol AUC 1,000 và `floR` 0,9681;
nalidixic `gyrA` 0,8582 và độ nhạy 0,6522; gentamicin 0,750 so với 0,9843), HQ (0,323 xuống 0,0852;
dám quyết 0,8868 xuống 0,8576), HS, HT, HU.

Bài một cần 13 lần soát mới xong. Đây mới là lần thứ nhất.

## Việc chỉ anh làm được

- Quyết định nộp đi đâu. Thứ tự em đề xuất: *Microbial Genomics*, *Journal of Antimicrobial
  Chemotherapy*, *mSystems*, *Briefings in Bioinformatics*.
- Lấy bản gốc của Nguyễn và cộng sự 2019 (JCM) để xác nhận con số 2,7% tỉ lệ sai nghiêm trọng. ASM
  chặn truy cập tự động, nên cần thư viện của trường. **Chưa được trích con số ấy trước khi đọc bản
  gốc**, đã đánh dấu trong `KHUNG_VI.md`.
- Tên tác giả, đơn vị, kho mã nguồn.

## Slide

`slides/MUC_LUC_DECK_MIC_VI.md` liệt kê mười deck của vòng cung này, kèm gợi ý ba deck đáng xem nếu
chỉ xem ba. Mọi con số trong deck đọc thẳng từ tệp kết quả, nên dựng lại là tự cập nhật.

## Bản nộp ghép sẵn

`BAN_NOP_GHEP_EN.md` là **một tệp duy nhất** theo đúng thứ tự tạp chí: tiêu đề, Abstract, Importance,
Introduction, Results, Discussion, Limitations, Materials and Methods, Data availability, chú thích
hình và bảng. Dựng bằng `code/gr2_mic/ghep_ban_nop.py`.

Mỗi hình có **hai bản**: `.png` ở 300 dpi để xem nhanh, và `.pdf` **vector** để nộp. Tạp chí thường
đòi vector cho hình đường nét, nên bản PDF mới là bản gửi đi.

**Đừng sửa trực tiếp trong tệp ghép.** Sửa ở tệp gốc rồi chạy lại lệnh ấy, nếu không lần ghép sau sẽ
đè mất. Lệnh ghép cũng tự kiểm **mọi hình và bảng đều được nhắc trong thân bài**, và `verify.py` kiểm
lại điều đó cùng với sự có mặt của đủ mười bốn tệp hình, bảng và bảng số liệu kèm theo.

## Về độ dài, và chỗ cắt được nếu tạp chí giới hạn

Tính lại 13:53 ngày 14/12/2026, sau đợt HAC và loạt sửa hôm nay, phần nộp là **9.307 từ**:

| phần | từ |
|---|---|
| tóm tắt cộng tầm quan trọng | 457 |
| Kết quả | 3.608 |
| Phương pháp | 1.598 |
| Mở đầu cộng Bàn luận cộng Giới hạn | 2.905 |
| chú thích hình bảng | 739 |

**Đây là quá dài.** Hầu hết tạp chí Q1 cho 6.000 tới 8.000. Bài đã lớn thêm 1.200 từ trong một buổi vì
đợt HAC và vì bốn chỗ hôm nay được thay bằng số đo chính xác hơn. Cả hai đều đáng, nhưng giờ phải cắt.

Thứ tự cắt, nhẹ nhất trước. Mỗi mục nói rõ cắt xong mất gì.

**Xuống còn khoảng 8.000:**

1. **Mục 4 của Kết quả, hiệu chuẩn theo nhóm Mondrian** (khoảng 300 từ) xuống phụ lục. Mất một kết quả
   âm có đối chứng, nhưng là cái **yếu nhất** trong năm cái.
2. **Đoạn công thức ngưỡng conformal** ở Kết quả và đoạn tương ứng ở Giới hạn (khoảng 250 từ) xuống phụ
   lục trọn vẹn. Đó là phép kiểm độ bền, không phải phát hiện.
3. **Mục đoàn hệ nội bộ** (khoảng 200 từ) còn **một câu** trong Giới hạn.
4. **Chú thích hình rút gọn** (khoảng 250 từ). Hiện mỗi chú thích đang kể cả cách đọc; chuyển phần ấy
   vào thân bài hoặc bỏ.
5. **Đoạn QRDR và k mer trong Bàn luận** gộp lại còn một đoạn (khoảng 150 từ).

**Xuống còn khoảng 6.500, nếu buộc phải:**

6. **Mục 6 của Kết quả, thang giá bốn phép chữa, rút còn bảng cộng hai câu** (khoảng 400 từ). Giữ hình
   5, bỏ phần diễn giải dài. **Đây là chỗ đau nhất**, vì đó là đóng góp chính.
7. **Phần truy ciprofloxacin rút còn ba câu** (khoảng 200 từ), đẩy chi tiết xuống phụ lục.
8. **Mở đầu rút một phần ba** (khoảng 250 từ).

**Đừng cắt mục 8, ví dụ dùng thử.** Đó là chỗ duy nhất bài cho người đọc lâm sàng thấy sản phẩm
thật trông ra sao, và chỗ duy nhất chỉ ra bản chất của một ca bỏ sót. Cũng **đừng cắt** bất cứ phần
nào của Phương pháp, và đừng cắt đoạn nói HAC4 trượt. Giá trị bán của bài là
tính kiểm chứng được cộng với sự thẳng thắn về chỗ mình đoán sai; Phương pháp là chỗ duy nhất nói kiểm
chứng ra sao, còn HAC4 là chỗ chứng minh việc chấm điểm là thật.

**Gợi ý thực dụng:** nhiều tạp chí cho phần phụ lục không giới hạn. Cắt một tới năm rồi đẩy nguyên văn
xuống phụ lục là mất ít nhất, vì người phản biện vẫn đọc được.
