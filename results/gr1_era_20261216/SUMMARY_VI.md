# Đêm thứ hai mươi chín (16/12/2026): dải trung gian mà dự án vứt đi, đợt EM tới EP

Chốt trước: `PREREGISTRATION_EM.md`, `_EN2.md`, `_EO.md`, `_EP.md` trong chính thư mục này, viết xong trước khi chạy dòng mã đầu tiên.
**16 dự đoán, 14 phép thử thật, 3 sai.** Độ tin trung bình 63,0 phần trăm, dự báo 5,2 lần trượt.

## Câu hỏi của đêm nay

Đêm thứ hai mươi tám phát hiện bốn thuốc mất hẳn một bậc khỏi lưới MIC vì dự án **bỏ ô trung gian**: AUG, CHL, FOX mất bậc 16 và TET mất bậc 8. Có 91 ô
như thế ở cohort nội bộ. Chưa đêm nào nhìn chúng, mà ghi chú bẫy dữ liệu của dự án thì từ lâu đã ghi rằng hai cohort dùng hai chính sách **ngược nhau**:
cohort ngoài gộp trung gian vào kháng, cohort nội bộ vứt đi. Danh mục được soát ở bên gộp rồi đem áp sang bên vứt.

## Đợt EM: luật tra gene không gọi được dải trung gian

| nhóm ô (bốn thuốc có ô trung gian) | số ô | luật gọi kháng | mang gene liên quan |
|---|---|---|---|
| ô trung gian | 91 | 0,0549 | 0,0549 |
| ô nhãn kháng | 444 | 0,9595 | 0,9595 |
| ô nhãn không kháng | 4.133 | 0,0010 | 0,0010 |

Cả bốn dự đoán đạt. Ô trung gian nằm **hẳn giữa** hai nhóm kia nhưng lệch rất xa về phía nhạy: luật chỉ gọi kháng **5 trên 91** ô, và cả 5 ô ấy đều là
FOX. Riêng AUG, **68 trên 68** ô trung gian **không mang một gene AUG nào**. Nói cách khác, dải trung gian về mặt kiểu gen là dải nhạy.

## Đợt EN2: chỗ vênh chính sách khiến luật sai gấp gần ba lần

| chính sách | số ô | số ô sai | tỉ lệ sai |
|---|---|---|---|
| vứt ô trung gian (nội bộ) | 8.078 | 49 | 0,0061 |
| gộp vào kháng (ngoài, và bài báo) | 8.169 | 135 | 0,0165 |

Cả bốn dự đoán đạt. Riêng trong 91 ô trung gian, luật sai **86 ô**, tức **94,5 phần trăm**, cao gấp **155,8 lần** tỉ lệ sai của các ô đã có nhãn. AUG một
mình đóng 68 ô. Không ô báo nhầm nào thêm, vì chính sách gộp chỉ đổi nhãn theo một chiều.

Đây là con số phải có trong báo cáo: **luật tra gene không dùng được ở nơi gộp trung gian vào kháng**, hoặc nếu dùng thì phải nói trước rằng mọi ô trung
gian sẽ bị gọi nhầm.

## Đợt EO: dải trung gian gánh một nửa sự bất ổn của nhãn

- **EO1 và EO3 em chấm là không phải phép thử.** Cả hai nói rằng cặp có một bên trung gian thì lệch nhiều hơn. Nhưng trung gian là một **lớp riêng**, và
  ô trung gian thì hiếm, nên gần như mọi cặp có một bên trung gian đều lệch theo đúng định nghĩa ba lớp (12.194 trên 13.148, tức 92,7 phần trăm). Hai
  mệnh đề ấy bị chính cấu trúc lớp quy định, không phải phép đo. Đáng lẽ em phải hỏi "mệnh đề này có thể sai được không" trước khi chốt.
- **EO2 đạt** (tin 65): riêng AUG, **56,9 phần trăm** cặp lệch ba lớp có ít nhất một bên trung gian.
- **EO4 trượt** (tin 50): em đoán bỏ ô trung gian chỉ làm tỉ lệ lệch giảm dưới 10 phần trăm tương đối. Thực tế giảm **50,5 phần trăm**. Cặp có trung gian
  chỉ chiếm **0,78 phần trăm** số cặp mà chiếm **50,9 phần trăm** số cặp lệch.

### Phần làm sau: đây chính là chỗ nhiễu ở sát vạch mà đêm thứ hai mươi tám đi tìm

Đêm thứ hai mươi tám kết luận rằng sinh đôi lệch nhãn **không bao giờ** kề nhau trên thang MIC (0,14 phần trăm), nên lệch nhãn không phải nhiễu đo ở sát
vạch. Phần làm sau của đêm nay (`part_eo_khoang_cach.py`) tính cùng con số ấy cho cặp lệch **có** trung gian:

| cặp lệch | số cặp | tỉ lệ kề nhau trên thang đầy |
|---|---|---|
| cả hai bên đều có nhãn S hoặc R | 29.906 | 0,0014 |
| ít nhất một bên trung gian | 12.194 | 0,6145 |

Riêng TET là **0,9901** và CHL là **0,5526**. Vậy nhiễu đo ở sát vạch **có tồn tại**, và nó nằm đúng ở dải trung gian, tức đúng dải mà dự án vứt đi trước
khi bất kỳ ai nhìn vào. Hai kết luận khớp nhau chứ không chọi nhau: trong phần dữ liệu đã lọc, lệch nhãn là chuyện chủng khác; trong phần bị lọc bỏ, lệch
nhãn đúng là nhiễu một bậc.

## Đợt EP: quy trình giao sống qua chính sách gộp, và còn rẻ hơn

| chính sách, bảy năm, bản hạn chế | số ô | ô sai trước | lần đo lại | ô sai còn lại | cắt | giá |
|---|---|---|---|---|---|---|
| vứt | 1.379 | 15 | 23 | 9 | 0,4000 | 3,8 |
| gộp | 1.435 | 66 | 54 | 36 | 0,4545 | 1,8 |

- **EP1 đạt** (tin 70): dưới chính sách gộp, phép hậu kiểm vẫn cắt **45,5 phần trăm** số ô sai.
- **EP2 trượt** (tin 60): em đoán giá sẽ **tăng**; nó **giảm** từ 3,8 xuống 1,8, vì chính sách gộp sinh ra nhiều ô sai hơn và phép kiểm bắt được một phần
  đáng kể trong số đó.
- **EP3 trượt** (tin 55): em đoán số ô bị đánh dấu tăng dưới 20 phần trăm; nó tăng **135 phần trăm**, từ 23 lên 54.
- **EP4 đạt** (tin 50): soát lại danh mục trên chính nhãn gộp của cohort nội bộ thêm **ba** cặp mà phép soát ngoài không có: (AUG, blaCARB), (AUG, floR),
  (AXO, blaHERA). Hai trong ba cặp ấy chính là những cặp mà bản sửa danh mục đã **loại** hồi tháng trước, nên đây là bằng chứng rằng phép soát trên nhãn
  gộp kéo danh mục về phía rộng hơn.

## Em đoán sai ở đâu

- **EO1 và EO3:** em chốt hai mệnh đề mà chính định nghĩa lớp đã quy định sẵn câu trả lời. Đây là họ lỗi của EK2 đêm trước, lặp lại ngay đêm sau: trước
  khi chốt, phải hỏi **mệnh đề này có thể sai được không**, chứ không chỉ hỏi có đủ đơn vị không.
- **EP2 và EP3:** em nghĩ phép hậu kiểm sẽ xấu đi dưới chính sách gộp. Nó rẻ hơn mà rộng hơn, vì ô sai mới sinh ra tập trung đúng vào chỗ nó nhìn.
- **EO4:** em đánh giá thấp phần đóng góp của dải trung gian: nửa sự bất ổn của nhãn nằm trong 0,78 phần trăm số cặp.

## Kết luận của đêm

Dải trung gian là dải nhạy về kiểu gen (luật gọi kháng 5 trên 91), là nơi phép đo thật sự không đứng yên (0,78 phần trăm số cặp nhưng 50,9 phần trăm số
cặp lệch, và 61,5 phần trăm trong số đó kề nhau đúng một bậc), và là chỗ hai cohort của dự án vênh nhau. Vứt nó đi như cohort nội bộ đang làm thì luật
sai 0,61 phần trăm; gộp nó vào kháng như cohort ngoài và bài báo thì luật sai 1,65 phần trăm.

Điều ấy không đổi khuyến nghị của đêm thứ hai mươi bảy, nhưng nó thêm một dòng bắt buộc vào bản giao: **ghi rõ chính sách trung gian**, vì mọi con số của
dự án đều đo dưới chính sách vứt.

## Phép tính lại độc lập

`code/gr1_catalog/verify.py` nay chạy **850 phép kiểm** và in `TAT CA KHOP`. Khối của đêm này tính tỉ lệ gọi kháng thẳng từ các cột của danh mục thay
vì qua `K.rule_pred`, đếm cặp sinh đôi của TET bằng cách liệt kê từng cặp, và kiểm rằng số ô bỏ sót thêm dưới chính sách gộp đúng bằng số ô trung gian mà
luật không gọi kháng. Console: `results/gr1_era_20261216/verify_console.txt`.
