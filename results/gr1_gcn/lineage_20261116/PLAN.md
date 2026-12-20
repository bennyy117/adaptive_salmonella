# Phụ lục A. Kế hoạch giai đoạn 2: đánh giá theo dòng phát sinh loài

Viết **trước khi chạy bất kỳ mô hình nào**, ngày 16/11/2026, theo yêu cầu ở
`results/gr1_gcn/geneset_20261115/PLAN.md` mục 6 ("Phụ lục A sẽ được viết trước
khi chạy giai đoạn 2").

Điều kiện kích hoạt của giai đoạn 2 là "chỉ chạy nếu giai đoạn 1 không thua".
Giai đoạn 1 cho parity với hồi quy logistic 18.125 cột (ΔAP +0,0045, McNemar
p ≥ 0,5 ở cả 5 thuốc), tức không thua. Điều kiện thỏa mãn.

---

## 0. Câu hỏi nghiên cứu

Toàn bộ kết quả đã công bố của dự án, và của bài báo gốc, đo trên một phép chia
**ngẫu nhiên** của một cohort gần như một dòng. Câu hỏi: **bao nhiêu phần của
kết quả đó còn lại khi tập kiểm thử thuộc một dòng phát sinh loài mà mô hình
chưa từng thấy?**

Đây không phải câu hỏi về việc mô hình nào thắng. Đây là câu hỏi về việc con số
đã công bố có nghĩa gì.

---

## 1. Sai lệch so với kế hoạch gốc, và lý do

Kế hoạch gốc chỉ định cụm `cluster_K20`. **Mức phân cụm đó không dùng được**, và
đây là số đo chứng minh:

| Mức | Số cụm | Cụm lớn nhất | Tỉ lệ cohort |
|---|---|---|---|
| cluster_K10 | 10 | 1.156 | 99,1% |
| **cluster_K20** | 20 | **1.131** | **96,9%** |
| cluster_K30 | 30 | 1.115 | 95,5% |
| cluster_K50 | 50 | 1.070 | 91,7% |
| cluster_K100 | 100 | 797 | 68,3% |
| **cluster_K150** | 150 | **411** | **35,2%** |
| cluster_K200 | 200 | 387 | 33,2% |
| cluster_K300 | 300 | 346 | 29,6% |

Ở K20, cụm số 9 chứa 1.131 trên 1.167 bộ gen và gần như toàn bộ ca kháng
(AMP 193/199, AUG 136/139, AXO 69/71, CHL 124/126, FOX 69/71). Bỏ cụm đó ra thì
còn 36 bộ gen để huấn luyện; bỏ bất kỳ cụm nào khác ra thì tập kiểm thử có 1 đến
11 bộ gen và gần như không ca dương nào. Cả hai đều vô nghĩa.

**Quyết định:** dùng `cluster_K150` làm mức chính, và `cluster_K300` làm kiểm
tra độ bền. Lý do chọn K150: đây là mức thô nhất mà cụm lớn nhất vẫn dưới 40%
cohort, tức vẫn là một phép giữ lại thật sự. K300 mịn hơn nên yêu cầu nhẹ hơn
(237 cụm chỉ có một thành viên, giữ chúng ra gần như một phép chia ngẫu nhiên),
nên K300 chỉ là tham chiếu, không phải kết quả chính.

Sai lệch này được ghi ở đây **trước khi chạy** và sẽ được nhắc lại trong phần
kết quả. Không được trình bày K150 như thể đó là mức đã định từ đầu.

---

## 2. Cấu trúc kháng thuốc theo dòng, đo trước khi chạy

Số liệu mô tả, không phải kết quả mô hình. Các cụm K150 có từ 20 thành viên:

| Cụm K150 | n | AMP | AUG | AXO | CHL | FOX | Tỉ lệ kháng AMP |
|---|---|---|---|---|---|---|---|
| 90 | 411 | 20 | 7 | 6 | 4 | 6 | 0,049 |
| 98 | 272 | 11 | 7 | 7 | 9 | 6 | 0,040 |
| 105 | 76 | 64 | 42 | 44 | 33 | 43 | **0,842** |
| 75 | 65 | 60 | 55 | 0 | 46 | 1 | **0,923** |
| 66 | 50 | 0 | 0 | 0 | 1 | 1 | 0,000 |
| 84 | 43 | 0 | 0 | 0 | 1 | 0 | 0,000 |

Kháng thuốc tập trung gần như hoàn toàn vào hai dòng 105 và 75. Hai dòng lớn
nhất (90 và 98, cộng lại 683 bộ gen, 58,5% cohort) gần như toàn nhạy. Đây chính
là cơ chế mà một phép chia ngẫu nhiên có thể bị khai thác: đoán đúng dòng là gần
như đoán đúng nhãn.

Lưu ý dòng 75: kháng nặng ở AMP, AUG, CHL nhưng **AXO 0 và FOX 1**. Dòng 105
kháng cả năm. Khác biệt này dự báo AXO và FOX sẽ hành xử khác ba thuốc còn lại.

---

## 3. Thiết kế

### 3.1. Chia fold

Chia cụm vào 5 fold bằng **đóng gói tham lam xác định**: sắp cụm theo số thành
viên giảm dần, gán lần lượt mỗi cụm vào fold đang có ít bộ gen nhất; hòa thì ưu
tiên fold có chỉ số nhỏ hơn. Không dùng số ngẫu nhiên. Không nhìn nhãn.

Mỗi bộ gen được dự đoán **đúng một lần**, ở lượt mà **toàn bộ cụm của nó** vắng
mặt khỏi tập huấn luyện.

### 3.2. Validation bên trong

Chọn checkpoint phải không được rò rỉ dòng. Trong 4 fold huấn luyện của mỗi
lượt, tách tiếp theo cụm thành train trong và validation trong, mục tiêu 85/15
theo số bộ gen, vẫn bằng đóng gói tham lam xác định trên danh sách cụm đã xáo
bằng `numpy.random.default_rng(42)`. Validation trong **không chia cụm** với
train trong.

Nếu validation trong của một thuốc có 0 ca dương thì BCE vẫn tính được nhưng vô
dụng để chọn; trường hợp đó dùng epoch cuối và **ghi rõ trong bảng kết quả**.

### 3.3. Hai cách đọc, khai báo trước

Mỗi lượt lưu hai bộ dự đoán:

- **(a) best**: checkpoint có BCE validation trong thấp nhất. Đây là bản tương
  ứng với giao thức đã công bố.
- **(b) final**: trạng thái sau epoch 200, không chọn gì cả. Đây là bản không
  thể rò rỉ qua bước chọn.

Kết quả chính báo cáo **(a)**, và **(b)** phải được báo cáo kèm trong cùng bảng.
Không được chọn cái nào đẹp hơn để báo cáo.

### 3.4. Mô hình so sánh

1. `G3_wide_attn`: kiến trúc được chọn ở giai đoạn 1.
2. `G2_wide`: chỉ đường tuyến tính rộng, không attention.
3. `LR18125`: hồi quy logistic trên đủ 18.125 cột, L2, C=1, liblinear, không
   trọng số lớp, bỏ cột hằng trên train. Đây là mốc trung thực nhất.
4. `LINEAGE_ONLY` (tham chiếu): hồi quy logistic chỉ trên one-hot của cụm. Dưới
   phép chia theo dòng, mô hình này **không có thông tin gì** về cụm chưa thấy,
   nên nó đo đúng mức sàn. Dưới phép chia ngẫu nhiên, nó đo trực tiếp phần kết
   quả có thể quy cho việc nhớ dòng.

Mọi siêu tham số của 1 và 2 giữ nguyên giai đoạn 1: Adam lr 1e-3, batch 32,
200 epoch, weight decay 1e-3 chỉ trên đường rộng, seed 42, từ vựng lọc tần suất
1% đến 99% **tính lại trên train trong của từng lượt**, embedding PPMI 64 chiều
**dựng lại trên train trong của từng lượt**. Không có bước nào nhìn nhãn.

### 3.5. Phép đối chứng quyết định

Vì fold được dựng từ cụm chứ không từ nhãn, phép chia **không phụ thuộc thuốc**.
Nên từ vựng và embedding PPMI của một lượt dùng chung cho cả 5 thuốc, và chỉ
phải dựng 5 lần cho mỗi lược đồ thay vì 25 lần.

Chạy **cùng một quy trình** hai lần, chỉ khác cách chia fold:

- **R (random)**: 5 fold ngẫu nhiên **không phân tầng**, có **đúng cùng kích
  thước** với 5 fold của L, sinh bằng `numpy.random.default_rng(42)`. Cố ý không
  phân tầng: phép chia L không thể phân tầng được, nên nếu cho R phân tầng thì R
  được lợi thêm một thứ mà L không có, và hiệu số R trừ L sẽ lẫn hai nguyên nhân.
  Giữ cùng kích thước fold để hai lược đồ chỉ khác nhau đúng một điều: có tôn
  trọng ranh giới dòng hay không.
- **L (lineage)**: 5 fold theo cụm như mục 3.1.

Hiệu số **R trừ L** trên cùng mô hình, cùng số lượt, là **số đo của rò rỉ cấu
trúc quần thể**. Đây là kết quả chính của giai đoạn 2, chứ không phải điểm số
tuyệt đối của bất kỳ mô hình nào.

---

## 4. Chỉ số và thống kê

Gộp dự đoán của cả 5 lượt rồi tính trên toàn bộ 1.167 bộ gen: AP, AUROC, F1 tại
ngưỡng 0,5, recall, tỉ lệ bỏ sót ca kháng (VME), accuracy, và mức sàn accuracy
của chính tập đó.

Gộp rồi tính, **không** tính từng fold rồi lấy trung bình, vì các fold lệch nhau
rất nhiều về kích thước và số ca dương.

So sánh ghép cặp giữa hai mô hình trên cùng tập dự đoán gộp bằng **McNemar** cho
quyết định tại ngưỡng 0,5, và **bootstrap ghép cặp 2.000 lần** cho ΔAP. Hiệu
chỉnh **Holm** trên 5 thuốc. Ngưỡng ý nghĩa 0,05.

---

## 5. Quy tắc kết luận, chốt trước

1. **Không được nói kiến trúc mới bền vững với dòng** trừ khi ΔAP giữa R và L
   của nó nhỏ hơn có ý nghĩa so với ΔAP của `LR18125`, sau Holm.
2. **Không được nói kiến trúc mới thắng** `LR18125` dưới phép chia L trừ khi
   kiểm định ghép cặp có ý nghĩa sau Holm. Parity thì gọi là parity.
3. **Không được nói nhận diện ca kháng tốt hơn** trừ khi số ca kháng thật nhận
   đúng (tp tại ngưỡng 0,5) **tăng thật** và không thuốc nào giảm.
4. Nếu cả hai mô hình cùng sụp dưới phép chia L thì đó là kết luận, và phải
   trình bày như kết luận chính, không được giấu xuống phần giới hạn.
5. Kết quả giai đoạn 2 **không thay thế** kết quả chính đã công bố ở
   `results/gr1_gcn/geneset_20261115/`. Đây là một giao thức đánh giá khác, báo
   cáo riêng.
6. Giai đoạn 2 dùng toàn bộ 1.167 bộ gen trong một phép kiểm định chéo. Điều này
   **không phải** là một lần đánh giá test thứ hai; tập test 234 mẫu đã công bố
   vẫn giữ nguyên con số của nó và không được chạy lại.

---

## 6. Môi trường

Bản đã công bố chạy trên torch 2.5.1, tức `.venv-gr1`. Giai đoạn 2 giữ đúng môi
trường đó cho mọi mô hình torch, để không lẫn chênh lệch phiên bản vào chênh
lệch do thiết kế. Phần sklearn và scipy chạy trên `.venv-string`, như giai đoạn 1.
Không dùng `/opt/anaconda3` (torch 2.8.0, numpy 1.26) cho mô hình.

---

## 7. Những gì KHÔNG làm trong giai đoạn 2

- Không tinh chỉnh siêu tham số. Mọi giá trị bê nguyên từ giai đoạn 1.
- Không thử thêm kiến trúc mới.
- Không chạy lại tập test đã công bố.
- Không thay đổi bất kỳ tệp nào trong `results/gr1_gcn/geneset_20261115/`.

---

# Bổ sung A1, viết 16/11/2026 sau lượt L150 và R150, trước khi chạy lượt sửa

## Khiếm khuyết phát hiện được trong chính thiết kế ở mục 3.2

Mục 3.2 yêu cầu validation bên trong phải tách theo cụm, để bước chọn checkpoint
không rò rỉ dòng. Ý định đúng, nhưng hậu quả định lượng thì không lường trước:
**vì ca kháng tập trung vào vài dòng, việc giữ nguyên cả cụm ra làm validation
bên trong đã lấy đi phần lớn ca dương khỏi tập huấn luyện.**

Số đo chứng minh. Cùng một mô hình hồi quy logistic 18.125 cột, chỉ khác lượng
dữ liệu huấn luyện, dưới cùng phép chia ngoài theo dòng:

| Nhánh | Huấn luyện trên | AP ngẫu nhiên | AP theo dòng | Chênh |
|---|---|---|---|---|
| `LR18125_full` | cả 4 fold huấn luyện | 0,9242 | 0,9059 | **0,0183** |
| `LR18125_matched` | train trong, đã bỏ cụm validation | 0,9186 | 0,7275 | **0,1911** |

Ví dụ ở lượt fold 2: fold giữ lại chứa 77 ca kháng AMP, validation bên trong lấy
thêm 78 ca nữa, nên train trong chỉ còn 44 trên 199 ca. `LR18125_full` có 122 ca.

Các mô hình torch bắt buộc phải có validation để chọn checkpoint, nên chúng chịu
đúng khoản thiệt đó, còn `LR18125_full` thì không. Vì vậy **hiệu số R trừ L của
mô hình torch ở lượt vừa chạy trộn hai nguyên nhân**: khó khăn thật khi chuyển
sang dòng chưa thấy, và việc mất ca dương vào validation. Không được dùng lượt
đó để kết luận về kiến trúc.

## Lượt sửa: lược đồ `L150v`

Giữ nguyên phép chia **ngoài** theo cụm, đổi **chỉ** validation bên trong thành
một mẫu ngẫu nhiên 15% của phần huấn luyện, không tách theo cụm.

Vì sao điều này vẫn trung thực. Fold giữ lại gồm trọn vẹn những cụm vắng mặt
hoàn toàn khỏi mọi dữ liệu huấn luyện, cả train trong lẫn validation trong. Nên
**đánh giá vẫn là leave lineage out đúng nghĩa**. Thứ duy nhất thay đổi là
checkpoint được chọn dựa trên các dòng đã thấy. Đó cũng là tình huống thực tế:
không ai chọn được checkpoint dựa trên một dòng mà mình chưa gặp bao giờ.

Chạy trên `L150v`: `G3_wide_attn`, `G2_wide`, `LR18125_matched` (dùng đúng train
trong mới), và `LR18125_full` để đối chiếu. So sánh ghép cặp chính của giai đoạn
2 chuyển sang **`G3_wide_attn` so với `LR18125_matched` trên `L150v`**, vì đó là
cặp duy nhất vừa dùng cùng dữ liệu vừa không bị khoản thiệt trên.

Lượt `L150` cũ **vẫn được báo cáo nguyên vẹn**, kèm giải thích này. Không được
xóa nó đi và trình bày `L150v` như thể đó là thiết kế ban đầu.

## Quy tắc kết luận bổ sung

7. Mọi phát biểu về kiến trúc dưới phép chia theo dòng phải dựa trên `L150v`.
   Phát biểu dựa trên `L150` chỉ được dùng cho câu hỏi "mất bao nhiêu ca dương
   thì mô hình hỏng tới đâu", không dùng cho câu hỏi về kiến trúc.
8. Nếu `L150v` vẫn cho kết luận kiến trúc kém hơn hoặc ngang mốc tuyến tính thì
   phải báo cáo đúng như vậy.

---

# Bổ sung A2, viết 16/11/2026 trước khi chạy

## Câu hỏi

Mục 5 của `SUMMARY_VI.md` cho thấy tín hiệu kháng thuốc nằm ở một nhúm gene
quyết định. Câu hỏi tự nhiên tiếp theo: **thực ra cần bao nhiêu cột gene?** Nếu
vài chục cột đã ngang 18.125 cột thì giá trị của dự án nằm ở việc xác định
determinant, không nằm ở sức chứa của mô hình.

## Thiết kế

Trên đúng các fold của `L150v` và `R150`, với mỗi lượt và mỗi thuốc:

1. Khớp hồi quy logistic 18.125 cột **chỉ trên train trong** của lượt đó.
2. Lấy `k` cột có trị tuyệt đối hệ số lớn nhất. **Việc chọn cột chỉ dùng train
   trong**, nên fold giữ lại không tham gia vào việc chọn.
3. Khớp lại hồi quy logistic chỉ trên `k` cột đó, vẫn chỉ trên train trong.
4. Dự đoán fold giữ lại.

Quét `k` thuộc {5, 10, 20, 50, 100, 500}. **Báo cáo toàn bộ đường cong, không
chọn `k` tốt nhất rồi báo cáo mỗi giá trị đó.** Mốc so sánh là `LR18125_matched`
đã có, tức `k` bằng tất cả.

## Quy tắc kết luận

9. Chỉ được nói "vài chục gene là đủ" nếu AP tại `k` đó nằm trong khoảng tin cậy
   bootstrap của mốc đủ cột, trên cả 5 thuốc.
10. Đường cong phải báo cáo cho cả hai lược đồ. Nếu `k` nhỏ trông tốt dưới chia
    ngẫu nhiên mà sụp dưới chia theo dòng thì phải nói rõ.

---

# Bổ sung A3, viết 16/11/2026 trước khi chạy

## Câu hỏi

Mục 5 của `SUMMARY_VI.md` để lại một chỗ trống: bốn cột quyết định
(`FKE51_24750`, `EEK86_04735`, `group_8256`, `group_2239`, cộng `group_2238`)
chưa có tên. Mọi tài liệu cũ của dự án đều ghi "cần sequence để chú giải", và
catalog hiện không có trình tự cho chúng.

Nhưng có một đường khác không cần BLAST. Thư mục `results/seqgraph_data/` có
`determ_allele.csv`: bảng 1.167 bộ gen nhân 71 allele kháng thuốc **có tên**
(`blaCMY-2`, `blaCTX-M-9`, `floR`, `tet(A)`...), dựng tháng 9/2026 bằng một
pipeline trình tự **độc lập với ma trận Roary**. Chỉ số bộ gen trùng khít và
cùng thứ tự. Vậy có thể hỏi: **bốn cột vô danh đó đánh dấu đúng những bộ gen nào
mà một allele có tên cũng đánh dấu?**

## Thiết kế

Với mỗi cột trong tập {5 cột cassette, `floR`, và 20 cột hệ số lớn nhất mỗi
thuốc của `lr18125_top_weights.csv`} và mỗi allele trong 71 allele có tên, tính:

1. Jaccard giữa hai tập mang.
2. `P(allele | cột)`, tức trong số bộ gen mang cột, bao nhiêu phần mang allele.
3. `P(cột | allele)`, chiều ngược lại.

Không khớp mô hình nào. Không có ngưỡng nào để chỉnh.

## Quy tắc kết luận

11. **Kiểm chứng bằng đối chứng dương.** Ma trận Roary có một cột tên sẵn là
    `floR`, và danh sách allele cũng có `floR`. Phép đo phải nhận ra cặp đó với
    cả hai xác suất điều kiện từ 0,90 trở lên. Nếu không, toàn bộ phân tích A3
    báo cáo là **không kết luận được** và không được đặt tên cho cột nào.
12. "Định danh được" đòi **cả hai** xác suất điều kiện từ 0,90. "Cùng một nguyên
    tố" chỉ đòi `P(allele | cột)` từ 0,90. Thấp hơn thì ghi là chưa xác định,
    không đặt tên.
13. Đây là định danh bằng đồng hành, không phải bằng trình tự. Dù quy tắc có
    đạt, câu chữ phải là "cột này đánh dấu đúng những bộ gen mà allele X đánh
    dấu", **không** được viết "cột này là gene X". Chỉ BLAST mới nói được câu
    sau.
14. A3 không khớp lại mô hình nào và không đổi một con số hiệu năng nào.

---

# Bổ sung A4, viết 16/11/2026 trước khi chạy

## Câu hỏi

A2 quét `k` rồi thấy `k = 500` cho +0,0263 AP, nhưng `k` được chọn sau khi đã
xem cả đường cong, nên con số đó lạc quan. Câu hỏi đúng: **nếu `k` phải chọn mà
không được nhìn fold giữ lại, phần cải thiện còn lại bao nhiêu?**

## Thiết kế

Trên đúng các fold của `L150v` và `R150`, với mỗi lượt và mỗi thuốc:

1. Chia **train trong** thêm một lần nữa thành chọn-train và chọn-val, tỷ lệ
   0,15 như mục 3.2, hạt giống 7, chia ngẫu nhiên vì inner của `L150v` là ngẫu
   nhiên.
2. Khớp mô hình đủ cột trên chọn-train, xếp hạng cột, với mỗi `k` trong lưới A2
   {5, 10, 20, 50, 100, 500} cộng thêm `all` thì khớp lại trên chọn-train và đo
   AP trên chọn-val.
3. Chọn `k` có AP chọn-val cao nhất. Trùng nhau thì lấy `k` nhỏ hơn.
4. Khớp lại trên **toàn bộ train trong** với `k` đó, cột xếp hạng lại trên toàn
   bộ train trong, rồi dự đoán fold giữ lại.

Fold giữ lại không tham gia vào bất kỳ bước nào, kể cả bước chọn `k`.

## Quy tắc kết luận

15. Chỉ được nói "cắt cột là một cải thiện" nếu mô hình chọn-lồng-nhau vượt mô
    hình đủ cột ở trung bình 5 thuốc **và** khoảng tin cậy bootstrap cặp không
    chứa 0 ở ít nhất 3 trong 5 thuốc.
16. Nếu kết quả lồng nhau yếu hơn `k` tốt nhất của A2, phải nói rõ con số A2 là
    lạc quan và con số lồng nhau mới là con số trung thực.
17. Tỷ lệ 0,15, hạt giống 7 và lưới `k` chốt ở đây, không xem lại.

---

# Bổ sung A5, viết 16/11/2026 sau khi A3 thất bại, trước khi chạy lại

## Tôi đã thấy gì trước khi viết mục này

Ghi rõ để người đọc tự trừ đi phần lạc quan. Trước khi viết A5 tôi đã thấy:

1. Kết quả đối chứng của quy tắc 11: cột Roary `floR` có 44 bộ gen mang, **cả 44
   đều mang** allele có tên `floR`, nhưng allele đó có 107 bộ gen mang. Nên
   `P(allele | cột)` bằng 1,0000 còn `P(cột | allele)` chỉ 0,4112. Quy tắc 11
   đòi cả hai từ 0,90 nên **đã thất bại**, và A3 đã dừng, không in ra một dòng
   nào về cassette.
2. Chẩn đoán sau đó: đếm trên toàn ma trận thì có **106 cột** (mỗi cột từ 5 bộ
   gen mang trở lên) nằm từ 90% trở lên bên trong tập mang của allele `floR`,
   mỗi cột phủ 33% đến 50% allele, và **hợp của chúng phủ 107 trên 107**.

Tôi **chưa** xem một dòng nào về năm cột cassette.

## Vì sao A3 sai hướng

Phép đo hai chiều giả định một cột Roary tương ứng một allele. Chẩn đoán nói
không phải: Roary xé một gene thu nhận thành hàng chục cột, vì gene trên nguyên
tố di động được chú giải bằng locus tag riêng của từng chủng nên Roary không gộp
được chúng qua các bộ gen. Chiều đúng là **chiều chứa**, không phải chiều song
ánh.

Và trong danh sách 106 cột đó có cả `tet(G)`, một gene nằm cùng đảo với `floR`.
Nên phép đo đồng hành định vị được **nguyên tố**, không định danh được **gene**.
Điều này quy tắc 13 đã nói trước, A5 giữ nguyên quy tắc 13.

## Thiết kế sửa

1. **Một chiều.** Một cột được coi là nằm trong tập mang của allele X nếu
   `P(X | cột)` từ 0,90 trở lên và cột có từ 20 bộ gen mang.
2. **Đối chứng dương, một chiều.** Cặp `floR` với `floR` phải đạt. Tôi đã biết
   nó đạt, nên đối chứng này không còn sức chứng minh; nó chỉ còn để bắt lỗi lập
   trình.
3. **Đối chứng đặc hiệu, chưa biết kết quả.** Với mỗi cột, liệt kê **mọi** allele
   mà cột nằm trong. Nếu một cột nằm trong allele của ba lớp thuốc không liên
   quan trở lên thì báo cáo là "nằm trên một nguyên tố đa kháng", không đặt tên
   gene.
4. **Đếm phân mảnh cho cả 71 allele**, không chọn lọc: mỗi allele bị bao nhiêu
   cột chứa, và hợp của chúng phủ bao nhiêu phần allele.

## Quy tắc kết luận

18. Giữ nguyên quy tắc 13. Câu chữ tối đa được phép là "cột này nằm trong tập bộ
    gen mang allele X", không bao giờ là "cột này là gene X".
19. **Giả thuyết có thể bị bác.** Năm cột cassette dự đoán kháng cả bốn beta
    lactam với precision 1,00. Nếu allele chứa chúng là **một beta lactamase**
    thì giả thuyết cơ chế được củng cố. Nếu allele chứa chúng **không** phải
    beta lactamase, phải báo cáo đó là một thất bại của giả thuyết, không được
    diễn giải lại cho vừa.
20. Kết quả đếm phân mảnh phải được đối chiếu với đường cong A2: nếu allele của
    thuốc cần nhiều cột bị phân mảnh nặng hơn allele của thuốc chỉ cần vài cột
    thì nói ra, còn nếu không thì cũng nói ra.
21. A5 không khớp lại mô hình nào và không đổi một con số hiệu năng nào.

# Bổ sung A6: gộp cột Roary của cùng một gene

Viết ngày 17/11/2026, trước khi viết một dòng code thí nghiệm nào của mục này.

## Tôi đã thấy gì trước khi viết mục này

Bổ sung A5 kết luận bằng câu "giới hạn thật là Roary xé một gene thu nhận thành
hàng chục cột". Câu đó mô tả một phép đo, nó **chưa** phải một phát biểu về hiệu
năng dự đoán. Mục A6 tồn tại để kiểm tra chính câu đó.

Trước khi viết mục này tôi đã chạy một phép chẩn đoán **không dùng nhãn kháng
thuốc**, chỉ dùng ma trận hiện diện và bảng allele có tên. Kết quả tôi đã thấy,
và tôi ghi ra đây để người đọc biết tôi không chọn quy tắc sau khi biết đáp án:

| allele | số cột nằm trong | Jaccard trung vị giữa các cột | tỉ lệ cặp Jaccard dưới 0,1 | cột tốt nhất phủ | hợp phủ |
|---|---|---|---|---|---|
| blaCMY-2 | 52 | 0,804 | 0,000 | 0,985 | 66/66 |
| blaCARB-2 | 50 | 0,500 | 0,004 | 0,986 | 73/73 |
| blaTEM-1B | 8 | 0,739 | 0,000 | 0,696 | 41/46 |
| tet(A) | 207 | 0,621 | 0,122 | 0,979 | 95/95 |
| sul2 | 214 | 0,603 | 0,185 | 0,697 | 105/109 |
| floR | 44 | 0,012 | 0,507 | 0,495 | 107/107 |

Hai hình dạng khác nhau, và chúng khác nhau rõ. Các cột nằm trong `blaCMY-2`
**đồng hành với nhau**, mỗi bộ gen mang hầu hết chúng (trung vị 44 trong 52), và
một cột đơn lẻ đã gói được 98,5% tập mang. Các cột nằm trong `floR` thì **loại
trừ nhau**, mỗi bộ gen chỉ mang 12 trong 44, hơn nửa số cặp gần như không giao
nhau, nhưng hợp của chúng phủ trọn 107/107.

Tôi **chưa** chạy một mô hình nào trên đặc trưng gộp, chưa biết gộp làm hiệu năng
lên hay xuống hay không đổi, và chưa xem một con số AP nào của A6.

## Câu hỏi

Nếu nguyên nhân thật của giới hạn là Roary xé determinant, thì trả lại cho mô
hình một đặc trưng ở mức gene phải làm nó dự đoán tốt hơn trong đánh giá theo
dòng. Nếu không tốt hơn, phát biểu "giới hạn thật là phân mảnh" phải bị hạ cấp
xuống còn một phép đo mô tả, và tôi phải nói ra.

## Toán tử gộp

Gộp là phép **hợp**: đặc trưng gộp của một nhóm cột bằng 1 nếu bộ gen mang ít
nhất một cột trong nhóm.

Cột được phép gộp là cột **trong dải**: tần suất trên tập huấn luyện trong của
fold nằm trong khoảng (0,01; 0,99), đúng hai hằng số `LOW` và `HIGH` đã chốt ở
giai đoạn 1. Cột ngoài dải đi vào mô hình nguyên dạng, không gộp.

## Bốn cách nhóm, chốt trước

1. **`ppmi`, không dùng chú giải.** Nhúng PPMI 64 chiều của ma trận đồng xuất
   hiện cột theo cột, tính **chỉ trên bộ gen huấn luyện trong**, rồi KMeans
   `n_clusters=K`, `n_init=10`, `random_state=42`. Lý do chọn toán tử này chứ
   không chọn Jaccard: hai biến thể loại trừ nhau của cùng một nguyên tố có
   Jaccard gần 0 nên phân cụm theo Jaccard **không** gộp được chúng, nhưng hàng
   PPMI của chúng lại gần nhau vì chúng đồng xuất hiện với cùng những cột khác.
   Đây là lý do cơ chế, viết trước khi chạy.
2. **`oracle`, dùng chú giải, đây là mức trần không phải một phương pháp.** Một
   đặc trưng cho mỗi allele có tên trong `determ_allele.csv` có từ 20 bộ gen mang
   trên tập huấn luyện trong; thành viên là các cột trong dải thoả
   `P(allele | cột) >= 0,90` tính **chỉ trên tập huấn luyện trong**. Phép này cần
   một pipeline trình tự độc lập nên không triển khai được từ Roary đơn thuần;
   nó trả lời câu "nếu không bị xé thì được thêm bao nhiêu", không trả lời câu
   "nên dùng mô hình nào".
3. **`random`, đối chứng âm.** Hoán vị ngẫu nhiên nhãn cụm của cách 1 với
   `seed=999`, giữ **nguyên phân bố kích thước nhóm**. Nếu cách này ăn bằng cách
   1 thì phần tăng đến từ việc giảm số chiều, không đến từ việc tìm lại gene.
4. **`none`.** Không gộp.

## Năm tập đặc trưng đem so

| tên | nội dung |
|---|---|
| F0 | mọi cột dùng được, tức `std > 0` trên tập huấn luyện trong |
| F1 | cột ngoài dải, cộng K đặc trưng gộp `ppmi` thay cho cột trong dải |
| F2 | F0, cộng thêm K đặc trưng gộp `ppmi` |
| F3 | F0, cộng thêm các đặc trưng gộp `oracle` |
| F4 | F0, cộng thêm K đặc trưng gộp `random` |

Mọi tập đều vào cùng một mô hình: hồi quy logistic `penalty="l2"`, `C=1.0`,
`solver="liblinear"`, `random_state=42`, `max_iter=1000`, không trọng số lớp.
Giống từng chữ với `run_linear.py`, để cái khác nhau duy nhất là đặc trưng.

Huấn luyện trên **tập huấn luyện trong** của fold, dự đoán fold giữ lại, gộp dự
đoán cả 5 fold rồi mới tính chỉ số. Lược đồ chính là `L150v`, lược đồ đối chiếu
là `R150`.

## Chọn K

Lưới chốt trước: `K thuộc {100, 250, 500, 1000, 2000}`. Không có giá trị nào
được đọc ra từ bảng kết quả. K chọn bằng **một phép chia thứ hai bên trong tập
huấn luyện trong**, `seed=7`, `share=0.15`, đúng như bổ sung A4; xếp hạng theo
average precision trên tập chọn-val. Hoà thì **ưu tiên `none`**, sau đó ưu tiên
K lớn hơn, tức ưu tiên can thiệp ít hơn. F1 và F2 chọn K riêng.

Nếu `none` thắng trên tập chọn-val thì mô hình tương ứng **bằng đúng F0** và phải
báo cáo là không gộp, không được thay bằng K tốt thứ hai.

## Thống kê

McNemar chính xác hai phía ở ngưỡng 0,5, và khoảng tin cậy phân vị của chênh lệch
AP bằng bootstrap ghép cặp 2000 lần với `seed=12345`. Hiệu chỉnh Holm trên 5
thuốc, trong mỗi phép so sánh riêng. Y nguyên quy ước giai đoạn 1.

## Quy tắc kết luận

22. **Phép kiểm chính là F3 so với F0, mức trần.** Nếu F3 không cho chênh AP
    trung bình dương với khoảng tin cậy loại trừ 0 ở **từ 3 trong 5 thuốc** trên
    `L150v`, thì câu "giới hạn thật là Roary xé determinant" **không được chống
    đỡ ở mức dự đoán**. Khi đó phải hạ câu đó xuống thành một phép đo mô tả trong
    `SUMMARY_VI.md`, `README.md`, `TOM_TAT_DU_AN_de_hoi_dap.md` và trong ký ức,
    và phải nói rõ là A6 đã bác nó.
23. **Dự đoán theo thuốc, viết trước khi chạy.** Nếu có phần tăng thì nó phải lớn
    nhất ở **CHL**, vì `floR` là allele bị xé nặng nhất (cột tốt nhất 0,495), và
    phải gần 0 ở **AXO** và **FOX**, vì `blaCMY-2` đã có một cột gói được 0,985.
    Nếu phần tăng xuất hiện ở AXO hoặc FOX mà không ở CHL thì lời giải cơ chế là
    sai và phải báo cáo đúng như vậy, không được diễn giải lại cho vừa.
24. **Đối chứng âm phải trượt.** Nếu F4 ăn bằng hoặc ăn hơn F2 thì mọi phần tăng
    của F1 và F2 phải báo cáo là hiệu ứng giảm số chiều, không phải hiệu ứng tìm
    lại gene.
25. Đường cong theo K là **bảng chẩn đoán**, không phải kết quả. Chỉ con số ở K
    đã chọn qua tập chọn-val được báo cáo như kết quả. Đây là bài học của A2 và
    A4, viết lại ở đây để không tái phạm.
26. A6 **không** chạy lại và **không** ghi đè bất kỳ tệp nào đã có. Mọi tệp mới
    mang tiền tố `merge_`.
27. Giữ nguyên quy tắc 18. Khi liệt kê các nhóm gộp nặng nhất, câu chữ tối đa vẫn
    là "nhóm này nằm trong tập bộ gen mang allele X", không bao giờ là "nhóm này
    là gene X".

# Bổ sung A7: pangenome so với một panel 71 allele có tên

Viết ngày 17/11/2026, sau khi A6 đã chạy nhưng trước khi viết một dòng code nào
của mục này.

## Tôi đã thấy gì trước khi viết mục này

Tôi đã thấy kết quả của một lượt A6 **rút gọn** (chỉ lược đồ `L150v`, chỉ
`K = 100`): đặc trưng hợp dựng theo allele cộng thêm vào cột thô cho chênh AP
trung bình khoảng `+0,005`, cả 5 thuốc cùng chiều dương, còn đối chứng ngẫu nhiên
nằm ở `0,0000`. Nghĩa là tôi đã biết trước khi viết mục này rằng thông tin allele
có thêm một chút giá trị trên nền cột thô. Tôi **chưa** chạy mô hình nào dùng
panel allele làm đặc trưng chính, và chưa biết panel một mình mạnh hay yếu hơn
18.125 cột.

Phép so quy tắc gene đã có trong `gene_rule_vs_published.csv` là một phép so
**trên cột Roary**, trên đúng một phép chia test của giai đoạn 1, chỉ bằng F1, và
không có kiểm định ghép cặp. Mục này là phép so khác: đặc trưng là **allele có
tên**, đánh giá là leave lineage out, và có thống kê ghép cặp.

## Câu hỏi, và vì sao nó quan trọng hơn mọi câu còn lại

Toàn bộ dự án đứng trên giả định rằng học máy trên ma trận pangenome đem lại một
thứ gì đó. Nếu một panel 71 allele đã biết tên làm bằng hoặc hơn 18.125 cột
Roary, và nếu thêm 18.125 cột vào panel không thêm được gì, thì đóng góp của phần
học máy trên cohort này bằng không, và luận văn phải nói đúng như vậy. Câu hỏi
này chưa từng được hỏi dưới phép chia theo dòng.

## Bốn mô hình

| tên | đặc trưng |
|---|---|
| P0_panel | 71 cột allele có tên trong `determ_allele.csv`, lọc `std > 0` trên train |
| P1_raw | mọi cột Roary dùng được, y nguyên F0 của A6 |
| P2_both | panel cộng cột Roary |
| P3_rule | **không có tham số nào được khớp**, xem dưới |

`P3_rule` chốt trước, không được sửa sau khi thấy kết quả: dự đoán kháng nếu bộ
gen mang ít nhất một allele thuộc lớp thuốc tương ứng. Với AMP, AUG, AXO, FOX lớp
đó là beta lactam, tức mọi allele có tên bắt đầu bằng `bla`. Với CHL lớp đó là
phenicol, tức `floR`, `catA1`, `catA2`, `catB3`, `cmlA1`. Quy tắc này thô một
cách có chủ ý: nó không phân biệt penicillinase với cephalosporinase, nên nó
**được dự đoán trước là sẽ dở ở AXO và FOX theo chiều precision**. Nếu nó dở
đúng như vậy thì đó là một dự đoán đúng, không phải một lỗi cần sửa.

Mô hình, phép chia, cách gộp dự đoán, và thống kê: y nguyên A6 và `run_linear.py`.
Lược đồ chính `L150v`, đối chiếu `R150`. Không có siêu tham số nào phải chọn nên
không cần phép chia chọn-val.

## Ba phép so

- **C1, P0 so với P1.** Toàn bộ pangenome có hơn một panel 71 gene không.
- **C2, P2 so với P0.** Thêm pangenome vào panel có thêm được gì không. Đây là
  câu hỏi vật chất tối dưới phép chia theo dòng.
- **C3, P3 so với P0.** Việc khớp tham số có hơn một quy tắc hiện diện không.

## Quy tắc kết luận

28. **C2 là phép kiểm quyết định.** Nếu `P2_both` không hơn `P0_panel` với khoảng
    tin cậy loại trừ 0 ở **từ 3 trong 5 thuốc** trên `L150v`, thì kết luận phải
    viết ra đúng câu này: trên cohort này, dưới leave lineage out, ma trận
    pangenome phụ **không thêm được gì đo được** so với một panel 71 allele đã
    biết tên. Câu đó phải vào `SUMMARY_VI.md` và
    `TOM_TAT_DU_AN_de_hoi_dap.md`, kể cả khi nó làm xấu dự án.
29. Nếu `P0_panel` hơn `P1_raw` về AP trung bình thì nói thẳng: panel mạnh hơn
    pangenome, và phần học máy trên 18.125 cột đóng góp bằng không hoặc âm.
30. **Cảnh báo chốt trước, phải kèm theo mọi lần báo cáo P0.** Bảng allele dựng
    bằng một pipeline trình tự độc lập và **không** suy ra được từ ma trận Roary.
    Nên P0 không phải "một mô hình đơn giản hơn trên cùng đầu vào", nó là **một
    đầu vào khác và tốt hơn**. Không được trình bày C1 như thể nó chứng minh mô
    hình phức tạp là vô dụng trên cùng dữ liệu.
31. `P3_rule` không được khớp lại, không được đổi danh sách allele, và không được
    thêm ngoại lệ sau khi thấy kết quả.
32. A7 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `panel_`.

# Ghi chú A8: đối chiếu với bảng S3 của bài báo gốc

Viết ngày 17/11/2026. **Mục này không cần chốt trước**, và lý do phải nói rõ:
nó không khớp một mô hình nào, không chọn một siêu tham số nào, không chạm vào
một phép chia nào. Nó chỉ gồm hai phép đo trên toàn cohort, cả hai đã định nghĩa
từ trước: độ chứa `P(allele | cột)` của A5, và precision với recall của một cột
dùng một mình. Không có chỗ nào để winner's curse chen vào.

Nguồn: tệp phụ lục `1-s2.0-S209580992500030X-mmc1.docx` đã có trong repo, bảng
S3, "Top 5 features most correlated with resistance to each antimicrobial", kèm
cột chú giải chức năng do pipeline chú giải của NCBI sinh ra. Bảng này được chép
tay vào `code/gr1_lineage/annotate_paper.py` để phép đo tái lập được.

Giá trị của nó: bảng S3 **gọi tên** đúng những cột mà dự án này đọc ra từ trọng
số mô hình tuyến tính, và nó do người khác làm, từ trình tự, trên đúng cohort
này. Nên nó là một đối chứng độc lập cho phép đo chứa của A5, mạnh hơn nhiều so
với đối chứng `floR` hai chiều đã thất bại ở A3.

Một đính chính cũng thuộc mục này: phụ lục bài báo **không dùng một lần nào** các
từ accuracy, F1, AUC, precision hay recall. Bảng S4 chỉ có ba cột Mean, Variance,
P value, chỉ cho AMP và FOX, và **không ghi tên chỉ số**. Mọi chỗ trong dự án
trình bày 0,911 và 0,951 như "accuracy của bài báo" là sai và phải sửa.

# Bổ sung A9: kết luận C2 của A7 có phải chỉ là hiệu ứng chuẩn hoá?

Viết ngày 17/11/2026, sau khi A7 đã chạy, trước khi viết một dòng code nào của
mục này.

## Tôi đã thấy gì, và vì sao mục này tồn tại

Tôi đã thấy toàn bộ kết quả A7: panel 71 allele hơn 18.125 cột pangenome 0,0500
AP, và nối hai khối lại thì **xấu đi** 0,0400 AP.

Mục này tồn tại vì phép so C2 của A7 có một chỗ yếu mà tôi phải tự tấn công.
`P2_both` nối 71 cột panel với 18.125 cột Roary rồi khớp **một** hệ số phạt L2 duy
nhất cho cả 18.196 cột. Trong cách đó, 71 cột tốt bị 18.125 cột còn lại làm loãng:
hình phạt tính trên tổng bình phương mọi trọng số, nên mô hình không có cách nào
giữ trọng số lớn cho panel mà vẫn ép phần còn lại về 0. Nếu đúng vậy thì **−0,0400
là một hiện tượng của cách chuẩn hoá, không phải bằng chứng rằng pangenome không
có thông tin**, và kết luận quan trọng nhất của đêm nay bị hỏng.

Mục này cho pangenome **cơ hội công bằng nhất tôi biết cách tạo ra**. Nếu nó vẫn
không thêm được gì thì kết luận C2 mới được coi là vững.

## Năm mô hình

| tên | nội dung |
|---|---|
| S0_panel | 71 cột panel, `C = 1.0`, y nguyên `P0_panel` của A7 |
| S1_stack | **xếp tầng**: mô hình panel và mô hình thô khớp riêng, rồi một bộ kết hợp hai đặc trưng học trên tập chọn-val |
| S2_both_tuned | panel cộng cột thô, `C` chọn trên tập chọn-val |
| S3_panel_tuned | panel một mình, `C` chọn trên tập chọn-val. **Đối chứng cho việc đổi `C`** |
| S4_panel_plus_topk | panel cộng `k` cột thô có trọng số lớn nhất, `k` chọn trên tập chọn-val |

Xếp tầng ở `S1` làm như sau, và cách này giải quyết đúng vấn đề làm loãng: khớp
mô hình panel và mô hình thô **riêng rẽ** trên phần train của tập chọn, lấy xác
suất của cả hai trên tập chọn-val, khớp một hồi quy logistic **hai đặc trưng**
trên logit của chúng, rồi khớp lại hai mô hình nền trên toàn bộ tập huấn luyện
trong và áp bộ kết hợp lên fold giữ lại. Mỗi khối giữ hệ số phạt riêng, nên không
khối nào làm loãng khối nào.

## Lưới chốt trước

- `C` thuộc `{0.01, 0.1, 1.0, 10.0}` cho `S2` và `S3`.
- `k` thuộc `{10, 50, 200}` cho `S4`.
- Mọi lựa chọn làm trên **một phép chia thứ hai bên trong tập huấn luyện trong**,
  `seed = 7`, `share = 0.15`, đúng như A4 và A6. Hoà thì ưu tiên phương án can
  thiệp ít hơn, tức `C = 1.0` và `k` nhỏ nhất.
- Xếp hạng cột thô cho `S4` làm bằng `|coef|` của một lượt khớp chỉ trên cột thô,
  **chỉ trên tập huấn luyện trong**, y như `parsimony.py`.
- Fold giữ lại không tham gia vào bất cứ bước nào.

## Ba phép so

- **D1, `S1_stack` so với `S0_panel`.** Xếp tầng có cứu được pangenome không.
- **D2, `S2_both_tuned` so với `S3_panel_tuned`.** Với `C` được chọn tử tế, thêm
  pangenome có thêm được gì không. Đây là phép so sạch nhất của mục này, vì hai
  bên dùng cùng một cách chọn `C`.
- **D3, `S4_panel_plus_topk` so với `S0_panel`.** Chỉ thêm vài cột thô tốt nhất,
  thay vì thêm tất cả, có thêm được gì không.

## Quy tắc kết luận

33. **Nếu không phép so nào trong D1, D2, D3 cho chênh AP trung bình dương với
    khoảng tin cậy loại trừ 0 ở từ 3 trong 5 thuốc trên `L150v`**, thì kết luận
    C2 của A7 **được coi là vững**, và phải ghi rõ trong `SUMMARY_VI.md` rằng nó
    đã chịu được một phép tấn công có chủ đích vào chỗ yếu nhất của nó.
34. **Nếu có một phép so đạt**, thì kết luận C2 của A7 **phải bị hạn định ngay**:
    câu đúng khi đó là "nối cột thẳng thì pangenome không thêm gì, nhưng với cách
    kết hợp X thì nó thêm được", và con số của A7 phải kèm cảnh báo đó ở mọi chỗ
    đã viết.
35. `S3_panel_tuned` là đối chứng bắt buộc. Không được so `S2_both_tuned` với
    `S0_panel`, vì như vậy sẽ lẫn hiệu ứng của việc đổi `C` vào hiệu ứng của việc
    thêm cột.
36. Lưới `C` và lưới `k` ở trên là **lưới chốt trước**. Không được mở rộng sau khi
    thấy kết quả, và nếu phương án tốt nhất nằm ở biên của lưới thì phải nói ra
    rằng nó nằm ở biên.
37. A9 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `fair_`.

# Đính chính nguồn gốc panel, liên quan quy tắc 30 của A7

Viết ngày 17/11/2026, sau khi A7 và A9 đã chạy. **Quy tắc 30 không bị sửa**, vì
quy tắc đã chốt thì không được viết lại; mục này đính chính phần **mô tả nguồn
gốc** mà quy tắc 30 và mục 3 của A5 đã dùng.

Câu cũ: bảng 71 allele "dựng bằng một pipeline trình tự độc lập". **Câu đó sai.**
Kiểm lại `code/seqgraph_pipeline/build_features.py` dòng 85: bảng đó là bản giải
mã nhiều nhãn của cột `Resistance Determinants` trong
`data/gr1_gcn/source_samples.csv`, tức **chính bảng mẫu NARMS đi kèm bộ dữ liệu**,
đúng tệp mà phụ lục S1 của bài báo gốc trỏ tới. `test_lineage.py` nay dựng lại
bảng đó từ `source_samples.csv` rồi so **từng ô**.

Hệ quả, và nó theo chiều có lợi cho kết luận: panel **không phải dữ liệu thêm** do
dự án tạo ra, nó **đi kèm sẵn** bộ dữ liệu mà bài báo gốc đã dùng. Phần cốt lõi
của quy tắc 30 **vẫn đứng nguyên**: panel không suy ra được từ ma trận Roary, nên
C1 vẫn là phép so về **đầu vào**, không phải về mô hình.

Thêm một phép kiểm mà quy tắc 30 chưa đòi nhưng phải có, vì nếu trượt thì cả A7
vô giá trị: **cột determinant có phải nhãn kiểu hình viết lại không.** Không phải.
Bất đồng kiểu gen so với kiểu hình xuất hiện ở cả hai chiều với số lượng lớn (AXO:
118 bộ gen mang beta lactamase mà vẫn nhạy; CHL: 14 ca kháng không mang
determinant nào của lớp phenicol). Bảng NARMS còn hai cột **có thể** rò rỉ kiểu
hình, là `Resistance Pattern` và `Predictive Resistance Pattern`; không script nào
của giai đoạn 2 đọc chúng, và có unit test khẳng định điều đó.

# Bổ sung A10: giải phẫu lỗi của panel

Viết ngày 17/11/2026, sau A7 và A9, trước khi viết một dòng code nào của mục này.

## Tôi đã thấy gì trước khi viết mục này

Tôi đã thấy toàn bộ A7 và A9, và tôi đã thấy bảng bất đồng kiểu gen so với kiểu
hình trong phép kiểm rò rỉ: số bộ gen **kháng mà không mang determinant nào của
lớp thuốc** là AMP 12, AUG 2, AXO 1, CHL 14, FOX 3; số bộ gen **mang mà vẫn nhạy**
là AMP 1, AUG 51, AXO 118, CHL 0, FOX 120. Và tôi đã thấy danh sách 9 allele `bla`
có mặt trong cohort. Tôi **chưa** chạy một phép kiểm nào trên các nhóm đó.

## Vì sao mục này tồn tại

A7 và A9 trả lời "pangenome có thêm gì vào panel không" **ở mức trung bình**, và
câu trả lời là không. Chúng **không** trả lời được câu "panel sai ở đâu, và chỗ sai
đó có cơ chế gì". Với một người đọc phản biện thì đó là câu hỏi tiếp theo, vì
5 đến 8 phần trăm lỗi còn lại của panel phải có một lời giải.

Mục này không khớp mô hình mới nào và không sinh ra con số hiệu năng nào.

## Ba phần

**Phần A, mô tả.** Dùng lại dự đoán của `P0_panel` trên `L150v` từ A7. Với mỗi
thuốc, liệt kê số ca bỏ sót và số ca báo nhầm ở ngưỡng 0,50, và với mỗi ca sai thì
ghi bộ gen đó mang những allele nào. Không kiểm định, chỉ đếm.

**Phần B, phép kiểm dược lý, có thể bị bác.** Trong số bộ gen **nhạy** cefoxitin
hoặc ceftriaxone mà **mang** một allele `bla`, allele mang phải chủ yếu là
penicillinase (`blaTEM`, `blaCARB`, `blaOXA`), **không** phải cephalosporinase
(`blaCMY-2`, `blaCTX-M-9`, `blaSHV-12`). Đây là điều dược lý đòi, và nó là lời giải
duy nhất tôi có cho việc quy tắc thô `P3_rule` của A7 sụp ở AXO và FOX.

Ngưỡng chốt trước: **từ 90% trở lên** số bộ gen nhạy AXO có mang `bla` phải
**không** mang `blaCMY-2`, `blaCTX-M-9` hay `blaSHV-12`. Nếu dưới 90% thì lời giải
dược lý **sai** và phải báo cáo đúng như vậy, không được diễn giải lại cho vừa.
Cùng ngưỡng, cùng cách, cho FOX.

**Phần C, sàng lọc cơ chế bị bỏ sót.** Với mỗi thuốc, so hai nhóm **đều không
mang determinant nào của lớp thuốc**: nhóm kháng và nhóm nhạy. Với mỗi cột Roary
có từ 5 bộ gen mang trở lên, một phép Fisher chính xác hai phía. Hiệu chỉnh
Benjamini và Hochberg ở `q = 0,05` trên **toàn bộ** số cột đã kiểm, cho mỗi thuốc
riêng.

Cỡ nhóm kháng rất nhỏ (AMP 12, CHL 14, các thuốc còn lại 1 đến 3), nên **lực kiểm
định gần như bằng không** và tôi viết ra điều đó trước khi chạy. Chỉ AMP và CHL
đáng chạy; ba thuốc còn lại chạy để báo cáo đầy đủ chứ không để kết luận.

**Đối chứng âm của phần C, bắt buộc.** Lặp lại đúng phép sàng lọc, nhưng thay nhóm
kháng bằng một mẫu ngẫu nhiên **cùng cỡ** lấy từ nhóm nhạy không mang determinant,
`seed = 2026`, 20 lần lặp. Báo cáo số lần sàng lọc đối chứng cho ra ít nhất một
hit. Nếu đối chứng cũng cho hit thường xuyên thì mọi hit của phần C vô nghĩa.

## Quy tắc kết luận

38. Phần C là **sinh giả thuyết**, không phải phát hiện. Một cột có `q` dưới 0,05
    chỉ được gọi là **ứng viên đáng BLAST**, không bao giờ được gọi là determinant,
    và phải báo kèm số bộ gen mang ở cả hai nhóm.
39. Nếu phần C không cho hit nào sau hiệu chỉnh ở AMP và CHL, kết luận phải viết
    rõ: **ma trận pangenome không chứa một cột đơn lẻ nào giải thích được những ca
    kháng không có determinant**, và những ca đó do vậy có thể là đột biến nhiễm
    sắc thể (pangenome phụ không thấy), là cơ chế nhiều gene, hoặc là nhiễu nhãn.
    Không được chọn một trong ba lời giải đó khi dữ liệu không phân biệt được.
40. Phần B có ngưỡng 90% chốt trước. Không được hạ ngưỡng sau khi thấy số.
41. Cỡ nhóm nhỏ phải được in **cùng** mọi con số của phần C, không để ở phần giới
    hạn cuối bài.
42. A10 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `panel_error_`.

# Bổ sung A11: chỉnh ngưỡng và hiệu chuẩn có cứu được 77 ca bỏ sót không?

Viết ngày 17/11/2026, sau A10, trước khi viết một dòng code nào của mục này.

## Tôi đã thấy gì trước khi viết mục này

Toàn bộ A7, A9, A10, gồm bảng per-fold của A10: ở fold giữ gần hết bộ gen mang
`blaCARB-2`, panel có AP 0,9945 nhưng recall ở ngưỡng 0,50 chỉ 0,8000. Tức mô hình
xếp hạng đúng mà xác suất rơi dưới 0,50. Tôi **chưa** thử một ngưỡng nào khác và
chưa hiệu chuẩn lần nào trên nhánh này.

Lịch sử dự án về chuyện ngưỡng không thuần một chiều: giai đoạn trước, hạ ngưỡng
xuống tỉ lệ dương của train có lúc ăn (AMP F1 0,7660 so với 0,5517 ở ngưỡng 0,50),
có lúc không chuyển được sang cohort khác. Nên đây là một câu hỏi mở thật, không
phải một mẹo chắc ăn.

## Vì sao mục này quan trọng hơn vẻ ngoài của nó

Trong lâm sàng, cái đắt là **bỏ sót ca kháng**, không phải vài ca báo nhầm. Panel
bỏ sót 77 ca và báo nhầm 10 ca. Nếu dịch một ngưỡng mà bắt thêm được ca kháng thật
mà không làm precision sụp thì đó là phần cải thiện có giá trị sử dụng, dù AP
không đổi một chữ số nào.

## Bốn cách, và cái mốc

| tên | cách đặt điểm làm việc |
|---|---|
| C0_half | ngưỡng 0,50, y nguyên `P0_panel` của A7. Đây là mốc |
| C1_prevalence | ngưỡng bằng **tỉ lệ dương của tập huấn luyện trong**, không dò gì |
| C2_tuned | ngưỡng chọn trên tập chọn-val để F1 lớn nhất, lưới `0,05` tới `0,95` bước `0,05` |
| C3_platt | hiệu chuẩn Platt (một hồi quy logistic trên logit) khớp trên tập chọn-val, rồi ngưỡng 0,50 |
| C4_isotonic | hiệu chuẩn đẳng hướng khớp trên tập chọn-val, rồi ngưỡng 0,50 |

Mô hình nền là **đúng một mô hình**: panel 71 cột, `C = 1.0`, khớp trên tập huấn
luyện trong, y nguyên `P0_panel`. Năm dòng chỉ khác nhau ở **điểm làm việc**, nên
mọi chênh lệch là chênh lệch của điểm làm việc chứ không của mô hình.

Ngưỡng và bộ hiệu chuẩn khớp **chỉ trên tập chọn-val bên trong tập huấn luyện
trong**, `seed = 7`, `share = 0.15`, như A4, A6 và A9. Fold giữ lại không tham gia
bất cứ bước nào.

## Chỉ số chính, và nó không phải AP

Chỉ số chính là **số ca kháng thật bắt được**, tức TP gộp qua 5 fold, kèm
precision, recall và F1 gộp. AP và AUROC vẫn báo, nhưng với `C3` và `C4` chúng
**phải không đổi**, xem quy tắc 44.

## Quy tắc kết luận

43. **Một cách chỉ được gọi là cải thiện nếu TP gộp tăng ở từ 3 trong 5 thuốc
    VÀ F1 gộp không giảm ở bất kỳ thuốc nào.** Tăng TP bằng cách hạ ngưỡng cho báo
    nhầm tràn lan thì không phải cải thiện, và quy tắc này chặn đúng chuyện đó.
44. **Phép kiểm tự bắt lỗi.** Platt và đẳng hướng đều là biến đổi **đơn điệu**, nên
    AP và AUROC của `C3` và `C4` **phải trùng** với `C0` tới sai số số học. Nếu
    lệch thì có lỗi lập trình, không phải có phát hiện. Đẳng hướng có thể tạo các
    giá trị bằng nhau nên AP được phép lệch ở chữ số cuối; AUROC thì phải trùng.
45. Không một ngưỡng, một tham số Platt hay một bậc đẳng hướng nào được đọc ra từ
    fold giữ lại, và có kiểm tra khẳng định tập chọn rời khỏi fold giữ lại.
46. **Nếu không cách nào đạt quy tắc 43**, phải viết ra: vấn đề ngưỡng của panel
    **không sửa được** bằng bốn dụng cụ tiêu chuẩn này trên cohort này, và 77 ca
    bỏ sót vẫn đứng. Không được chọn cách tốt nhất trong bốn cách rồi báo nó như
    một cải thiện.
47. A11 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `operating_`.

# Bổ sung A12: kiến trúc tập gene so trực tiếp với panel 71 allele

Viết ngày 17/11/2026, sau A11, trước khi viết một dòng code nào của mục này.

## Tôi đã thấy gì trước khi viết mục này

Toàn bộ A6 tới A11. Nghĩa là tôi đã biết panel hơn hồi quy logistic 18.125 cột
0,0500 AP, và tôi đã biết từ mục 3 rằng kiến trúc `G3_wide_attn` đạt AP trung bình
0,8676 trên `L150v` so với 0,8975 của mốc tuyến tính. Hai con số đó cộng lại gần
như đã cho câu trả lời. Tôi **chưa** ghép cặp hai bảng dự đoán và chưa chạy một
kiểm định nào giữa chúng.

## Vì sao mục này phải có

Dự án này dành phần lớn công sức cho một kiến trúc mạng, và luận văn trình bày
kiến trúc đó là đóng góp. Sau A7, một người đọc phản biện sẽ hỏi đúng một câu:
**kiến trúc đó có hơn 71 cột chú giải đi kèm sẵn bộ dữ liệu không.** Nếu báo cáo
không trả lời câu đó thì nó có một lỗ hổng rõ ràng. Tôi phải hỏi câu khó cho chính
mình, kể cả khi đã đoán được câu trả lời.

## Thiết kế

**Không khớp lại mô hình nào.** Dự đoán từng bộ gen của cả hai phía đã có trên
đĩa, trên **đúng cùng phép phân fold**: kiến trúc ở `predictions_L150v.csv` và
`predictions_L150_R150.csv`, panel ở `panel_predictions.csv`. Mục này chỉ ghép cặp
và kiểm định.

Phía kiến trúc dùng `readout = best`, vì đó là readout mà quy tắc chốt trước của
giai đoạn 1 chỉ định (chọn checkpoint trên validation) và là readout mà mục 3 của
báo cáo này báo cáo. `readout = final` báo kèm làm phép thử độ bền, và **không**
được dùng để kết luận, vì nó không phải readout đã chốt.

Thống kê: McNemar chính xác hai phía ở ngưỡng 0,50, bootstrap ghép cặp 2000 lần
`seed = 12345`, Holm trên 5 thuốc. Y nguyên quy ước từ giai đoạn 1.

Lược đồ chính `L150v`. Lược đồ `L150` và `R150` báo kèm.

## Dự đoán viết trước khi chạy

Tôi dự đoán **panel thắng**, và thắng rõ, vì kiến trúc chỉ ngang mốc tuyến tính
còn mốc tuyến tính kém panel 0,0500 AP. Nếu ngược lại, tức kiến trúc hơn panel ở
từ 3 trong 5 thuốc với khoảng tin cậy loại trừ 0, thì đó là một điều bất ngờ thật
và phải báo cáo đúng như vậy, kèm việc nó bác dự đoán này.

## Quy tắc kết luận

48. Kết quả phải được báo **bất kể chiều nào**, và phải vào `SUMMARY_VI.md` cùng
    `TOM_TAT_DU_AN_de_hoi_dap.md`, kể cả khi nó làm xấu phần đóng góp của luận văn.
49. Nếu panel thắng, câu phải viết ra là: **kiến trúc tập gene không vượt được một
    panel 71 cột chú giải có sẵn trong bộ dữ liệu, dưới phép chia theo dòng.** Và
    phải kèm cảnh báo của quy tắc 30: đây là phép so về **đầu vào**, panel dùng một
    nguồn thông tin mà kiến trúc không được cấp. Không được đọc thành "kiến trúc
    được thiết kế tồi".
50. Không khớp lại mô hình nào, và phải có kiểm tra khẳng định hai bảng dự đoán
    ghép cặp đúng từng bộ gen cho mỗi fold và mỗi thuốc.
51. `readout = final` chỉ là phép thử độ bền. Nếu `final` cho kết luận khác `best`
    thì nói ra, nhưng kết luận vẫn theo `best`.
52. A12 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `arch_vs_panel_`.

# Audit A13: average precision phụ thuộc thứ tự dòng

Viết ngày 17/11/2026. **Mục này không có chốt trước, và không thể có.** Nó không
phải một thí nghiệm tôi thiết kế; nó là một lỗi do **một kiểm tra chéo của A12 bị
trượt** lật ra. Kiểm tra đó so chênh AP trong bảng kiểm định với hiệu hai AP trong
bảng gộp và thấy lệch 0,0013. Tôi không nới biên của kiểm tra để nó qua; tôi đi tìm
nguyên nhân.

Nguyên nhân: `metrics.py` có **hai** hàm tính average precision, sắp thứ tự khác
nhau (`np.argsort(-p)` không ổn định, so với `kind="mergesort"` ổn định), và AP
phụ thuộc thứ tự của những điểm **bằng nhau**, nên cả hai đều phụ thuộc thứ tự
dòng của dữ liệu vào. Lỗi có từ giai đoạn 1, vì `metrics.py` là bản sao.

Phạm vi đã đo trên **442 ô** của toàn bộ giai đoạn 2, mỗi ô tính lại theo 50 thứ
tự dòng ngẫu nhiên: mọi mô hình có điểm gần liên tục an toàn tới **0,005**, nên
không kết luận chính nào đổi; chỉ ba họ điểm gần như toàn bằng nhau bị ảnh hưởng.

Quyết định: **không sửa hai hàm cũ**, vì chúng phải giữ trùng từng chữ số với giai
đoạn 1 và phạm vi ảnh hưởng không đáng cái giá. Đã thêm
`average_precision_tie_aware` làm hàm mới, ghi rõ không phải bản sao và không phải
bản thay thế, kèm bảng độ nhạy cho mọi ô.

Chi tiết và bảng số: `../AUDIT_AP_20261117.md` và `audit_ap.csv`.

# Bổ sung A14: panel có cấu trúc tương tác mà mô hình tuyến tính bỏ sót không?

Viết ngày 17/11/2026, sau A12 và audit A13, trước khi viết một dòng code nào của
mục này.

## Tôi đã thấy gì trước khi viết mục này

Toàn bộ A6 tới A13. Nghĩa là tôi biết panel hơn pangenome 0,0500 AP, hơn kiến trúc
tập gene 0,0799 AP, và không cách nào trong ba cách của A9 cộng bốn cách của A11
cải thiện được nó.

## Mục này KHÔNG phải cái gì

A12 kết thúc bằng một câu hỏi mở: cấp panel **làm đầu vào** cho kiến trúc tập gene
thì sao. Mục này **không** trả lời câu đó. Nó trả lời câu cơ chế đứng sau nó, rẻ
hơn nhiều và trả lời được ngay: **panel có cấu trúc tương tác giữa các allele mà
một mô hình tuyến tính bỏ sót không.** Nếu không có, thì lý do để kỳ vọng một mô
hình phi tuyến, kiến trúc attention gồm trong đó, thắng trên panel là rất mỏng.
Nhưng đó là một **suy luận**, không phải một phép đo về kiến trúc, và phải nói rõ
như vậy mỗi lần nhắc tới.

## Vì sao câu hỏi này có thật

Có một cơ chế cụ thể để tương tác tồn tại, và chính A10 đã đo được nó: `blaTEM-1`
là penicillinase nên gây kháng AMP mà không gây kháng cephalosporin, còn
`blaCMY-2` là cephalosporinase nên gây kháng cả bốn beta lactam. Một mô hình tuyến
tính học được **trọng số riêng cho từng allele**, nhưng không học được **tương
tác** kiểu "mang allele X cùng allele Y thì khác mang riêng lẻ". Nếu có tương tác
thật, một mô hình cây hoặc một đặc trưng nhân sẽ bắt được.

## Bốn mô hình

| tên | nội dung |
|---|---|
| N0_lr | hồi quy logistic trên 71 cột panel, `C = 1.0`, y nguyên `P0_panel` của A7 |
| N1_lr_pairs | N0 cộng **mọi tích đôi** giữa các allele có từ 20 bộ gen mang trên tập huấn luyện trong |
| N2_forest | `RandomForestClassifier(n_estimators=500, random_state=42)` trên panel |
| N3_boost | `HistGradientBoostingClassifier(random_state=42)` trên panel |

Tất cả huấn luyện trên **tập huấn luyện trong** của fold, dự đoán fold giữ lại,
gộp dự đoán rồi mới tính chỉ số. Lược đồ chính `L150v`, đối chiếu `R150`.

## Siêu tham số: CỐ Ý KHÔNG DÒ

Mọi siêu tham số ở trên là **giá trị mặc định của thư viện**, chốt ở đây, **không
dò**. Lý do viết trước: bốn lần trước trong dự án này (A2 với A4, A6, A9, A11) việc
dò siêu tham số trên một tập chọn khoảng 110 bộ gen đều **thất bại hoặc tự bác
bỏ**. Nên lần này tôi không dò, và tôi ghi đó là **giới hạn** chứ không phải điểm
mạnh: một mô hình cây với tham số mặc định có thể dưới sức của nó.

## Chỉ số và thống kê

AP gộp cùng số ca kháng bắt được, McNemar chính xác, bootstrap ghép cặp 2000 lần
`seed = 12345`, Holm trên 5 thuốc. **AP tính bằng `average_precision_tie_aware`**,
theo quy tắc mới của audit A13, vì mô hình cây sinh ra nhiều điểm bằng nhau; AP
theo `curve_metrics` báo kèm để so với các bảng cũ.

## Dự đoán viết trước khi chạy

Tôi dự đoán **không mô hình nào thắng N0**, vì kháng thuốc do determinant thu nhận
gần như **cộng tính trong log odds**: mang determinant thì kháng, và mang hai cái
thì vẫn kháng. Nếu một mô hình cây thắng rõ thì đó là điều bất ngờ thật và phải
báo cáo kèm việc nó bác dự đoán này.

## Quy tắc kết luận

53. Một mô hình chỉ được gọi là thắng nếu chênh AP trung bình dương **và** khoảng
    tin cậy loại trừ 0 ở từ 3 trong 5 thuốc trên `L150v`, **và** số ca kháng bắt
    được không giảm ở thuốc nào.
54. Nếu không mô hình nào đạt, phải viết ra: **panel không có cấu trúc tương tác
    đủ lớn để một mô hình phi tuyến với tham số mặc định tìm thấy**, kèm giới hạn
    rằng tham số không được dò.
55. Kết quả này **không** được trình bày như một phép đo về kiến trúc tập gene.
    Câu hỏi của A12 vẫn mở.
56. A14 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `nonlinear_`.

# Bổ sung A15: cấp panel LÀM ĐẦU VÀO cho kiến trúc tập gene

Viết ngày 17/11/2026, sau A14, trước khi viết một dòng code nào của mục này. Đây
là câu hỏi mà A12 để mở và mục 11 gọi là việc đáng làm nhất còn lại về phía kiến
trúc.

## Tôi đã thấy gì trước khi viết mục này

Toàn bộ A6 tới A14. Và trước khi viết mục này tôi đã đo ba con số **không dùng
nhãn kháng thuốc để chọn gì cả**, chỉ để biết thí nghiệm có khả thi:

- **919 trong 1.167 bộ gen mang không allele nào** trong panel 71 cột.
- Nhưng **93 tới 99 phần trăm ca kháng của từng thuốc thì có mang** ít nhất một
  allele (AMP 187/199, AUG 137/139, AXO 70/71, CHL 117/126, FOX 69/71).
- Panel sinh ra tập có kích thước trung vị 0, lớn nhất 16.

Con số đầu gần như làm tôi bỏ thí nghiệm, vì một mô hình pooling trên tập mà 79%
dữ liệu có tập rỗng thì vô nghĩa. Con số thứ hai cứu nó: nhánh tập hợp hoạt động
đúng trên gần như toàn bộ **ca dương**, và 919 bộ gen tập rỗng thì gần hết là ca
nhạy, nơi mô hình chỉ cần tiếp tục trả lời "nhạy".

Tôi **chưa** chạy kiến trúc trên panel lần nào.

## Hai sai lệch bắt buộc, khai báo trước

1. **Thêm một cột mốc `no_determinant`**, bằng 1 khi bộ gen không mang allele nào.
   **Bắt buộc**, vì `pool` của kiến trúc là softmax hoặc trung bình trên các thành
   viên của tập, và cả hai **không định nghĩa được trên tập rỗng**; không có cột
   này thì 919 bộ gen cho `NaN`. Panel vào kiến trúc vì vậy có **72 cột**, trong
   khi `P0_panel` của A7 có 71. Hồi quy logistic **không cần** cột này vì hệ số
   chặn của nó đã xử lý một hàng toàn 0. Nghĩa là kiến trúc được cấp **một đặc
   trưng nhiều hơn**, tức sai lệch này **có lợi cho kiến trúc**, không có hại.
2. **Từ vựng là mọi cột panel có `std > 0` trên tập huấn luyện trong**, không phải
   dải 1% tới 99% như giai đoạn 1. Lý do: dải đó dùng để bỏ cột gần lõi và cột
   singleton của Roary; trên một panel 71 determinant thì **chính các allele hiếm
   là tín hiệu**, bỏ chúng đi là bỏ mất đề bài.

Mọi thứ còn lại **giữ nguyên giai đoạn 1 từng con số**: `EMBED_DIM = 64`, 200
epoch, batch 32, Adam `lr = 1e-3`, `weight_decay = 1e-3` chỉ trên đường rộng, hai
readout `best` và `final`, `seed = 42`. Mô hình dùng **đúng lớp `GeneSetModel`**
của giai đoạn 1, không sửa một dòng nào; cái duy nhất đổi là ma trận đầu vào.

## Chạy cả năm bậc, không chọn bậc

Chạy đủ `G0_mean`, `G1_attn`, `G2_wide`, `G3_wide_attn`, `A1_shuffle`. Báo cáo
**cả năm**. Nếu chỉ báo bậc tốt nhất thì đó lại là winner's curse, lần thứ năm.

`A1_shuffle` là đối chứng then chốt ở đây: nó giữ đám mây nhúng nhưng hoán vị xem
allele nào sở hữu vector nào. Nếu nhánh tập hợp có giúp mà `A1_shuffle` cũng giúp
bằng thế, thì phần giúp là **thêm dung lượng**, không phải **biết allele nào là
allele nào**.

Và `G2_wide` trên panel gần như **chính là hồi quy logistic trên panel**, chỉ khác
bộ tối ưu. Nên khoảng cách giữa `G2_wide` và `P0_panel` là một phép đo trực tiếp
xem bao nhiêu phần chênh lệch chỉ là chuyện tối ưu hoá, chứ không phải chuyện kiến
trúc. Đây là thông tin mà A12 không có.

## Hai phép so

- **E1, `G3_wide_attn` so với `P0_panel`.** Kiến trúc trên panel có hơn hồi quy
  logistic trên panel không. Đây là phép so đúng về kiến trúc mà A12 để mở.
- **E2, `G1_attn` so với `G0_mean`.** Attention có hơn pooling đều, trên cùng
  nhánh tập hợp, cùng đầu vào, không có đường rộng. Đây là phép so nội bộ sạch
  nhất, và nó không dính gì tới hồi quy logistic.

Lược đồ chính `L150v`. McNemar chính xác, bootstrap ghép cặp 2000 lần
`seed = 12345`, Holm trên 5 thuốc. AP báo bằng **cả hai** hàm, theo quy tắc của
audit A13.

## Dự đoán viết trước khi chạy

Tôi dự đoán **parity hoặc kém một chút**, vì A14 không tìm thấy cấu trúc tương tác
nào trên panel cho một mô hình phi tuyến khai thác. Nhưng attention là một dạng
hàm khác với cây, và trên 248 bộ gen mang allele thì kích thước tập là 1 tới 16,
đủ để một phép trọng số hoá có chỗ hoạt động. Nên đây là một phép kiểm thật, không
phải thủ tục.

## Quy tắc kết luận

57. Kiến trúc chỉ được gọi là thắng nếu chênh AP trung bình dương **và** khoảng tin
    cậy loại trừ 0 ở từ 3 trong 5 thuốc trên `L150v`, **và** số ca kháng bắt được
    không giảm ở thuốc nào.
58. **Báo cả năm bậc.** Không được báo riêng bậc tốt nhất.
59. Nếu `A1_shuffle` ăn bằng `G3_wide_attn` thì mọi phần lợi của nhánh tập hợp phải
    báo cáo là hiệu ứng **dung lượng**, không phải hiệu ứng danh tính allele.
60. Nếu kiến trúc không thắng, câu phải viết ra là: **kiến trúc tập gene không vượt
    hồi quy logistic kể cả khi được cấp đúng đầu vào tốt**, và khi đó đóng góp về
    kiến trúc của dự án là parity trên **cả hai** đầu vào. Phải vào `SUMMARY_VI.md`
    và `TOM_TAT_DU_AN_de_hoi_dap.md`.
61. Khoảng cách `G2_wide` so với `P0_panel` phải báo riêng, và phải gọi đúng tên:
    đó là chênh lệch do **bộ tối ưu và số epoch**, không phải do kiến trúc.
62. A15 không ghi đè tệp nào đã có. Mọi tệp mới mang tiền tố `panelarch_`.

## A15, tinh chỉnh sai lệch 1, ghi lại vì phép canh của chính nó đã bắt lỗi

Khi viết code tôi dựng cột mốc **một lần cho toàn cohort**, đúng như câu chữ của
sai lệch 1. Phép canh trong `prepare_fold` (nếu còn bộ gen nào có tập rỗng thì
dừng) **đã bắt lỗi ngay ở fold 1**: 1 bộ gen vẫn có tập rỗng. Nguyên nhân: một
allele mà chỉ bộ gen bị giữ lại mang, còn không bộ gen huấn luyện nào mang, thì bị
loại khỏi từ vựng của fold đó theo sai lệch 2, và bộ gen ấy còn lại tập rỗng dù nó
**có** mang determinant.

Nên cột mốc phải có nghĩa là "không mang gì **trong từ vựng của fold này**", tức
nó là một lượng **theo từng fold**, không phải một cột toàn cục. Đã sửa đúng vậy,
và cột mốc luôn được giữ trong từ vựng bất kể phương sai của nó.

Hệ quả về số: từ vựng mỗi fold là **60 tới 67 cột**, gồm cột mốc, chứ không phải
72 như câu chữ ban đầu, vì allele không có phương sai trên tập huấn luyện trong bị
loại. Kích thước tập là **1 tới 16**, trung vị 1.

Tôi ghi mục này ra vì nó là một sai sót của tôi mà một phép canh viết sẵn đã chặn,
và vì nó đổi một con số trong kế hoạch.

# Bổ sung A16: kết luận panel có bền với mức phân cụm và hạt giống khác không?

Viết ngày 17/11/2026, sau A15, trước khi viết một dòng code nào của mục này.

## Tôi đã thấy gì, và vì sao mục này tồn tại

Tôi đã thấy toàn bộ A6 tới A15. Kết luận quan trọng nhất của đêm nay là C1 và C2
của A7: panel hơn pangenome `+0,0500` AP, và nhồi pangenome vào panel thì xấu đi
`0,0400`. Kết luận đó đã chịu được ba phép tấn công của A9 và một bảng độ nhạy về
cách tính AP của audit A13.

Nhưng nó vẫn đứng trên **một mức phân cụm** (`cluster_K150`) và **một hạt giống**
(`seed = 42` cho phép chia trong). Giới hạn 1 và giới hạn 2 của báo cáo này đã nói
sẵn điều đó về toàn bộ dự án. Mục này kiểm chính kết luận quan trọng nhất ở hai
chiều đó, vì nếu nó đổ thì nhiều mục khác phải viết lại.

## Thiết kế

Chạy lại **đúng** `run_panel.py`, không sửa một dòng logic nào, ở hai điều kiện
mới:

1. **Mức phân cụm mịn hơn**, lược đồ `L300` và `R300`. Fold đã có sẵn trong
   `folds.csv` từ giai đoạn 2, không dựng lại. `cluster_K300` nhẹ hơn `K150` (237
   cụm một thành viên), nên đây là một phép chia theo dòng **dễ hơn**; nếu khoảng
   cách panel so với pangenome **co lại** ở đó thì đó là điều dự đoán được, và
   phải nói ra.
2. **Hạt giống khác cho phép chia trong**, `seed = 7` thay cho 42, trên `L150v` và
   `R150`. Chỉ đổi phép chia train trong so với validation trong; phân fold ngoài
   **không đổi**, nên tập giữ lại vẫn y nguyên.

Để làm được điều 2 phải thêm một tham số `--seed` vào `run_panel.py`. Đây là một
thay đổi **chỉ thêm tham số**, giá trị mặc định vẫn 42, nên mọi con số đã báo tái
lập y nguyên. Có kiểm tra khẳng định mặc định không đổi.

## Dự đoán viết trước khi chạy

- Trên `L300`: tôi dự đoán **C1 vẫn dương nhưng nhỏ hơn** `+0,0500`, vì phép chia
  mịn hơn thì dễ hơn, nên mọi đầu vào đều khá lên và khoảng cách co lại. Dự đoán
  này có thể sai.
- Với `seed = 7`: tôi dự đoán **gần như không đổi**, vì phép chia trong chỉ quyết
  định 15% dữ liệu huấn luyện bị giữ làm validation, mà hồi quy logistic ở đây
  không dùng validation để chọn gì cả.

## Quy tắc kết luận

63. Kết luận C1 được gọi là **bền** nếu chênh AP trung bình vẫn **dương** ở cả bốn
    điều kiện (`L150v`, `R150` đã có, cộng `L300` và `seed = 7`).
64. Kết luận C2 được gọi là **bền** nếu chênh AP trung bình vẫn **không dương** ở
    cả bốn điều kiện.
65. Nếu một điều kiện nào đó đảo dấu, phải nói ra ngay trong kết luận Bốn của
    `SUMMARY_VI.md`, không để ở phần giới hạn cuối bài.
66. A16 **không ghi đè** `panel_*.csv` của A7. Tệp của `L300 R300` mang hậu tố
    lược đồ, tệp của hạt giống khác mang hậu tố hạt giống.
