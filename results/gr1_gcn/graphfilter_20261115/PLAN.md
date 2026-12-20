# Lọc tín hiệu hiện diện trên graph protein — kế hoạch chốt trước khi chạy

Ngày chốt: 15/11/2026, viết trước khi chạy lượt nào. Không thay kết quả chính trong
`results/gr1_gcn/`, cũng không thay thí nghiệm readout ngày 14/11.

## 1. Câu hỏi

Thí nghiệm readout đã sửa được lỗi của toán tử đọc graph, nhưng mô hình vẫn chỉ
vượt mốc hồi quy logistic trên vector hiện diện protein ở hai trong năm thuốc.
Vì vậy câu hỏi đúng cần trả lời không còn là "GCN có chạy được không", mà là:

> **Graph tương tác protein STRING có mang thông tin dự đoán nào vượt ra ngoài
> việc gene nào có mặt hay không?**

Mọi thí nghiệm graph trước đây của dự án đều chạy trên **graph mẫu**, tức đồ thị
nối genome với genome theo độ giống nhau. Chương lý thuyết đã chứng minh graph đó
bị dòng clonal chi phối nên không thể thêm thông tin. **Graph protein là một đối
tượng khác hẳn**: node là protein, không phải genome, nên lập luận đó không áp
dụng, và câu hỏi còn mở.

## 2. Công thức

Gọi x_G ∈ {0,1}^810 là vector hiện diện protein của genome G, A là adjacency của
graph STRING trên đúng 810 protein đó, và

    Ŝ = D^{-1/2}(A + I)D^{-1/2},   D = diag((A + I)·1)

là toán tử GCN chuẩn, **cố định và dùng chung cho mọi genome**. Đặc trưng bậc k là

    φ_k(G) = Ŝ^k x_G .

Trên đặc trưng đó chạy một hồi quy logistic duy nhất. Hai tính chất làm thí nghiệm
này sạch:

1. **k = 0 cho lại đúng mốc hiện có.** φ_0 = x, nên k = 0 là hồi quy logistic trên
   vector hiện diện. Mọi so sánh vì thế là so với chính mốc trung thực, không phải
   với một baseline yếu.
2. **Số tham số không đổi theo k.** Mọi bậc đều cho 810 đặc trưng, nên nếu k > 0
   thắng thì không thể quy cho tăng capacity.

Cơ sở của giả thuyết: đây là bộ lọc thông thấp trên graph, dạng đã biết dưới tên
Simplified Graph Convolution. Tối thiểu hóa BCE(w) + λ·wᵀLw với L là Laplacian
tương đương đổi biến w = (I + λL)^{-1/2}v rồi phạt ‖v‖², tức **một tiên nghiệm
rằng hai protein có tương tác thì có hệ số gần nhau**. Về sinh học, determinant
kháng thuốc đi theo cassette và operon, nên sự hiện diện của một gene đơn lẻ là
chỉ báo nhiễu của việc tế bào có cơ chế đó; làm trơn trên lân cận tương tác gộp
bằng chứng lại, đổi một chút chệch để lấy giảm phương sai. Với 816 mẫu train và
810 đặc trưng, phương sai là thành phần chi phối, nên một tiên nghiệm đúng phải
thắng.

## 3. Phép đối chứng quyết định

Một bộ lọc thông thấp bất kỳ cũng giảm phương sai, nên nếu chỉ thấy k > 0 thắng
k = 0 thì **chưa** kết luận được là nhờ sinh học. Vì vậy chạy thêm:

- **Null bảo toàn bậc.** Hoán vị cạnh graph STRING bằng double edge swap, giữ
  nguyên dãy bậc của mọi node, 20 lần, rồi lặp lại đúng pipeline. Nếu graph thật
  không thắng được phân phối null này thì mức tăng chỉ là làm trơn, không phải
  topology sinh học.
- **Null cùng mật độ.** Một graph Erdos Renyi cùng số cạnh.

Giá trị p thực nghiệm là tỷ lệ null đạt mức tăng bằng hoặc hơn graph thật.

## 4. Giao thức đánh giá, chốt trước

1. **Chọn k bằng lặp cross validation chỉ trong tập train.** 5 fold phân tầng lặp
   5 lần, tức 25 fold, chỉ trên 816 mẫu train. Validation và test **không tham gia
   việc chọn**. Lý do: validation chỉ có 7 đến 20 mẫu dương nên quá nhiễu để chọn
   siêu tham số, và nó đã bị dùng để chọn checkpoint ở các thí nghiệm trước.
2. **Thống kê.** Với từng thuốc, so ΔAP và ΔF1 theo từng fold giữa k và k = 0, dùng
   t-test ghép cặp và Wilcoxon, rồi hiệu chỉnh Holm trên năm thuốc. Đây đúng giao
   thức mà Direction Y và Y2 của dự án đã dùng.
3. **Kiểm trên validation.** Sau khi k đã chốt bằng train, báo kết quả validation
   như một phép kiểm độc lập, không dùng nó để chọn lại.
4. **Test đúng một lượt**, chỉ cho cấu hình đã chốt.
5. Hồi quy logistic giữ đúng cấu hình của mốc đã công bố: L2, C = 1, liblinear,
   seed 42, không trọng số lớp, bỏ cột không đổi trên train. **Không dò C.**
6. Mọi bảng báo đồng thời ngưỡng 0,5 và ngưỡng bằng tỷ lệ kháng của train.
7. Đặc trưng được z score bằng thống kê của train. Vì phép này đổi thang của k = 0
   so với bản nhị phân thô, cả hai bản của k = 0 đều được báo, và bản z score là
   bản dùng để so khớp với k > 0.

## 5. Điều sẽ không được nói

- Nếu k > 0 thắng k = 0 nhưng không thắng null bảo toàn bậc, kết luận phải là
  "làm trơn giúp, topology chưa chứng minh được".
- Thắng trên một cohort gần như một dòng không phải bằng chứng tổng quát hóa sang
  serovar hay dòng mới.
- Graph protein chỉ phủ 810 trong số protein của genome, suy ra từ 812 trong 18.125
  cột gene, nên mọi kết luận giới hạn trong phần đã map đó.

---

# Phụ lục A, chốt lúc 15/11/2026 sau lượt thăm dò bậc k

## A.1 Điều đã thấy ở lượt đầu

Với graph STRING dùng toàn bộ cạnh, không trọng số, lặp 5 lần 5 fold chỉ trong
train: k = 1 cho ΔAP trung bình **+0,0196** trên năm thuốc. Chỉ **AMP** sống sót
hiệu chỉnh Holm (ΔAP +0,0413, p 0,0046, Holm 0,0231). AXO có ΔAP +0,0511 nhưng
Holm 0,1577. Mean AP theo bậc: k0 0,6913; k1 0,7109; k2 0,7107; k3 0,7026.

Kết luận tạm: làm trơn một bước có ích nhẹ, nhưng chưa đủ để nói graph mang thông
tin. Một nguyên nhân khả dĩ đã nhìn ra được: graph hiện dùng **toàn bộ** cạnh của
bản STRING, tức 19.461 cạnh trên 810 node, bậc trung bình 48. Rất nhiều cạnh đó là
textmining điểm thấp, nên lân cận bị nhòe và tiên nghiệm bị pha loãng.

## A.2 Không gian toán tử được khai báo, cố định trước khi chạy

| Trục | Các giá trị |
| --- | --- |
| Ngưỡng tin cậy STRING θ | 0, 400, 700, 900 trên `combined_score` |
| Trọng số cạnh | không trọng số, hoặc dùng chính combined_score |
| Bậc k | 1, 2 |
| Dạng đặc trưng | chỉ Ŝ^k x, hoặc ghép [x, Ŝ^k x] |

Tổng 32 cấu hình. Ngưỡng 700 là mức high confidence tiêu chuẩn của STRING, và một
pilot cũ của dự án từng dùng đúng mức đó.

## A.3 Hai giao thức, để mức tăng không phải winner's curse

Dự án đã ghi lại một trường hợp winner's curse: chọn gene trên toàn dữ liệu cho
mức tăng rõ, nhưng chọn đúng cách trong từng fold thì mức tăng bốc hơi, p 0,30.
Để không lặp lại, đợt này báo **hai** con số khác nhau về bản chất:

1. **Tốt nhất trong 32 cấu hình**, chọn bằng mean AP của lặp CV trong train. Con số
   này **có** thiên lệch chọn lọc, và bảng đầy đủ 32 dòng được công bố kèm, không
   chỉ dòng thắng.
2. **Cross validation lồng nhau.** Vòng ngoài 5 fold lặp 5 lần trong train; trong
   mỗi fold ngoài, cấu hình được chọn lại **chỉ bằng** 3 fold trong của phần train
   của fold ngoài đó, rồi mới đánh giá trên phần giữ lại. Con số này đo **toàn bộ
   quy trình chọn rồi khớp**, nên không bị thiên lệch chọn lọc. Đây là con số dùng
   để kết luận.

Nếu con số lồng nhau không vượt k = 0 thì phải viết là quy trình không cải thiện,
bất kể dòng thắng ở bảng 32 cấu hình trông đẹp thế nào.

## A.4 Đối chứng topology, chạy trên cấu hình thắng

**50 lần** hoán vị cạnh bảo toàn bậc trên đúng graph đã lọc theo θ của cấu hình
thắng, rồi lặp lại toàn bộ pipeline. Thống kê so sánh là ΔAP trung bình trên năm
thuốc. Giá trị p thực nghiệm là (số null đạt bằng hoặc hơn graph thật, cộng 1) chia
51. Nếu graph thật không vượt phân phối null thì kết luận là "làm trơn giúp,
topology chưa chứng minh được", không được nói graph protein mang thông tin sinh
học.

## A.5 Thứ tự công bố

Validation chỉ được xem sau khi cả A.3 và A.4 đã xong, và chỉ như một phép kiểm độc
lập. Test chạy **đúng một lượt** cho cấu hình đã chốt, sau cùng.

---

# Phụ lục B, chốt lúc 15/11/2026, trước khi chạy

## B.1 Câu hỏi

Toàn bộ nhánh GCN chỉ dùng **812 trong 18.125 cột gene**, tức 4,5%, vì chỉ số đó
ánh xạ được vào protein STRING. README của dự án ghi đây là việc phải giải quyết
trước khi kết luận gì về kiến trúc. Một readout chẩn đoán ngày 07/11 còn cho thấy
nhóm gene **chưa** map có average precision **0,8614 đến 0,9430**, cao hơn nhóm đã
map **0,7151 đến 0,8143**. Nếu đúng thì giới hạn chính của nhánh này là **độ phủ
đầu vào**, không phải kiến trúc.

Câu hỏi: **mất bao nhiêu khi giới hạn đầu vào ở 810 protein đã map?**

## B.2 Ba tập đặc trưng, cùng một giao thức

| Mã | Đặc trưng | Số cột |
| --- | --- | --- |
| `mapped810` | hiện diện 810 protein đã map, tức đầu vào của nhánh GCN | 810 |
| `all18125` | hiện diện toàn bộ cột accessory gốc | 18.125 |
| `unmapped` | phần bù, các cột không ánh xạ được | 18.125 trừ số cột đã map |

Cùng một hồi quy logistic L2 C = 1 liblinear seed 42 không trọng số lớp, cùng lặp
5 lần 5 fold chỉ trong train, cùng cách báo hai ngưỡng. **Không dò siêu tham số**,
vì mục đích là đo độ phủ chứ không phải tìm mô hình tốt nhất.

## B.3 Phép thử ghép, nếu B.2 cho thấy độ phủ là giới hạn

`hybrid` ghép đặc trưng đã lọc trên graph của phần đã map với hiện diện thô của
phần chưa map. Diễn giải: dùng tiên nghiệm graph ở nơi có graph, và dùng hiện diện
trần ở nơi không có. Đây là một cấu hình **thêm vào** không gian tìm kiếm, nên nếu
nó thắng thì vẫn phải qua đúng hai giao thức ở phụ lục A mục A.3 và phép đối chứng
hoán vị cạnh ở A.4 trước khi được gọi là cải tiến.

## B.4 Điều sẽ không được nói

- `all18125` thắng `mapped810` **không** phải bằng chứng cho bất cứ kiến trúc nào.
  Nó chỉ đo cái giá của việc cắt đầu vào, và cái giá đó thuộc về bước ánh xạ chứ
  không thuộc về toán tử readout hay graph.
- Mọi số vẫn nằm trong một cohort gần như một dòng, trên một split duy nhất.
