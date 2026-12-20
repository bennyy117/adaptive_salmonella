# Kế hoạch thí nghiệm toán tử readout — chốt trước khi chạy

Ngày chốt: 14/11/2026. Viết trước khi chạy bất kỳ lượt 200 epoch nào.
Kết quả chính của GR1 trong `results/gr1_gcn/` **không bị thay thế** bởi thí nghiệm này.

## 1. Cơ sở: lỗi đã đo được, không phải phỏng đoán

Số liệu lấy từ `code/gr1_readout/measure_collapse.py` trên đúng graph và checkpoint đang có.

| Đại lượng | Giá trị đo |
| --- | --- |
| Số protein trong vũ trụ node | 810 |
| Số node mỗi graph | min 663, median 744, max 757 |
| Protein hiện diện ở ≥95% genome | 660 |
| Protein thực sự biến thiên (5–95%) | 100 |
| Hiệu đối xứng giữa hai genome \|V_G Δ V_G'\| | mean 27,9 (median 26, p95 53) |
| **Hệ số co của mean pooling đều** ρ = E\|Δ\| / E n_G | **0,0376** |
| Đo trên checkpoint AMP: mean ‖ε_G‖ / ‖μ‖ của vector pooled 128 chiều | **0,0272** |
| Đo trên checkpoint CHL | 0,0311 |
| Đơn vị ẩn của head chết với **toàn bộ** 1.167 graph (AMP / CHL) | 41/64 và 38/64 |
| Đơn vị có trọng số đầu ra dương mà còn hoạt động | 0 ở cả 5 thuốc |
| Xác suất lớn nhất head có thể sinh ra trên toàn cohort (AMP / CHL) | 0,5234 / 0,4344 |

## 2. Dẫn giải

Gọi V là tập 810 protein, V_G tập protein hiện diện trong genome G, n_G = |V_G|,
h_i^G là embedding node sau hai lớp GCN. Readout hiện tại là trung bình đều

    R(G) = (1/n_G) Σ_{i∈V_G} h_i^G .

Viết h_i^G = m_i + δ_i^G với m_i là embedding trung bình của protein i trên toàn
quần thể. Với hai genome G, G' có phần chung C = V_G ∩ V_G':

    R(G) − R(G') ≈ (1/n) [ Σ_{i∈V_G\C} m_i − Σ_{i∈V_G'\C} m_i ] + O(δ)
    ⇒ ‖R(G) − R(G')‖ ≲ (|V_G Δ V_G'| / n_G) · max_i ‖m_i‖ = ρ · max_i ‖m_i‖ .

Tức readout **co** thành phần phân biệt lại ρ = 0,0376 lần. Đo thực tế cho 0,027,
khớp với dự đoán.

Hệ quả lên head f(R) = w₂ᵀ ReLU(W₁R + b₁) + b₂. Khai triển quanh μ = E[R]:

    f(μ + ε) = f(μ) + w₂ᵀ D_μ W₁ ε + o(‖ε‖),   D_μ = diag(1[W₁μ + b₁ > 0]).

Khi ‖ε‖ ≈ 0,03‖μ‖, không một pre-activation nào đổi dấu, nên **D_μ là hằng số**
trên toàn bộ dữ liệu: head suy biến thành một hàm affine. Những đơn vị ReLU có
W₁μ + b₁ < 0 nhận gradient **đúng bằng 0** nên không bao giờ sống lại (không có
weight decay). Đo được 41/64 đơn vị như vậy, và 22 đơn vị mang trọng số dương
đều nằm trong nhóm chết. Vì activation sau ReLU không âm, logit ≤ b₂, nên

    P(kháng | G) ≤ sigmoid(b₂)  với mọi G.

Với CHL là 0,4661 và FOX là 0,4616, cả hai **dưới 0,5**, nên hai mô hình này
không thể trả lời "kháng" cho bất kỳ genome nào trong cohort. Đây là lý do toán
học của hiện tượng "dự đoán toàn nhãn 0", không phải do thiếu epoch hay mất cân
bằng lớp.

Adam không sửa được chỗ này: Adam chuẩn hóa độ lớn gradient theo từng tham số,
nhưng gradient của một đơn vị ReLU đã chết bằng 0 tuyệt đối, nên bước cập nhật
cũng bằng 0. Vị trí của đám mây dữ liệu so với các siêu phẳng W₁·+b₁ là thứ phải
đổi, và đó là việc của phép chuẩn hóa readout.

## 3. Ba thay đổi công thức được thử, mỗi cái một lý do riêng

**(A) Chuẩn hóa readout.** Chèn BatchNorm1d ngay sau phép pooling:
R ↦ (R − μ̂_train) / σ̂_train theo từng chiều. Đây là một phép affine khả nghịch
nên **không thêm một bit thông tin nào**; nó chỉ bỏ μ, thứ ghim mọi ReLU vào một
mẫu dấu cố định, và đưa ε về phương sai đơn vị. Thống kê chạy chỉ tích lũy từ
batch huấn luyện, nên không rò rỉ validation hay test.
Dự đoán kiểm chứng được: số đơn vị chết giảm mạnh, và nếu F1 tăng khi thông tin
đầu vào không đổi thì nguyên nhân thất bại đúng là điều kiện số của readout.

**(B) Readout nhiều moment.** Dùng [mean, std, max] thay vì chỉ mean. Trung bình
là moment bậc một; theo định lý về sức mạnh biểu diễn của GNN (Xu và cộng sự,
ICLR 2019), readout trung bình **không đơn ánh trên multiset** nên không phân
biệt được hai multiset cùng trung bình, mà ở đây mọi genome gần như cùng trung
bình do dùng chung 96% node. Một protein hiếm có bậc đặc trưng chỉ góp 1/744 vào
trung bình nhưng có thể chi phối max.

**(C) Pooling theo lượng tin.** Thay trọng số đều 1/n_G bằng
w_i = p_i(1 − p_i), với p_i là tần suất hiện diện của protein i **chỉ trên
genome train**, tức phương sai Bernoulli của biến chỉ báo hiện diện. Protein có
mặt ở mọi genome được trọng số 0 vì nó không mang thông tin phân biệt nào.
Hệ số co mới là ρ_w = E Σ_{i∈Δ} w_i / E Σ_{i∈V_G} w_i. Đo trên dữ liệu:

    ρ = 0,0376  →  ρ_w = 0,2915      khuếch đại 7,7 lần

88 protein biến thiên chiếm 73,8% tổng trọng số, 672 protein gần lõi chỉ còn
25,2%. Trọng số này **không dùng nhãn**, chỉ dùng tần suất hiện diện trên train.
Phải khai báo rõ: nó dùng định danh protein, nên về mặt thông tin nó cùng họ với
pilot protein ID ngày 08/11.

**(D) Ngưỡng quyết định.** Ngưỡng 0,5 là quy tắc Bayes cho mất mát 0–1, sai khi
tỷ lệ kháng là 6–17% và bỏ sót một ca kháng đắt hơn một báo động giả. Quy tắc
Bayes nhạy chi phí là: báo kháng khi p/(1−p) > c_ME/c_VME. Mọi bảng trong thí
nghiệm này báo **đồng thời** tại 0,5 và tại ngưỡng bằng tỷ lệ kháng của train,
để mức tăng do công thức không bị lẫn với mức tăng do ngưỡng.

## 4. Thang thí nghiệm, chốt trước

| Mã | Readout | Chuẩn hóa | Trọng số node | Cạnh |
| --- | --- | --- | --- | --- |
| M0_native | mean | không | đều | có |
| M1_norm | mean | có | đều | có |
| M2_moments | mean, std, max | có | đều | có |
| M3_weighted | wmean, wstd, max | có | Bernoulli | có |
| A1_M2_noedge | mean, std, max | có | đều | **A = I** |
| A2_M3_noedge | wmean, wstd, max | có | Bernoulli | **A = I** |

Hai rung A là phép loại trừ quyết định: nếu bỏ hết cạnh mà kết quả không giảm,
thì phần tăng **không đến từ graph**, và phải nói đúng như vậy.

Mốc so sánh trung thực: hồi quy logistic trên vector hiện diện protein, cùng
split, đã có sẵn cho AMP ở validation với F1 0,8947. Thí nghiệm này tính lại mốc
đó cho cả 5 thuốc.

## 5. Quy tắc cố định trước khi chạy

1. Backbone, split 816/117/234, Adam lr 0,001, batch 32, 200 epoch, seed 42 giữ
   nguyên. Rung M0 đã được test chứng minh nạp checkpoint gốc cho ra đúng logit
   của mô hình native (`code/gr1_readout/test_readout.py`).
2. Checkpoint chọn theo **validation BCE không trọng số** thấp nhất, đúng quy
   ước cũ.
3. Mọi so sánh giữa các rung đọc trên **validation**. Không nhìn test.
4. Cấu hình đem đánh giá test là cấu hình có validation BCE trung bình thấp nhất
   trên 5 thuốc, chọn **một lần**, và test chỉ chạy một lượt sau đó.
5. Không điều chỉnh epoch, learning rate hay ngưỡng theo điểm test.
6. Nếu một rung tăng F1 tại 0,5 nhưng giảm average precision, ghi rõ là hiệu ứng
   ngưỡng chứ không phải biểu diễn tốt hơn.
