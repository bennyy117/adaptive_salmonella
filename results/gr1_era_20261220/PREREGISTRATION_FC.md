# Chốt trước, đợt FC (20/12/2026): cần bao nhiêu bộ gen có nhãn thì phép soát mới thấy

## Câu hỏi

Đêm thứ ba mươi hai chốt rằng danh mục phải soát **trên chính quần thể sẽ áp dụng**, và việc ấy đưa quy trình từ 79 xuống 56 ô sai còn lại. Câu kế tiếp
là câu thực dụng nhất của cả dự án: **phải có bao nhiêu bộ gen có nhãn của quần thể ấy thì phép soát mới ăn**.

Có một đầu mối sẵn. Toàn bộ phần lãi của phép soát ngoài nằm ở việc bỏ **(AXO, blaHERA)**. Phép soát chỉ dám bỏ một cặp khi có **ít nhất `N_MIN` bằng 10**
bộ gen mang **một mình** họ gene ấy. Ở toàn cohort ngoài có đúng **23** bộ gen như thế trên 2.518, tức 0,91 phần trăm. Vậy câu hỏi quy về: bốc bao nhiêu
bộ gen thì gom đủ mười.

## Định nghĩa, chốt trước khi chạy

- **Bốc mẫu cỡ N**: lấy ngẫu nhiên không hoàn lại N bộ gen từ 2.518 bộ gen của cohort ngoài, hạt giống cố định, 50 lần bốc độc lập cho mỗi N.
- **Phép soát**: `K.revise(K.audit(Xe.loc[mẫu], Ye.loc[mẫu], K.CN.FAM_DRUG), K.CN.FAM_DRUG)`, đúng thủ tục các đêm trước.
- **Thấy cặp (AXO, blaHERA)**: danh mục sau khi soát **không còn** blaHERA trong danh sách của AXO.
- **Tỉ lệ thấy ở cỡ N**: số lần bốc mà phép soát thấy, chia cho 50.
- **N50**, **N90**: cỡ nhỏ nhất trong các cỡ đã thử mà tỉ lệ thấy đạt từ 0,50 và từ 0,90.
- **Các cỡ thử**: 100, 200, 400, 600, 800, 1000, 1200, 1500, 1800, 2100, 2400.
- **Kỳ vọng nhị thức**: xác suất một mẫu cỡ N chứa từ 10 bộ gen trở lên trong số 23 bộ gen mang blaHERA một mình, tính bằng phân phối siêu bội với tham
  số (2518, 23, N).

## Luật đọc, chốt trước khi chạy

- Phép so chính là tỉ lệ thấy theo N, không phải hiệu năng. Đợt FD mới hỏi hiệu năng.
- Đường kỳ vọng nhị thức là mô hình "chỉ do hiếm"; lệch khỏi nó nghĩa là còn cơ chế khác.

## Luật rỗng

Mỗi cỡ cần đủ 50 lần bốc. Phát biểu về N50 hay N90 chỉ tính là phép thử nếu tỉ lệ thấy thật sự vượt ngưỡng ở một cỡ nào đó trong dải đã thử; nếu không
thì ghi "không phải phép thử" và báo cáo tỉ lệ cao nhất đạt được.

## Dự đoán

1. **FC1 (tin 70)**: N50 **trên 1.000** bộ gen.
2. **FC2 (tin 65)**: N90 **trên 1.500** bộ gen.
3. **FC3 (tin 60)**: Tỉ lệ thấy ở N bằng 500 (nội suy giữa 400 và 600) **dưới 0,10**.
4. **FC4 (tin 55)**: Đường thật bám đường siêu bội trong vòng **0,10** ở **mọi** cỡ đã thử, tức chuyện này thuần túy do hiếm.

## Không được nói gì

- Không được nói một phòng thí nghiệm "cần N bộ gen" nói chung; con số này là của riêng cặp blaHERA trong cohort này.
- Không được suy ra cho cohort nội bộ, nơi cặp đáng bỏ là một cặp khác.
- Không được dùng kết quả này để đổi ngưỡng `N_MIN`; đổi ngưỡng là một quyết định khác và chưa đo.
