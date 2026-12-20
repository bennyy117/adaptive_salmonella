# Chốt trước, đợt DI: nếu được huấn luyện trên cohort có các beta lactamase hiếm thì chỗ cắt có chữa được không (09/12/2026, đêm thứ hai mươi hai)

## Chuyện gì đang treo

Đợt DE (phần làm sau) tìm ra rằng mô hình hỏng ở **họ cơ chế hiếm trong tập huấn luyện**: 43 trên 50 ca kháng AMP mang họ danh mục hiếm có điểm dưới 0,5,
và hai họ ấy là `blaHERA` (1 bộ gen huấn luyện) và `blaCTX M` (2). Nếu đúng là độ hiếm, thì huấn luyện trên một cohort **có** các họ ấy phải chữa được. Đó
là lý lẽ cuối cùng còn lại cho mô hình học so với bảng tra, nên đáng thử ngay trong đêm.

## Những gì em đã biết trước khi chạy

- Mọi con số của đợt DA, DE và DH ở trên; đặc biệt: ngoài cohort mô hình huấn luyện nội bộ bỏ sót kỳ vọng 88 so với 24 của luật, dồn ở AMP (60 so với 11).
- Cohort ngoài có 2.518 bộ gen, tám serovar; AMP có 2.121 ô nhãn và CHL có 2.099.
- Em **chưa** huấn luyện mô hình nào trên dữ liệu cohort ngoài.

## Định nghĩa, chốt trước khi chạy

- Chỉ hai thuốc **AMP và CHL**, hai chỗ độ hiếm cắn mạnh nhất; không chạy ba thuốc kia vì thời gian còn lại của đêm.
- **Bỏ một serovar ra ngoài:** với từng serovar trong tám serovar, huấn luyện trên bộ gen có nhãn của bảy serovar còn lại và kiểm trên serovar bị bỏ ra.
  Trong phần huấn luyện, cắt 10 phần trăm làm validation bằng `np.random.default_rng(42)`, không phân tầng.
- Kiến trúc đúng như đợt CX (chỉ nút họ gene, gộp trung bình, nhúng 16 chiều, Adam 0,001, batch 32, checkpoint ở BCE validation thấp nhất). **100 epoch**
  thay vì 200, vì tập huấn luyện lớn gấp chừng hai lần rưỡi; ghi rõ đây là khác biệt duy nhất so với CX.
- Vector đặc trưng ba chiều của nút họ gene lấy đúng như CX (từ thang đo khớp trên nút protein của tập huấn luyện nội bộ cùng thuốc), để hai bên so được.
- Đo trên serovar bị bỏ ra: diện tích ROC; bỏ sót kỳ vọng ở đúng ngân sách gọi kháng của luật (`fn_q`); và với AMP, số ca mang họ danh mục hiếm có điểm
  dưới 0,5.

## Dự đoán, viết trước khi chạy

**DI1.** Gộp tám serovar, bỏ sót kỳ vọng của mô hình **ít hơn** con số 88 của đợt DA (cùng hai thuốc thì so phần tương ứng). Tin chừng 70 phần trăm.

**DI2.** Mô hình **vẫn** bỏ sót nhiều hơn luật trên cùng những bộ gen ấy. Tin chừng 65 phần trăm.

**DI3.** Với AMP, số ca mang họ danh mục hiếm có điểm dưới 0,5 giảm xuống **dưới 20** (đợt DE: 43 trên 50). Tin chừng 60 phần trăm.

**DI4.** Trung bình diện tích ROC qua tám serovar bị bỏ ra, hai thuốc, **ít nhất 0,95**. Tin chừng 55 phần trăm.

## Luật đọc kết quả, chốt trước

- DI1 và DI3 đạt: xác nhận cách giải thích bằng độ hiếm, và báo cáo nói được rằng mô hình cần một cohort huấn luyện **mang đủ các họ cơ chế**, không phải
  một kiến trúc khác.
- DI2 trượt: lần đầu một mô hình hơn luật ở chỗ cắt; phải kiểm lại rất kỹ, kể cả chuyện rò nhãn qua serovar, trước khi viết câu ấy.
- DI3 trượt mà DI1 đạt: độ hiếm chỉ là một phần, và điều treo số 23 vẫn mở.

## Không được nói

- Bỏ một serovar ra ngoài vẫn là cùng một cohort, cùng một đợt chú giải và cùng một chính sách nhãn, nên nó **không** phải phép thử tổng quát hóa sang
  phòng xét nghiệm khác.
- 100 epoch khác 200 epoch của đợt CX, nên không so thẳng con số tuyệt đối giữa hai đợt mà chỉ so chiều.
