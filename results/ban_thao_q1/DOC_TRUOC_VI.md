# Thư mục bản thảo Q1: đọc theo thứ tự này

Mọi tệp tiếng Anh ở đây là bản nháp để nộp; tệp tiếng Việt là để người làm chủ dự án đọc nhanh. Mọi con số trong bản nháp tiếng Anh đều truy được
về một tệp trong `results/` qua bảng khẳng định C1 tới C38 của `KHUNG_BAN_THAO_EN.md`.

1. `TOM_TAT_KHUNG_VI.md`: bài nói gì, cái gì đã chắc, cái gì yếu đi, việc còn thiếu (có ba việc chỉ người làm chủ dự án làm được).
2. `TOM_TAT_BAI_EN.md`: Tóm tắt nộp bài (250 chữ, giới hạn của Microbial Genomics và mSystems), bản tóm tắt dài để đối chiếu số liệu, đoạn
   "tầm quan trọng", và câu về dữ liệu.
3. `KET_QUA_EN.md`: phần Kết quả, sáu mục.
4. `BAN_LUAN_EN.md`: Mở đầu, Bàn luận, Giới hạn, tài liệu tham khảo.
5. `PHUONG_PHAP_EN.md`: phần Phương pháp.
6. `HINH_BANG_EN.md`: chú thích các hình, Bảng 2 và Bảng 3 (13 lượt chạy bị xoay); hình là `hinh_1.png` tới `hinh_6.png`, mỗi hình kèm một bảng số liệu `hinh_N_data.csv`; Bảng 1
   là `bang_1.csv`.
7. `BAN_THAO_GON_EN.md`: **bản gọn để nộp** (chừng 6.000 chữ từ tiêu đề tới hết Giới hạn; phần chi tiết của các đợt dữ liệu công khai nằm ở Text S4 của phụ lục), ghép từ `KET_QUA_GON_EN.md`, `PHUONG_PHAP_GON_EN.md`,
   `BAN_LUAN_GON_EN.md` bằng `code/gr1_era/ghep_ban_thao_gon.py`.
7b. `BAN_THAO_DAY_DU_EN.md`: bản đầy đủ (chừng 13.200 chữ), sẽ thành Phương pháp bổ sung và Kết quả mở rộng; ghép bằng `code/gr1_era/ghep_ban_thao.py`.
8. `PHAN_BIEN_DU_KIEN_VI.md`: mười hai câu phản biện dự kiến và bài đang trả lời được tới đâu.
9. `PHU_LUC_EN.md`: mục lục phụ lục (bảng S1 tới S5, văn bản S1 tới S3), mỗi mục trỏ tới tệp có sẵn.
10. `KHUNG_BAN_THAO_EN.md`: khung đầy đủ, bảng khẳng định với tệp nguồn và trạng thái (chốt trước, hậu nghiệm, mô tả) của từng khẳng định.

Hình được vẽ bằng `code/gr1_era/hinh_ban_thao.py` và `code/gr1_era/hinh_4.py`, chạy bằng Python của Anaconda vì chỉ nó có matplotlib.

Điều cần nhớ khi đọc: bài là một bài **phân tích** phần dư, không phải bài giới thiệu công cụ. Phép kiểm "sinh đôi" của các đêm 24 tới 33 bị
thực hành chuẩn của NARMS (đo lại mọi chỗ lệch) áp đảo, nên nó chỉ còn là dụng cụ định nghĩa cặp cùng kiểu gen.
11. `THU_GUI_TOA_SOAN_EN.md`: bản nháp thư gửi tòa soạn; các chỗ trong ngoặc vuông (tên, đơn vị, người phản biện đề xuất, kho mã) cần người làm
    chủ dự án quyết định.
12. `SOAT_LAN_3_VI.md`: phép soát độc lập lần ba và cách đã sửa từng mục.
13. `THU_HOI_FDA_EN.md`: bản nháp thư hỏi nhóm giải trình tự FDA CVM về 13 lượt chạy bị lệch và sáu cặp tráo nhãn; **chưa gửi**, để người làm chủ dự án
    quyết định.
14. `THOI_GIAN_TIEN_DANG_KY_VI.md`: giờ tạo tệp của mọi tiền đăng ký từ đêm 41, so với dữ liệu đầu tiên.
15. `SOAT_LAN_4_VI.md` tới `SOAT_LAN_8_VI.md`: năm phép soát độc lập sau (lần bảy và tám cho bản gọn) và cách đã sửa.

## Thêm sau đêm thứ năm mươi sáu

- `SOAT_LAN_9_VI.md`: kiểm toán độc lập trên **chữ** của bản thảo, 20 vấn đề và cách sửa từng cái. Đọc tệp này trước khi tin bất kỳ câu nào trong phần
  dữ liệu công khai.
- `hinh_5.png` (sơ đồ 13 lượt bị xoay) và `hinh_6.png` (ba ô: tỉ lệ ô sai, bộ gen hợp kiểu hình của ai, tỉ lệ trái theo dự án), mỗi hình kèm bảng số
  liệu cùng tên.
- `PHU_LUC_EN.md` có thêm **Text S4**: toàn bộ chi tiết các đợt GL tới GP, gồm cả những dự đoán đã trượt.
- `PHAN_BIEN_DU_KIEN_VI.md` có thêm câu 16 tới 20, trong đó câu 16 là câu nặng nhất: nếu phần lớn bản ghi trái serovar vẫn dự báo đúng kiểu hình của
  chính nó thì cơ chế của bài còn lại bao nhiêu.
