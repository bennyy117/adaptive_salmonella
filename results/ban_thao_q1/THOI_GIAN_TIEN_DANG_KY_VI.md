# Thời điểm tạo tiền đăng ký so với dữ liệu (đêm 41 tới 48)

Phép soát lần sáu nhận ra giờ ghi trong các tiền đăng ký từ đêm 41 trở đi muộn hơn giờ lưu tệp. Lý do: em ước lượng sai giờ đồng hồ (sớm hơn thực tế một
tới hai giờ), không phải vì viết tiền đăng ký sau dữ liệu. Bản ghi có thẩm quyền là **giờ tạo tệp** của hệ thống. Bảng dưới so giờ tạo tệp tiền đăng ký
với giờ tạo tệp dữ liệu đầu tiên của đợt ấy (lấy bằng `stat`, ngày 11/12/2026).

| Đợt | Tiền đăng ký tạo lúc | Sửa đổi lúc | Dữ liệu đầu tiên tạo lúc | Ghi chú |
|---|---|---|---|---|
| FW, FX, FY, FZ | 17:37:38 | | 17:38:21 (`fw_bvbrc_meta.csv`) | trước |
| GA, GB | 18:02:21 | | 18:30:00 (`gb_log.txt`), 18:35 (`ga_tho`) | trước |
| GC | 18:21:42 | | 18:21:45 (`gc_bvbrc_amr.csv`) | trước |
| GD | 18:39:14 | 18:40:06 | 18:39:33 (`gd_ena_prjna292661.tsv`) | sửa GD5 khi lần lấy dữ liệu đang chạy, chưa mở tệp nào |
| GE | 18:48:56 | | 18:49:35 (`ge_cap.csv`) | trước |
| GF | 19:03:48 | | 19:04:13 (`gf_xet.csv`) | trước |
| GG | 19:12:34 | | 19:13:07 (`gg_bvbrc_meta.csv`) | trước |
| GH | 19:15:35 | 19:20:03 | 19:16:00 (lần lấy đầu, đã dừng); 19:19:31 (lần lấy lại, `gh_bvbrc_amr.csv`) | sửa danh sách cặp sau lỗi đọc ST, trước khi mở hay chấm (chấm lúc 19:26) |
| GI | 19:35:41 | | 19:36:28 (`gi_lang_gieng.csv`) | trước |

Mọi tiền đăng ký được tạo trước dữ liệu của đợt mình. Hai sửa đổi (GD, GH) được lưu sau khi lần lấy dữ liệu đã bắt đầu ghi tệp, nhưng trước khi em mở
bất kỳ kết quả nào hay chạy mã chấm; nội dung của chúng không dựa trên dữ liệu mới (GD5 dựa trên hai sự kiện đã biết từ đêm 41; GH dựa trên lần quét đã sửa
lỗi của đêm 46).
