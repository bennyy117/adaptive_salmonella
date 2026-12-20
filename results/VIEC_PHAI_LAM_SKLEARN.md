# Việc phải làm: `sklearn` sẽ xoá tham số `penalty` ở phiên bản 1.10

Ghi 14:11 ngày 14/12/2026. Máy đang chạy **sklearn 1.9.0**.

## Chuyện gì

Từ 1.8, `LogisticRegression(penalty=...)` bị khai tử và sẽ **xoá hẳn ở 1.10**. Cảnh báo in ra đầy khi
chạy `code/gr1_catalog/verify.py`:

> 'penalty' was deprecated in version 1.8 and will be removed in 1.10. Use `l1_ratio=0` instead of
> `penalty='l2'`, `l1_ratio=1` instead of `penalty='l1'`, ... and `C=np.inf` instead of `penalty=None`.

## Ảnh hưởng tới đâu

- **65 tệp** trong `code/` dùng `penalty=`, hầu hết ở `code/gr1_audit/`.
- **`code/gr1_mic/` KHÔNG dùng**, nên đường ống của bản thảo thứ hai không việc gì.
- Nhưng `verify.py` có gọi mã cũ, nên khi sklearn lên 1.10 thì **bộ kiểm chứng của cả dự án gãy**, và
  đó mới là chỗ đau: tính kiểm chứng được là điểm bán của hai bản thảo.

## Phải làm gì

Thay máy móc, một lần, trên cả 65 tệp:

| cũ | mới |
|---|---|
| `penalty="l2"` | `l1_ratio=0` |
| `penalty="l1"` | `l1_ratio=1` |
| `penalty=None` | `C=np.inf` |

**Phải chạy `verify.py` ngay sau khi thay**, vì nếu `l1_ratio` đổi nghiệm dù chỉ ở chữ số thứ tư thì
hàng trăm phép kiểm sẽ báo lệch, và lúc ấy mới biết thay như vậy có thật sự tương đương hay không.
Nếu lệch thì **đừng** sửa trị đã báo; ghim sklearn ở dưới 1.10 trong tệp phụ thuộc và ghi lý do.

**Đừng làm việc này cùng lúc với một đợt nghiên cứu**, vì nếu `verify.py` báo lệch thì sẽ không biết
lệch do thay thư viện hay do đợt mới.
