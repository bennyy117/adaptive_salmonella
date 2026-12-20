# Đính chính chính chẩn đoán của chính nó, viết 12:23 ngày 14/12/2026

Bản dưới nói "đêm nay thì đảo chiều hoàn toàn", gộp mọi đợt từ HG trở đi. Tách nhỏ ra thì câu ấy
**quá rộng**:

| khối | phép thử | sai | dự báo | lệch | độ tin trung bình |
|---|---|---|---|---|---|
| HG tới HQ | 53 | 28 | 20,0 | **+8,0** | 62,3 |
| HR tới HT | 21 | 11 | 10,3 | +0,7 | 51,0 |
| HV tới HZ | 18 | 8 | 8,1 | am 0,1 | 54,7 |

Chỗ tự tin quá mức nằm **gọn trong khối HG tới HQ**. Hai khối sau hiệu chuẩn gần như hoàn hảo, và cả
hai đều dùng độ tin trung bình **thấp hơn hẳn** khối đầu (51 và 55 so với 62).

Hai hệ quả:

1. **Phép phân tích này không phải thứ đã chữa.** Khối HR tới HT được chấm **trước** khi em viết bản
   dưới lúc 11:49, và nó đã hiệu chuẩn chuẩn rồi. Em đã hạ độ tin từ trước, vì lý do khác.
2. **Nhưng chẩn đoán vẫn đúng cho khối nó nói về.** Mười lần trượt vì ngưỡng đếm đều nằm trong khối
   HG tới HQ và khối HR tới HT; và đúng là ngưỡng đếm, không phải độ tin, mới là chỗ hỏng.

Bài học thật, và nó khác bài học bản dưới rút ra: **đừng gộp hai chế độ làm việc khác nhau vào một
phép hiệu chuẩn.** Khối đầu là các đợt dựng công cụ nơi em dự đoán về chính ý tưởng của mình; hai
khối sau là các đợt kiểm chứng nơi em dự đoán về dữ liệu. Chúng có độ khó khác nhau và phải đếm riêng.

---

# Độ tin em tự gán có hiệu chuẩn không, và vì sao đêm nay đảo chiều

Đo 11:49 ngày 14/12/2026 trên `results/du_doan_tat_ca.csv`, 829 phép thử thật. Đây là phân tích meta
về chính cách em làm việc, không phải một đợt có chốt trước.

## Trên cả dự án: hiệu chuẩn tốt, hơi dè dặt

| dải độ tin | số phép thử | độ tin trung bình | tỉ lệ đúng thực tế | lệch |
|---|---|---|---|---|
| dưới 45 | 34 | 33,7 | 0,382 | +4,5 |
| 45 tới 54 | 103 | 48,6 | 0,534 | +4,8 |
| 55 tới 64 | 319 | 57,6 | 0,636 | +6,1 |
| 65 tới 74 | 218 | 67,7 | 0,716 | +3,9 |
| 75 tới 84 | 73 | 76,6 | 0,781 | +1,5 |
| 85 trở lên | 24 | 85,3 | 0,917 | +6,3 |

Dương nghĩa là thực tế **tốt hơn** độ tin. Mọi dải đều dương, lệch 1,5 tới 6,3 điểm. Đó là hiệu
chuẩn tốt, hơi dè dặt.

## Đêm nay thì đảo chiều hoàn toàn

| dải độ tin | số phép thử | độ tin trung bình | tỉ lệ đúng thực tế | lệch |
|---|---|---|---|---|
| dưới 45 | 3 | 40,0 | 0,667 | +26,7 |
| 45 tới 54 | 14 | 48,2 | 0,500 | +1,8 |
| 55 tới 64 | 31 | 57,1 | 0,419 | **am 15,2** |
| 65 tới 74 | 21 | 67,1 | 0,524 | **am 14,8** |
| 75 tới 84 | 4 | 77,5 | 0,500 | **am 27,5** |
| 85 trở lên | 1 | 85,0 | 0,000 | **am 85,0** |

Mọi dải trên 55 đều âm. Em tự tin quá mức, và càng tự tin thì càng sai.

## Vì sao, và đây mới là phần dùng được

Đếm 39 lần sai của đêm nay theo nguyên nhân:

- **10 lần trượt vì NGƯỠNG ĐẾM, không phải vì phương pháp.** Dạng điển hình: "cải thiện ở 3 trên 5
  thuốc, cần 4", trong khi hai thuốc còn lại **đứng yên đúng từng chữ số** vì nền đã bỏ sót dưới 2%
  và không còn chỗ cải thiện (HQ2, HS1). Hoặc "2 trên 9 thuốc, cần 7" khi bảy thuốc kia có nhóm suy
  biến nên phép thử không áp được (HL1).
- **3 lần trượt theo hướng TỐT**, tức phương pháp mạnh hơn em dự: trọng số cân bằng hơn hẳn chốt
  chặn và còn rẻ hơn (HS2, HS3), và conformal có trọng số hơn cách gộp chéo dòng của chính dự án
  (HT2).
- Phần còn lại là cơ chế em đề ra bị bác, đó là chuyện bình thường và lành mạnh.

**Kết luận dùng được: ngưỡng kiểu "cải thiện ở N trên M thuốc" là ngưỡng quá khắt khe một cách hệ
thống trong dự án này**, vì mười thuốc rất không đồng nhất: độ phổ biến kháng thuốc chênh hơn mười
lần (1,4% tới 15,3%), tỉ lệ kiểm duyệt chênh gần ba trăm lần (0,3% tới 80,1%), số mức lưới chênh từ
6 tới 8. Một phép chữa chỉ có chỗ phát huy ở vài thuốc, nên đếm đầu thuốc là đếm sai thứ.

## Phải đổi gì từ đợt sau

1. Ngưỡng đếm phải kèm điều kiện **còn chỗ cải thiện**: "cải thiện ở N trên M thuốc **trong số thuốc
   có nền trên X**", và điều kiện ấy phải viết trong chính chốt trước.
2. Khi phép chữa nhắm vào một chế độ (kháng thuốc hiếm), đừng đếm trên toàn bộ mười thuốc; nêu rõ
   tập thuốc mà phép thử áp được, ngay trong chốt trước.
3. Giữ nguyên thói quen hạ độ tin, nhưng hạ **đúng chỗ**: đêm nay em hạ độ tin đều tay dựa trên tỉ lệ
   sai tổng, trong khi nguyên nhân thật là ngưỡng, không phải độ tin.
4. **Không nâng độ tin lên trên 75 trừ khi phép thử là phép đo trực tiếp**, không phải phép đếm. Dải
   75 trở lên của đêm nay đúng 2 trên 5.
