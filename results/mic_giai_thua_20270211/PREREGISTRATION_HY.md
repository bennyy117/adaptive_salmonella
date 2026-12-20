# Chot truoc dot HY: hai kieu hong co THAT SU tach roi khong, kiem bang giai thua hai nhan hai

Viet 11:35, sua lai 11:39 ngay 14/12/2026, TRUOC khi co bat ky ket qua nao va TRUOC khi em xem ket
qua dot HV. KHONG sua tep nay sau khi chay.

> **Sua gi va vi sao.** Ban 11:35 dat quy tac rong cho HY1 va HY4 la "tu 8 thuoc tro len co do phu o
> ca bon nhanh". Mot phep kiem kha thi chay luc 11:39, chi dem CAU TRUC du lieu, cho thay nhanh co
> trong so can bang lop chi dinh nghia duoc o thuoc CO nguong R cua CLSI, va trong muoi thuoc cua du
> an chi co **bay** thuoc nhu vay (thieu azithromycin, streptomycin, ceftiofur). Tuc ban dau se tu
> dong ra "khong phai phep thu" o hai du doan ve do phu, dung kieu ma dot HS6 da vap. Nen nguong doi
> tu 8 xuong **6**. Lan chay dau da bi dung sau ba phut, chua ghi tep ket qua nao, va khong con so
> nao duoc xem truoc khi sua.

## Vi sao dot nay ton tai

Luan diem trung tam cua ban thao thu hai, ghi o `results/ban_thao_2_mic/KHUNG_VI.md`, la: conformal
cho du doan MIC hong theo HAI KIEU DOC LAP NHAU, va hai kieu ay can hai loai phep chua khac han.
Hong theo DONG chua duoc bang hieu chuan; hong theo LOP thi khong, no can doi mo hinh.

Nhung luan diem ay dang duoc **ghep tu nhieu dot khac nhau**: hong theo dong do o HI, HK, HT; hong
theo lop do o HO, HQ, HS, HU. Chua co dot nao do **ca hai cung luc tren cung mot lan chay**, nen chua
ai biet hai phep chua co can nhau khong, co trung nhau khong, hay co choi nhau khong.

Phan bien se hoi dung cau nay. Dot nay tra loi bang mot thiet ke giai thua.

## Bon nhanh, giai thua hai nhan hai

| | ham muc tieu NEN | ham muc tieu CO TRONG SO |
|---|---|---|
| **hieu chuan chia doi chuan** | nhanh 00 | nhanh 01 |
| **gop cheo dong CONG trong so** | nhanh 10 | nhanh 11 |

Hai yeu to:
- **Yeu to DONG**: hieu chuan chia doi chuan, so voi gop diem lech cheo dong cong trong so ti so hop
  ly, tuc nhanh D cua dot HT.
- **Yeu to LOP**: ham hop ly khong trong so, so voi ham hop ly co trong so can bang lop, tuc nhanh B
  cua dot HS.

Hai ket cuc, moi ket cuc nham vao mot kieu hong:
- **Do phu hai phia**, nham vao hong theo dong.
- **Ti le bo sot** duoi can tren mot phia, nham vao hong theo lop.

Cong hai ket cuc phu: so muc trung binh, va ti le dam quyet.

## Du doan, moi cai mot do tin

Dem nay da chay 74 phep thu that, sai 39, du bao 30,3 (dem lai luc 11:24), nen em HA do tin xuong.

- **HY1** (tin 70) **Tac dong chinh cua yeu to DONG len do phu** co that: do phu trung binh cua hai
  nhanh co gop cheo dong cao hon hai nhanh khong, tren it nhat 7 trong 10 thuoc.
- **HY2** (tin 65) **Tac dong chinh cua yeu to LOP len bo sot** co that: ti le bo sot trung binh cua
  hai nhanh co trong so thap hon hai nhanh khong, tren it nhat 4 trong so thuoc du dieu kien.
- **HY3** (tin 55) **Khong co tac dong cheo tu DONG sang BO SOT**: muc giam bo sot do yeu to dong gay
  ra NHO HON mot phan ba muc giam do yeu to lop gay ra.
- **HY4** (tin 55) **Khong co tac dong cheo tu LOP sang DO PHU**: muc doi do phu do yeu to lop gay ra
  NHO HON mot phan ba muc doi do yeu to dong gay ra, tinh tri tuyet doi.
- **HY5** (tin 45) **Hai phep chua khong choi nhau**: tri tuyet doi cua tuong tac tren ti le bo sot
  NHO HON mot nua tac dong chinh cua yeu to lop.
- **HY6** (tin 60) Nhanh 11, tuc co ca hai, tot nhat o CA HAI ket cuc: do phu cao nhat trong bon
  nhanh VA bo sot thap nhat trong bon nhanh.

Tong so lan sai du bao: 2,50 tren 6.

## Quy tac rong

- HY1, HY4 can tu 6 thuoc tro len co do phu tinh duoc o ca bon nhanh (chi bay thuoc cua du an co
  nguong R cua CLSI, nen bay la tran). Duoi do in "khong phai phep thu".
- HY2, HY3, HY5 can tu 4 thuoc tro len co ti le bo sot tinh duoc o ca bon nhanh VA tu 20 ca khang.
  Duoi do khong phai phep thu.
- HY6 can ca hai dieu kien tren. Duoi do khong phai phep thu.
- **Chan nghiem suy bien:** o nao ma mot nhanh tra tap bang TOAN BO luoi tren hon 50% quan sat, hoac
  co ti le dam quyet duoi 0,50, thi o ay bi loai khoi moi phep so cua nhanh ay va phai in ro. Neu
  loai xong con duoi nguong tren thi khong phai phep thu.
- Moi phep so trung binh phai tinh tren CUNG MOT tap thuoc; lay giao va in so con lai.

## Quy tac doc

- **Nhat quan trong:** nhanh 00 phai xap xi `phu_hep` cua dot HR va nhanh 10 xap xi `phu_D` cua dot
  HT, trong vong 0,01. Va ti le bo sot cua nhanh 01 phai xap xi `bo_sot_B` cua dot HS trong vong
  0,01. Neu lech hon, NGHI CAI DAT TRUOC khi tin bat ky ket qua nao.
- Neu HY3 hoac HY4 TRUOT, tuc CO tac dong cheo, thi luan diem "hai kieu hong tach roi" **phai duoc
  phat bieu yeu di** trong ban thao, va phai ghi ro muc tac dong cheo do duoc.
- Neu HY5 TRUOT theo huong tuong tac AM, tuc hai phep chua cong lai kem hon tong hai phan, thi do la
  mot canh bao thuc dung quan trong va phai dua vao phan Ban luan.
- Neu HY6 TRUOT thi khuyen nghi cua ban thao phai doi, va phai noi ro nhanh nao tot cho ket cuc nao.
- Luu y pham vi: dot nay chi chay tren bay thuoc co nguong R cua CLSI, vi khong co nguong thi khong
  dinh nghia duoc trong so lop. Moi con so cua dot nay la tren bay thuoc ay.
- **Chong loi nguoi thang cuoc:** bon nhanh nhan hai ket cuc. Ban tom tat in bang day du bon nhan
  bon, khong chi khoe o thang.
