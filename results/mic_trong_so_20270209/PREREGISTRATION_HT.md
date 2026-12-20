# Chot truoc dot HT: conformal CO TRONG SO, phep chua chuan cua nganh cho dich chuyen hiep bien

Viet 10:50 ngay 14/12/2026, TRUOC khi em xem ket qua lan chay lai cua dot HS. KHONG sua tep nay sau
khi chay.

## Vi sao dot nay ton tai

Tra tai lieu ngay 14/12/2026: phep chua CHUAN cho conformal duoi dich chuyen hiep bien la hieu chuan
co TRONG SO bang ti so hop ly giua phan bo test va phan bo huan luyen (Tibshirani va cong su, NeurIPS
2019; Barber va cong su). Du an nay chua thu no. Dot HR da do duoc rang ti so ay **uoc luong duoc** o
day: AUC bo phan loai phan biet mien vuot 0,80 o 10 tren 10 thuoc. Nen phep chua ap thang duoc, va
phan bien chac chan se hoi.

Day la mot trong hai phep chua chuan con thieu; cai kia la Mondrian theo nhan that, dot HU.

## Bon nhanh, tap hai phia

- **A** conformal chia doi chuan. Phai dung bang `phu_hep` cua dot HR.
- **B** conformal CO TRONG SO: moi diem hieu chuan nhan trong so w(x) = dQ/dP(x), uoc luong NGOAI gap
  bang bo phan loai phan biet mien, cong mot khoi luong o vo cuc mang trong so cua chinh diem test.
- **C** gop diem lech cheo dong, tuc cach cua dot HK. Phai dung bang `phu_rong` cua dot HR.
- **D** gop cheo dong CONG trong so, de xem hai cach co cong duoc khong.

Them mot phep do phu tro: **co mau hieu dung Kish** cua vector trong so moi o, vi diem yeu da biet
cua conformal co trong so la khi dich chuyen lon thi co mau hieu dung sup.

## Lam ro truoc khi chay, viet 10:52 ngay 14/12/2026, chua chay gi

Doi chung bat buoc chay luc 10:52 cho thay: conformal co trong so voi moi trong so bang 1 cho ra DUNG
cong thuc nguong CHUAN, khong phai cong thuc cua du an, vi cong thuc cua du an cao hon dung mot bac
thong ke thu tu (ghi chu ky thuat 10:38 cung ngay).

Nen de tach rieng hieu ung TRONG SO khoi hieu ung doi bac, moi phep so cua nhanh B (va D) duoc cham
voi nhanh A tinh bang cong thuc CHUAN, ghi la `phu_A_sach`. Con nhanh A tinh bang cong thuc cua du an
van duoc in day du de noi tiep voi dot HR va de do thang chenh lech giua hai cong thuc.

Noi gon: HT1, HT3 cham voi `A_sach`. Bang ket qua in ca hai.

## Du doan, moi cai mot do tin

Dem nay da chay 57 phep thu that, sai 30, du bao 22,1 (dem lai tu `du_doan_tat_ca.csv` luc 10:50),
nen em HA do tin xuong.

- **HT1** (tin 55) B nang do phu so voi A tren it nhat 6 trong 10 thuoc.
- **HT2** (tin 60) B KHONG dat toi do phu trung binh cua C.
- **HT3** (tin 50) Gia do rong ma B phai tra (so voi A) NHO HON gia ma C phai tra.
- **HT4** (tin 65) Trong so bi lech manh: co mau hieu dung Kish duoi 50% so diem hieu chuan tren it
  nhat 6 trong 10 thuoc.
- **HT5** (tin 45) D hon C ve do phu trung binh.
- **HT6** (tin 50) O nao co mau hieu dung cang nho thi B cang it nang duoc do phu: Spearman giua ti le
  co mau hieu dung va muc nang do phu dat tu 0,25 tro len.

Tong so lan sai du bao: 2,75 tren 6.

## Quy tac rong

- HT1, HT2, HT3, HT5 can tu 8 thuoc tro len co do phu tinh duoc cho ca bon nhanh. Duoi do in
  "khong phai phep thu".
- HT4 can tu 8 thuoc tro len tinh duoc co mau hieu dung. Duoi do khong phai phep thu.
- HT6 can tu 40 o tro len. Duoi do khong phai phep thu.
- **Chan nghiem suy bien:** o nao ma mot nhanh tra tap bang TOAN BO luoi tren hon 50% so quan sat thi
  o ay bi loai khoi moi phep so cua nhanh ay, va phai in ro. Mot tap chua tat ca thi di nhien phu
  het. Neu loai xong con duoi 8 thuoc thi khong phai phep thu.
- Moi phep so trung binh phai tinh tren CUNG MOT tap; lay giao va in so con lai.

## Quy tac doc

- **Nhat quan trong:** do phu nhanh A tung o phai khop voi `phu_hep` cua
  `results/mic_bao_truoc_20270206/hr_theo_o.csv` trong vong 0,01, va nhanh C khop voi `phu_rong`
  trong vong 0,01. Neu lech hon, NGHI CAI DAT TRUOC khi tin bat ky ket qua nao.
- **Doi chung bat buoc:** ep moi trong so bang 1 thi nhanh B phai cho ra DUNG nhanh A.
- Neu HT4 DAT ma HT1 TRUOT thi ket luan la: phep chua chuan cua nganh KHONG dung duoc o day, vi dich
  chuyen qua lon nen trong so tu huy co mau. Do la mot gioi han cua phuong phap chuan va phai bao cao
  nhu mot ket qua, khong phai nhu mot that bai cai dat.
- Neu HT1 DAT va HT2 cung DAT thi phat bieu la: trong so giup, nhung khong bang gop cheo dong, va ly
  do phai do duoc (xem co mau hieu dung).
- **Chuyen bac thong ke thu tu:** dot nay chay CA HAI cong thuc nguong tren nhanh A, cong thuc cua du
  an (`np.quantile` kieu "higher") va cong thuc chuan cua conformal (bac thu `ceil((n+1)(1-alpha))`),
  roi in thang chenh lech do phu. Ghi chu ky thuat 10:38 ngay 14/12/2026 o dau
  `results/mic_cheo_dong_20270130/SUMMARY_VI.md` da do rang cong thuc cua du an bao thu hon dung mot
  bac; dot nay dong lai chuyen do bang so do duoc.
- **Chong loi nguoi thang cuoc:** bon nhanh tren muoi thuoc. Ban tom tat in so cua ca bon.
