# Chot truoc dot HAA: bo gia dinh ti le odds, va do xem cho hong co phai vi suc mo hinh khong

Viet 12:25 ngay 14/12/2026. Da chay phep kiem kha thi luc 12:25 TRUOC khi dat nguong. KHONG sua tep
nay sau khi chay.

## Vi sao dot nay ton tai

Dot HZ dinh tra loi cau "cho hong co phai vi mo hinh nen yeu khong" bang cach lam giau anh xa dac
trung, va **khong tra loi duoc**, vi anh xa giau hon lai cho mo hinh YEU hon (do dong thuan gop theo
ca 0,9428 xuong 0,9261). Chinh quy tac doc cua HZ buoc ghi nhu vay.

Dot nay thu lai bang mot huong khac va manh hon: **bo gia dinh ti le odds**.

Mo hinh nen la logit tich luy, tuc moi nguong chia se CHUNG mot vector he so va chi khac he so chan.
Do la rang buoc cung nhat cua no. Tai lieu ve bien co hiem (PRESTO, 2023) cung chi dung vao cho ay.

## Cach lam, va vi sao no giu duoc kiem duyet

Thay vi mot mo hinh, khop **K tru 1 bo phan loai nhi phan rieng**, moi bo cho mot nguong tich luy
`F_j(x) = P(muc <= j | x)`. Moi bo chi huan tren nhung quan sat ma chi bao ay **XAC DINH duoc**:

| kieu quan sat | nguong j | chi bao "muc <= j" |
|---|---|---|
| do chinh xac tai t | moi j | 1 neu j >= t, 0 neu j < t |
| chan trai, muc <= t | j >= t | **1**, xac dinh |
| chan trai, muc <= t | j < t | khong xac dinh, bo |
| chan phai, muc > t | j <= t | **0**, xac dinh |
| chan phai, muc > t | j > t | khong xac dinh, bo |

Nen ca hai kieu kiem duyet deu vao dung cho cua no, khong phai bo di va khong phai doan. Day la diem
khac han moi cach dung mo hinh bo qua kiem duyet.

`F_j` khop rieng tung nguong thi co the khong tang theo j, nen lay cuc dai tich luy de ep tang. Phep
ep nay la chuan va phai ghi ro.

Phep kiem kha thi 12:25: moi nguong co tu 874 quan sat xac dinh tro len. Nhung vai nguong cuc lech
(nalidixic nguong dau co 1 so voi 1.676), nen nguong nao co duoi **5** quan sat o mot trong hai lop
thi **lui ve ti le nen** thay vi khop, va so lan lui duoc dem va in ra.

## Hai nhanh

- **A** nen: logit tich luy co kiem duyet, 30 ho gene, lam 1,0. Y het moi dot truoc.
- **B** bo ti le odds: K tru 1 hoi quy logistic **can bang lop**, moi nguong mot bo, roi ep tang.

Ba ket cuc: do dong thuan thiet yeu, ti le bo sot duoi can tren mot phia, do phu hai phia.

## Du doan, moi cai mot do tin

Buoi nay (cac dot HR toi HZ) da chay 39 phep thu that, sai 19, du bao 18,5 (dem lai luc 12:23), tuc
hieu chuan dang chuan, nen em KHONG ha do tin them.

- **HAA1** (tin 60) Nhanh B nang do dong thuan thiet yeu so voi A tren it nhat 6 trong 10 thuoc.
- **HAA2** (tin 55) Nhanh B HA ti le bo sot trung binh so voi A it nhat 0,05.
- **HAA3** (tin 70) **Bac thang van con**: duoi nhanh B, bo sot cua nalidixic acid tru bo sot cua
  gentamicin van tu 0,20 tro len.
- **HAA4** (tin 65) **Cho vo theo dong van con**: do phu hai phia cua B duoi 0,90 tren it nhat 6
  trong 10 thuoc.
- **HAA5** (tin 45) Nhanh B KHONG bang nhanh trong so can bang cua dot HS ve ti le bo sot: trung
  binh cua B cao hon 0,039.
- **HAA6** (tin 50) Nhanh B lam tap RONG ra so voi A tren it nhat 6 trong 10 thuoc, vi K tru 1 bo
  phan loai doc lap thi phan bo du doan phang hon.

Tong so lan sai du bao: 2,55 tren 6.

## Quy tac rong

- HAA1, HAA4, HAA6 can tu 8 thuoc tro len tinh duoc ca hai nhanh. Duoi do in "khong phai phep thu".
- HAA2, HAA5 can tu 4 thuoc tro len tinh duoc ti le bo sot o ca hai nhanh VA tu 20 ca khang. Chi bay
  thuoc cua du an co nguong R cua CLSI, va nam thuoc co tu 20 ca khang, nen nam la tran.
- HAA3 can CA nalidixic acid LAN gentamicin. Thieu mot thi khong phai phep thu.
- **Chan nghiem suy bien:** o nao ma mot nhanh tra tap bang TOAN BO luoi tren hon 50% quan sat thi o
  ay bi loai khoi moi phep so cua nhanh ay va phai in ro.
- **Chan khop qua:** neu nhanh B co do dong thuan tren tap HUAN LUYEN cao hon tren tap test qua 0,15
  o hon nua so thuoc, phai bao cao do la dau hieu khop qua.

## Quy tac doc

- **Nhat quan trong:** nhanh A phai khop `results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv`
  trong vong 0,01 tren moi thuoc, tinh tren ban KHONG LOC. (Dot HZ da vap dung cho nay: doi chieu ban
  da loc voi ban khong loc bao lech 0,0605 oan.)
- Neu HAA1 TRUOT, tuc bo ti le odds cung KHONG cho mo hinh manh hon, thi sau HAI lan thu that bai,
  phat bieu dung la: **trong tam voi cua du an nay, khong co mo hinh nao manh hon duoc tim thay**, va
  cau hoi cua phan bien phai de vao phan Gioi han chu khong de ngo nua.
- Neu HAA1 DAT ma HAA3 va HAA4 cung DAT, thi do la cau tra loi MANH cho phan bien: mo hinh **that su**
  manh hon ma hai cho hong van con nguyen.
- Neu HAA6 DAT thi phai noi ro no cung mau hinh voi HZ: phang hon thi phu tot hon ma khong phan biet
  hon, va phai kiem bang cach xem do dong thuan co di xuong khong.
- **Chong loi nguoi thang cuoc:** hai nhanh nhan ba ket cuc tren muoi thuoc. In bang day du.
