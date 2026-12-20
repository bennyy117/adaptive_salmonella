# Chot truoc dot HAB: tang cuong gradient NGAY TREN ham hop ly co kiem duyet

Viet 12:48 ngay 14/12/2026. KHONG sua tep nay sau khi chay.

## Vi sao dot nay ton tai

Hai lan thu lam mo hinh nen manh hon deu that bai, va theo quy tac doc da chot, cau hoi "cho hong co
phai vi suc mo hinh khong" da duoc dong vao phan Gioi han. Nhung ca hai lan deu hong vi CUNG mot le:
lam giau dac trung (dot HZ) va bo ti le odds (dot HAA) deu lam phan bo du doan PHANG hon chu khong
SAC hon, va ca hai deu bo mat phan cau truc ma mo hinh goc co.

Con mot huong chua thu, va la huong dung bai nhat: **giu nguyen ham hop ly co kiem duyet, chi thay
phan tu tuyen tinh bang mot tong cay**, bat dau tu chinh mo hinh tuyen tinh da khop. Nhu the nhanh
moi **chua** nhanh nen, nen cau hoi tro thanh sach: them phi tuyen co giup gi khong.

Dao ham phai tu viet. Da viet va da **kiem bang sai phan so** luc 12:44: lech lon nhat 2,6 nhan muoi
mu am bay, tuong quan 1,000000, dung cho ca ba kieu quan sat.

Sieu tham so (nhip 0,3, sau 5, kien nhan 60, toi da 400 vong) chon tren **du lieu tong hop** luc
12:46, KHONG do tim tren doan he nghien cuu. Tren du lieu tong hop khong co phi tuyen, bo ay lam hop
ly test te di chut (am 0,9622 xuong am 0,9648), tuc no khong tu bia ra tin hieu; co phi tuyen manh
thi no cai thien (am 0,9998 len am 0,9841). So vong chon bang mot tap kiem NOI BO tap huan luyen.

## Phep do "manh hon" doi lan nay, va vi sao

Hai dot truoc dung **do dong thuan thiet yeu**. Phep kiem tong hop 12:46 cho thay do la phep do SAI
cho cau hoi nay: khi hop ly test cai thien ro, do chinh xac dinh van **khong doi**, vi luoi pha loang
chi co sau toi tam muc nen dinh hiem khi nhay. Nen dot nay lay **log hop ly tren tap giu lai** lam
phep do chinh, do la phep do dung cho mot mo hinh xac suat, va giu do dong thuan lam phep do phu.

## Hai nhanh

- **A** nen: logit tich luy co kiem duyet, 30 ho gene, lam 1,0.
- **B** tang cuong: cung ham hop ly, cung theta, nhung eta la `X @ beta` cong tong cay.

## Du doan, moi cai mot do tin

Buoi nay (HR toi HAA) da chay 45 phep thu that, sai 22, du bao 21,0 (dem lai luc 12:38), tuc hieu
chuan dang chuan nen em KHONG ha do tin them.

- **HAB1** (tin 55) Nhanh B nang **log hop ly tren tap giu lai** so voi A tren it nhat 6 trong 10 thuoc.
- **HAB2** (tin 40) Nhanh B nang **do dong thuan thiet yeu** so voi A tren it nhat 6 trong 10 thuoc.
  Do tin thap vi phep kiem tong hop da cho thay dinh it nhay.
- **HAB3** (tin 65) **Bac thang van con**: duoi nhanh B, bo sot cua nalidixic acid tru bo sot cua
  gentamicin van tu 0,20 tro len, tinh tren ban KHONG LOC.
- **HAB4** (tin 65) **Cho vo theo dong van con**: do phu hai phia cua B duoi 0,90 tren it nhat 6
  trong 10 thuoc.
- **HAB5** (tin 55) Nhanh B KHONG lam tap rong ra nhieu nhu hai lan thu truoc: ti le so muc cua B
  chia cho A duoi 1,3 (dot HAA la 1,92, dot HZ la 1,03).
- **HAB6** (tin 45) So vong tang cuong trung binh tren mot o LON HON 0, tuc tap kiem noi bo that su
  chon duoc it nhat mot cay o phan lon cac o.

Tong so lan sai du bao: 2,75 tren 6.

## Quy tac rong

- HAB1, HAB2, HAB4, HAB5 can tu 8 thuoc tro len tinh duoc ca hai nhanh. Duoi do "khong phai phep thu".
- HAB3 can CA nalidixic acid LAN gentamicin co ti le bo sot tinh duoc o nhanh B tren ban KHONG LOC.
  Thieu mot thi khong phai phep thu.
- HAB6 can tu 40 o tro len. Duoi do khong phai phep thu.
- **Chan nghiem suy bien:** o nao ma mot nhanh tra tap bang TOAN BO luoi tren hon 50% quan sat thi o
  ay bi loai khoi moi phep so cua nhanh ay, va phai in ro. Nhung HAB3 chot ro la tinh tren ban KHONG
  LOC, vi dot HAA da cho thay phep loc cat mat phan duoi cua bac thang.
- **Chan khop qua:** neu nhanh B co log hop ly tren tap HUAN LUYEN cao hon tren tap test qua 0,30 o
  hon nua so thuoc, phai bao cao do la dau hieu khop qua.

## Quy tac doc

- **Nhat quan trong:** nhanh A phai khop `results/mic_do_dong_thuan_20270212/dong_thuan_theo_thuoc.csv`
  trong vong 0,01 tren moi thuoc, tinh tren ban **KHONG LOC**.
- Neu HAB1 TRUOT, tuc ca ba huong deu khong cho mo hinh manh hon, thi phat bieu cuoi cung la:
  **ba huong doc lap da thu va deu that bai, nen gioi han nay la ket qua chu khong con la viec chua
  lam**, va phai viet vao Gioi han dung nhu vay.
- Neu HAB1 DAT ma HAB3 va HAB4 cung DAT thi do la **cau tra loi manh nhat ma bai co the co** cho phan
  bien: mo hinh that su manh hon, do bang phep do dung, ma hai cho hong van con nguyen.
- Neu HAB1 DAT ma HAB5 TRUOT, tuc no manh hon NHUNG van noi tap ra, thi phai noi ro rang phan loi do
  phu van la mua bang de dat, va chi phan loi HOP LY moi la mua bang phan biet.
- **Chong loi nguoi thang cuoc:** hai nhanh nhan bon ket cuc tren muoi thuoc. In bang day du.
