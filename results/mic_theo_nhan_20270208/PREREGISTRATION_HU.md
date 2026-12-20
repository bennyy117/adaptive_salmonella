# Chot truoc dot HU: Mondrian theo NHAN THAT, bien the chuan ma dot HL chua do

Viet lai 10:44 ngay 14/12/2026, TRUOC khi chay bat ky thu gi va TRUOC khi em xem ket qua dot HS.
KHONG sua tep nay sau khi chay.

> **Ban dau va vi sao viet lai.** Ban 10:42 dat phep do chinh la "do phu tren quan sat KHANG do chinh
> xac", voi quy tac rong can 4 thuoc moi thuoc mot o tu 20 quan sat nhu the. Mot phep kiem kha thi
> chay luc 10:43, chi dem CAU TRUC du lieu chu khong dung ket qua nao, cho thay chi **2** trong 10
> thuoc cua du an co noi mot o nhu vay: gentamicin 2 o, cefoxitin 1 o; chloramphenicol co dung **2**
> quan sat khang do chinh xac tren toan bo doan he, ciprofloxacin 2, nalidixic 4, sulfisoxazole 0.
> Tuc ban dau se tu dong ra "khong phai phep thu" o hai du doan chinh. Day chinh la phat hien M5 cua
> du an hien lai o cho khac. Nen em doi phep do sang ti le BO SOT duoi can tren mot phia, thuoc do
> tinh duoc tren ca quan sat bi kiem duyet va la dung phep do ma dot HQ va dot HS dung, nen ba dot so
> truc tiep duoc voi nhau. Khong con so ket qua nao duoc xem truoc khi viet lai.

## Vi sao dot nay ton tai

Tra tai lieu ngay 14/12/2026 tim ra mot tien an 2026 ve chuyen conformal BIEN bo roi lop thieu so
tren du lieu phan tu: do phu chung 90,2% ma lop thieu so chi 64,8%, mot bo du lieu khac con 38,9%.
Phep chua ho dung la Mondrian theo NHAN THAT, keo 64,8% len 90,3%.

Dot HL cua du an da chay Mondrian nhung chia nhom theo MUC MO HINH DOAN NANG NHAT, tuc mot thuoc
tinh co luc test, va no hong vi nhom suy bien. Bien the theo NHAN THAT thi CHUA DO.

## Ba nhanh, cung mot lop hieu chuan

- **A** bien, mot nguong chung. Day la nen, va no phai dung bang nhanh A cua dot HS.
- **B** Mondrian theo TUNG MUC pha loang: chia tap hieu chuan theo muc that, moi muc mot nguong.
  Chi dung quan sat do chinh xac de chia nhom, vi quan sat bi kiem duyet khong co muc that.
- **C** Mondrian NHI PHAN theo nhan nhay hay khang o nguong R cua CLSI: hai nhom, moi nhom mot nguong.
  Quan sat bi kiem duyet VAN vao duoc mot trong hai nhom khi dau kiem duyet da quyet dinh nhan.

Phep do chinh: **ti le bo sot** duoi can tren mot phia, tuc ti le bo gen THAT SU khang ma bi goi la
chac nhay, y het dot HQ va dot HS. Phep do phu: do phu mot phia tren toan tap test.

Chia theo serovar giu lai, muoi thuoc, muc danh nghia 0,90.

## Du doan, moi cai mot do tin

Dem nay den truoc dot HS da chay 57 phep thu that, sai 30, du bao 22,1 (dem lai tu
`results/du_doan_tat_ca.csv` luc 10:19), nen em HA do tin xuong.

- **HU1** (tin 55) Mondrian nhi phan (C) giam ti le bo sot so voi bien (A) tren it nhat 4 thuoc du
  dieu kien.
- **HU2** (tin 65) Mondrian theo tung muc (B) co nhom SUY BIEN, tuc co it nhat mot nhom duoi 10 diem
  hieu chuan, tren it nhat 6 trong 10 thuoc.
- **HU3** (tin 45) Do phu mot phia CHUNG cua C nam trong vong 0,03 cua A, tuc no danh doi giua hai
  lop chu khong mat chung.
- **HU4** (tin 50) C KHONG bang chot chan o tang quyet dinh cua dot HQ: ti le bo sot trung binh cua C
  van cao hon con so 0,085 ma HQ da do.
- **HU5** (tin 40) C lam ti le dam quyet tut it hon chot chan cua HQ, tuc giam it hon 2,9 diem phan tram.
- **HU6** (tin 55) C **khong** chua duoc chuyen vo theo dong: do phu mot phia chung cua C van duoi
  0,90 tren it nhat 5 trong 10 thuoc, tuc hai kieu hong la hai kieu khac nhau va can hai phep chua
  khac nhau.

Tong so lan sai du bao: 2,90 tren 6.

## Quy tac rong

- HU1, HU4, HU5 can tu 4 thuoc tro len co tu 20 ca khang trong tap test VA co nguong S cua CLSI.
  Duoi do in "khong phai phep thu".
- HU2 can tu 8 thuoc tro len chay duoc nhanh B. Duoi do khong phai phep thu.
- HU3, HU6 can tu 8 thuoc tro len co do phu tinh duoc cho ca A lan C. Duoi do khong phai phep thu.
- **Chan nghiem suy bien:** thuoc nao ma mot nhanh co ti le dam quyet duoi 0,50 thi bi loai khoi moi
  phep so bo sot cua nhanh ay, va phai in ro. Neu con duoi 4 thuoc thi khong phai phep thu.
- Moi phep so trung binh phai tinh tren CUNG MOT tap thuoc; lay giao va in so thuoc con lai.

## Quy tac doc

- **Nhat quan trong:** ti le bo sot nhanh A tung thuoc phai khop voi `bo_sot_A` cua dot HQ trong vong
  0,01. Neu lech hon, NGHI CAI DAT TRUOC khi tin bat ky ket qua nao.
- **Doi chung bat buoc:** chay nhanh B voi so nhom ep bang MOT phai cho ra DUNG nhanh A. Neu khong,
  cai dat sai.
- Neu HU1 TRUOT thi phat bieu cua tien an 2026 kia **khong chuyen** sang bai toan thu tu co kiem
  duyet, va do la ket qua dang bao cao.
- Neu HU1 DAT va HU6 cung DAT thi luan diem trung tam cua ban thao duoc chong: hai kieu hong tach
  roi nhau, moi kieu mot phep chua.
- Neu HU3 TRUOT theo huong do phu chung TANG, phai kiem xem C co chi don gian day can tren len khong,
  bang cach so ti le vo dung; neu co thi goi dung ten, do la noi rong chu khong phai Mondrian.
- **Chong loi nguoi thang cuoc:** ba nhanh tren muoi thuoc. Ban tom tat in so cua ca ba nhanh tren
  tung thuoc.
