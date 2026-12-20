# Chot truoc dot HR: bao truoc do phu vo, truoc khi co nhan

Viet 09:59 ngay 14/12/2026. KHONG sua tep nay sau khi chay.

## Cho con mo ma dot nay nham vao

Dot HI cho thay conformal dat muc danh nghia khi chia ngau nhien nhung VO khi chia theo dong
(9/10 thuoc tut, Kentucky xuong 0,465). Dot HK chua duoc bang cach gop diem lech cheo dong
(Kentucky 0,465 len 0,918) nhung phai tra 0,280 muc do rong. Den gio van chua biet VI SAO
do phu vo o Kentucky, va cung chua biet khi nao thi ca cach cua HK cung se khong du.

Van de thuc dung: tren mot dong moi, ta KHONG DO DUOC do phu, vi khong co nhan MIC. Neu doan
duoc truoc, chi tu bo gen chua gan nhan, rang dong nay sap vo, thi ta biet luc nao phai noi
rong, va chi noi rong o do.

## Thiet ke

8 serovar giu lai nhan 10 thuoc. Moi o cho mot do phu da thuc hien o nhanh CHUAN (nhanh vo).
Nam dai luong bao truoc, tinh HOAN TOAN tu bo gen test va tu dau ra cua mo hinh, khong bao gio
dung nhan test:

1. `auc_mien` AUC cua bo phan loai phan biet "bo gen huan luyen" voi "bo gen test" chi tu 30 ho
   gene khang thuoc, do ngoai gap. Day la THUC HANH CHUAN cua van dich chuyen hiep bien, nen no
   chay truoc.
2. `nghi_ngo` trung binh tren test cua (1 tru xac suat lon nhat) ma mo hinh tu gan. Mo hinh co
   the da tu biet la no lac duong.
3. `kc_gene` trung binh tren test cua khoang cach Hamming nho nhat toi bat ky bo gen huan luyen nao.
4. `gene_la` ti le bo gen test mang it nhat mot ho gene vang mat hoan toan trong tap huan luyen.
5. `lech_tam` tri tuyet doi cua hieu giua ky vong du doan trung binh tren test va tren huan luyen.

Ket cuc: `hut_phu` = 0,90 tru do phu thuc hien, nhanh chuan. Duong la vo, am la du.

## Du doan, moi cai mot do tin

Dem qua chay 74 phep thu, sai 37, du bao 27,4 nen em HA do tin xuong.

- **HR1** (tin 55) Cai tot nhat trong nam dai luong dat |Spearman rho| tu 0,30 tro len voi `hut_phu`,
  gop chung cac o.
- **HR2** (tin 40) `nghi_ngo` manh hon `auc_mien` theo |rho|. Noi cach khac, phep tu danh gia cua
  mo hinh bao duoc nhieu hon phep do dich chuyen hiep bien chuan.
- **HR3** (tin 45) Trung vi `auc_mien` vuot 0,80 tren it nhat 6 trong 10 thuoc, tuc cac dong tach
  duoc ro ngay chi voi 30 ho gene khang thuoc.
- **HR4** (tin 35) Noi rong CO CHON LOC, chi noi rong o nhung o bi gan co, lay duoc it nhat 80%
  phan loi do phu cua HK voi khong qua 60% phan gia do rong cua HK.
- **HR5** (tin 50) Bo chon theo chan doan hon bo chon NGAU NHIEN cung so o, ve loi do phu trung binh.
- **HR6** (tin 45) `gene_la` yeu, |rho| duoi 0,20, dung mach voi viec HI da bac bo co che ho so
  gene chua tung thay.

Tong so lan sai du bao: 3,30 tren 6.

## Quy tac rong

- HR1, HR2, HR6 can tu 40 o tro len co ca dai luong lan do phu thuc hien. Duoi do in
  "khong phai phep thu", khong in DAT hay TRUOT.
- HR3 can tu 8 thuoc tro len, moi thuoc tu 3 o. Duoi do khong phai phep thu.
- HR4, HR5 can tu 6 thuoc tro len ma bo chon gan co cho IT NHAT MOT o va KHONG PHAI TAT CA o.
  Gan het hoac gan khong thi no khong phai bo chon. Duoi do khong phai phep thu.

## Quy tac doc

- **Nhat quan trong:** do phu nhanh chuan tinh lai o day phai khop voi
  `results/mic_cheo_dong_20270130/hk_theo_o.csv` trong vong 0,01 tren nhung o co o ca hai. Neu lech
  hon, NGHI CAI DAT TRUOC khi tin bat ky ket qua nao.
- Neu HR1 dat ma HR4 truot thi chan doan chi XEP HANG duoc chu khong LAI duoc. Phai bao cao no la
  cong cu theo doi, khong phai chinh sach.
- Neu HR5 truot, tuc ngau nhien cung tot bang chan doan, thi phan loi cua HR4 neu co chi la he qua
  cua viec noi rong mot so o bat ky. Khi do phai kiem tra xem tap o bi gan co co don thuan la tap o
  it mau khong, bang cach tuong quan co voi `n_te`.
- Neu MOI rho deu nguoc dau voi co che, tuc cang nghi ngo thi do phu cang tot, thi do la phat hien
  va phai bao cao, khong duoc bo.
- **Chong loi nguoi thang cuoc:** em thu NAM dai luong tren khoang 70 o. Ban tom tat phai in CA NAM
  gia tri rho va phai noi ro la da thu nam cai, khong duoc chi khoe cai tot nhat. Nguong cua HR1
  ap cho cai tot nhat, nhung con so nay la hau nghiem va phai goi dung ten nhu vay.
