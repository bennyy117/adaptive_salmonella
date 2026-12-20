# Chot truoc dot HAG: kiem dinh ngoai, mu, tren serovar ngoai tam serovar cua cohort

Viet 19:14 ngay 14/12/2026 (gio may, lenh `date`). **KHONG sua tep nay sau khi chay.** Neu thay mot
lo hong TRUOC khi co ket qua nao cua dot nay, ghi bo sung o cuoi tep kem gio va ly do.

Dot nay nham vao gioi han thu nhat cua ban thao thu hai: "mot cohort, tam dong". Tam serovar cua cohort
do script lay du lieu cu ghi cung trong ma, moi serovar toi da 350 bo gen. BV-BRC con nhieu serovar
khac co MIC do that. Cau hoi: duong ong khuyen nghi, khop tren CA tam serovar, co giu duoc do phu, ti
le bo sot va ti le dam quyet tren serovar no chua tung thay khong.

## Da biet gi truoc khi viet (de nguoi doc biet cai gi khong mu)

Chua tinh BAT KY dai luong nao cua mo hinh tren bo gen serovar moi hay bo gen doi chung. Da biet:

1. **Kha thi** (`hag_dem.txt`, `hag_kha_thi.csv`): so bo gen, so do chinh xac, so ca khang theo
   serovar va thuoc. Nguon: `genome_amr`, taxon 590, `evidence = Laboratory Method`, `mg/L`,
   83.241 ban ghi, dung bang `numFound`, 5.276 bo gen, khong bo gen nao thieu metadata.
2. **Dong thuan dac trung** (`hag_dac_trung.txt`): quy tac chot o `QUY_TAC_DAC_TRUNG_HAG.md`
   (19:07) chon cach P1a, giu 9 thuoc, loai streptomycin (ho aadA bi mot ban ghi nhiem sac the gan
   nhu moi bo gen mang lam hong: mang 1,000 so voi 0,185 o X, kappa 0). **Sulfisoxazole khong bi
   loai**, trai voi du kien: con so 4,75 phan tram la loi cua bo tach cu, khong phai loi chu giai.
   Sau khi chon cach, da xem ti le mang 12 ho o tung nhom test (chi dac trung, khong nhan).
3. **Kiem cai dat tren cohort** (truoc chot, chi cohort, chi dac trung X): goi `BoDuDoanMIC` qua
   khung cua dot nay, giu Kentucky, chloramphenicol: do phu 0,9394, 2,242 muc, dam quyet 0,9102.
   O tuong ung cua dot HY nhanh 11 la 0,9351, 2,264, 0,9143. Lech 0,0043 do phu (mot bo gen tren
   231). Hai o nalidixic acid dau tien cua lan bo mot serovar tren X (Anatum 0,9605, Enteritidis
   0,9224) trung HY nhanh 11 toi bon chu so. Lan bo mot serovar day du tren X va tren sp_gene dang
   chay luc viet, ket qua se dung lam moc, khong phai ket cuc.
4. **Moc tu cac dot truoc, X, bo mot serovar**: dot HY nhanh 11 (duong ong khuyen nghi), 51 o cua
   bay thuoc co nguong: do phu trung binh o 0,926, nhanh 00 (chia doi chuan) 0,861, 11 hon 00 o
   62,7 phan tram so o; dam quyet 0,799 so voi 0,881; bo sot gop 0,0122 tren 574 ca khang so voi
   0,1167. Dot HR, 67 o cua chin thuoc giu lai: `phu_rong` trung binh 0,902, trung vi 0,942, tu 0,85
   tro len o 82,1 phan tram so o; `phu_hep` trung binh 0,865.

## Thiet ke

**Huan luyen.** Dung tap cua ban thao: `chay_hc.load()`, bo gen co trong X, serovar thuoc tam serovar,
moi thuoc bo trung theo bo gen nhu cac dot truoc. Dac trung: 30 cot ho gene dung lai tu sp_gene NDARO
theo cach P1a (`hag_dac_trung_P1a.csv`), **ca huan luyen lan test**, khong dung X.

**Hai nhanh, cung luoi muc (luoi lay tu tap huan luyen, `chay_hi.luoi`):**

- **R, duong ong khuyen nghi**: nguyen `BoDuDoanMIC(alpha=0.10, can_bang=True, cheo_dong=True,
  trong_so=True)`, khop MOT lan moi thuoc tren ca tam serovar. Nhan khang cho trong so lop lay theo
  nguong CLSI (`chay_hc.CLSI` giao thuoc nghien cuu); azithromycin va ceftiofur khong co nguong nen
  trong so lop tu tat, dung nhu giao dien da ghi. Ti so mat do uoc luong rieng cho tung lo test (mot
  serovar moi, mot thuoc), giua tap cham diem lech cheo dong va lo ay, nhu mot phong thi nghiem nhan
  mot lo bo gen cua dong moi.
- **S, chia doi chuan**: tap hieu chuan max(40, 25 phan tram) quan sat do chinh xac cua tap huan
  luyen, rut ngau nhien, hat giong tu MD5 cua `thuoc|HAG`; mo hinh trien khai khop tren phan con lai,
  khong trong so lop; nguong theo `chay_ho.nguong` (numpy "higher", nhu cac dot truoc).

**Test.** Mot o la (nhom, thuoc).

- **Moi**: muoi nhom serovar dat san 60 bo gen co MIC tren it nhat nam thuoc nghien cuu: Typhimurium
  (gop var. 5- va var. Copenhagen), Hadar, Reading, Schwarzengrund, Derby, I 4,[5],12:i:- (gop ba cach
  viet), Agona, Senftenberg, IIIa 18:z4,z23:- (phan loai IIIa, arizonae), Muenchen. Bo moi bo gen co
  trong `external_amr_raw.csv`, bo bo gen trung biosample, bo cap (bo gen, thuoc) co ban ghi mau thuan.
- **Doi chung**: bo gen cua Kentucky, Heidelberg, Enteritidis co trong pool nhung KHONG co trong cohort
  (serovar da thay, bo gen chua thay). Saintpaul co 53 bo gen, duoi san, khong dung.

**Muc test ngoai luoi.** Muc cua quan sat test duoc dua ve luoi huan luyen bang
`searchsorted(luoi, t)` roi cat vao [0, K-1]: muc nam giua hai muc luoi thuoc ve muc luoi tren no,
muc vuot dau luoi thuoc ve muc dau, dung voi y nghia hai dau mo cua mo hinh logit tich luy.

**Dai luong.**

- Do phu hai phia: chi quan sat do chinh xac. Mot o du dieu kien khi co tu 20 quan sat do chinh xac
  (quy tac cua ban thao). Thong ke chinh: **trung binh khong trong so cua do phu theo o** tren cac o du
  dieu kien. Do phu gop theo quan sat in kem, khong cham.
- Bo sot: ca khang (`t >= log2(R CLSI)`, quy tac cua ban thao, moi dau) nhan loi goi chac nhay
  (`muc[U] <= log2(S CLSI)`). Thong ke chinh: **gop theo quan sat** tren moi ca khang cua cac thuoc
  co nguong. Ti le theo thuoc in kem.
- Dam quyet: ti le quan sat (moi loai) nhan loi goi chac nhay, thuoc co nguong, gop theo quan sat.

## Dem dung dai luong, dung nhanh, truoc khi dat vach

Tu `hag_kha_thi.csv`, chin thuoc giu lai:

| dai luong | moi | doi chung |
|---|---|---|
| o du dieu kien do phu (tu 20 quan sat chinh xac) | 82, trai du 10 nhom (7 toi 9 o moi nhom) | 25, ca 3 nhom |
| quan sat chinh xac trong cac o ay | 11.764 | 4.892 |
| quan sat moi loai, bay thuoc co nguong | 14.683 | 6.001 |
| ca khang, bay thuoc co nguong | 1.065 | 384 |
| ca khang theo thuoc | AMC 435, FOX 351, GEN 199, CHL 69, NAL 10, CIP 1, FIS 0 | AMC 130, FOX 114, GEN 125, CHL 12, NAL 3 |
| ca khang cua Typhimurium | 763 tren 1.065 | khong ap dung |
| gentamicin: ca khang, so nhom co ca khang | 199, ca 10 nhom | |

**Hai dieu dem ra phai noi truoc.** Typhimurium chiem 72 phan tram ca khang va khoang 41 phan tram
quan sat co nguong, nen moi con so gop deu nghieng ve no; moi con so gop duoi day in them ban bo
Typhimurium. Va sulfisoxazole khong co ca khang nao theo quy tac cua ban thao (ca khang ghi la "> 256"
nam duoi nguong 512), ciprofloxacin co mot ca, nen bo sot thuc chat do tren nam thuoc.

## Du doan, moi cai mot do tin

Tong do tin 825 tren 13 du doan, tuc du kien sai 4,75 cai.

**(a) Do phu hai phia**

- **HAG1** (tin 70) Trung binh do phu theo o cua R tren cac o moi du dieu kien dat tu 0,88 tro len.
- **HAG2** (tin 80) Trung binh do phu theo o cua R lon hon cua S, tren cung tap o.
- **HAG3** (tin 60) Hieu ay (R tru S) tu 0,03 tro len.
- **HAG4** (tin 55) R dat do phu tu 0,85 tro len o it nhat 80 phan tram so o moi du dieu kien.

**(b) Bo sot ca khang**

- **HAG5** (tin 60) Ti le bo sot gop cua R tren 1.065 ca khang cua serovar moi khong qua 0,05.
- **HAG6** (tin 80) Ti le bo sot gop cua R nho hon cua S (nghiem ngat).
- **HAG7** (tin 60) Ti le bo sot cua R o gentamicin (199 ca khang, trai du 10 nhom, chi 36 o
  Typhimurium) khong qua 0,10.

**(c) Dam quyet**

- **HAG8** (tin 65) Ti le dam quyet gop cua R tren 14.683 quan sat co nguong tu 0,70 tro len.
- **HAG9** (tin 85) Ti le dam quyet gop cua R nho hon cua S (nghiem ngat): an toan mua bang de dat.

**(d) So voi pham vi bo mot serovar trong cohort** (`results/mic_bao_truoc_20270206/hr_theo_o.csv`,
cot `phu_rong`, la nhanh gop cheo dong; moi thuoc lay [min, max] tren cac o cua thuoc ay)

Neu o moi hoan doi duoc voi o bo mot serovar thi xac suat mot o moi nam trong [min, max] cua n o cu
la (n-1)/(n+1), tuc 0,67 toi 0,78 o day (5 toi 8 o moi thuoc), trung binh khoang 0,76; nam duoi min
khoang 0,12.

- **HAG10** (tin 65) Ti le o moi co do phu R DUOI min cua thuoc minh khong qua 0,10.
- **HAG11** (tin 55) Ti le o moi co do phu R NAM TRONG [min, max] cua thuoc minh tu 0,70 tro len.

**Doi chung va do khong dong nhat**

- **HAG12** (tin 60) Trung binh do phu theo o cua R tren o doi chung (serovar da thay, bo gen chua
  thay) cao hon hoac bang tren o moi.
- **HAG13** (tin 30) IIIa 18:z4,z23:- (khac phan loai) co trung binh do phu theo o cua R THAP NHAT
  trong muoi nhom moi. Muc ngau nhien la 10 phan tram.

## Quy tac rong

- HAG1 toi HAG4, HAG10, HAG11 can tu 40 o moi du dieu kien, trai tu 6 nhom tro len. Duoi do in
  "khong phai phep thu".
- HAG12 can tu 15 o doi chung du dieu kien. HAG13 can moi nhom moi co tu 5 o du dieu kien.
- HAG5, HAG6 can tu 30 ca khang gop, trai tu 3 thuoc tro len. HAG7 can tu 30 ca khang gentamicin
  trai tu 5 nhom.
- HAG8, HAG9 can tu 500 quan sat co nguong.
- **Ngoai luoi**: neu qua 20 phan tram quan sat chinh xac cua cac o moi du dieu kien nam ngoai luoi
  huan luyen, moi du doan ve do phu (HAG1 toi HAG4, HAG10 toi HAG13) la "khong phai phep thu". Tu 5
  toi 20 phan tram thi van cham, nhung phai in them do phu tren rieng quan sat nam tren luoi.
- Neu `BoDuDoanMIC` lui ve chia doi chuan (`.da_cheo_dong` sai) o thuoc nao, cac o cua thuoc ay van
  tinh cho R nhung phai bao ten.

## Quy tac doc

- **Nhat quan trong** (kiem cai dat): lan bo mot serovar cua nhanh R tren X qua khung nay
  (`hag_kiem_x.csv`) phai khop `phu_11` cua `results/mic_giai_thua_20270211/hy_theo_o.csv` trong vong
  0,02 trung binh tuyet doi tren cac o co o ca hai. Lech hon thi NGHI CAI DAT truoc khi tin ket qua.
- **Doi nguon dac trung**: lan bo mot serovar cua R tren sp_gene (`hag_loso_sp.csv`) so voi tren X cho
  biet rieng tac dong cua viec doi nguon chu giai. Neu do phu theo o tut qua 0,02 trung binh khi doi
  sang sp_gene, thi phan tut tren serovar moi phai doc tru di phan ay.
- R giu (HAG1, HAG10 dat) va S tut (HAG2 dat): gioi han "tam dong" yeu di. Ban thao duoc noi: tren
  muoi serovar chua thay, cung co so du lieu, cung panel, dac trung tu chu giai BV-BRC, do phu giu
  quanh muc danh nghia. Khong duoc noi la kiem dinh ngoai DOC LAP: cung co so du lieu, cung kieu
  panel, chu yeu cung chuong trinh giam sat.
- R tut tren moi VA tut tren doi chung: lech o cap bo du lieu (nam, phong thi nghiem, panel, chu giai),
  khong phai o cap dong. Ban thao phai noi do phu khong song sot khi doi nguon du lieu, ngay ca trong
  cung serovar.
- R tut tren moi nhung giu tren doi chung: gioi han "tam dong" la that. Ban thao phai noi tap cham
  diem lech cheo dong khong trai du rong su da dang giua cac dong.
- Do phu giu nhung bo sot cao (HAG5 truot): manh trong so lop khong chuyen duoc. Phai mo ta cac ca
  bo sot theo co mang ho quyet dinh hay khong, nhu hinh 6 cua ban thao. Mo ta, khong phai phep thu.
- Dam quyet sap (duoi 0,50): trong so ti le mat do tu choi cam ket tren dong moi. Trung thuc nhung
  mat gia tri; phai bao cai gia ay.
- Chi IIIa vo: bao nhu mot ranh gioi phan loai, khong phai ranh gioi serovar.
- **Typhimurium**: moi con so gop in ca ban bo Typhimurium. Neu ket luan doi chieu khi bo no thi phai
  noi ra, khong duoc chon ban dep.
- **Chong loi nguoi thang cuoc**: in moi du doan, ca dat ca truot, va in moi o, khong chi o dep. Cach
  dung dac trung da duoc chon theo quy tac viet truoc; hai cach khong duoc chon (P0, P1) KHONG duoc
  chay lai tren serovar moi de tim cach "tot hon".
- Chay MOT lan. Neu sau khi chay thay loi cai dat, sua roi chay lai, giu ca hai tep, bao ca loi lan
  tac dong cua no, nhu dot HY da lam voi tep `_LOI_TAP_TEST`.
