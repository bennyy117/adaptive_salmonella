# Dot HAG: quy tac dung dac trung va loai thuoc, viet TRUOC khi do do dong thuan voi X

Viet 19:07 ngay 14/12/2026 (gio may, lenh `date`). Chua khop mo hinh nao, chua tinh ket cuc nao tren
bo gen serovar moi. Da dem: so bo gen, so do chinh xac, so ca khang theo serovar va thuoc
(`hag_kha_thi.csv`, `hag_dem.txt`). Da doc: tu vung `product` cua sp_gene NDARO va phan bo identity
cua vai nhom san pham. CHUA tinh do dong thuan nao giua sp_gene va X.

## Dieu da thay o tu vung, truoc khi do gi

1. Bo tach cu cua du an (`external_fetch.fam`: lay `gene`, neu trong thi lay chu dung sau `=>`)
   bo sot nguyen nhom sul: san pham `Dihydropteroate synthase type-2 @ Sulfonamide resistance protein`
   khong co `=>`, va o 1.725 bo gen truong `gene` trong. Day dung la nguon cua 4,75 so voi 19,78.
2. Mot san pham `ANT(3'')-Ia (AadA family) @ ANT(9)-I` co o 6.296 tren 6.385 bo gen, identity
   khoang 98, do phu truy van 90. Co o gan nhu moi bo gen thi khong the la gene thu nhan. Bo tach cu
   doi no thanh `ant` khi `gene` trong va thanh `aadA` khi `gene` la `aadA`.
3. Truong `evidence` cua sp_gene tron hai doi chu giai: `BLAT` (cu) va `AMRFinderPlus: ...` (moi,
   co ca `POINTP` la dot bien diem). Hai doi nay co the khac nhau theo nam nop, tuc theo serovar.

## Hai cach dung, ca hai deu tinh va deu bao cao

- **P0, cach cu cua du an**: `external_fetch.fam` roi `canon.canon`, voi hai luat cua
  `build_unified.family` (folP bo, blaPSE thanh blaCARB). Giu 30 cot cua X.
- **P1, cach tach theo van ban san pham**, van qua `canon.canon` lam anh xa ho. Doc toan bo chuoi
  `product` (va `gene` neu co), tim theo thu tu: `Sulfonamide resistance` hoac `sul` thanh sul;
  `DNA gyrase subunit A` thanh gyrA, `subunit B` thanh gyrB; `topoisomerase IV subunit A` thanh parC;
  `Dihydrofolate reductase` hoac `Dfr` thanh dfrA; `FosA` thanh fosA; `Qnr` thanh qnr;
  `AAC(6')-Ib-cr` thanh aac6Ib-cr; `ANT(3'')` hoac `AadA family` thanh aadA; `ANT(2'')` thanh ant;
  con lai lay chu dung sau `=>` dau tien roi qua `canon`. Them mot loc: chi giu ban ghi co identity
  tu 99 tro len VA do phu truy van tu 95 tro len, de bo cac ban ghi dong dang nhiem sac the (muc 2).
  Ban P1 khong loc (P1a) cung tinh va bao cao, de thay loc ay doi gi.

## Do dong thuan, va chon cach

Do tren bo gen cohort tam serovar co it nhat mot MIC do that cua mot thuoc nghien cuu (tap huan
luyen thuc te). Moi ho: ti le mang theo X va theo cach dung, kappa Cohen, do nhay va do dac hieu
lay X lam chuan.

Chon cach dung xuong duoi: cach nao cho NHIEU thuoc qua quy tac duoi day hon thi chon; hoa thi chon
cach co trung vi kappa tren cac ho co ti le mang theo X tu 2 phan tram tro len cao hon. Moi cach da
thu deu in ra, khong chi in cach thang.

## Quy tac loai thuoc, chot ngay day

Ho quyet dinh cua tung thuoc (anh xa `canon.FAM_DRUG` cua du an, them ba thuoc no khong co):

| thuoc | ho quyet dinh |
|---|---|
| amoxicillin/clavulanic acid | blaCMY (cac ho con lai cua FAM_DRUG khong co trong 30 cot) |
| cefoxitin | blaCMY, blaFOX |
| ceftiofur | blaCMY, blaFOX, blaCTX-M, blaSHV, blaHERA (danh sach ceftriaxone cua FAM_DRUG giao 30 cot) |
| chloramphenicol | floR, cat, cmlA |
| ciprofloxacin | qnr, gyrA, parC, aac6Ib-cr, oqx |
| nalidixic acid | qnr, gyrA, parC, oqx |
| gentamicin | aac, aph |
| sulfisoxazole | sul |
| streptomycin | aadA, aph, ant |
| azithromycin | mph, msr, ere |

Chi so cap thuoc: mang IT NHAT MOT ho quyet dinh. **Mot thuoc bi loai neu kappa cua chi so cap thuoc
giua cach dung da chon va X, tren bo gen huan luyen co MIC cua thuoc ay, duoi 0,80.** Thuoc bi loai
khong vao bat ky du doan nao cua dot HAG. Kappa tung ho van in ra de doc, nhung khong dung de loai.

Ly do chon 0,80: o muc ay hai nguon "gan nhu trung" theo thang Landis va Koch. Duoi muc ay thi duong
ong dung tren sp_gene khong con la duong ong cua ban thao nua, va mot ket qua tren no khong noi duoc
gi ve ban thao.
