# Chot truoc dot HV: can bao nhieu dong trong tap huan luyen thi bao dam moi giu

Viet 11:24 ngay 14/12/2026. KHONG sua tep nay sau khi chay.

## Vi sao dot nay ton tai

Dot HT tim ra cach tot nhat: gop diem lech cheo dong CONG trong so ti so hop ly, dat do phu 0,9220
va 9 tren 10 thuoc dung muc danh nghia. Nhung ca ba dot HK, HT, HU deu chay voi **bay** dong trong
tap huan luyen, vi do la tat ca nhung gi doan he nay co.

Cau hoi trien khai la: **bao nhieu dong thi du?** Mot phong thi nghiem co ba serovar khong the dung
mot phep chua da do voi bay. Va day cung la gioi han chinh con lai cua ban thao, da ghi trong
`results/ban_thao_2_mic/KHUNG_VI.md`.

## Thiet ke lieu luong

Voi moi thuoc va moi serovar giu lai, boc ngau nhien k serovar huan luyen trong so bay con lai, voi
k chay qua **2, 3, 4, 5, 7**, moi k boc **hai lan** voi hat giong co dinh tu md5. Voi moi lan boc,
chay ba nhanh:

- **A** conformal chia doi chuan tren tap huan luyen k dong ay
- **C** gop diem lech cheo dong trong k dong ay (nen can k tu 2)
- **D** nhanh C cong trong so ti so hop ly, tuc cach tot nhat cua dot HT

Do do phu hai phia va so muc trung binh. Luu y: dot nay HA nguong so dong toi thieu tu 5 xuong 2, vi
do chinh la bien dang do; moi so lieu cua dot nay chi so trong noi bo dot nay, khong so truc tiep voi
cac dot truoc.

## Du doan, moi cai mot do tin

Dem nay da chay 74 phep thu that, sai 39, du bao 30,3 (dem lai tu `du_doan_tat_ca.csv` luc 11:24),
nen em HA do tin xuong.

- **HV1** (tin 70) Do phu cua nhanh D TANG theo k tren it nhat 7 trong 10 thuoc, do bang he so
  tuong quan hang Spearman giua k va do phu duong.
- **HV2** (tin 60) O k bang 2, nhanh D KHONG dat muc danh nghia 0,90 tren it nhat 7 trong 10 thuoc.
- **HV3** (tin 55) Muc loi BAO HOA: muc tang do phu tu k=5 len k=7 NHO HON muc tang tu k=2 len k=3,
  tinh trung binh qua cac thuoc.
- **HV4** (tin 50) Nhanh A cung tang theo k (vi mo hinh khop tren nhieu du lieu hon) nhung TANG IT
  HON nhanh D, so muc tang tu k=2 len k=7.
- **HV5** (tin 45) So muc trung binh cua nhanh D GIAM khi k tang, tren it nhat 6 trong 10 thuoc.
- **HV6** (tin 40) Co mot nguong: o k bang 2 va 3, nhanh D KHONG hon nhanh A ve do phu tren da so
  thuoc; tu k bang 4 tro len thi co.

Tong so lan sai du bao: 2,80 tren 6.

## Quy tac rong

- HV1, HV2, HV4, HV5, HV6 can tu 8 thuoc tro len co du lieu o CA NAM muc k. Duoi do in
  "khong phai phep thu".
- HV3 can tu 8 thuoc tro len co du lieu o ca k=2, 3, 5, 7. Duoi do khong phai phep thu.
- Moi o (thuoc, serovar giu lai, k, lan boc) chi tinh khi tap test co tu 20 quan sat do chinh xac,
  tap huan luyen co tu 120 quan sat va tu 2 muc phan biet, va nhanh C gop duoc tu 2 dong.
- **Chan nghiem suy bien:** o nao ma mot nhanh tra tap bang TOAN BO luoi tren hon 50% quan sat thi o
  ay bi loai khoi moi phep so cua nhanh ay va phai in ro. Neu loai xong con duoi 8 thuoc thi khong
  phai phep thu.

## Quy tac doc

- **Nhat quan trong:** o k bang 7, nhanh C phai xap xi `phu_rong` cua dot HR va nhanh A xap xi
  `phu_hep`, trong vong 0,05 trung binh. Khong doi hoi khop tuyet doi vi k=7 o day van boc ngau
  nhien tu bay dong tuc lay ca bay, nhung tap hieu chuan cua nhanh A duoc boc lai voi hat giong
  khac. Neu lech hon 0,05, NGHI CAI DAT TRUOC khi tin bat ky ket qua nao.
- Neu HV1 TRUOT, tuc do phu KHONG tang theo so dong, thi phat bieu "gop cheo dong hoat dong nho bien
  thien giua cac dong" bi nghi ngo va phai kiem lai bang cach xem do tan cua nguong theo k.
- Neu HV2 TRUOT, tuc hai dong da du, thi do la mot ket qua **manh va bat ngo** va phai kiem ky xem
  co phai o k=2 tap diem lech qua nho nen nguong ve toi da khong (xem ghi chu ky thuat 10:38: duoi
  19 diem thi nguong vo dung).
- Neu HV5 TRUOT theo huong so muc TANG khi k tang, phai bao cao, vi no nguoc voi truc giac.
- **Chong loi nguoi thang cuoc:** ba nhanh nhan nam muc k. Ban tom tat in bang day du ba nhan nam,
  khong chi khoe duong cong dep nhat.
