# Chot truoc dot HS: doi HAM MUC TIEU, kiem thang ket luan cua dot HQ

Viet 10:25 ngay 14/12/2026. KHONG sua tep nay sau khi chay.

## Vi sao dot nay ton tai

Dot HQ do duoc hai dieu cung luc. Dua diem bo phan loai VAO mo hinh thu tu nhu mot cot dac trung
thi KHONG giup (2 tren 5 thuoc) va con lam hong do phu chung. Nhung dat no lam CHOT CHAN o tang
quyet dinh thi chua duoc nhieu: bo sot trung binh 0,323 xuong 0,085.

Tu do em suy ra: van de nam o HAM MUC TIEU cua mo hinh thu tu, no toi uu hop ly tren toan luoi pha
loang noi dai da so bo gen la nhay, nen no co he so lai ngay ca khi cot dac trung mang dung tin hieu.

Do la mot SUY LUAN, chua phai mot phep do. Dot nay do no. Neu doi ham muc tieu ma khong giup gi thi
suy luan ay SAI va phai rut, va phat bieu dung phai la van de nam o QUY TAC QUYET DINH chu khong o
ham muc tieu.

## Nam nhanh

- **A** nen, y het dot HQ nhanh A: hop ly co kiem duyet khong trong so.
- **B** hop ly co TRONG SO CAN BANG: quan sat khang duoc keo len bang tong trong so voi quan sat
  nhay, y het `class_weight="balanced"` da lam bo phan loai thang cua dot HP chay tot.
- **C** hop ly cong PHAT LECH: cong kappa nhan khoi xac suat nam duoi muc that, kappa dat co dinh
  bang 1,0, KHONG do tim. Em ghi ro la khong do tim, mot ban co do tim co the hon.
- **D** nhanh A cong chot chan o tang quyet dinh, y het dot HQ nhanh C. Day la MOC so sanh.
- **E** nhanh B cong chot chan, de xem doi ham muc tieu co CONG THEM gi vao chot chan khong.

Thuoc, chia, do phu, ti le dam quyet, ti le bo sot: y het dot HQ, de so sanh duoc truc tiep.

## Du doan, moi cai mot do tin

Dem nay (cac dot HG toi HR) da chay 57 phep thu that, sai 30, du bao 22,1 nen em HA do tin xuong.

- **HS1** (tin 55) Trong so can bang (B) giam duoc bo sot so voi nen A tren it nhat 4 thuoc du dieu kien.
- **HS2** (tin 60) Cai tot hon trong B va C VAN co ti le bo sot trung binh CAO HON D, tuc doi ham muc
  tieu khong bang chot chan o tang quyet dinh.
- **HS3** (tin 50) Ti le dam quyet trung binh cua B THAP HON cua D, tuc doi ham muc tieu tra gia
  dat hon.
- **HS4** (tin 40) Phat lech (C) hon trong so (B) ve bo sot trung binh.
- **HS5** (tin 45) E, tuc B cong chot chan, hon D ve bo sot trung binh it nhat 0,02.
- **HS6** (tin 55) Doi ham muc tieu lam HONG do phu mot phia so voi A tren it nhat 6 trong 10 thuoc.

Tong so lan sai du bao: 2,95 tren 6.

## Quy tac rong

- HS1, HS2, HS3, HS4, HS5 can tu 4 thuoc tro len co tu 20 ca khang trong tap test VA co nguong S
  cua CLSI. Duoi do in "khong phai phep thu".
- HS6 can tu 8 thuoc tro len co do phu tinh duoc cho ca A lan B. Duoi do khong phai phep thu.
- **Chan nghiem suy bien:** thuoc nao ma mot nhanh co ti le dam quyet duoi 0,50 thi thuoc ay bi LOAI
  khoi moi phep so sanh bo sot cua nhanh ay, va phai in ro da loai cai gi. Mot chot chan tu choi gan
  het thi di nhien khong bo sot gi, do khong phai thanh tich. Neu loai xong con duoi 4 thuoc thi
  khong phai phep thu.

## Quy tac doc

- **Nhat quan trong:** `bo_sot_A` tung thuoc phai khop voi `bo_sot_A` cua `hq_theo_o.csv` trong vong
  0,01, va `bo_sot_D` phai khop voi `bo_sot_C` cua tep ay trong vong 0,01. Neu lech hon, NGHI CAI DAT
  TRUOC khi tin bat ky ket qua nao.
- Neu HS1 TRUOT, tuc trong so can bang khong giup o bat cu dau, thi suy luan "van de o ham muc tieu"
  cua dot HQ SAI. Phai gan dinh chinh vao dau ban tom tat cua HQ, va phat bieu lai thanh "van de o
  quy tac quyet dinh".
- Neu C xap xi B va ca hai xap xi mot phep DAY DEU len, thi phai kiem xem hieu ung cua C co dung lai
  duoc bang cach HA phan vi conformal khong. Neu duoc, phai goi dung ten: do khong phai doi ham muc
  tieu, do chi la hieu chuan lai.
- **Chong loi nguoi thang cuoc:** nam nhanh tren chung 5 thuoc. Ban tom tat phai in so cua CA NAM
  nhanh tren tung thuoc, khong duoc chi khoe nhanh thang.
