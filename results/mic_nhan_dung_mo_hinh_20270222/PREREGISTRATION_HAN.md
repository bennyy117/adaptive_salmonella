# Chot truoc dot HAN: cham lai cac phep chua phia mo hinh va Hinh 5A bang nhan khang dung theo CLSI

Viet 20:58 ngay 14/12/2026, dem 91. KHONG sua tep nay sau khi chay. Neu phai bo sung mot cho hong phat
hien TRUOC khi co ket qua dung nhan nao, ghi ngay trong tep kem gio va ly do.

## Vi sao dot nay ton tai

Quy uoc nhan khang `t >= log2(R)` dung o moi dot truoc goi sai ca kiem duyet phai "> v" khi 2v bang R
(phien HAH phat hien, phien dieu phoi xac nhan). Nhan dung la `nhan_khang(t, kind, rmin, "kiem_duyet")`
trong `code/gr1_mic/hah_kha_thi.py`. Ty le bo sot, va do do gia moi don vi bo sot tranh duoc tren Hinh
5A, deu dung tren quy uoc sai. Dot nay cham lai: tang cuong (HAB), bo ti le odds (HAA), bon nhanh cua
HAI, va, de tra loi cau hoi thu tu cua bon phep chua, ca dot giai thua HY (trong so can bang lop, gop
cheo dong cong trong so).

## Dem kha thi (chi dem nhan, chua cham ket qua mo hinh nao)

- Toan doan he, bay thuoc co nguong: 631 ca khang theo quy uoc, **868** theo nhan dung (sulfisoxazole
  them 227, cefoxitin them 10).
- 51 o co nguong trong bo o cua HAB va HAA. O co it nhat 5 ca khang (dieu kien de ti le bo sot xac
  dinh): **23** theo quy uoc, **29** theo nhan dung (sulfisoxazole them 6 o). Tong ca khang tren cac o
  ay: 574 va **804**.
- Dot HY: thuoc co it nhat 20 ca khang (dieu kien vao phep tinh gia): 5 theo quy uoc, **6** theo nhan
  dung (them sulfisoxazole).
- Thoi gian: HAB 15 phut, HAA 7 phut, HY 15 phut tren mot luong cho ca hai phia; dot nay chi chay lai
  phan phu thuoc nhan nen vua trong mot tieng.

## Da biet truoc khi viet tep nay

- So cu cua Hinh 5A: tang cuong (1,011; 0,053), trong so can bang lop (1,067; 0,027), gop cheo dong cong
  trong so (1,247; 0,237), bo ti le odds (1,922; 0,677).
- **Nhanh tuyen tinh theo nhan dung da tinh roi**, mo ta, trong dot HAI (`results/mic_gcn_thu_tu_20270221/
  nhan_dung_hai.txt`): bo sot gop P1 0,0808 (so voi 0,1080 theo quy uoc), mlp 0,0398, gcn 0,1505,
  xao 0,1928, don 0,1007. Vi vay em **khong** dat du doan nao cho bon nhanh HAI; chung duoc bao cao lai
  cho sach, khong cham.
- Ti le dam goi chac nhay KHONG phu thuoc nhan khang (no tinh tren moi bo gen giu lai), va so muc cung
  vay, tru o nhanh can bang lop cua HY la noi nhan di vao ham muc tieu. Nen voi tang cuong, bo ti le
  odds va nhanh hieu chuan cua HY, chi ti le bo sot va gia moi don vi doi; ti so be rong doi chi qua bo
  loc o suy bien cua HY.

## Lam gi

- `code/gr1_mic/han_chay.py`: chay lai can tren mot phia (gop diem lech cheo dong, nguong khong trong
  so) cua lin, tang cuong (`mo_hinh_tang_cuong.fit_tang_cuong`) va bo ti le odds
  (`mo_hinh_khong_ti_le.fit_khong_ti_le`), dung cach chon o cua `chay_hab.py`/`chay_haa.py`, tren 51 o
  co nguong; cham ca hai nhan; luu ma tran xac suat va diem lech tung bo gen.
- `code/gr1_mic/han_hy.py`: chep `chay_hy.py`, chay hai lan, mot lan moi nhan. Lan nhan dung thi trong
  so can bang lop cung dung nhan dung.
- Gop dung kieu cua tung dot goc: HAB va HAA gop ti le bo sot theo so ca khang va ti le dam quyet theo
  so bo gen giu lai, ban KHONG loc, roi gia = |chenh dam quyet / chenh bo sot|. Ti so be rong cua HAB la
  trung binh theo thuoc da loc (1,011), cua HAA la gop khong loc (1,922). HY: bo o co tap vo dung tren
  0,50 hay dam quyet duoi 0,50 o bat ky nhanh nao, trung binh theo thuoc; gia tren cac thuoc co it nhat
  20 ca khang, ti so be rong tren cac thuoc co du do phu, dung nhu `code/gr1_catalog/verify.py`.

## Cong vao

- **G1**: chay lai voi nhan quy uoc phai cho LAI DUNG, tung o, cac cot `vd1`, `chac`, `bo_sot` cua nhanh
  A va B trong `hab_theo_o.csv` va `haa_theo_o.csv` (lech duoi 1e-9). Truot thi cac du doan cua dot ay
  la khong phai phep thu.
- **G2**: `han_hy.py --nhan quy_uoc` phai cho lai dung moi cot cua `hy_theo_o.csv`. Truot thi moi du
  doan dung den HY (HAN5 toi HAN10) la khong phai phep thu.

## Du doan, moi cai mot do tin

Moi so "dung nhan" duoi day la so tinh lai theo nhan dung; "lin dung nhan" la 0,0808 da biet.

- **HAN1** (tin 85) Tang cuong van giam bo sot theo nhan dung: bo sot gop cua no duoi 0,0808.
- **HAN2** (tin 70) Gia moi don vi cua tang cuong theo nhan dung TANG len tren 0,053 (mau so co lai vi
  bo sot cua nen tut tu 0,1080 xuong 0,0808 ma chenh dam quyet giu nguyen).
- **HAN3** (tin 90) Bo ti le odds van giam bo sot theo nhan dung: bo sot gop duoi 0,0808.
- **HAN4** (tin 70) Gia moi don vi cua bo ti le odds theo nhan dung TANG len tren 0,677.
- **HAN5** (tin 80) Thu tu cua bon phep chua theo ti so be rong giu nguyen: tang cuong < trong so can
  bang < gop cheo dong cong trong so < bo ti le odds.
- **HAN6** (tin 45) Thu tu theo GIA giu nguyen: trong so can bang < tang cuong < gop cheo dong cong
  trong so < bo ti le odds.
- **HAN7** (tin 65) Tuong quan Pearson giua ti so be rong va gia tren bon diem dung nhan tu 0,90 tro len
  (so cu 0,993).
- **HAN8** (tin 55) Trong so can bang lop van la phep chua RE NHAT theo nhan dung.
- **HAN9** (tin 60) Gia cua trong so can bang lop theo nhan dung TANG len tren 0,027.
- **HAN10** (tin 50) Gia cua gop cheo dong cong trong so theo nhan dung nam trong 0,10 quanh 0,237.

Tong so lan sai du bao: 3,30 tren 10.

## Quy tac rong

- Gia moi don vi chi xac dinh khi bo sot doi it nhat 0,01 theo chieu GIAM; neu khong, du doan ve gia
  cua phep chua ay, va moi du doan thu tu dung den no (HAN6, HAN7, HAN8), la khong phai phep thu.
- HAN5 toi HAN10 can G2 dat va ca bon diem dung nhan tinh duoc.
- HAN1 toi HAN4 can G1 dat cho dot tuong ung.

## Quy tac doc

- Neu HAN6 va HAN7 deu dat: Hinh 5A dung nguyen y nghia, chi thay bon con so.
- Neu thu tu gia doi ma Pearson van tu 0,90: tieu chi dung ve do lon, cau ve xep hang (rho 0,800) phai
  viet lai theo so moi.
- Neu Pearson duoi 0,90: cau "ti so be rong du bao gia" phai ha xuong, va ghi ro la do sua nhan.
- Moi so cu va so dung nhan in canh nhau trong mot bang CSV, ca khi bat loi. Hinh 5B (quet trong so)
  nam ngoai pham vi dot nay va phai ghi ro la chua cham lai.
