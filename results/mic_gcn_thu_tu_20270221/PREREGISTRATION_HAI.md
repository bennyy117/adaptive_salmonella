# Chot truoc dot HAI: bieu dien hoc duoc (MLP, GCN tren do thi ho gene) cho MIC thu tu co kiem duyet

Viet 19:24 ngay 14/12/2026, dem 91. KHONG sua tep nay sau khi chay. Neu phai bo sung mot cho hong
phat hien TRUOC khi co ket qua, ghi ngay trong tep kem gio va ly do.

## Vi sao dot nay ton tai

Ban thao thu hai ghi rang bieu dien hoc tren do thi chua duoc thu va la "lan thu tu nhien nhat tiep
theo cho mot mo hinh nen manh hon". GR1 cua anh la mot GCN, nen day la cau hoi kien truc anh van hoi.
Ba lan truoc da thu lam mo hinh nen manh hon: lam giau dac trung (HZ), bo ti le odds (HAA), tang cuong
gradient tren chinh ham hop ly (HAB). Theo quy tac da chot, ca ba khong "manh hon deu": tang cuong chi
nang log hop ly giu lai tren 4 trong 10 thuoc. Dot nay hoi lan thu tu, bang dung thuoc do ay.

Bang chung truoc phai ton trong: GraphSAGE tren do thi hai phia bo gen va yeu to quyet dinh thua dac
trung mot nong ho gene khi goi nhi phan (F1 0,519 so voi 0,724, `results/transfer_bipartite_gnn.csv`),
va k mer thang khi chia ngau nhien nhung thua khi bo mot serovar (`results/loso_kmer_vs_mechanism.csv`).

## Da lam truoc khi viet tep nay (khong cham nhan cua muoi thuoc nghien cuu)

- **Ham hop ly viet lai bang torch** (`code/gr1_mic/hai_mo_hinh.py`), float64, so voi
  `mo_hinh_thu_tu.loglik` tren cung tham so: 20 bo tham so ngau nhien (K 3 toi 9, ca ba kieu kiem
  duyet) va hai thuoc ngoai nghien cuu voi tham so tu chinh `TT.fit`: lech lon nhat 8,9 nhan 10 mu
  am 16. Bo toi uu torch (L-BFGS, tim buoc Wolfe manh) tren mo hinh tuyen tinh dat muc tieu phat cua
  scipy, thap hon 2 toi 3 phan trieu. Xem `kiem_hop_ly.txt`.
- **Do thi**: NPMI giua hai ho tren 0,30 VA it nhat 5 bo gen mang ca hai, tinh tren tap huan luyen
  cua MOI lan khop. Dem tren 1.677 bo gen (khong dung nhan): 30 canh, 14 dinh co canh, bac trung binh
  4,29. Xao giu bac (doi canh kep, 20 lan so canh) **giu lai 16 tren 30 canh goc**: do thi nho va dac
  nen phep xao giu bac buoc phai giu khoang mot nua. Vi the em them doi chung thu hai, do thi RONG.
- **Kha thi**: cung bo o voi HAB, 74 o tren 10 thuoc (amoxicillin/clavulanic 5, ciprofloxacin 6,
  streptomycin 7, con lai 8). 10.700 quan sat do chinh xac giu lai, 14.462 tong. Ti le bo sot chi
  xac dinh tren **23 o** (it nhat 5 ca khang), tong **574 ca khang**, o nam thuoc; doi 0,01 trong ti
  le bo sot gop la khoang 6 ca. Mot o day du (5 nhanh, khoang 9 lan khop moi nhanh, ca hai cach hieu
  chuan) mat khoang 2 phut tren mot luong; 74 o chia ba tien trinh khoang mot gio.
- **Chon do phat lam** (`code/gr1_mic/hai_chinh.py`, `hai_chot_lam.py`) tren BON THUOC NGOAI nghien
  cuu: ampicillin, tetracycline, ceftriaxone, trimethoprim/sulfamethoxazole. Cung bo gen va cung 30
  ho gene nhung nhan khong thuoc bai. Bo mot serovar, tieu chi log hop ly co kiem duyet giu lai gop
  tren moi o; hoa trong 1e-4 thi lay lam lon hon. Luoi 0,01 / 0,03 / 0,1 / 0,3 / 1 / 3 / 10.
  **Ket qua chon** (`chon_lam.txt`, `hai_lam_chot.json`), viet ra day truoc khi cham doan he nghien
  cuu: mlp lam 3, gcn lam 1, xao lam 1, don lam 3. Log hop ly gop tren bon thuoc ngoai nghien cuu, o
  lam da chon: lin am 0,3405; mlp am 0,3359; don am 0,3318; **gcn am 0,3751; xao am 0,3735**. Theo
  thuoc: gcn THUA lin tren ca 4 thuoc, thua don tren ca 4, va hon xao tren 2 trong 4. mlp hon lin tren
  1 trong 4, don hon lin tren 2 trong 4. Nghia la tren bon thuoc nay, lan truyen tren do thi dong xuat
  hien lam HAI, con do thi that hay xao thi nhu nhau. Cac do tin duoi day dat SAU khi biet dieu nay,
  va em noi ro la vay: day la xem truoc tren nhan khac, khong phai tren doan he nghien cuu.
  So buoc: gcn o lam 1 trung binh 1.472 tren toi da 1.500 (gradient trung vi 0,097), tuc thuong cham
  tran so buoc; tran so buoc la mot phan cua dinh nghia mo hinh, giong nhau o buoc chon va buoc chay.

## Nam nhanh, cung dau ra logit tich luy co kiem duyet

  P(bac <= j | x) = sigmoid(theta_j - eta(x)), theta tang dan, ham hop ly y het `mo_hinh_thu_tu`.

- **lin** mo hinh tuyen tinh cua bai, `mo_hinh_thu_tu.fit` lam 1, tuc nhanh A cua HAB.
- **mlp** eta = w2 . tanh(W1' x + b1), 16 don vi an.
- **gcn** eta = w2 . tanh(H' x + b1), H = A tanh(A E Wa + ba) Wb. E la nhung hoc duoc (16 chieu) cua
  30 ho, A la ma tran ke chuan hoa Kipf va Welling cua do thi tren. Bieu dien bo gen la TONG cac hang
  cua H ung voi ho no mang, roi qua tanh. MLP chinh la GCN voi H tu do, nen hai mo hinh long nhau va
  khac nhau dung o cho do thi rang buoc H.
- **xao** y het gcn, do thi xao giu bac voi hat giong rieng cho moi lan khop.
- **don** y het gcn, do thi rong (A la ma tran don vi): khong lan truyen gi.

Ca bon nhanh hoc: phat lam nhan tong binh phuong moi trong so (khong phat nguong, khong phat chan),
cong vao TONG am log hop ly, y het `mo_hinh_thu_tu._nll`. L-BFGS toan lo, toi da 1.500 buoc, float64,
mot luong. Hat giong khoi tao rut tu md5 cua (thuoc, o, lan khop), giong nhau giua gcn, xao va don.
Them mot lan khop chinh thu hai cua gcn voi hat giong khac, chi de do nhieu khoi tao (mo ta).

## Cach chon o va hai cach hieu chuan

Cach chon o, chia 75/25 va hat giong giu NGUYEN nhu `code/gr1_mic/chay_hab.py`.

- **P1 (giong HAB, de dat canh diem tang cuong tren Hinh 5)**: tap hai phia bang conformal chia doi
  chuan 75/25 trong tap huan luyen; can tren mot phia bang gop diem lech cheo dong, nguong khong trong
  so. Ti le bo sot va ti le dam goi chac nhay tinh tu can tren mot phia.
- **P2 (cach bai khuyen nghi, nhu `bo_du_doan_mic.py` voi cheo_dong va trong_so bat)**: ca hai phia
  lan mot phia deu gop diem lech cheo dong, nguong co trong so ti so mat do giua bo gen hieu chuan va
  bo gen test. Ham muc tieu KHONG nhan trong so can bang lop: dot nay so mo hinh nen, khong so ham muc
  tieu.

Phep do moi o: log hop ly co kiem duyet tren moi quan sat giu lai (chinh), do dong thuan thiet yeu tren
quan sat do chinh xac (muc co xac suat lon nhat cach gia tri ghi khong qua mot bac), va voi ca P1 lan
P2: do phu hai phia, so muc trung binh, ti le tap vo dung, ti le bo sot va ti le dam goi chac nhay tren
bay thuoc co nguong CLSI.

Gop theo dung quy uoc HAB: log hop ly theo so quan sat giu lai, do dong thuan, do phu va so muc theo so
quan sat do chinh xac, ti le dam quyet theo so quan sat giu lai, ti le bo sot theo so ca khang. Bang
theo thuoc bo o suy bien theo cap (bo o neu mot cot vo dung cua MOT trong hai nhanh dang so vuot
0,50). Ti so be rong = trung binh theo thuoc cua so muc nhanh hoc chia trung binh theo thuoc cua lin,
tren ban da loc. Bo sot va dam quyet gop tren ban KHONG LOC, nhu HAB.

**Gia moi don vi bo sot tranh duoc** = so diem dam quyet mat di chia so diem bo sot giam di, so voi
lin, tren ban khong loc. Chi xac dinh khi bo sot gop GIAM it nhat 0,01 (khoang 6 ca); con lai la "khong
phai phep chua", in ro va KHONG dat len Hinh 5. Em in kem tri tuyet doi kieu HAB de doi chieu, vi cong
thuc cua HAB lay tri tuyet doi nen se cho mot con so duong ca khi bo sot TANG.

## Cong vao, truoc moi cham diem

- **G0**: nhanh lin phai lap lai cot _A cua `results/mic_tang_cuong_20270216/hab_theo_o.csv` tren ca 74
  o: log hop ly lech duoi 1e-6, cac cot con lai trung han. Neu truot, moi du doan la khong phai phep
  thu cho toi khi tim ra loi, va tom tat phai noi ro.

## Du doan, moi cai mot do tin

Hieu chuan cua em: 120 phep thu gan nhat trong `du_doan_tat_ca.csv` dat 69, ky vong 70,3; nen em giu
nguyen cach dat do tin.

- **HAI1** (tin 90) gcn KHONG nang log hop ly giu lai so voi lin tren tu 6 trong 10 thuoc (dung thuoc
  do HAB1, loc theo cap). Tuc theo quy tac cua bai, gcn khong phai mo hinh nen manh hon deu.
- **HAI2** (tin 75) mlp KHONG nang log hop ly giu lai so voi lin tren tu 6 trong 10 thuoc.
- **HAI3** (tin 80) gcn KHONG hon do thi xao giu bac ve log hop ly giu lai tren tu 7 trong 10 thuoc.
- **HAI4** (tin 75) do thi rong (don) hon gcn ve log hop ly giu lai tren tu 6 trong 10 thuoc, tuc lan
  truyen tren do thi dong xuat hien lam hai chu khong giup.
- **HAI5** (tin 60) do dong thuan thiet yeu gop (74 o, theo so quan sat do chinh xac) cua gcn cach lin
  khong qua 0,01.
- **HAI6** (tin 55) ti so be rong P1 cua gcn so voi lin nam trong [0,95; 1,10].
- **HAI7** (tin 55) do phu P2 theo thuoc cua gcn cach lin khong qua 0,03 tren tu 8 thuoc (hieu chuan
  khong phu thuoc mo hinh, nen do phu phai gan nhu dung yen khi doi mo hinh).
- **HAI8** (tin 45) NEU gcn giam bo sot gop P1 it nhat 0,01 thi gia moi don vi cua no nam trong 0,15
  cua duong Hinh 5A (gia bang 0,712 nhan ti so be rong tru 0,686, lay lai bang polyfit tu bon diem).
- **HAI9** (tin 35) gcn ha ti le bo sot gop P1 (ban khong loc) xuong duoi lin.
- **HAI10** (tin 50) loi log hop ly theo o cua gcn so voi lin tuong quan hang duong voi loi cua tang
  cuong so voi nen (HAB, cot ll_B tru ll_A) tren 74 o, rho tren 0,20: cho nao mo hinh linh hoat hon
  thang hay thua thi ca hai cung thang hay thua.

Tong so lan sai du bao: 3,80 tren 10.

Phan tich phu MO TA, khong cham: (a) ti le bo sot voi nhan khang DUNG theo CLSI (phien HAH chi ra quy
uoc `t >= log2(R)` goi sai ca "> v" khi 2v = R: sulfisoxazole 227 ca, cefoxitin 10 ca); dot nay giu
quy uoc cu cho moi phep cham de so duoc voi HAB, va tinh lai bang nhan dung tu du doan da luu
(`code/gr1_mic/hai_nhan_dung.py`). (b) Cung cac phep so voi tuyen tinh cho mlp, xao, don, in day du.
(c) So o va thuoc ma moi nhanh hoc hon tang cuong.

## Quy tac rong

- HAI1 toi HAI4 can tu 8 thuoc tro len tinh duoc ca hai nhanh sau khi loc theo cap.
- HAI7 can tu 8 thuoc co do phu P2 cua ca hai nhanh sau khi loc P2 theo cap.
- HAI8 chi la phep thu khi bo sot gop P1 cua gcn GIAM it nhat 0,01 so voi lin; neu khong, khong phai
  phep thu.
- HAI9 can ti le bo sot gop tinh duoc cho ca hai nhanh.
- Neu G0 truot: moi du doan khong phai phep thu.

## Quy tac doc, chot truoc

- **"Bieu dien hoc giup"** cho mot nhanh khi va chi khi ca ba: (a) nang log hop ly giu lai tren tu 6
  trong 10 thuoc, dung thuoc do HAB1; (b) trung binh theo thuoc cua log hop ly cao hon lin; (c) do dong
  thuan gop khong tut qua 0,01. Neu gcn dat ca ba, cau gioi han cua ban thao ("chua co mo hinh co kiem
  duyet nao manh hon") phai sua. Neu mlp dat ma gcn khong, thi phi tuyen giup ma do thi khong.
- Neu ca mlp lan gcn khong dat, phat bieu cho ban thao la: **bon huong doc lap (lam giau dac trung, bo
  ti le odds, tang cuong, bieu dien hoc gom MLP va GCN tren do thi ho gene) deu khong cho mo hinh manh
  hon deu**, va cau "bieu dien do thi chua duoc thu" phai bo.
- **"Cau truc do thi quan trong"** khi va chi khi gcn hon CA HAI doi chung (xao va don) ve log hop ly
  giu lai tren tu 7 trong 10 thuoc moi cai. Nguoc lai: khong cho thay do thi quan trong.
- **Nhieu khoi tao**: neu trung vi theo o cua |gcn tru gcn hat giong hai| LON HON trung vi theo o cua
  |gcn tru xao|, thi so sanh do thi nam trong nhieu khoi tao va khong doc duoc theo chieu nao, du HAI3
  va HAI4 ra sao.
- **Hinh 5**: diem cua gcn (va mlp) dung P1, cung giao thuc voi diem tang cuong. Neu bo sot giam it
  nhat 0,01 thi diem ay vao Hinh 5 va HAI8 cho biet no co nam gan duong giua bon phep chua khong. Neu
  khong giam thi ghi la "khong phai phep chua" va khong ve. P2 in kem, khong ve.
- **Chong khop qua**: in khoang cach log hop ly huan luyen tru giu lai cua moi nhanh.
- **Chong nguoi thang cuoc**: in bang day du nam nhanh nhan muoi thuoc, ca khi bat loi.
