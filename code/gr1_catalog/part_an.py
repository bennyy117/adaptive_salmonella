"""Dot AN: nalidixic acid (NAL), thuoc ma tinh khang khong mat theo plasmid.

  python code/gr1_catalog/part_an.py > results/gr1_catalog_20261208/part_an_console.txt

Tien de cua ban chot truoc: khang NAL la do dot bien diem tren nhiem sac the (gyrA, parC), khong
roi mat theo plasmid. Neu mot bo gen thuoc nhom bat thuong (khang thuoc chinh ma trong ho gene) lai
ghi khang NAL trong khi khong mang dot bien nao, thi "mat plasmid" khong giai thich duoc o ay. Dot
nay dem chuyen do tren cohort noi bo, kem mot phan nho o cohort ngoai (AN10). Muc HN8 o phan hau
nghiem dem lai chinh tien de ay tren cohort noi bo.

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_AN.md. Cho nao ban chot truoc de
ngo thi script lay cach doc sat chu nhat va in mot dong "CHU Y cach doc" ngay tai cho. Thu tu: cong
kiem G0 truoc, roi tung du doan AN1 toi AN10, roi cac muc "phai bao du ket qua the nao", cuoi cung
moi toi phan HAU NGHIEM (khong chot truoc, khong cham diem).
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact

sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
pd.set_option("display.max_colwidth", 140)

NAL4 = ["qnr", "gyrA", "parC", "oqx"]          # cot NAL cua danh muc
KQ = []                                        # bang tong ket du doan


def chot(ma, loi, quan_sat, dat):
    """In dong ket cua mot du doan. dat = True / False / None (khong danh gia duoc)."""
    v = "khong danh gia duoc" if dat is None else ("dat" if dat else "TRUOT")
    print(f"{ma} du doan: {loi} -> {quan_sat} -> {v}")
    KQ.append(dict(du_doan=ma, noi_dung=loi, quan_sat=quan_sat, ket_qua=v))


def ho_cua(row):
    """Chuoi ten cac ho gene ma mot dong cua ma tran ho mang."""
    v = [c for c, x in zip(row.index, row.to_numpy()) if x > 0]
    return " ".join(v) if v else "(khong ho nao)"


def cham(X, y, fams):
    """Cham luat 'mang it nhat mot ho trong fams -> goi khang' tren nhan nhi phan y."""
    p = K.rule_pred(X, {"NAL": list(fams)}, "NAL")
    tp = int((y & p).sum()); fn = int((y & ~p).sum())
    fp = int((~y & p).sum()); tn = int((~y & ~p).sum())
    return dict(n=int(len(y)), R=int(y.sum()), TP=tp, FN=fn, FP=fp, TN=tn,
                bo_sot=round(fn / max(tp + fn, 1), 4), bao_nham=round(fp / max(fp + tn, 1), 4),
                f1=round(2 * tp / max(2 * tp + fn + fp, 1), 4))


# ---------------------------------------------------------------- nap du lieu
s, _, _ = C.load()
Xfam, Yint, _, _ = K.load_internal()
assert set(Xfam.index) == set(s.index), "ma tran ho noi bo khong khop bang s"
Xfam = Xfam.reindex(s.index); Yint = Yint.reindex(s.index)
assert Xfam.shape[1] == 30, "ma tran ho phai co 30 cot"
Xe, Ye, sv = K.load_external()
GOC = {d: list(v) for d, v in K.CN.FAM_DRUG.items()}
SUA = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
assert sorted(GOC["NAL"]) == sorted(NAL4) and sorted(SUA["NAL"]) == sorted(NAL4), \
    "cot NAL cua danh muc khong con la qnr gyrA parC oqx"
nal = s.pat.map(lambda p: "Nal" in p).to_numpy()            # khang NAL = co token Nal trong s.pat
assert (nal == (Yint["NAL"].to_numpy() > 0)).all()
print("=" * 30, "du lieu")
print(f"{len(s)} bo gen noi bo | {Xfam.shape[1]} cot ho gene | khang NAL (token Nal trong s.pat): "
      f"{int(nal.sum())} | con lai coi la nhay: {int((~nal).sum())}")
print(f"cot NAL cua danh muc goc: {GOC['NAL']} | cua danh muc sua 08/12: {SUA['NAL']} (khong doi)")
print(f"cohort ngoai: {len(Xe)} bo gen | o NAL co nhan: {int(Ye['NAL'].notna().sum())} | "
      f"khang: {int((Ye['NAL'] == 1).sum())}")

# ---------------------------------------------------------------- G0
print("\n" + "=" * 30, "G0 cong kiem: NAL co duoc do moi nam khong")
yr_all = s.year.to_numpy()
co = {f: Xfam[f].to_numpy() > 0 for f in Xfam.columns}
mut_all = co["gyrA"] | co["parC"]
rows = []
for y in sorted(np.unique(yr_all)):
    m = yr_all == y
    rows.append(dict(nam=int(y), n_bo_gen=int(m.sum()), khang_NAL=int((nal & m).sum()),
                     mang_gyrA_hoac_parC=int((mut_all & m).sum()),
                     trong_so_ay_khang_NAL=int((nal & mut_all & m).sum()),
                     mang_gyrA=int((co["gyrA"] & m).sum()), mang_parC=int((co["parC"] & m).sum()),
                     mang_qnr=int((co["qnr"] & m).sum()), mang_oqx=int((co["oqx"] & m).sum()),
                     mang_gyrB=int((co["gyrB"] & m).sum())))
G = pd.DataFrame(rows)
G.to_csv(OUT / "an_g0_theo_nam.csv", index=False)
print(G.to_string(index=False))
khoi = []                                       # khoi nam lien nhau o cuoi co 0 bo gen khang NAL
for y in sorted(G.nam, reverse=True):
    if int(G.loc[G.nam == y, "khang_NAL"].iloc[0]) == 0:
        khoi.append(int(y))
    else:
        break
khoi = sorted(khoi)
n_mut_khoi = int(G.loc[G.nam.isin(khoi), "mang_gyrA_hoac_parC"].sum())
g0_kich = len(khoi) > 0 and n_mut_khoi >= 3
print("CHU Y cach doc: 'khoi nam lien nhau o cuoi' = chuoi nam DAI NHAT tinh nguoc tu nam cuoi ma moi "
      "nam deu co 0 bo gen khang NAL; 'co tu 3 bo gen mang gyrA hoac parC' dem GOP ca khoi.")
if khoi:
    tung_nam = G.loc[G.nam.isin(khoi), "mang_gyrA_hoac_parC"].tolist()
    print(f"khoi nam cuoi co 0 bo gen khang NAL: {khoi} | bo gen mang gyrA hoac parC trong khoi: "
          f"{n_mut_khoi} (tung nam {tung_nam})")
    print(f"  cach doc khac (MOI nam cua khoi deu co tu 3 bo gen mang): "
          f"{'cung kich cong' if min(tung_nam) >= 3 else 'khong kich cong'}")
else:
    print(f"khoi nam cuoi co 0 bo gen khang NAL: khong co (nam cuoi {int(G.nam.max())} co "
          f"{int(G.khang_NAL.iloc[-1])} bo gen khang NAL)")
if g0_kich:
    giu = ~np.isin(yr_all, khoi)
    print(f"G0: NAL coi nhu KHONG DO o {khoi}. Moi con so noi bo duoi day chi tinh tren cac nam con "
          f"lai: {int(giu.sum())} tren {len(s)} bo gen.")
else:
    giu = np.ones(len(s), bool)
    print(f"G0: cong KHONG kich (khong co khoi nam cuoi nao vua 0 bo gen khang NAL vua co tu 3 bo gen "
          f"mang gyrA hoac parC). Giu ca {len(np.unique(yr_all))} nam, {len(s)} bo gen.")
nam_khong_khang = G.nam[G.khang_NAL == 0].tolist()
print(f"nam co 0 bo gen khang NAL (o bat ky dau): {nam_khong_khang if nam_khong_khang else 'khong nam nao'}"
      + "".join(f" | nam {y}: {int(G.mang_gyrA_hoac_parC[G.nam == y].iloc[0])} bo gen mang gyrA hoac "
                f"parC, {int(G.mang_qnr[G.nam == y].iloc[0])} mang qnr" for y in nam_khong_khang))

# S20 lay tren bang day du, dung nhu part_ah4.py, roi moi cat theo cong kiem
t_gen = C.genome_table(s)
kt = t_gen.index[t_gen.nFN.values > 0]
n_s20_day_du = len(kt)
s = s[giu]; Xfam = Xfam[giu]; nal = nal[giu]
co = {f: Xfam[f].to_numpy() > 0 for f in Xfam.columns}
yr = s.year.to_numpy()
N = len(s)
STT = np.arange(N)

# ---------------------------------------------------------------- cac tap chot truoc
print("\n" + "=" * 30, "cac tap chot truoc")
anyR = np.zeros(N, bool)
for d in K.PRIMARY:
    anyR |= (s[f"{d}_c"] == "R").to_numpy()
n_ho = Xfam.sum(axis=1).to_numpy()
zero = n_ho == 0                                 # mang 0 tren 30 ho
S20 = s.index.isin(kt)
Z16 = anyR & zero
rule = K.rule_pred(Xfam, SUA, "NAL")             # luat tra gene cho NAL: qnr gyrA parC oqx
trong = nal & ~rule                              # khang NAL trong gene
bao = ~nal & rule                                # o bao nham cua NAL
donor = anyR & ~S20                              # nhom cho
nen = zero & ~anyR                               # tap tinh muc nen b
cu = np.isin(yr, [2015, 2016])
print(f"S20 (nFN > 0 trong C.genome_table, nhu AH4): {n_s20_day_du} bo gen tren bang day du; "
      f"{int(S20.sum())} sau cong kiem")
print(f"khang (Concl == R) it nhat mot trong bay thuoc chinh: {int(anyR.sum())} bo gen | "
      f"mang 0 tren 30 ho: {int(zero.sum())} bo gen")
print(f"Z16 (khang it nhat mot thuoc chinh VA mang 0 tren 30 ho): dem ra {int(Z16.sum())} bo gen "
      f"(ban chot truoc goi la 16) | trong S20: {int((Z16 & S20).sum())} | ngoai S20: "
      f"{int((Z16 & ~S20).sum())}")
if int(Z16.sum()) != 16:
    print(f"  CHU Y: so dem khong ra 16. Theo ban chot truoc, bao ca hai (16 va {int(Z16.sum())}) "
          f"va dung so dem that {int(Z16.sum())}.")
print(f"S20 khong thuoc Z16: {int((S20 & ~Z16).sum())} bo gen (mang it nhat mot ho, hoac khong R "
      f"thuoc chinh nao)")
print(f"nhom cho (khang it nhat mot thuoc chinh, khong thuoc S20): {int(donor.sum())} bo gen, trong "
      f"do 2015 va 2016: {int((donor & cu).sum())}")
print(f"tap muc nen (0 ho, khong khang thuoc chinh nao): {int(nen.sum())} bo gen")
tp = int((nal & rule).sum())
print(f"luat NAL (qnr gyrA parC oqx) tren {N} bo gen: khang {int(nal.sum())} | bat dung {tp} | "
      f"bo sot {int(trong.sum())} | bao nham {int(bao.sum())} | nhay goi dung "
      f"{int((~nal & ~rule).sum())}   (dot L ghi 28 / 21 / 7 / 20)")
Zt = s.loc[Z16, ["Specimen ID", "year", "Region Name", "k300", "Resistance Pattern"]].copy()
Zt.columns = ["so_mau", "nam", "vung", "cum_k300", "kieu_hinh"]
Zt["thuoc_S20"] = S20[Z16]
Zt["khang_NAL"] = nal[Z16]
Zt = Zt.sort_values("so_mau")
Zt.to_csv(OUT / "an_z16.csv")
print(f"\ncac bo gen cua Z16 ({len(Zt)}):")
print(Zt.to_string(index=False))

# ---------------------------------------------------------------- bang tung bo gen khang NAL trong gene
print("\n" + "=" * 30, "bang tung bo gen khang NAL trong gene (phai bao)")
m_ = s["Specimen ID"].str.extract(r"^(\d{4}[A-Z]+)-(\d+)")       # nhu part_a_posthoc.py
assert m_.notna().all().all(), "co Specimen ID khong khop mau so"
pre = m_[0].to_numpy(); num = m_[1].astype(int).to_numpy()
k300 = s.k300.to_numpy()


def lien(i, tap):
    """Cac bo gen cua tap (khac chinh no) cung tien to, so hieu lech khong qua 2."""
    return np.where(tap & (pre == pre[i]) & (np.abs(num - num[i]) <= 2) & (STT != i))[0]


def kc(i, tap):
    """Khoang cach so hieu toi bo gen gan nhat cua tap, cung tien to (khac chinh no)."""
    j = np.where(tap & (pre == pre[i]) & (STT != i))[0]
    return int(np.abs(num[j] - num[i]).min()) if len(j) else np.nan


def dong(i):
    """Ti le khang NAL trong cung cum k300, bo chinh bo gen dang xet."""
    anh = (k300 == k300[i]) & (STT != i)
    n = int(anh.sum())
    return (float(nal[anh].mean()) if n else np.nan), n, int(nal[anh].sum())


rows = []
for i in np.where(trong)[0]:
    j = lien(i, S20); tl, n_anh, r_anh = dong(i)
    rows.append(dict(genome=s.index[i], so_mau=s["Specimen ID"].iloc[i], nam=int(yr[i]),
                     vung=s["Region Name"].iloc[i], cum_k300=int(k300[i]), cum_k150=int(s.k150.iloc[i]),
                     kieu_hinh=s["Resistance Pattern"].iloc[i],
                     chi_Nal=bool(s.pat.iloc[i] == ["Nal"]), khang_thuoc_chinh=bool(anyR[i]),
                     n_ho=int(n_ho[i]), ho=ho_cua(Xfam.iloc[i]), gyrB=bool(co["gyrB"][i]),
                     thuoc_S20=bool(S20[i]), thuoc_Z16=bool(Z16[i]),
                     lien_S20=bool(len(j)), lien_voi=" ".join(s["Specimen ID"].iloc[j]),
                     kc_S20_gan_nhat=kc(i, S20), n_anh_cum=n_anh, anh_khang_NAL=r_anh,
                     ti_le_NAL_dong=round(tl, 4) if n_anh else np.nan))
T = pd.DataFrame(rows).sort_values("so_mau").reset_index(drop=True)
nT = len(T)
Tcsv = T.merge(Xfam.add_prefix("ho_").rename_axis("genome").reset_index(),
               on="genome", how="left") if nT else T
Tcsv.to_csv(OUT / "an_khang_nal_trong_gene.csv", index=False)
print(f"{nT} bo gen khang NAL ma khong mang ho nao trong qnr, gyrA, parC, oqx")
if nT:
    print(T[["so_mau", "nam", "vung", "cum_k300", "kieu_hinh", "n_ho", "ho", "gyrB", "thuoc_S20",
             "thuoc_Z16", "lien_S20", "lien_voi", "kc_S20_gan_nhat"]].to_string(index=False))
    print("30 ho cua tung bo gen: cot 'ho' o tren liet du cac ho bo gen mang (cac ho con lai deu 0); "
          "30 cot 0/1 nam trong an_khang_nal_trong_gene.csv")
    print(T[["so_mau", "genome", "cum_k150", "n_anh_cum", "anh_khang_NAL", "ti_le_NAL_dong",
             "chi_Nal"]].to_string(index=False))
if nT != 7:
    print(f"CHU Y: ban chot truoc viet 'tren 7'; so bo gen dem ra o day la {nT}. Cac du doan AN3 toi "
          f"AN7 va AN9 cham tren tu so dung nhu loi van, mau so that la {nT}.")

# ---------------------------------------------------------------- AN1
print("\n" + "=" * 30, "AN1 ti le khang NAL trong nhom cho")
nd = int(donor.sum()); rd = int((nal & donor).sum())
ndc = int((donor & cu).sum()); rdc = int((nal & donor & cu).sum())
q_tat = rd / nd if nd else np.nan
q_cu = rdc / ndc if ndc else np.nan
lo_t, hi_t = K.wilson(rd, nd); lo_c, hi_c = K.wilson(rdc, ndc)
print("CHU Y cach doc: q_cu la MOT ti le gop hai nam 2015 va 2016 (thoi ky cu), khong phai hai ti le.")
print(f"q_tat (ca cohort):      {rd} tren {nd} = {q_tat:.4f} [{lo_t:.4f}; {hi_t:.4f}]")
print(f"q_cu  (2015 va 2016):   {rdc} tren {ndc} = {q_cu:.4f} [{lo_c:.4f}; {hi_c:.4f}]")
Q = pd.DataFrame([dict(nam=int(y), nhom_cho=int((donor & (yr == y)).sum()),
                       khang_NAL=int((nal & donor & (yr == y)).sum())) for y in sorted(np.unique(yr))])
Q["ti_le"] = (Q.khang_NAL / Q.nhom_cho.where(Q.nhom_cho > 0)).round(4)
Q.to_csv(OUT / "an_nhom_cho_theo_nam.csv", index=False)
print("nhom cho theo nam:")
print(Q.to_string(index=False))
chot("AN1", "q_tat duoi 0,10", f"q_tat = {q_tat:.4f} ({rd} tren {nd})",
     None if not nd else bool(q_tat < 0.10))

# ---------------------------------------------------------------- AN2
print("\n" + "=" * 30, "AN2 bao nhieu bo gen cua Z16 khang NAL, va ti so hop ly")
nZ = int(Z16.sum()); k = int((nal & Z16).sum())
nb = int(nen.sum()); rb = int((nal & nen).sum())
b = rb / nb if nb else np.nan
lo_b, hi_b = K.wilson(rb, nb)
b_dung = b if rb > 0 else hi_b
print(f"k = {k} bo gen khang NAL trong Z16 ({nZ} bo gen)")
if k:
    print(Zt[Zt.khang_NAL].to_string(index=False))
print(f"muc nen b: {rb} tren {nb} = {b:.5f} [{lo_b:.5f}; {hi_b:.5f}]")
if rb == 0:
    print(f"  b bang 0 nen thay bang can tren Wilson 95 phan tram: {hi_b:.5f}")
LR = {}
for ten, q in (("q_cu", q_cu), ("q_tat", q_tat)):
    p1 = float(binom.pmf(k, nZ, q)); p0 = float(binom.pmf(k, nZ, b_dung))
    LR[ten] = p1 / p0 if p0 > 0 else np.inf
    print(f"LR voi {ten} = {q:.4f}: P(k={k} | quan the khac) = {p1:.5g}; "
          f"P(k={k} | mat plasmid, b = {b_dung:.5f}) = {p0:.5g}; LR = {LR[ten]:.4g} "
          f"(so ky vong duoi quan the khac {nZ * q:.2f}, duoi mat plasmid {nZ * b_dung:.3f})")
print("luat doc chot truoc (dung LR voi q_cu, dung dinh nghia):")
if k >= 2 and LR["q_cu"] >= 10:
    print(f"  k = {k} tu 2 tro len va LR = {LR['q_cu']:.4g} tu 10: mat plasmid KHONG the la loi giai "
          f"thich duy nhat cho nhom bat thuong.")
elif k >= 2:
    print(f"  k = {k} tu 2 tro len nhung LR = {LR['q_cu']:.4g} duoi 10: luat doc chot truoc khong co "
          f"nhanh cho truong hop nay; bao LR, khong ket luan.")
elif k == 1:
    print(f"  k = 1: goi y, bao LR = {LR['q_cu']:.4g}, khong ket luan.")
else:
    print(f"  k = 0: gan nhu khong co thong tin. Viet 'khong tach duoc', LR = {LR['q_cu']:.4g}; "
          f"KHONG viet 'ung ho mat plasmid'.")
chot("AN2", "k bang 0", f"k = {k} tren {nZ} bo gen cua Z16", bool(k == 0))
pd.DataFrame([dict(q_cu=q_cu, q_cu_tu=rdc, q_cu_mau=ndc, q_tat=q_tat, q_tat_tu=rd, q_tat_mau=nd,
                   b=b, b_tu=rb, b_mau=nb, b_can_tren_wilson=hi_b, b_dung_trong_LR=b_dung,
                   n_Z16=nZ, k=k, LR_q_cu=LR["q_cu"], LR_q_tat=LR["q_tat"],
                   n_S20=int(S20.sum()), n_nhom_cho=nd, g0_kich=bool(g0_kich))]).to_csv(
    OUT / "an_q_b_k_lr.csv", index=False)

# ---------------------------------------------------------------- AN3
print("\n" + "=" * 30, "AN3 bo gen khang NAL trong gene co thuoc S20 khong")
n3 = int((trong & S20).sum())
print(f"{n3} tren {nT} bo gen khang NAL trong gene thuoc S20"
      + (f": {' '.join(T.so_mau[T.thuoc_S20])}" if n3 else ""))
print(f"(thuoc Z16: {int((trong & Z16).sum())} tren {nT})")
chot("AN3", "khong qua 1 bo gen khang NAL trong gene thuoc S20", f"{n3} tren {nT}",
     None if not nT else bool(n3 <= 1))

# ---------------------------------------------------------------- AN4
print("\n" + "=" * 30, "AN4 cac bo gen ay co don vao 2015 va 2016 khong")
n4 = int((trong & cu).sum())
ty_cu = float(cu.mean())
print("theo nam:", {int(y): int((trong & (yr == y)).sum()) for y in sorted(np.unique(yr))})
print(f"{n4} tren {nT} thuoc 2015 va 2016; thoi ky ay chiem {int(cu.sum())} tren {N} bo gen = "
      f"{ty_cu:.4f}, nen ky vong neu rai theo co thoi ky la {nT * ty_cu:.2f}")
chot("AN4", "tu 2 toi 4 tren 7 thuoc 2015 va 2016", f"{n4} tren {nT}",
     None if not nT else bool(2 <= n4 <= 4))

# ---------------------------------------------------------------- AN5
print("\n" + "=" * 30, "AN5 gyrB")
n5 = int((trong & co["gyrB"]).sum())
print(f"{n5} tren {nT} bo gen khang NAL trong gene mang gyrB "
      f"(ca cohort: {int(co['gyrB'].sum())} bo gen mang gyrB, trong do khang NAL "
      f"{int((nal & co['gyrB']).sum())})")
chot("AN5", "duoi 3 tren 7 mang gyrB", f"{n5} tren {nT}", None if not nT else bool(n5 < 3))

# ---------------------------------------------------------------- AN6
print("\n" + "=" * 30, "AN6 lien so mau voi S20")
n6 = int(T.lien_S20.sum()) if nT else 0
print("dinh nghia nhu part_a_posthoc.py: cung tien to cua Specimen ID, so hieu lech khong qua 2, "
      "khong tinh chinh no")
if nT:
    print(T[["so_mau", "thuoc_S20", "lien_S20", "lien_voi", "kc_S20_gan_nhat"]].to_string(index=False))
print(f"{n6} tren {nT} bo gen khang NAL trong gene nam lien so mau voi mot bo gen cua S20")
chot("AN6", "khong qua 1 bo gen nam lien so mau voi mot bo gen cua S20", f"{n6} tren {nT}",
     None if not nT else bool(n6 <= 1))

# ---------------------------------------------------------------- AN7
print("\n" + "=" * 30, "AN7 kieu hinh chi mot chu Nal")
n7 = int(T.chi_Nal.sum()) if nT else 0
if nT:
    print("kieu hinh cua tung bo gen:", T.kieu_hinh.value_counts().to_dict())
    lech = int((T.chi_Nal & T.khang_thuoc_chinh).sum())
    print(f"doi chieu: trong {n7} bo gen chi mot chu Nal, so bo gen co Concl == R o mot thuoc chinh: "
          f"{lech}")
chot("AN7", "tu 4 tren 7 co kieu hinh chi mot chu Nal", f"{n7} tren {nT}",
     None if not nT else bool(n7 >= 4))

# ---------------------------------------------------------------- AN8
print("\n" + "=" * 30, "AN8 o bao nham cua NAL la gi")
nfp = int(bao.sum())
chi_qnr = bao & co["qnr"] & ~co["gyrA"] & ~co["parC"]
n8 = int(chi_qnr.sum())
B = s.loc[bao, ["Specimen ID", "year", "Resistance Pattern"]].copy()
B.columns = ["so_mau", "nam", "kieu_hinh"]
B["ho_NAL"] = [" ".join(f for f in NAL4 if co[f][i]) for i in np.where(bao)[0]]
B["gyrB"] = co["gyrB"][bao]
B["qnr_khong_gyrA_parC"] = chi_qnr[bao]
B["ho"] = [ho_cua(Xfam.iloc[i]) for i in np.where(bao)[0]]
B = B.sort_values(["ho_NAL", "so_mau"])
B.to_csv(OUT / "an_bao_nham.csv")
print(f"{nfp} o bao nham (nhay NAL ma mang it nhat mot ho trong qnr gyrA parC oqx); theo to hop ho:")
print(B.ho_NAL.value_counts().to_string())
print(f"{n8} tren {nfp} la bo gen mang qnr ma khong mang gyrA hay parC")
if nfp != 20:
    print(f"CHU Y: ban chot truoc viet 'tren 20'; so o bao nham dem ra la {nfp}.")
chot("AN8", "tu 18 tren 20 o bao nham la bo gen mang qnr ma khong mang gyrA hay parC",
     f"{n8} tren {nfp}", None if not nfp else bool(n8 >= 18))

# ---------------------------------------------------------------- AN9
print("\n" + "=" * 30, "AN9 ti le khang NAL cua dong (cum k300, bo chinh no)")
if nT:
    print(T[["so_mau", "cum_k300", "n_anh_cum", "anh_khang_NAL", "ti_le_NAL_dong"]].to_string(index=False))
v9 = T.ti_le_NAL_dong.dropna().to_numpy() if nT else np.array([])
tv9 = float(np.median(v9)) if len(v9) else np.nan
if nT and len(v9) < nT:
    tv9_0 = float(np.median(T.ti_le_NAL_dong.fillna(0.0).to_numpy()))
    print(f"CHU Y cach doc: {nT - len(v9)} bo gen la thanh vien duy nhat cua cum k300, ti le khong "
          f"dinh nghia duoc; trung vi tinh tren {len(v9)} bo gen con lai = {tv9:.4f}. Neu coi hai ti "
          f"le thieu ay la 0 thi trung vi tren {nT} bo gen = {tv9_0:.4f}.")
print(f"muc so sanh: ti le khang NAL ca cohort {int(nal.sum())} tren {N} = {nal.mean():.4f}")
chot("AN9", "trung vi ti le khang NAL cua dong duoi 0,10",
     f"trung vi = {tv9:.4f} (n = {len(v9)})", None if not len(v9) else bool(tv9 < 0.10))

# ---------------------------------------------------------------- AN10
print("\n" + "=" * 30, "AN10 cohort ngoai: o NAL ma luat bo sot thuoc bo gen nao")
src = K.CO.read_keyed(K.RES / "external_labels_lab_plus_mic_clsi_source.csv", numeric=False)
meta = K.CO.read_keyed(ROOT / "results/seqgraph_data/external_meta.csv", numeric=False)
Yraw = K.CO.read_keyed(K.RES / "external_labels_lab_plus_mic_clsi.csv")
ye = Ye["NAL"].dropna()
Xn = Xe.loc[ye.index]
yb_e = ye.to_numpy() > 0
r_e = K.rule_pred(Xn, SUA, "NAL")
nho_e = Xn.sum(axis=1).to_numpy()
ng = src["NAL"].reindex(ye.index)
ngoai_mt = Yraw.index.difference(Xe.index)
print(f"bang nhan ngoai: {int(Yraw['NAL'].notna().sum())} o NAL co nhan ({int((Yraw['NAL'] == 1).sum())} "
      f"khang) tren {len(Yraw)} bo gen. Trong do {int(Yraw.loc[ngoai_mt, 'NAL'].notna().sum())} o "
      f"({int((Yraw.loc[ngoai_mt, 'NAL'] == 1).sum())} khang) thuoc {len(ngoai_mt)} bo gen nam ngoai "
      f"cohort {len(Xe)} bo gen cua K.load_external (giao cua ma tran ho, bang nhan va bang serovar), "
      f"luat khong cham duoc.")
print(f"o NAL co nhan lab trong cohort (ca hai nguon): {len(ye)} | theo nguon: "
      f"{ng.fillna('(thieu)').value_counts().to_dict()} | khang {int(yb_e.sum())}")
fn_e = yb_e & ~r_e
print(f"luat (qnr gyrA parC oqx): bat dung {int((yb_e & r_e).sum())} | bo sot {int(fn_e.sum())} | "
      f"bao nham {int((~yb_e & r_e).sum())}   (j0_rule_original.csv ghi 49 / 5 / 6)")
E = pd.DataFrame(dict(genome=ye.index[fn_e], serovar=sv.reindex(ye.index[fn_e]).to_numpy(),
                      nam=meta.year.reindex(ye.index[fn_e]).to_numpy(),
                      nguon_nhan=ng[fn_e].to_numpy(), n_ho=nho_e[fn_e],
                      ho=[ho_cua(Xn.iloc[i]) for i in np.where(fn_e)[0]],
                      trong_ho_gene=nho_e[fn_e] == 0))
E.to_csv(OUT / "an_ngoai_bo_sot.csv", index=False)
print(E.to_string(index=False))
nfn_e = int(fn_e.sum()); n10 = int((fn_e & (nho_e == 0)).sum())
print(f"{n10} tren {nfn_e} o bo sot thuoc bo gen trong ho gene (0 tren 30 ho)")
if nfn_e != 5:
    print(f"CHU Y: ban chot truoc viet 'trong 5 o'; so o bo sot dem ra la {nfn_e}.")
chot("AN10", "tu 3 trong 5 o NAL ma luat bo sot o cohort ngoai thuoc bo gen trong ho gene",
     f"{n10} tren {nfn_e}", None if not nfn_e else bool(n10 >= 3))

# ---------------------------------------------------------------- phai bao: q, b, k, LR
print("\n" + "=" * 30, "phai bao: q_cu, q_tat, b, k, LR")
print(f"q_cu = {q_cu:.4f} ({rdc} tren {ndc}) | q_tat = {q_tat:.4f} ({rd} tren {nd}) | "
      f"b = {b:.5f} ({rb} tren {nb})" + (f", thay bang can tren Wilson {hi_b:.5f}" if rb == 0 else "")
      + f" | k = {k} tren |Z16| = {nZ}")
print(f"LR voi q_cu = {LR['q_cu']:.4g} | LR voi q_tat = {LR['q_tat']:.4g}")

# ---------------------------------------------------------------- phai bao: ba luat, hai cohort
print("\n" + "=" * 30, "phai bao: NAL cham lai voi ba luat, tren ca hai cohort (mo ta, khong co du doan)")
LUAT = (("nhu danh muc: qnr gyrA parC oqx", NAL4),
        ("chi dot bien diem: gyrA parC", ["gyrA", "parC"]),
        ("dot bien diem cong gyrB: gyrA parC gyrB", ["gyrA", "parC", "gyrB"]))
rows = []
for ten_c, Xc, yc in (("noi bo", Xfam, nal), ("ngoai", Xn, yb_e)):
    for ten_l, fams in LUAT:
        rows.append(dict(cohort=ten_c, luat=ten_l, **cham(Xc, yc, fams)))
L3 = pd.DataFrame(rows)
L3.to_csv(OUT / "an_ba_luat.csv", index=False)
print(L3.to_string(index=False))
print(f"(noi bo: {N} bo gen, nhan la token Nal, khong co token coi la nhay; ngoai: {len(ye)} o co nhan "
      f"lab, ca hai nguon)")

# ---------------------------------------------------------------- phai bao: dinh chinh deck 63 slide 7
print("\n" + "=" * 30, "phai bao: dinh chinh deck 63 slide 7")
sc_e = {(c, r.thuoc): r for c, cat in (("goc", GOC), ("sua", SUA))
        for _, r in K.score(Xe, Ye, cat, drugs=["CIP", "NAL"]).iterrows()}
Yn = pd.DataFrame({"NAL": nal.astype(float), "CIP": Yint["CIP"].reindex(s.index).to_numpy()},
                  index=s.index)
sc_i = {(c, r.thuoc): r for c, cat in (("goc", GOC), ("sua", SUA))
        for _, r in K.score(Xfam, Yn, cat, drugs=["CIP", "NAL"]).iterrows()}
print("cot danh muc, doc thang tu canon.FAM_DRUG va tu danh muc sua 08/12:")
for d in ("CIP", "NAL"):
    print(f"  {d} goc: {GOC[d]} | sua: {SUA[d]} | goc co gyrA: {'gyrA' in GOC[d]}, co parC: "
          f"{'parC' in GOC[d]} | sua co gyrA: {'gyrA' in SUA[d]}, co parC: {'parC' in SUA[d]}")
print("luat tren hai thuoc ay (danh muc goc va danh muc sua):")
DC = pd.DataFrame([dict(cohort=ten_c, thuoc=d, danh_muc=c, o=int(sc[(c, d)].n), khang=int(sc[(c, d)].R),
                        bo_sot=int(sc[(c, d)].FN), bao_nham=int(sc[(c, d)].FP),
                        f1=round(float(sc[(c, d)].f1), 4))
                   for ten_c, sc in (("ngoai", sc_e), ("noi bo", sc_i))
                   for d in ("NAL", "CIP") for c in ("goc", "sua")])
DC.to_csv(OUT / "an_dinh_chinh_cip_nal.csv", index=False)
print(DC.to_string(index=False))
rn_e, rn_i = sc_e[("sua", "NAL")], sc_i[("sua", "NAL")]
rc_e, rc_i = sc_e[("sua", "CIP")], sc_i[("sua", "CIP")]
goc_du = all(f in GOC[d] for d in ("CIP", "NAL") for f in ("gyrA", "parC"))
if SUA["CIP"] == GOC["CIP"]:
    ve_sua = "danh muc sua 08/12 giu nguyen cot CIP"
else:
    bo = sorted(set(GOC["CIP"]) - set(SUA["CIP"])); them = sorted(set(SUA["CIP"]) - set(GOC["CIP"]))
    ve_sua = (f"danh muc sua 08/12 bo {' '.join(bo) if bo else 'khong ho nao'} khoi CIP"
              + (f", them {' '.join(them)}" if them else "")
              + f", con lai {' '.join(SUA['CIP'])}")
print("cau cu (deck 63 slide 7): 'Khang ciprofloxacin la do dot bien gyrA va parC, khong nam tren gene "
      "thu nhan, nen mot danh muc gene thu nhan o do gan nhu chi sinh bao nham. Bay thuoc chinh deu la "
      "thuoc gene thu nhan. CIP va NAL thi khong, va luat khong nen giao nguyen cho hai thuoc ay.'")
print("sai hai cho:")
print(f"  (1) goi danh muc o do la 'danh muc gene thu nhan' la sai: cot goc cua CIP va cua NAL "
      f"{'deu CO liet gyrA va parC' if goc_du else 'KHONG liet du gyrA va parC (xem bang tren)'}; "
      f"{ve_sua}; cot NAL khong doi.")
print(f"  (2) gop NAL voi CIP la sai: o NAL luat tren cohort ngoai co F1 {rn_e.f1:.2f}, bo sot "
      f"{int(rn_e.FN)} tren {int(rn_e.R)}, bao nham {int(rn_e.FP)}; noi bo F1 {rn_i.f1:.2f}, bo sot "
      f"{int(rn_i.FN)} tren {int(rn_i.R)}, bao nham {int(rn_i.FP)}. O CIP (danh muc sua) luat bo sot "
      f"{int(rc_e.FN)} tren {int(rc_e.R)} va {int(rc_i.FN)} tren {int(rc_i.R)}, bao nham "
      f"{int(rc_e.FP)} va {int(rc_i.FP)}.")
print(f"cau viet lai: 'Bay thuoc chinh deu la thuoc gene thu nhan. Cot danh muc cua CIP va NAL thi "
      f"khong chi co gene thu nhan: ca hai liet dot bien diem gyrA va parC canh qnr va oqx ({ve_sua}; "
      f"cot NAL khong doi). Voi CIP luat bo sot {int(rc_e.FN)} tren {int(rc_e.R)} o khang ngoai cohort "
      f"va {int(rc_i.FN)} tren {int(rc_i.R)} noi bo ma bao nham {int(rc_e.FP)} va {int(rc_i.FP)}, nen "
      f"loi canh bao la cua CIP. NAL khong duoc gop vao do: ngoai cohort luat bo sot {int(rn_e.FN)} "
      f"tren {int(rn_e.R)} o khang, bao nham {int(rn_e.FP)}, F1 {rn_e.f1:.2f}; noi bo bo sot "
      f"{int(rn_i.FN)} tren {int(rn_i.R)}, bao nham {int(rn_i.FP)}, F1 {rn_i.f1:.2f}.'")
tp_cat = {c: int(L3[(L3.cohort == c) & L3.luat.str.startswith("nhu danh muc")].TP.iloc[0])
          for c in ("ngoai", "noi bo")}
tp_mut = {c: int(L3[(L3.cohort == c) & L3.luat.str.startswith("chi dot bien diem")].TP.iloc[0])
          for c in ("ngoai", "noi bo")}
print(f"ghi them, doc tu bang ba luat o tren: trong so o khang NAL ma luat bat dung, so mang gyrA hoac "
      f"parC la {tp_mut['ngoai']} tren {tp_cat['ngoai']} o cohort ngoai va {tp_mut['noi bo']} tren "
      f"{tp_cat['noi bo']} o noi bo; phan con lai chi mang qnr hoac oqx. Vi vay cau viet lai khong noi "
      f"'khang NAL la do dot bien diem' (xem HN8 o phan hau nghiem).")
print("(script nay khong sua tep deck nao; cau viet lai o tren la de nguoi giu deck chep vao.)")

# ---------------------------------------------------------------- tong ket
print("\n" + "=" * 30, "tong ket du doan")
KQt = pd.DataFrame(KQ)
KQt.to_csv(OUT / "an_du_doan.csv", index=False)
print(KQt.to_string(index=False))
print(f"dat {int((KQt.ket_qua == 'dat').sum())} | TRUOT {int((KQt.ket_qua == 'TRUOT').sum())} | "
      f"khong danh gia duoc {int((KQt.ket_qua == 'khong danh gia duoc').sum())} | tren {len(KQt)} du doan")
print("khong duoc noi: 7 bo gen la so nho, khong phep kiem nao o day du suc de noi 'khong co hieu ung'; "
      "noi bo khong co MIC cua NAL nen khong biet o nao sat nguong; k bang 0 khong ung ho mat plasmid.")

# ================================================================= HAU NGHIEM
print("\n" + "#" * 100)
print("# HAU NGHIEM (post hoc): moi thu duoi dong nay KHONG chot truoc, chi de mo ta, khong cham diem.")
print("# So nho (7 bo gen); moi gia tri p o day la hau nghiem va khong sua cho so phep thu.")
print("#" * 100)
mut = co["gyrA"] | co["parC"]                    # dot bien diem cua cot NAL
dd = rule & ~mut                                 # chi mang qnr hoac oqx (gene thu nhan cua cot NAL)

print("\n" + "-" * 20, "HN1 cot determinant va cot du doan cua chinh NARMS cho cac bo gen khang NAL trong gene")
QUI = r"^gyr|^par|^qnr|^oqx|^aac\(6'\)-Ib-cr"
if nT:
    ix = T.genome.to_list()
    H1 = pd.DataFrame(dict(
        so_mau=T.so_mau.to_numpy(),
        determinant_NARMS=s["Resistance Determinants"].reindex(ix).to_numpy(),
        du_doan_NARMS=s["Predictive Resistance Pattern"].reindex(ix).to_numpy(),
        NARMS_co_determinant_quinolone=s.det.reindex(ix).map(lambda t: C.has(t, QUI)).to_numpy(),
        nFN_sau_lop=t_gen.nFN.reindex(ix).to_numpy(), nFP_sau_lop=t_gen.nFP.reindex(ix).to_numpy(),
        FPset=t_gen.FPset.reindex(ix).to_numpy(),
        do_tre_nam=s.lag.reindex(ix).to_numpy(), hoi_cuu=s.retro.reindex(ix).to_numpy()))
    H1.to_csv(OUT / "an_hn1_narms.csv", index=False)
    print(H1.to_string(index=False))
    print(f"(muc so sanh: ti le bo gen 'hoi cuu' (do tre tu 2 nam) trong 2015 va 2016 la "
          f"{int((s.retro.to_numpy() & cu).sum())} tren {int(cu.sum())}; trong {nT} bo gen nay "
          f"{int(H1.hoi_cuu.sum())})")

print("\n" + "-" * 20, "HN2 bo gen khang NAL ma luat bat dung: mang ho nao")
tpm = nal & rule
H2a = (pd.Series([" ".join(f for f in NAL4 + ["gyrB"] if co[f][i]) for i in np.where(tpm)[0]],
                 name="ho_cot_NAL_va_gyrB").value_counts().rename("so_bo_gen").reset_index())
H2a.to_csv(OUT / "an_hn2_to_hop_ho.csv", index=False)
print(H2a.to_string(index=False))
print("theo nam, khang NAL bat dung / bo sot / bao nham:")
H2b = (pd.DataFrame({"bat_dung": pd.Series(yr[tpm]).value_counts(),
                     "bo_sot": pd.Series(yr[trong]).value_counts(),
                     "bao_nham": pd.Series(yr[bao]).value_counts()}).fillna(0).astype(int)
       .sort_index().rename_axis("nam").reset_index())
H2b.to_csv(OUT / "an_hn2_theo_nam.csv", index=False)
print(H2b.to_string(index=False))

print("\n" + "-" * 20, "HN3 tung ho cua cot NAL, mang MOT MINH (bang soat cua K.audit), hai cohort")
Yn_all = pd.DataFrame({d: np.nan for d in K.DRUGS}, index=s.index)
Yn_all["NAL"] = nal.astype(float)
a_i = K.audit(Xfam, Yn_all, K.CN.FAM_DRUG); a_e = K.audit(Xe, Ye, K.CN.FAM_DRUG)
H3 = pd.concat([a_i[a_i.thuoc == "NAL"].assign(cohort="noi bo"),
                a_e[a_e.thuoc == "NAL"].assign(cohort="ngoai")], ignore_index=True)
H3 = H3[H3.ho.isin(NAL4 + ["gyrB", "aac6Ib-cr"])][
    ["cohort", "ho", "trong_danh_muc", "n_don", "R_don", "p_don", "lo", "hi", "n_nen", "p_nen"]].round(4)
H3.to_csv(OUT / "an_hn3_ho_don.csv", index=False)
print(H3.to_string(index=False))
for ten_c, Xc, yc in (("noi bo", Xfam, nal), ("ngoai", Xn, yb_e)):
    for f in NAL4 + ["gyrB"]:
        m = Xc[f].to_numpy() > 0
        print(f"  {ten_c:6s} mang {f:5s} (bat ke ho khac): {int(m.sum()):4d} bo gen, khang NAL "
              f"{int((yc & m).sum()):3d}")

print("\n" + "-" * 20, "HN4 S20 va NAL")
print(f"trong {int(S20.sum())} bo gen S20: khang NAL {int((nal & S20).sum())}, trong do luat bat dung "
      f"{int((nal & S20 & rule).sum())}, trong gene {int((trong & S20).sum())}")
if int((nal & S20).sum()):
    w = np.where(nal & S20)[0]
    H4 = pd.DataFrame(dict(so_mau=s["Specimen ID"].iloc[w].to_numpy(), nam=yr[w],
                           kieu_hinh=s["Resistance Pattern"].iloc[w].to_numpy(),
                           ho=[ho_cua(Xfam.iloc[i]) for i in w], thuoc_Z16=Z16[w]))
    H4.to_csv(OUT / "an_hn4_s20_khang_nal.csv", index=False)
    print(H4.to_string(index=False))
kS = int((nal & S20 & zero).sum())
print(f"k tinh tren S20 giao 0 ho ({int((S20 & zero).sum())} bo gen) thay cho Z16: {kS}")

print("\n" + "-" * 20, "HN5 do nhay cua LR theo q va theo b")
rows = []
for ten, q in (("q_cu", q_cu), ("q_tat", q_tat), ("q = 0,05", 0.05), ("q = 0,10", 0.10)):
    for tb, bb in (("b nhu tren", b_dung), ("b = can tren Wilson", hi_b)):
        rows.append(dict(q_ten=ten, q=round(q, 4), b_ten=tb, b=round(bb, 5),
                         **{f"LR_neu_k_{kk}": float(binom.pmf(kk, nZ, q)) / float(binom.pmf(kk, nZ, bb))
                            for kk in (0, 1, 2)}))
H5 = pd.DataFrame(rows)
H5.to_csv(OUT / "an_hn5_lr.csv", index=False)
print(f"k quan sat = {k}; ba cot cuoi la LR neu k la 0, 1, 2")
print(H5.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

print("\n" + "-" * 20, "HN6 cohort ngoai theo nguon nhan (ca hai deu la du lieu phong thi nghiem)")
rows = []
for nguon in ("kieu_hinh", "MIC"):
    mk = (ng == nguon).to_numpy()
    for ten_l, fams in LUAT:
        rows.append(dict(nguon=nguon, luat=ten_l, **cham(Xn[mk], yb_e[mk], fams)))
H6 = pd.DataFrame(rows)
H6.to_csv(OUT / "an_hn6_ngoai_theo_nguon.csv", index=False)
print(H6.to_string(index=False))
fp_e = ~yb_e & r_e
print("o bao nham NAL o cohort ngoai, theo to hop ho:",
      pd.Series([" ".join(f for f in NAL4 if Xn[f].iloc[i] > 0) for i in np.where(fp_e)[0]])
      .value_counts().to_dict())
print("o khang NAL o cohort ngoai theo serovar (khang / bo sot):")
H6b = (pd.DataFrame({"khang": sv.reindex(ye.index)[yb_e].value_counts(),
                     "bo_sot": sv.reindex(ye.index)[fn_e].value_counts()}).fillna(0).astype(int)
       .rename_axis("serovar").reset_index())
H6b.to_csv(OUT / "an_hn6_ngoai_theo_serovar.csv", index=False)
print(H6b.to_string(index=False))
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
rr = raw[(raw.antibiotic == "nalidixic acid") & raw.genome_id.isin(E.genome)
         & raw.laboratory_typing_method.notna()]
print(f"ban ghi phong thi nghiem tho (BV-BRC) cua {nfn_e} o bo sot:")
rr = rr[["genome_id", "evidence", "laboratory_typing_method", "measurement_sign", "measurement_value",
         "resistant_phenotype", "testing_standard", "testing_standard_year"]].sort_values("genome_id")
rr.to_csv(OUT / "an_hn6_ban_ghi_tho.csv", index=False)
print(rr.to_string(index=False))

print("\n" + "-" * 20, "HN7 bo gen khang NAL trong gene so voi muc nen b")
print(f"trong {nT} bo gen khang NAL trong gene: mang 0 tren 30 ho {int((trong & zero).sum())}; "
      f"khang it nhat mot thuoc chinh {int((trong & anyR).sum())}; nam trong tap muc nen "
      f"(0 ho, khong khang thuoc chinh) {int((trong & nen).sum())}")
print(f"tuc la {rb} bo gen lam nen tu so cua b chinh la {int((trong & nen).sum())} trong {nT} bo gen "
      f"khang NAL trong gene.")

print("\n" + "-" * 20, "HN8 tien de cua dot: o noi bo, khang NAL co dung la thu 'khong mat theo plasmid' khong")
rows = []
for ten, mk in (("ca cohort", np.ones(N, bool)), ("nhom cho", donor), ("nhom cho, 2015 va 2016", donor & cu)):
    r = nal & mk
    rows.append(dict(tap=ten, n=int(mk.sum()), khang_NAL=int(r.sum()),
                     co_gyrA_hoac_parC=int((r & mut).sum()), chi_qnr_hoac_oqx=int((r & dd).sum()),
                     trong_gene=int((r & ~rule).sum()),
                     n_khong_dot_bien=int((mk & ~mut).sum()),
                     khang_NAL_khong_dot_bien=int((r & ~mut).sum())))
H8 = pd.DataFrame(rows)
H8["ti_le_khong_dot_bien"] = (H8.khang_NAL_khong_dot_bien / H8.n_khong_dot_bien).round(4)
H8.to_csv(OUT / "an_hn8_tien_de.csv", index=False)
print(H8.to_string(index=False))
r0 = H8.iloc[0]
print(f"trong {int(r0.khang_NAL)} bo gen khang NAL noi bo: {int(r0.co_gyrA_hoac_parC)} mang dot bien diem "
      f"gyrA hoac parC, {int(r0.chi_qnr_hoac_oqx)} chi mang qnr hoac oqx (gene thu nhan), "
      f"{int(r0.trong_gene)} khong mang ho nao cua cot NAL.")
qn = s.det.map(lambda t: " ".join(sorted(x for x in t if x.lower().startswith(("qnr", "oqx")))))
print("  allele qnr/oqx (cot determinant NARMS) cua cac bo gen khang NAL chi mang qnr hoac oqx:",
      qn[nal & dd].value_counts().to_dict())
print("  allele qnr/oqx cua cac o bao nham:", qn[bao].value_counts().to_dict())
print("du lieu nay KHONG cho biet qnr nam tren plasmid hay nhiem sac the. Neu no nam tren plasmid thi "
      "mot bo gen 0 ho (da mat het gene thu nhan) cung da mat qnr, va duoi 'mat plasmid' xac suat kieu "
      "hinh khang NAL cua mot bo gen Z16 khong phai muc nen b ma la ti le khang NAL cua nhom cho KHONG "
      "mang dot bien diem. Tinh lai LR theo cach do (hau nghiem, khong thay LR chot truoc):")
rows = []
for ten, q, r in (("q_cu", q_cu, H8.iloc[2]), ("q_tat", q_tat, H8.iloc[1])):
    q0 = r.khang_NAL_khong_dot_bien / r.n_khong_dot_bien
    lrs = {kk: float(binom.pmf(kk, nZ, q)) / float(binom.pmf(kk, nZ, q0)) for kk in (0, 1, 2, 3, 4)}
    lr_k = float(binom.pmf(k, nZ, q)) / float(binom.pmf(k, nZ, q0))
    print(f"  {ten} = {q:.4f}; ti le khang NAL cua nhom cho khong mang dot bien = "
          f"{int(r.khang_NAL_khong_dot_bien)} tren {int(r.n_khong_dot_bien)} = {q0:.4f}; "
          f"LR voi k quan sat ({k}) = {lr_k:.4g}; "
          f"neu k la 0, 1, 2, 3, 4: " + ", ".join(f"{v:.3g}" for v in lrs.values()))
    rows.append(dict(q_ten=ten, q=q, ti_le_nhom_cho_khong_dot_bien=q0, k=k, LR_k_quan_sat=lr_k,
                     **{f"LR_neu_k_{kk}": v for kk, v in lrs.items()}))
pd.DataFrame(rows).to_csv(OUT / "an_hn8_lr.csv", index=False)

print("\n" + "-" * 20, "HN9 AN4 truot ve phia 'don vao 2015 va 2016': cac con so di kem")
p_duoi = float(binom.sf(n4 - 1, nT, ty_cu)) if nT else np.nan
print(f"{n4} tren {nT} thuoc 2015 va 2016; neu rai theo co thoi ky ({ty_cu:.4f}) thi xac suat thay tu "
      f"{n4} tro len la {p_duoi:.4f} (nhi thuc mot phia)")
a1 = int((trong & cu).sum()); a2 = int((nal & cu).sum())
c1 = int((trong & ~cu).sum()); c2 = int((nal & ~cu).sum())
n_cu = int(cu.sum()); n_moi = int((~cu).sum())
nb_c = int((nen & cu).sum()); rb_c = int((nal & nen & cu).sum())
nb_m = int((nen & ~cu).sum()); rb_m = int((nal & nen & ~cu).sum())
rows = []
for ten, x1, m1, x2, m2 in (("bo gen khang NAL tren moi bo gen", a2, n_cu, c2, n_moi),
                            ("phan trong gene trong so bo gen khang NAL", a1, a2, c1, c2),
                            ("khang NAL ma trong gene tren moi bo gen", a1, n_cu, c1, n_moi),
                            ("muc nen b (0 ho, khong khang thuoc chinh)", rb_c, nb_c, rb_m, nb_m)):
    rows.append(dict(phep_so=ten, tu_2015_2016=x1, mau_2015_2016=m1, ti_le_2015_2016=round(x1 / max(m1, 1), 5),
                     tu_con_lai=x2, mau_con_lai=m2, ti_le_con_lai=round(x2 / max(m2, 1), 5),
                     p_fisher_hai_phia=float(fisher_exact([[x1, m1 - x1], [x2, m2 - x2]])[1])))
H9 = pd.DataFrame(rows)
H9.to_csv(OUT / "an_hn9_thoi_ky.csv", index=False)
print(H9.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

print("\n" + "-" * 20, "HN10 cac bo gen co kieu hinh dung mot chu Nal mang gi")
pure = s.pat.map(lambda p: p == ["Nal"]).to_numpy()
lop = np.where(mut, "co gyrA hoac parC", np.where(rule, "chi qnr hoac oqx", "khong ho nao cua cot NAL"))
H10 = pd.crosstab(pd.Series(lop[pure], name="kieu hinh chi Nal"),
                  pd.Series(np.where(cu[pure], "2015-2016", "2017-2022"), name="thoi ky"),
                  margins=True, margins_name="tong")
H10.to_csv(OUT / "an_hn10_chi_nal.csv")
print(H10.to_string())

print("\n" + "-" * 20, "HN11 dau vet doi mau: bo gen khang NAL trong gene co nam lien so mau voi mot o bao nham NAL khong")
if nT:
    w = [int(np.where(s.index == g)[0][0]) for g in T.genome]
    H11 = pd.DataFrame(dict(so_mau=T.so_mau.to_numpy(),
                            lien_bao_nham=[" ".join(s["Specimen ID"].iloc[lien(i, bao)]) for i in w],
                            kc_bao_nham_gan_nhat=[kc(i, bao) for i in w],
                            lien_khang_NAL_bat_dung=[" ".join(s["Specimen ID"].iloc[lien(i, tpm)]) for i in w],
                            kc_khang_NAL_bat_dung_gan_nhat=[kc(i, tpm) for i in w],
                            lien_khang_NAL_trong_gene_khac=[" ".join(s["Specimen ID"].iloc[lien(i, trong)])
                                                            for i in w]))
    H11.to_csv(OUT / "an_hn11_lien_so_mau.csv", index=False)
    print(H11.to_string(index=False))
    print(f"so bo gen khang NAL trong gene nam lien so mau (lech khong qua 2) voi mot o bao nham NAL: "
          f"{int((H11.lien_bao_nham != '').sum())} tren {nT}")
