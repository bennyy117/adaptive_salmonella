"""MO TA HAU NGHIEM cho dem thu sau muoi (dot GU), chay SAU khi part_gu.py da cham.
Khong doi diem nao cua GU1 toi GU4; chi tra loi cau: mot "tin hieu protein" trong o bo sot co vuot nen cua doi chung khong.

Vi sao can: bo gen bo_sot dau tien chay xong (GCA_006132935.1) co bon ho o tu 15 doc tro len (blaCSR, floR, tetA, tmexD) du
ban lap rap goi la trong allele. Phan lon trong so ay co the la ho hang nhiem sac the hoac khop cheo 7-mer, khong phai gene
mac phai. Nen moi ho phai duoc so voi chinh no trong nhom sinh doi KHONG khang truoc khi doc thanh y nghia.

  /c/Python313/python.exe -P code/gr1_era/part_gu_hau_nghiem.py > results/protein_doc_tho_20270117/part_gu_hau_nghiem_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/protein_doc_tho_20270117"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 240)
NGUONG_DOC = 15
LOP = {"AMP": "BETA-LACTAM", "AUG": "BETA-LACTAM", "AXO": "BETA-LACTAM", "FOX": "BETA-LACTAM",
       "CHL": "PHENICOL", "FIS": "SULFONAMIDE", "TET": "TETRACYCLINE"}
print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")

tep = sorted((OUT / "ket_qua").glob("*.csv"))
if not tep:
    print("chua co ket qua"); sys.exit(0)
# bo_gen phai doc kieu chuoi: khoa ngoai nhu 58712.80 bi doc thanh float 58712.8 va mat so 0 cuoi (bay cu cua du an)
D = pd.concat([pd.read_csv(f, dtype={"bo_gen": str, "luot": str, "nhom": str}) for f in tep], ignore_index=True)
assert D.bo_gen.map(lambda x: isinstance(x, str)).all(), "bo_gen khong phai chuoi"
neo = (D[D.ho.isin(["mdsA", "mdsB"])].groupby("bo_gen").doc_ung_ho.sum())
dat = set(neo[neo >= 50].index)
D = D[D.bo_gen.isin(dat)]
print(f"bo gen co ket qua: {D.bo_gen.nunique()} | dat neo mdsAB tu 50 doc: {len(dat)}")
print("theo nhom:", D.drop_duplicates('bo_gen').nhom.value_counts().to_dict())

K = D[D.lop != "DOI_CHUNG"].copy()
K["co"] = K.doc_ung_ho >= NGUONG_DOC

# ---- 1. Moi ho: bao nhieu bo gen cua tung nhom co tin hieu
print("\n=== 1. Tung ho gene: so bo gen co tu 15 doc ung ho, theo nhom")
g = K.groupby(["ho", "lop", "nhom"]).co.agg(["sum", "count"])
piv = g["sum"].unstack("nhom", fill_value=0)
tot = g["count"].unstack("nhom", fill_value=0)
nh = [c for c in ("bo_sot", "ngoai", "dung_khang", "sinh_doi_khong_khang") if c in piv.columns]
bang = pd.DataFrame(index=piv.index)
for c in nh:
    bang[c] = [f"{int(a)}/{int(b)}" for a, b in zip(piv[c], tot[c])]
bang = bang[(piv[nh].sum(axis=1) > 0)]
print(bang.to_string() if len(bang) else "  (khong ho nao co tin hieu)")

# ---- 2. Ho nao thay o doi chung AM tinh: do la nen, khong phai bang chung
am = "sinh_doi_khong_khang"
if am in piv.columns:
    nen = piv[am][piv[am] > 0]
    print(f"\n=== 2. Ho CO tin hieu o doi chung sinh doi khong khang ({len(nen)} ho): day la NEN")
    for ho, n in nen.sort_values(ascending=False).items():
        print(f"  {ho[0]:12s} {ho[1]:14s} {int(n)}/{int(tot.loc[ho, am])} bo gen doi chung am")
    print("  => tin hieu cua bat ky ho trong danh sach nay, trong mot o bo sot, KHONG doc duoc thanh gene mac phai")
else:
    nen = pd.Series(dtype=int)

# ---- 3. Chi cac o bo sot: tin hieu dung lop thuoc, va co vuot nen khong
A = pd.read_csv(ROOT / "results/doc_tho_20261224/giai_phau_moi_o_sai.csv", dtype=str)
O = A[A.loai.str.startswith("bo sot, gene vang trong doc tho")].copy()
O["lop"] = O.thuoc.map(LOP)
O = O[O.bo_gen.isin(dat)]
print(f"\n=== 3. {len(O)} o bo sot co neo dat: tin hieu protein cua DUNG lop thuoc")
rows = []
for r in O.itertuples():
    x = K[(K.bo_gen == r.bo_gen) & (K.lop == r.lop) & K.co]
    for y in x.itertuples():
        la_nen = (y.ho, y.lop) in set(nen.index)
        rows.append(dict(cohort=r.cohort, bo_gen=r.bo_gen, thuoc=r.thuoc, lop=r.lop, ho=y.ho,
                         doc=int(y.doc_ung_ho), do_phu=round(float(y.do_phu_tuong_doi), 3), ho_la_nen=la_nen))
T = pd.DataFrame(rows)
if len(T):
    T.to_csv(OUT / "gu_hau_nghiem_tin_hieu.csv", index=False)
    print(T.to_string(index=False))
    print(f"\n  o bo sot co it nhat mot tin hieu dung lop: {T.bo_gen.nunique()} bo gen, {len(T.groupby(['bo_gen', 'thuoc']))} o")
    sach = T[~T.ho_la_nen]
    print(f"  trong do tin hieu o ho KHONG thay trong doi chung am: {len(sach)} dong, "
          f"{sach.bo_gen.nunique() if len(sach) else 0} bo gen")
    if len(sach):
        print(sach.to_string(index=False))
else:
    print("  khong o nao co tin hieu protein dung lop thuoc")

# ---- 4. Tin hieu SAI lop: cho biet muc khop cheo
print("\n=== 4. Tin hieu o lop KHAC lop cua o bo sot (do nhieu khop cheo, khong phai bang chung)")
bs = set(O.bo_gen)
x = K[K.bo_gen.isin(bs) & K.co]
if len(x):
    print(x.groupby(["ho", "lop"]).bo_gen.nunique().sort_values(ascending=False).head(20).to_string())
else:
    print("  (khong co)")

# ---- 5. So doc trung vi cua tung ho, theo nhom: so sanh lien tuc thay vi nhi phan
print("\n=== 5. So doc ung ho trung vi cua tung ho, theo nhom (chi ho co tin hieu o dau)")
ho_qt = [h for h in piv.index if piv.loc[h, nh].sum() > 0]
if ho_qt:
    m = K[K.set_index(["ho", "lop"]).index.isin(ho_qt)]
    print(m.pivot_table(index=["ho", "lop"], columns="nhom", values="doc_ung_ho",
                        aggfunc="median").fillna(0).round(1).to_string())

# ---- 6. Nguong theo nen cua tung ho, thay cho nguong 15 doc chung
# Nguong 15 doc la nguong duy nhat cho MOI ho, chot truoc trong tien dang ky. Nhung nen cua tung ho khac nhau rat
# nhieu (blaCSR, tetA, tmexD chay o moi bo gen). Phep do dung hon: so moi ho voi chinh no trong doi chung am.
print("\n=== 6. Phep do co tru nen: moi ho so voi cao nhat cua chinh no trong doi chung sinh doi khong khang")
if am in set(K.nhom):
    nen_max = (K[K.nhom == am].groupby(["ho", "lop"]).doc_ung_ho.max())
    nen_n = int((K[K.nhom == am].bo_gen.nunique()))
    print(f"  nen lay tu {nen_n} bo gen doi chung am; ho khong xuat hien o doi chung thi nen = 0")
    rows6 = []
    for r in O.itertuples():
        x = K[(K.bo_gen == r.bo_gen) & (K.lop == r.lop)]
        for y in x.itertuples():
            nmax = float(nen_max.get((y.ho, y.lop), 0.0))
            if y.doc_ung_ho > max(nmax, NGUONG_DOC - 1):
                rows6.append(dict(cohort=r.cohort, bo_gen=r.bo_gen, thuoc=r.thuoc, lop=r.lop, ho=y.ho,
                                  doc=int(y.doc_ung_ho), nen_cao_nhat=int(nmax),
                                  lan_tren_nen=round(float(y.doc_ung_ho) / max(nmax, 1.0), 2)))
    T6 = pd.DataFrame(rows6)
    if len(T6):
        T6.to_csv(OUT / "gu_hau_nghiem_tru_nen.csv", index=False)
        print(T6.sort_values("lan_tren_nen", ascending=False).to_string(index=False))
        print(f"\n  o bo sot vuot nen cua chinh ho ay: {len(T6.groupby(['bo_gen', 'thuoc']))} o tren {len(O)}")
    else:
        print("  KHONG o bo sot nao co ho nao vuot nen cua chinh ho ay trong doi chung am")
        print("  => tin hieu protein thay o cac o bo sot la nen cua phep do, khong phai gene phan ky")

# ---- 7. Do nhay that: bo gen dung_khang co thay dung ho ma ban lap rap goi khong
# GU4 chot truoc chi hoi "co ho khang nao tu 15 doc", ma blaCSR/tetA/tmexD chay o moi bo gen nen cau ay gan nhu
# luon dung. Phep do nhay dung hon: voi tung bo gen dung_khang, ho ma ban lap rap goi co hien ra o muc protein khong.
print("\n=== 7. Do nhay that: bo gen dung_khang, ho ma ban lap rap goi co hien ra khong")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
uni = uni.set_index("key")
cot = [c for c in uni.columns if c != "cohort"]
# Pham vi cua co so du lieu protein: chi bon lop. Ho khang aminoglycoside (aac, aadA, aph, ant), trimethoprim (dfrA),
# quinolone (gyrA, parC, qnr, oqx), macrolide (ere, mph, msr) va khac khong co trong do, nen "khong thay" chung
# khong phai thieu nhay ma la ngoai pham vi. Lay thang tap ho cua co so du lieu tu chinh ket qua.
HO_DB = set(D.ho)
# ten ho cua AMRFinderPlus khac ten ho cua du an o vai cho (blaCARB-2 la blaPSE, floR tach thanh floR va floR2)
DOI = {"blaCARB": {"blaPSE"}, "floR": {"floR", "floR2"}, "tet": {f"tet({x})" for x in "ABCDGMX"} | {"tetA", "tetB"},
       "sul": {"sul1", "sul2", "sul3"}, "blaHERA": {"blaHER"}, "cat": {"catA", "catB", "cat"}}
rows7 = []
for g in sorted(set(K[K.nhom == "dung_khang"].bo_gen)):
    if g not in uni.index:
        rows7.append(dict(bo_gen=g, ho_trong_pham_vi="(khong co trong bang)", thay="", thieu="", ngoai_pham_vi="")); continue
    r = uni.loc[g]
    if isinstance(r, pd.DataFrame):
        r = r.iloc[0]
    co = [c for c in cot if str(r.get(c, "0")) not in ("0", "nan", "")]
    d = K[(K.bo_gen == g) & K.co]
    thay_ho = set(d.ho)
    thay, thieu, ngoai = [], [], []
    for c in co:
        muc = DOI.get(c, {c}) & HO_DB
        if not muc:                      # ho khong thuoc bon lop cua co so du lieu protein: ngoai pham vi
            ngoai.append(c); continue
        (thay if (thay_ho & muc) else thieu).append(c)
    rows7.append(dict(bo_gen=g, ho_trong_pham_vi=" ".join(thay + thieu) or "(khong ho nao)",
                      thay=" ".join(thay) or "-", thieu=" ".join(thieu) or "-",
                      ngoai_pham_vi=" ".join(ngoai) or "-"))
T7 = pd.DataFrame(rows7)
if len(T7):
    T7.to_csv(OUT / "gu_hau_nghiem_do_nhay.csv", index=False)
    print(T7.to_string(index=False))
    co_ho = T7[~T7.ho_trong_pham_vi.isin(["(khong ho nao)", "(khong co trong bang)"])]
    if len(co_ho):
        tron = int((co_ho.thieu == "-").sum())
        print(f"\n  bo gen dung_khang co ho trong ban lap rap: {len(co_ho)} | phep protein thay DU moi ho trong pham vi: {tron}")
print("\nxong")
