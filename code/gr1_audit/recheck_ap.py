"""Dot AP, KIEM LAI DOC LAP: nhan nhieu o phia huan luyen co phai ly do mo hinh thua luat khong.

  /c/Python313/python.exe code/gr1_audit/recheck_ap.py \
      > results/gr1_audit_20261208/recheck_ap_console.txt

Duong doc lap voi ban chinh:
  - KHONG import cat.py hay common.py. Tu nap file tho (source_samples.csv, SAMN2GCA.txt,
    accessory_original.npz, unified_family_amr.csv) va tu viet lai tung dinh nghia theo loi van cua
    results/gr1_era_20261208/PREREGISTRATION_AP.md.
  - Danh muc sua 08/12 duoc GHI CUNG (khong chay K.audit): bo blaHERA khoi AXO, bo gyrA khoi CIP,
    bo aph khoi GEN, them ant vao GEN. canon.py chi duoc import de doc FAM_DRUG goc va doi chieu.
  - Chi lam nhanh KHAC THOI KY (mang ca sau du doan). Nhanh ngau nhien la viec cua ban chinh.
  - Khong mo part_ap.py, part_ap_console.txt hay ap_*.csv cua ban chinh.

Thu tu in: (1) kiem tra du lieu, (2) phep tai lap bat buoc V0, L1 -> 12, 49, 61, neu khong ra thi
DUNG, (3) moi con so chot truoc va sau du doan, (4) sau do moi toi phan HAU NGHIEM.
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")   # may dung chung voi tac tu khac: mot luong

import re
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 80)
pd.set_option("display.max_rows", 500)

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)
T0 = time.time()

# ---------------------------------------------------------------------------------------------
# 0. Hang so chot truoc, chep tu PREREGISTRATION_AP.md
# ---------------------------------------------------------------------------------------------
PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
MOC_NAM = 2016                       # cu = nam <= 2016
N_BAND_CHO = 4073                    # so cot cua dai accessory ma ban chot truoc ghi
TAI_LAP = {"kiem_cu": 12, "kiem_moi": 49, "gop": 61}        # V0, L1, o bo sot sach
TAI_LAP_LUAT = {"kiem_cu": 2, "kiem_moi": 2, "gop": 4}      # luat, o bo sot sach
# cot mh_FN_sach tung thuoc trong part_ah4_console.txt, chi de doi chieu them (so THAM CHIEU)
AH4_THUOC = {"kiem_cu": dict(AMP=3, AUG=2, AXO=0, CHL=3, FIS=3, FOX=0, TET=1),
             "kiem_moi": dict(AMP=13, AUG=4, AXO=4, CHL=11, FIS=10, FOX=1, TET=6)}
CHIEU = ["kiem_cu", "kiem_moi"]
TEN_CHIEU = {"kiem_cu": "kiem 2015-2016, huan luyen tren 2017-2022",
             "kiem_moi": "kiem 2017-2022, huan luyen tren 2015-2016"}
CACH = ["V0", "V1", "V2"]
MO_HINH = ["L1", "L2"]

# Danh muc sua 08/12, GHI CUNG tung ho mot (khong suy ra bang K.audit)
CAT_SUA = {
    "AMP": ["blaTEM", "blaCARB", "blaOXA", "blaSHV", "blaCMY", "blaCTX-M", "blaHERA", "blaDHA",
            "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AUG": ["blaCMY", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "AXO": ["blaCTX-M", "blaSHV", "blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM",
            "blaKPC"],
    "FOX": ["blaCMY", "blaFOX", "blaDHA", "blaACC", "blaNDM", "blaVIM", "blaKPC"],
    "CHL": ["floR", "cat", "cmlA"],
    "FIS": ["sul"],
    "TET": ["tet"],
    "CIP": ["qnr", "parC", "aac6Ib-cr", "oqx"],
    "NAL": ["qnr", "gyrA", "parC", "oqx"],
    "GEN": ["aac", "ant"],
}


def banner(t):
    print("\n" + "=" * 100)
    print(t)
    print("=" * 100)


def kiem(dk, loi):
    """Kiem tra cung: in ket qua, sai thi dung han."""
    print(f"  [{'ok' if dk else 'SAI'}] {loi}")
    if not dk:
        print("DUNG: mot kiem tra du lieu khong qua, khong doc con so nao phia sau.")
        sys.exit(3)


print("KIEM LAI DOC LAP DOT AP (recheck_ap.py)")
print(f"python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__} | "
      f"sklearn {sklearn.__version__}")

# ---------------------------------------------------------------------------------------------
# 1. Nap file tho va kiem tra hinh dang, khoa, NaN
# ---------------------------------------------------------------------------------------------
banner("1. NAP DU LIEU THO VA KIEM TRA")
src = pd.read_csv(DATA / "source_samples.csv", dtype=str)
print(f"source_samples.csv: {src.shape[0]} dong x {src.shape[1]} cot")
kiem(src.shape[0] == 1167, "source_samples co 1.167 dong")
kiem(src["NCBI Accession Number"].notna().all() and src["NCBI Accession Number"].is_unique,
     "ma BioSample khong thieu, khong trung")

mp = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str)
print(f"SAMN2GCA.txt: {mp.shape[0]} dong, cot {list(mp.columns)}")
kiem(mp.BioSample.is_unique and mp.GenBank.is_unique, "bang BioSample -> GenBank la mot doi mot")
samn2gca = dict(zip(mp.BioSample, mp.GenBank))
src["genome_id"] = [samn2gca.get(a) for a in src["NCBI Accession Number"]]
kiem(src.genome_id.notna().all() and src.genome_id.is_unique,
     "moi dong co dung mot ma bo gen GenBank, khong trung")

# nam: 'Data Year' co the mang dau * o cuoi
kiem(src["Data Year"].str.fullmatch(r"\d{4}\*?").all(), "moi 'Data Year' co dang 4 chu so, co the kem *")
src["nam"] = src["Data Year"].str.slice(0, 4).astype(int)
nam_sid = src["Specimen ID"].str.slice(0, 4)
print(f"  (doi chieu them) nam trung voi 4 ky tu dau cua Specimen ID: "
      f"{int((nam_sid == src.nam.astype(str)).sum())} tren {len(src)} dong")
for _, r_ in src[nam_sid != src.nam.astype(str)].iterrows():
    doi_tk = (int(r_["Specimen ID"][:4]) <= MOC_NAM) != (r_.nam <= MOC_NAM)
    print(f"    lech: {r_['Specimen ID']} co Data Year {r_['Data Year']} -> thoi ky "
          f"{'DOI' if doi_tk else 'khong doi'} neu lay nam theo Specimen ID")

z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
genomes = [str(g) for g in z["genomes"]]
Xacc = z["X"]
print(f"accessory_original.npz: X {Xacc.shape} kieu {Xacc.dtype}, {len(genomes)} bo gen, "
      f"{len(z['genes'])} gene")
kiem(Xacc.shape == (len(genomes), len(z["genes"])), "hinh dang X khop so bo gen va so gene")
kiem(len(set(genomes)) == len(genomes) == 1167, "1.167 ma bo gen trong npz, khong trung")
kiem(set(genomes) == set(src.genome_id), "tap bo gen cua npz trung tap bo gen cua source_samples")
kiem(set(np.unique(Xacc).tolist()) <= {0, 1}, "ma tran accessory chi co 0 va 1")
fo = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str)
kiem(fo.genome_id.is_unique and set(fo.genome_id) == set(genomes),
     "folds.csv mang dung 1.167 ma bo gen ay (chi doi chieu khoa; nhanh khac thoi ky khong dung cum dong ho)")
print(f"  thu tu hang cua folds.csv trung thu tu cua npz: {list(fo.genome_id) == genomes}")

# xep bang mau theo dung thu tu hang cua ma tran accessory
s = src.set_index("genome_id").loc[genomes]
kiem(list(s.index) == genomes, "bang mau da xep dung thu tu hang cua ma tran accessory")
cu = (s.nam.to_numpy() <= MOC_NAM)
print(f"thoi ky: cu (<= {MOC_NAM}) {int(cu.sum())} bo gen | moi {int((~cu).sum())} bo gen")
print("  so bo gen moi nam: " + ", ".join(f"{y}: {n}" for y, n in s.nam.value_counts().sort_index().items()))
kiem(int(cu.sum()) == 454 and int((~cu).sum()) == 713, "454 bo gen cu va 713 bo gen moi nhu ban chot truoc")

# dai accessory: cot co tan suat trong [0,01; 0,99] tinh tren ca 1.167 bo gen
dem = Xacc.sum(axis=0, dtype=np.int64)
n_all = Xacc.shape[0]
band = np.where((dem / n_all >= 0.01) & (dem / n_all <= 0.99))[0]
band_nguyen = np.where((dem * 100 >= n_all) & (dem * 100 <= 99 * n_all))[0]     # cung dieu kien, so nguyen
kiem(np.array_equal(band, band_nguyen), "dai accessory tinh bang so thuc va bang so nguyen trung nhau")
print(f"dai accessory [0,01; 0,99]: {len(band)} cot (so bo gen mang: tu {int(dem[band].min())} "
      f"toi {int(dem[band].max())})")
kiem(len(band) == N_BAND_CHO, f"dai accessory co dung {N_BAND_CHO} cot")
M = np.ascontiguousarray(Xacc[:, band]).astype(np.float64)

# ma tran ho gene noi bo
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
print(f"unified_family_amr.csv: {uni.shape}, cohort {uni.cohort.value_counts().to_dict()}")
noi = uni[uni.cohort == "internal"]
kiem(noi.key.is_unique and len(noi) == 1167, "1.167 dong noi bo, khoa khong trung")
kiem(set(noi.key) == set(genomes), "khoa noi bo cua bang ho gene trung tap bo gen")
Xfam = noi.drop(columns="cohort").set_index("key").apply(pd.to_numeric).reindex(genomes)
kiem(Xfam.shape == (1167, 30), "ma tran ho gene noi bo la 1.167 x 30")
kiem(bool(Xfam.notna().all().all()), "ma tran ho gene khong co NaN sau khi xep lai")
print(f"  gia tri trong ma tran ho gene: {sorted(np.unique(Xfam.to_numpy()).tolist())}")
HO = list(Xfam.columns)

# nhan: cot Concl, R -> 1, S -> 0, con lai (I) -> bo
Y = pd.DataFrame(index=genomes, columns=PRIMARY, dtype=float)
print("nhan (cot '<thuoc> Concl'): R = khang, S = nhay, I = trung gian (bo khoi huan luyen lan kiem)")
for d in PRIMARY:
    c = s[f"{d} Concl"]
    kiem(set(c.dropna().unique()) <= {"S", "I", "R"} and c.notna().all(),
         f"{d}: Concl chi co S, I, R va khong thieu")
    Y[d] = np.where(c.to_numpy() == "R", 1.0, np.where(c.to_numpy() == "S", 0.0, np.nan))
    vc = c.value_counts()
    print(f"    {d}: R {int(vc.get('R', 0))} | S {int(vc.get('S', 0))} | I {int(vc.get('I', 0))} | "
          f"co nhan {int(Y[d].notna().sum())} (cu {int((Y[d].notna().to_numpy() & cu).sum())}, "
          f"moi {int((Y[d].notna().to_numpy() & ~cu).sum())})")

# ---------------------------------------------------------------------------------------------
# 2. S20: bo gen co nFN > 0 trong bang bo gen (viet lai theo C.genome_table, khong import)
# ---------------------------------------------------------------------------------------------
banner("2. S20 = BO GEN CO nFN > 0 (kieu hinh khang ma NARMS khong ghi gene cua lop do)")
kiem(s["Resistance Pattern"].notna().all(), "cot Resistance Pattern khong thieu")


def tach_kieu_hinh(x):
    return [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)


def tach_gene(x):
    return [] if (not isinstance(x, str) or x.startswith("No ")) else x.split()


pat = [tach_kieu_hinh(x) for x in s["Resistance Pattern"]]
det = [tach_gene(x) for x in s["Resistance Determinants"]]


def co_gene(mau):
    rx = re.compile(mau)
    return np.array([any(rx.search(t) for t in toks) for toks in det], dtype=bool)


def co_token(tok):
    return np.array([tok in toks for toks in pat], dtype=bool)


def khang(d):
    return (s[f"{d} Concl"].to_numpy() == "R")


FN = {}
FN["BL"] = (khang("AMP") & ~co_gene(r"^bla")) | \
           (khang("AXO") & ~co_gene(r"^blaCMY|^blaCTX|^blaSHV|^blaFOX"))
FN["C"] = khang("CHL") & ~co_gene(r"^floR|^cmlA|^catA")
FN["Su"] = khang("FIS") & ~co_gene(r"^sul")
FN["T"] = khang("TET") & ~co_gene(r"^tet\(")
FN["Gen"] = co_token("Gen") & ~co_gene(r"^aac\(3\)|^ant\(2''\)")
FN["Cot"] = co_token("Cot") & ~co_gene(r"^dfrA")
nFN = np.sum([FN[c].astype(int) for c in ("BL", "C", "Su", "T", "Gen", "Cot")], axis=0)
S20 = nFN > 0
print("so bo gen co FN theo lop: " + ", ".join(f"{c} {int(FN[c].sum())}" for c in FN))
print(f"S20: {int(S20.sum())} bo gen | thoi ky cu {int((S20 & cu).sum())} | thoi ky moi {int((S20 & ~cu).sum())}")
tb = pd.DataFrame({"genome": np.array(genomes)[S20], "specimen": s["Specimen ID"].to_numpy()[S20],
                   "nam": s.nam.to_numpy()[S20], "nFN": nFN[S20],
                   "lop_FN": [" ".join(c for c in FN if FN[c][i]) for i in np.where(S20)[0]],
                   "kieu_hinh": s["Resistance Pattern"].to_numpy()[S20],
                   "gene_NARMS": s["Resistance Determinants"].to_numpy()[S20],
                   "ho_gene": [" ".join(h for h in HO if Xfam.iloc[i][h] > 0) or "(trong)"
                               for i in np.where(S20)[0]]})
print(tb.to_string(index=False))
tb.to_csv(OUT / "recheck_ap_s20.csv", index=False)
kiem(int(S20.sum()) == 20, "S20 co dung 20 bo gen (ten goi cua ban chot truoc)")
kiem(int((S20 & cu).sum()) == 18, "18 tren 20 bo gen S20 nam trong thoi ky cu (ban chot truoc, AP2)")

# ---------------------------------------------------------------------------------------------
# 3. Luat = danh muc sua 08/12 (ghi cung), doi chieu voi FAM_DRUG goc
# ---------------------------------------------------------------------------------------------
banner("3. LUAT TRA GENE THEO DANH MUC SUA 08/12 (GHI CUNG)")
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon  # noqa: E402  (chi de doc FAM_DRUG goc)

goc = {d: list(v) for d, v in canon.FAM_DRUG.items()}
tu_goc = {d: list(v) for d, v in goc.items()}
tu_goc["AXO"].remove("blaHERA")
tu_goc["CIP"].remove("gyrA")
tu_goc["GEN"].remove("aph")
tu_goc["GEN"].append("ant")
kiem(set(tu_goc) == set(CAT_SUA) and all(set(tu_goc[d]) == set(CAT_SUA[d]) for d in CAT_SUA),
     "danh muc ghi cung = FAM_DRUG goc + bon sua doi (bo blaHERA/AXO, gyrA/CIP, aph/GEN; them ant/GEN)")
for d in PRIMARY:
    co = [h for h in CAT_SUA[d] if h in HO]
    khac = sorted(set(goc[d]) ^ set(CAT_SUA[d]))
    print(f"  {d}: ho co cot trong ma tran {co}" + (f" | khac danh muc goc: {khac}" if khac else ""))
print(f"  so bo gen noi bo mang blaHERA: {int((Xfam['blaHERA'] > 0).sum())} "
      f"(neu bang 0 thi danh muc goc va danh muc sua goi giong het nhau tren bay thuoc chinh)")


def luat(d):
    co = [h for h in CAT_SUA[d] if h in HO]
    if not co:
        return np.zeros(len(genomes), bool)
    return (Xfam[co].to_numpy() > 0).any(axis=1)


RULE = {d: luat(d) for d in PRIMARY}
OK = {d: Y[d].notna().to_numpy() for d in PRIMARY}
YI = {d: np.where(OK[d], Y[d].to_numpy(), 0).astype(int) for d in PRIMARY}

dong = []
for d in PRIMARY:
    for e, m_ in (("kiem_cu", cu), ("kiem_moi", ~cu)):
        te = OK[d] & m_
        t = YI[d] == 1
        dong.append(dict(thuoc=d, thoi_ky=e, n=int(te.sum()), R=int((te & t).sum()),
                         R_sach=int((te & t & ~S20).sum()), k_luat=int((te & RULE[d]).sum()),
                         luat_FN=int((te & t & ~RULE[d]).sum()),
                         luat_FN_S20=int((te & t & ~RULE[d] & S20).sum()),
                         luat_FN_sach=int((te & t & ~RULE[d] & ~S20).sum()),
                         luat_FP=int((te & ~t & RULE[d]).sum())))
LU = pd.DataFrame(dong)
print(LU.to_string(index=False))
gl = LU.groupby("thoi_ky")[["n", "R", "R_sach", "k_luat", "luat_FN", "luat_FN_S20", "luat_FN_sach",
                             "luat_FP"]].sum()
gl.loc["gop"] = gl.sum()
print(gl.to_string())
for e in ("kiem_cu", "kiem_moi", "gop"):
    kiem(int(gl.at[e, "luat_FN_sach"]) == TAI_LAP_LUAT[e],
         f"luat, o bo sot sach, {e}: {int(gl.at[e, 'luat_FN_sach'])} (ban chot truoc ghi {TAI_LAP_LUAT[e]})")
print(f"  o khang ma luat goi nhay nam trong S20: {int(gl.at['gop', 'luat_FN_S20'])} "
      f"(dot AH goi la 34 o); tong o luat bo sot: {int(gl.at['gop', 'luat_FN'])}")

# ---------------------------------------------------------------------------------------------
# 4. Huan luyen va cham
# ---------------------------------------------------------------------------------------------
CANH_BAO = Counter()
MAU_CANH_BAO = {}


def tao(ten):
    if ten == "L1":
        return LogisticRegression(penalty="l1", C=1.0, solver="liblinear", random_state=0)
    if ten == "L2":
        return LogisticRegression(C=1.0, solver="lbfgs", max_iter=3000)
    raise ValueError(ten)


def tap_huan(cach, d, tr):
    """Tra (chi so hang huan luyen, nhan huan luyen, so bo gen bi loai, so o bi doi nhan)."""
    y = YI[d][tr].copy()
    if cach == "V0":
        return tr, y, 0, 0
    if cach == "V1":                       # bo: loai bo gen S20 khoi tap huan luyen
        giu = ~S20[tr]
        return tr[giu], y[giu], int((~giu).sum()), 0
    if cach == "V2":                       # sua nhan, doc sat chu: chi trong cac bo gen S20
        doi = S20[tr] & (y == 1) & ~RULE[d][tr]
        y[doi] = 0
        return tr, y, 0, int(doi.sum())
    if cach == "V2b":                      # doc thay the (hau nghiem): moi o khang ma luat goi nhay
        doi = (y == 1) & ~RULE[d][tr]
        y[doi] = 0
        return tr, y, 0, int(doi.sum())
    raise ValueError(cach)


def top_k(p, k):
    """Chep giao thuc part_ah4: k o diem cao nhat, np.argsort(-p)."""
    out = np.zeros(len(p), bool)
    if k > 0:
        out[np.argsort(-p)[:min(k, len(p))]] = True
    return out


def bien_hoa(p, k, xau):
    """Khoang (it nhat, nhieu nhat) so o 'xau' khong duoc goi neu doi cach pha hoa o diem cat."""
    if k <= 0:
        return int(xau.sum()), int(xau.sum()), 0
    if k >= len(p):
        return 0, 0, 0
    ng = np.sort(p)[::-1][k - 1]
    tren = p > ng
    hoa = p == ng
    cho = k - int(tren.sum())              # so cho con lai cho nhom hoa
    khong = int(hoa.sum()) - cho           # so o hoa khong duoc goi
    xd = int((xau & (p < ng)).sum())
    xh = int((xau & hoa).sum())
    return xd + max(0, khong - (int(hoa.sum()) - xh)), xd + min(xh, khong), khong


KHOI = {}        # (mo hinh, cach, thuoc, chieu) -> dict cac mang va con so


def chay(mh, cach, d, e):
    key = (mh, cach, d, e)
    if key in KHOI:
        return KHOI[key]
    m_ = cu if e == "kiem_cu" else ~cu
    te = np.where(OK[d] & m_)[0]
    tr0 = np.where(OK[d] & ~m_)[0]
    tr, ytr, n_loai, n_doi = tap_huan(cach, d, tr0)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        mo = tao(mh).fit(M[tr], ytr)
    for x in w:
        CANH_BAO[(mh, x.category.__name__)] += 1
        MAU_CANH_BAO.setdefault((mh, x.category.__name__), str(x.message)[:160])
    p = mo.predict_proba(M[te])[:, 1]
    t = YI[d][te] == 1
    r = RULE[d][te]
    kg = S20[te]
    sach = ~kg
    k = int(r.sum())
    goi_k = top_k(p, k)
    goi_05 = p >= 0.5
    lo, hi, n_hoa = bien_hoa(p, k, t & sach)
    res = dict(
        mo_hinh=mh, cach=cach, thuoc=d, chieu=e,
        n_huan=len(tr), R_huan=int(ytr.sum()), loai_S20=n_loai, doi_nhan=n_doi,
        n_kiem=len(te), R=int(t.sum()), R_sach=int((t & sach).sum()), S_sach=int((~t & sach).sum()),
        k=k,
        luat_FN_sach=int((t & ~r & sach).sum()),
        FNk=int((t & ~goi_k).sum()), FNk_sach=int((t & ~goi_k & sach).sum()),
        FPk_sach=int((~t & goi_k & sach).sum()),
        FNk_sach_min=lo, FNk_sach_max=hi, hoa_ngoai=n_hoa,
        FN05=int((t & ~goi_05).sum()), FN05_sach=int((t & ~goi_05 & sach).sum()),
        FP05=int((~t & goi_05).sum()), FP05_sach=int((~t & goi_05 & sach).sum()),
        ap_sach=float(average_precision_score(t[sach], p[sach])),
        ap_tat_ca=float(average_precision_score(t, p)),
        so_vong=int(np.max(mo.n_iter_)), he_so_khac_0=int((mo.coef_ != 0).sum()),
        lech_predict=int((mo.predict(M[te]).astype(int) != goi_05.astype(int)).sum()),
        gan_05=float(np.min(np.abs(p - 0.5))),
    )
    KHOI[key] = dict(res=res, p=p, t=t, sach=sach, te=te)
    return KHOI[key]


def bang(mh, cach):
    return pd.DataFrame([chay(mh, cach, d, e)["res"] for d in PRIMARY for e in CHIEU])


def tong(mh, cach, cot, chieu=None):
    b = bang(mh, cach)
    if chieu is not None:
        b = b[b.chieu == chieu]
    return int(b[cot].sum())


def ap_gop(mh, cach, chieu=None):
    """AP sach gop, doc sat chu: cong O (noi cac o sach cua bay thuoc va hai chieu) roi tinh mot AP."""
    ts, ps = [], []
    for d in PRIMARY:
        for e in (CHIEU if chieu is None else [chieu]):
            kb = chay(mh, cach, d, e)
            ts.append(kb["t"][kb["sach"]])
            ps.append(kb["p"][kb["sach"]])
    return float(average_precision_score(np.concatenate(ts), np.concatenate(ps)))


def ap_tb(mh, cach, chieu=None):
    """Doc thay the: trung binh AP sach cua tung khoi (thuoc x chieu)."""
    b = bang(mh, cach)
    if chieu is not None:
        b = b[b.chieu == chieu]
    return float(b.ap_sach.mean())


# ------------------------------------------------------------------ 4a. phep tai lap bat buoc
banner("4a. PHEP TAI LAP BAT BUOC: V0, L1, KHAC THOI KY, NGAN SACH BANG LUAT -> 12, 49, 61")
B0 = bang("L1", "V0")
print(B0[["thuoc", "chieu", "n_huan", "n_kiem", "R", "R_sach", "k", "luat_FN_sach", "FNk", "FNk_sach",
          "FNk_sach_min", "FNk_sach_max", "so_vong", "he_so_khac_0"]].to_string(index=False))
ra = {e: tong("L1", "V0", "FNk_sach", e) for e in CHIEU}
ra["gop"] = tong("L1", "V0", "FNk_sach")
lech_thuoc = []
for e in CHIEU:
    for d in PRIMARY:
        co = int(B0[(B0.thuoc == d) & (B0.chieu == e)].FNk_sach.iloc[0])
        if co != AH4_THUOC[e][d]:
            lech_thuoc.append((e, d, co, AH4_THUOC[e][d]))
for e in ("kiem_cu", "kiem_moi", "gop"):
    print(f"  {e}: o bo sot sach cua V0, L1 = {ra[e]} | phai ra {TAI_LAP[e]} -> "
          f"{'KHOP' if ra[e] == TAI_LAP[e] else 'LECH'}")
print(f"  tung thuoc so voi cot mh_FN_sach cua part_ah4_console.txt: "
      f"{'khop ca 14 o' if not lech_thuoc else 'LECH ' + str(lech_thuoc)}")
print(f"  tong o khang sach R_sach: kiem_cu {tong('L1', 'V0', 'R_sach', 'kiem_cu')}, kiem_moi "
      f"{tong('L1', 'V0', 'R_sach', 'kiem_moi')}, gop {tong('L1', 'V0', 'R_sach')} "
      f"(part_ah4_console.txt ghi 371, 499, 870)")
if any(ra[e] != TAI_LAP[e] for e in TAI_LAP):
    print("\nDUNG: phep tai lap bat buoc KHONG ra 12, 49, 61. Theo ban chot truoc, khong doc bat cu so nao khac.")
    sys.exit(2)
print("PHEP TAI LAP DAT: 12, 49, 61. Duoc phep doc cac so con lai.")

# ------------------------------------------------------------------ 4b. moi con so chot truoc
banner("4b. BA CACH HUAN LUYEN x HAI MO HINH, KHAC THOI KY (cham giong nhau: ca tap kiem, chi dem o sach)")
for mh in MO_HINH:
    for cach in CACH:
        bang(mh, cach)
print(f"da huan luyen {len(KHOI)} mo hinh sau {time.time() - T0:.0f} giay")
print("canh bao khi huan luyen (dem theo mo hinh va loai):")
for (mh, loai), n in sorted(CANH_BAO.items()):
    print(f"  {mh} {loai}: {n} lan | vi du: {MAU_CANH_BAO[(mh, loai)]}")
TAT = pd.concat([bang(mh, cach) for mh in MO_HINH for cach in CACH], ignore_index=True)
TAT.round(6).to_csv(OUT / "recheck_ap_blocks.csv", index=False)
print(f"so vong lap: L1 toi da {int(TAT[TAT.mo_hinh == 'L1'].so_vong.max())} (tran mac dinh 100) | "
      f"L2 toi da {int(TAT[TAT.mo_hinh == 'L2'].so_vong.max())} (tran 3000)")
print(f"so he so khac 0: L1 tu {int(TAT[TAT.mo_hinh == 'L1'].he_so_khac_0.min())} toi "
      f"{int(TAT[TAT.mo_hinh == 'L1'].he_so_khac_0.max())} tren {len(band)} | L2 tu "
      f"{int(TAT[TAT.mo_hinh == 'L2'].he_so_khac_0.min())} toi {int(TAT[TAT.mo_hinh == 'L2'].he_so_khac_0.max())}")
print(f"nguong 0,5: goi khang khi p >= 0,5; so o lech voi .predict() cua sklearn: "
      f"{int(TAT.lech_predict.sum())}; khoang cach nho nhat tu mot diem toi 0,5: {TAT.gan_05.min():.2e}")

print("\nthay doi cua tap huan luyen (so bo gen S20 bi loai o V1, so o bi doi nhan o V2):")
th = TAT[TAT.mo_hinh == "L1"].pivot_table(index=["chieu", "thuoc"], columns="cach",
                                          values=["n_huan", "R_huan", "loai_S20", "doi_nhan"], aggfunc="first")
th = th[[("n_huan", "V0"), ("R_huan", "V0"), ("loai_S20", "V1"), ("n_huan", "V1"), ("R_huan", "V1"),
         ("doi_nhan", "V2"), ("R_huan", "V2")]]
print(th.to_string())
for e in CHIEU:
    sub = TAT[(TAT.mo_hinh == "L1") & (TAT.chieu == e)]
    print(f"  {e} ({TEN_CHIEU[e]}): V1 loai tong {int(sub[sub.cach == 'V1'].loai_S20.sum())} o-bo gen "
          f"(R_huan giam {int(sub[sub.cach == 'V0'].R_huan.sum() - sub[sub.cach == 'V1'].R_huan.sum())}); "
          f"V2 doi {int(sub[sub.cach == 'V2'].doi_nhan.sum())} o tu khang sang nhay "
          f"tren {int(sub[sub.cach == 'V0'].R_huan.sum())} o khang cua tap huan luyen")

print("\ntung thuoc va chieu, o bo sot sach o ngan sach bang luat (FNk_sach):")
for mh in MO_HINH:
    pv = TAT[TAT.mo_hinh == mh].pivot_table(index=["chieu", "thuoc"], columns="cach", values="FNk_sach",
                                            aggfunc="first")[CACH]
    pv["R_sach"] = TAT[(TAT.mo_hinh == mh) & (TAT.cach == "V0")].set_index(["chieu", "thuoc"]).R_sach
    pv["k"] = TAT[(TAT.mo_hinh == mh) & (TAT.cach == "V0")].set_index(["chieu", "thuoc"]).k
    print(f"-- {mh}")
    print(pv.to_string())

print("\ntung thuoc va chieu, nguong 0,5: o bo sot sach (FN05_sach) va o bao nham sach (FP05_sach):")
for mh in MO_HINH:
    a = TAT[TAT.mo_hinh == mh].pivot_table(index=["chieu", "thuoc"], columns="cach",
                                           values=["FN05_sach", "FP05_sach"], aggfunc="first")
    print(f"-- {mh}")
    print(a.to_string())

print("\ntung thuoc va chieu, AP sach:")
for mh in MO_HINH:
    a = TAT[TAT.mo_hinh == mh].pivot_table(index=["chieu", "thuoc"], columns="cach", values="ap_sach",
                                           aggfunc="first")[CACH].round(4)
    print(f"-- {mh}")
    print(a.to_string())

banner("4c. BANG GOP (cong o tren bay thuoc; 'gop' = ca hai chieu)")
dong = []
for mh in MO_HINH:
    for cach in CACH:
        for e in CHIEU + ["gop"]:
            c = None if e == "gop" else e
            R_s = tong(mh, cach, "R_sach", c)
            S_s = tong(mh, cach, "S_sach", c)
            dong.append(dict(mo_hinh=mh, cach=cach, chieu=e, R_sach=R_s, S_sach=S_s,
                             k=tong(mh, cach, "k", c),
                             luat_FN_sach=tong(mh, cach, "luat_FN_sach", c),
                             FNk_sach=tong(mh, cach, "FNk_sach", c),
                             FNk_tat_ca=tong(mh, cach, "FNk", c),
                             FPk_sach=tong(mh, cach, "FPk_sach", c),
                             FN05_sach=tong(mh, cach, "FN05_sach", c),
                             ti_le_FN05_sach=round(tong(mh, cach, "FN05_sach", c) / R_s, 6),
                             FP05_sach=tong(mh, cach, "FP05_sach", c),
                             AP_sach_gop_o=round(ap_gop(mh, cach, c), 6),
                             AP_sach_tb_khoi=round(ap_tb(mh, cach, c), 6)))
G = pd.DataFrame(dong)
print(G.to_string(index=False))
G.to_csv(OUT / "recheck_ap_pooled.csv", index=False)


def g(mh, cach, e, cot):
    return G[(G.mo_hinh == mh) & (G.cach == cach) & (G.chieu == e)][cot].iloc[0]


# ------------------------------------------------------------------ 5. sau du doan
banner("5. SAU DU DOAN CHOT TRUOC (cham sat chu)")
KQ = {}

v1 = int(g("L1", "V1", "gop", "FNk_sach")); v2 = int(g("L1", "V2", "gop", "FNk_sach"))
v0 = int(g("L1", "V0", "gop", "FNk_sach"))
KQ["AP1"] = (58 <= v1 <= 64) and (58 <= v2 <= 64)
print(f"AP1. L1, ngan sach bang luat, gop hai chieu: o bo sot sach V0 {v0} | V1 {v1} | V2 {v2}. "
      f"Du doan: V1 va V2 deu trong [58; 64] -> {'DAT' if KQ['AP1'] else 'TRUOT'}")

a2 = int(g("L1", "V1", "kiem_moi", "FNk_sach")); a2_0 = int(g("L1", "V0", "kiem_moi", "FNk_sach"))
a2_2 = int(g("L1", "V2", "kiem_moi", "FNk_sach"))
KQ["AP2"] = 46 <= a2 <= 52
print(f"AP2. Chieu huan luyen tren 2015-2016 (kiem 2017-2022), L1, ngan sach bang luat: o bo sot sach "
      f"V0 {a2_0} | V1 {a2} | (V2 {a2_2}). Du doan: V1 trong [46; 52] -> {'DAT' if KQ['AP2'] else 'TRUOT'}")

R_moi = int(g("L2", "V0", "kiem_moi", "R_sach"))
f0 = int(g("L2", "V0", "kiem_moi", "FN05_sach")); f1 = int(g("L2", "V1", "kiem_moi", "FN05_sach"))
f2 = int(g("L2", "V2", "kiem_moi", "FN05_sach"))
kiem(R_moi == int(g("L2", "V1", "kiem_moi", "R_sach")), "mau so R_sach cua V0 va V1 la mot (cung tap kiem)")
lech3 = abs(f1 / R_moi - f0 / R_moi)
KQ["AP3"] = lech3 < 0.01
print(f"AP3. Cung chieu, L2, nguong 0,5: ti le bo sot sach V0 {f0}/{R_moi} = {f0 / R_moi:.4f} | "
      f"V1 {f1}/{R_moi} = {f1 / R_moi:.4f} | lech {lech3:.4f} (V2 {f2}/{R_moi} = {f2 / R_moi:.4f}). "
      f"Du doan: lech duoi 0,01 -> {'DAT' if KQ['AP3'] else 'TRUOT'}")

b0 = int(g("L1", "V0", "kiem_moi", "FP05_sach")); b1 = int(g("L1", "V1", "kiem_moi", "FP05_sach"))
b2 = int(g("L1", "V2", "kiem_moi", "FP05_sach"))
KQ["AP4"] = abs(b1 - b0) <= 2
print(f"AP4. Cung chieu, L1, nguong 0,5: o bao nham sach V0 {b0} | V1 {b1} | lech {abs(b1 - b0)} o "
      f"(V2 {b2}). Du doan: lech khong qua 2 o -> {'DAT' if KQ['AP4'] else 'TRUOT'}")

ok5 = True
print("AP5. AP sach gop (doc sat chu: noi moi o sach cua bay thuoc va hai chieu, tinh mot AP):")
for mh in MO_HINH:
    a0 = ap_gop(mh, "V0")
    for cach in ("V1", "V2"):
        a = ap_gop(mh, cach)
        dat = abs(a - a0) < 0.005
        ok5 &= dat
        print(f"     {mh}: V0 {a0:.6f} | {cach} {a:.6f} | lech {a - a0:+.6f} -> "
              f"{'duoi 0,005' if dat else 'KHONG duoi 0,005'}")
KQ["AP5"] = bool(ok5)
print(f"     Du doan: ca bon phep so deu lech duoi 0,005 -> {'DAT' if KQ['AP5'] else 'TRUOT'}")

KQ["AP6"] = f1 <= f0
print(f"AP6. Chieu huan luyen tren 2015-2016, L2, nguong 0,5: o bo sot sach V0 {f0} | V1 {f1}. "
      f"Du doan: V1 khong lon hon V0 -> {'DAT' if KQ['AP6'] else 'TRUOT'}")

print("\ntom tat: " + " | ".join(f"{k} {'DAT' if v else 'TRUOT'}" for k, v in KQ.items()))

banner("6. LUAT DOC KET QUA (chot truoc)")
tut1 = a2_0 - a2; tut2 = a2_0 - a2_2
print(f"chieu huan luyen cu, L1, ngan sach bang luat: V0 {a2_0} -> V1 {a2} (tut {tut1:+d}) | "
      f"V0 {a2_0} -> V2 {a2_2} (tut {tut2:+d})")
if KQ["AP1"] and KQ["AP2"]:
    print("nhanh 1: AP1 va AP2 deu dat -> nhan nhieu o phia huan luyen KHONG phai ly do mo hinh thua.")
else:
    print("nhanh 1 (AP1 va AP2 deu dat): KHONG ap dung.")
if max(tut1, tut2) >= 10:
    print("nhanh 2: so o bo sot sach o chieu huan luyen cu tut tu 10 o tro len -> mot phan cho thua la do nhan.")
else:
    print(f"nhanh 2 (tut tu 10 o tro len, 49 xuong 39 hoac thap hon): KHONG ap dung "
          f"(tut nhieu nhat {max(tut1, tut2)} o).")
if not (KQ["AP1"] and KQ["AP2"]) and max(tut1, tut2) < 10:
    print("nhanh 3 (o giua): bao con so, khong doi ket luan.")
print(f"luat van bo sot {int(g('L1', 'V0', 'gop', 'luat_FN_sach'))} o sach; mo hinh L1 o ngan sach bang luat: "
      f"V0 {v0}, V1 {v1}, V2 {v2}.")

# =============================================================================================
# HAU NGHIEM
# =============================================================================================
banner("HAU NGHIEM (post hoc): cac cach doc thay the va kiem tra do vung. KHONG phai so chot truoc.")

print("H1. Cach doc thay the cua V2 ('V2b'): doi nhan MOI o khang ma luat goi nhay trong tap huan luyen,")
print("    ke ca o cua bo gen khong thuoc S20 (ban chot truoc viet 'giu cac bo gen S20, nhung o nao...').")
for mh in MO_HINH:
    bang(mh, "V2b")
TB = pd.concat([bang(mh, "V2b") for mh in MO_HINH], ignore_index=True)
kh = TB[TB.mo_hinh == "L1"].set_index(["chieu", "thuoc"]).doi_nhan - \
    TAT[(TAT.mo_hinh == "L1") & (TAT.cach == "V2")].set_index(["chieu", "thuoc"]).doi_nhan
print("    so o doi nhan them so voi V2 (chi khac o nhung khoi nay): " +
      (", ".join(f"{i[1]} {i[0]} +{int(v)}" for i, v in kh[kh != 0].items()) or "khong khoi nao"))
for mh in MO_HINH:
    for e in CHIEU + ["gop"]:
        c = None if e == "gop" else e
        print(f"    {mh} {e}: FNk_sach V2 {tong(mh, 'V2', 'FNk_sach', c)} | V2b {tong(mh, 'V2b', 'FNk_sach', c)} || "
              f"FN05_sach V2 {tong(mh, 'V2', 'FN05_sach', c)} | V2b {tong(mh, 'V2b', 'FN05_sach', c)} || "
              f"FP05_sach V2 {tong(mh, 'V2', 'FP05_sach', c)} | V2b {tong(mh, 'V2b', 'FP05_sach', c)} || "
              f"AP gop o V2 {ap_gop(mh, 'V2', c):.6f} | V2b {ap_gop(mh, 'V2b', c):.6f}")
v2b = tong("L1", "V2b", "FNk_sach")
print(f"    AP1 neu doc V2 theo cach nay: V1 {v1}, V2b {v2b} -> "
      f"{'DAT' if (58 <= v1 <= 64 and 58 <= v2b <= 64) else 'TRUOT'}")
ok5b = all(abs(ap_gop(mh, c_) - ap_gop(mh, "V0")) < 0.005 for mh in MO_HINH for c_ in ("V1", "V2b"))
print(f"    AP5 neu doc V2 theo cach nay (AP gop o): " +
      " | ".join(f"{mh} V2b lech {ap_gop(mh, 'V2b') - ap_gop(mh, 'V0'):+.6f}" for mh in MO_HINH) +
      f" -> {'DAT' if ok5b else 'TRUOT'}")

print("\nH2. Cach doc thay the cua 'AP sach gop': trung binh AP sach cua 14 khoi (thuoc x chieu),")
print("    thay vi noi o roi tinh mot AP.")
ok5c = True
for mh in MO_HINH:
    a0 = ap_tb(mh, "V0")
    for cach in ("V1", "V2", "V2b"):
        a = ap_tb(mh, cach)
        if cach != "V2b":
            ok5c &= abs(a - a0) < 0.005
        print(f"    {mh}: V0 {a0:.6f} | {cach} {a:.6f} | lech {a - a0:+.6f}")
print(f"    AP5 theo cach doc nay (V1 va V2) -> {'DAT' if ok5c else 'TRUOT'}")
print("    lech AP sach lon nhat cua mot khoi rieng le (V1 hoac V2 so voi V0):")
for mh in MO_HINH:
    b0_ = bang(mh, "V0").set_index(["chieu", "thuoc"]).ap_sach
    for cach in ("V1", "V2"):
        dl = bang(mh, cach).set_index(["chieu", "thuoc"]).ap_sach - b0_
        i = dl.abs().idxmax()
        print(f"      {mh} {cach}: {i[1]} {i[0]} lech {dl[i]:+.4f}")

print("\nH3. Hoa diem o diem cat ngan sach: khoang o bo sot sach neu doi cach pha hoa (it nhat; nhieu nhat).")
for mh in MO_HINH:
    for cach in CACH:
        b = bang(mh, cach)
        for e in CHIEU + ["gop"]:
            bb = b if e == "gop" else b[b.chieu == e]
            print(f"    {mh} {cach} {e}: giao thuc {int(bb.FNk_sach.sum())} | khoang "
                  f"[{int(bb.FNk_sach_min.sum())}; {int(bb.FNk_sach_max.sum())}]")
co_hoa = TAT[(TAT.FNk_sach_min != TAT.FNk_sach_max)]
print("    khoi co hoa lam doi so o bo sot sach: " +
      ("khong khoi nao" if co_hoa.empty else
       "; ".join(f"{r.mo_hinh} {r.cach} {r.thuoc} {r.chieu} [{r.FNk_sach_min}; {r.FNk_sach_max}]"
                 for r in co_hoa.itertuples())))

print("\nH4. O bo sot sach nao DOI giua V0 va V1 (L1, ngan sach bang luat, chieu huan luyen cu):")
for d in PRIMARY:
    k0 = chay("L1", "V0", d, "kiem_moi"); k1 = chay("L1", "V1", d, "kiem_moi"); k2 = chay("L1", "V2", d, "kiem_moi")
    kk = int(RULE[d][k0["te"]].sum())
    m0 = k0["t"] & ~top_k(k0["p"], kk) & k0["sach"]
    m1 = k1["t"] & ~top_k(k1["p"], kk) & k1["sach"]
    m2 = k2["t"] & ~top_k(k2["p"], kk) & k2["sach"]
    print(f"    {d}: V0 {int(m0.sum())} | V1 {int(m1.sum())} (chung voi V0 {int((m0 & m1).sum())}, "
          f"moi {int((m1 & ~m0).sum())}, het {int((m0 & ~m1).sum())}) | V2 {int(m2.sum())} "
          f"(chung voi V0 {int((m0 & m2).sum())}, moi {int((m2 & ~m0).sum())}, het {int((m0 & ~m2).sum())})")

print("\nH5. Ca hai mo hinh, ca ba cach, dem TAT CA o (khong dat S20 sang mot ben) o ngan sach bang luat:")
for mh in MO_HINH:
    print("    " + mh + ": " + " | ".join(
        f"{cach} kiem_cu {tong(mh, cach, 'FNk', 'kiem_cu')}, kiem_moi {tong(mh, cach, 'FNk', 'kiem_moi')}, "
        f"gop {tong(mh, cach, 'FNk')}" for cach in CACH))

print("\nH6. L2 o ngan sach bang luat (khong co du doan nao chot cho L2 o ngan sach): o bo sot sach")
print("    " + " | ".join(f"{cach} kiem_cu {tong('L2', cach, 'FNk_sach', 'kiem_cu')}, kiem_moi "
                          f"{tong('L2', cach, 'FNk_sach', 'kiem_moi')}, gop {tong('L2', cach, 'FNk_sach')}"
                          for cach in CACH))

print("\nH7. Muc nen cua tap huan luyen: ti le o khang truoc va sau khi lam sach (bay thuoc gop):")
for e in CHIEU:
    sub = TAT[(TAT.mo_hinh == "L1") & (TAT.chieu == e)]
    for cach in CACH:
        x = sub[sub.cach == cach]
        print(f"    {e} {cach}: {int(x.R_huan.sum())} o khang tren {int(x.n_huan.sum())} o huan luyen = "
              f"{x.R_huan.sum() / x.n_huan.sum():.4f}")

print("\nH8. Cac cach doc khac cua AP2 va AP3 (de biet ket qua cham co phu thuoc cach doc khong):")
print(f"    AP2, V1, chieu huan luyen cu: L1 ngan sach {tong('L1', 'V1', 'FNk_sach', 'kiem_moi')} | "
      f"L1 nguong 0,5 {tong('L1', 'V1', 'FN05_sach', 'kiem_moi')} | "
      f"L2 ngan sach {tong('L2', 'V1', 'FNk_sach', 'kiem_moi')} | "
      f"L2 nguong 0,5 {tong('L2', 'V1', 'FN05_sach', 'kiem_moi')} (khoang chot truoc la [46; 52])")
for cach in ("V1", "V2"):
    b0_ = bang("L2", "V0"); b1_ = bang("L2", cach)
    b0_ = b0_[b0_.chieu == "kiem_moi"].set_index("thuoc"); b1_ = b1_[b1_.chieu == "kiem_moi"].set_index("thuoc")
    tb0 = float((b0_.FN05_sach / b0_.R_sach).mean()); tb1 = float((b1_.FN05_sach / b1_.R_sach).mean())
    R_tat = int(b0_.R.sum())
    print(f"    AP3, L2, nguong 0,5, {cach} so voi V0: gop o (mau so R_sach {int(b0_.R_sach.sum())}) lech "
          f"{abs(b1_.FN05_sach.sum() - b0_.FN05_sach.sum()) / b0_.R_sach.sum():.4f} | trung binh ti le bay thuoc "
          f"V0 {tb0:.4f}, {cach} {tb1:.4f}, lech {abs(tb1 - tb0):.4f} | o sach chia cho moi o khang ({R_tat}) lech "
          f"{abs(b1_.FN05_sach.sum() - b0_.FN05_sach.sum()) / R_tat:.4f}")


VONG = {"max": 0}


def dem_sach(kw, d, e, tr, ytr):
    """Mot khoi L1 voi tham so kw: (o bo sot sach o ngan sach, o bo sot sach o 0,5, o bao nham sach o 0,5)."""
    m_ = cu if e == "kiem_cu" else ~cu
    te = np.where(OK[d] & m_)[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mo = LogisticRegression(**kw).fit(M[tr], ytr)
    VONG["max"] = max(VONG["max"], int(np.max(mo.n_iter_)))
    p = mo.predict_proba(M[te])[:, 1]
    t = YI[d][te] == 1
    sach = ~S20[te]
    goi = top_k(p, int(RULE[d][te].sum()))
    return np.array([int((t & ~goi & sach).sum()), int((t & (p < 0.5) & sach).sum()),
                     int((~t & (p >= 0.5) & sach).sum())])


def tong_cach(kw, cach, e):
    m_ = cu if e == "kiem_cu" else ~cu
    tot = np.zeros(3, int)
    for d in PRIMARY:
        tr, ytr, _, _ = tap_huan(cach, d, np.where(OK[d] & ~m_)[0])
        tot += dem_sach(kw, d, e, tr, ytr)
    return tot


print("\nH9. Hat cua liblinear co lam doi con so khong: L1 voi random_state 0 toi 9, o bo sot sach o ngan sach")
print("    (hat 0 la hat chot truoc; cot = cach x chieu)")
dong = []
for hat in range(10):
    kw = dict(penalty="l1", C=1.0, solver="liblinear", random_state=hat)
    row = dict(hat=hat)
    for cach in CACH:
        for e in CHIEU:
            row[f"{cach}_{e}"] = int(tong_cach(kw, cach, e)[0])
    for cach in CACH:
        row[f"{cach}_gop"] = row[f"{cach}_kiem_cu"] + row[f"{cach}_kiem_moi"]
    dong.append(row)
HT = pd.DataFrame(dong).set_index("hat")
print(HT.to_string())
kiem(int(HT.at[0, "V0_gop"]) == 61 and int(HT.at[0, "V1_gop"]) == v1 and int(HT.at[0, "V2_gop"]) == v2,
     "hat 0 cua vong nay ra lai dung cac so chinh (61, V1, V2)")
print(f"    tren 10 hat: V0 gop tu {int(HT.V0_gop.min())} toi {int(HT.V0_gop.max())} | V1 gop tu "
      f"{int(HT.V1_gop.min())} toi {int(HT.V1_gop.max())} | V2 gop tu {int(HT.V2_gop.min())} toi {int(HT.V2_gop.max())}")
print(f"    chieu huan luyen cu: V0 tu {int(HT.V0_kiem_moi.min())} toi {int(HT.V0_kiem_moi.max())} | V1 tu "
      f"{int(HT.V1_kiem_moi.min())} toi {int(HT.V1_kiem_moi.max())} | V2 tu {int(HT.V2_kiem_moi.min())} toi "
      f"{int(HT.V2_kiem_moi.max())} | muc tut V0 - V1 cung hat: tu {int((HT.V0_kiem_moi - HT.V1_kiem_moi).min())} "
      f"toi {int((HT.V0_kiem_moi - HT.V1_kiem_moi).max())} o | muc tut V0 - V2 cung hat: tu "
      f"{int((HT.V0_kiem_moi - HT.V2_kiem_moi).min())} toi {int((HT.V0_kiem_moi - HT.V2_kiem_moi).max())} o")
print(f"    so hat ma V1 gop nam trong [58; 64]: {int(((HT.V1_gop >= 58) & (HT.V1_gop <= 64)).sum())} tren 10 | "
      f"so hat ma V1 chieu huan luyen cu nam trong [46; 52]: "
      f"{int(((HT.V1_kiem_moi >= 46) & (HT.V1_kiem_moi <= 52)).sum())} tren 10")

print("\nH10. L1 hoi tu chat hon (tol 1e-8, max_iter 20000; giao thuc chot truoc dung tol mac dinh 1e-4):")
VONG["max"] = 0
print("     o bo sot sach o ngan sach, ba hat 0, 1, 2 (neu da hoi tu that thi ba hat phai ra mot so)")
for hat in (0, 1, 2):
    kw_chat = dict(penalty="l1", C=1.0, solver="liblinear", random_state=hat, tol=1e-8, max_iter=20000)
    for cach in CACH:
        a_cu = tong_cach(kw_chat, cach, "kiem_cu"); a_moi = tong_cach(kw_chat, cach, "kiem_moi")
        print(f"    hat {hat} {cach}: kiem_cu {int(a_cu[0])} | kiem_moi {int(a_moi[0])} | gop "
              f"{int(a_cu[0] + a_moi[0])} || nguong 0,5 chieu huan luyen cu: bo sot sach {int(a_moi[1])}, "
              f"bao nham sach {int(a_moi[2])}")
print(f"     so vong lap lon nhat cua cac mo hinh hoi tu chat: {VONG['max']} (tran 20000)")
print("     vi sao hat van doi con so du da hoi tu: so cot cua dai accessory PHAN BIET duoc tren hang huan luyen")
for ten_tk, m_tk in (("cu (454 bo gen)", cu), ("moi (713 bo gen)", ~cu)):
    cot_h = np.unique(M[m_tk].T, axis=0).shape[0]
    hang_so = int((M[m_tk].min(axis=0) == M[m_tk].max(axis=0)).sum())
    print(f"       huan luyen tren thoi ky {ten_tk}: {cot_h} mau cot khac nhau tren {M.shape[1]} cot "
          f"({hang_so} cot la hang so trong thoi ky ay); tren ca 1.167 bo gen: "
          f"{np.unique(M.T, axis=0).shape[0]} mau cot khac nhau")
print("       (cot trung nhau tren hang huan luyen ma khac nhau tren hang kiem thi L1 chon cot nao la tuy hat)")
print(f"     (xong H10 sau {time.time() - T0:.0f} giay)")

print("\nH11. Doi chung: bo 18 bo gen KHAC khoi tap huan luyen cu (thay vi 18 bo gen S20), L1 hat 0,")
print("     chieu huan luyen cu, 20 lan rut (hat rut 20261208). V0 = 49, V1 = 36 o cung thuoc do.")
KW1 = dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)
co_R = np.zeros(len(genomes), bool)
for d in PRIMARY:
    co_R |= (OK[d] & (YI[d] == 1))
ung_a = np.where(cu & ~S20)[0]                  # moi bo gen cu khong thuoc S20
ung_b = np.where(cu & ~S20 & co_R)[0]           # bo gen cu khong thuoc S20, co it nhat mot o khang
n_bo = int((S20 & cu).sum())
print(f"     nhom a: rut {n_bo} tu {len(ung_a)} bo gen cu khong thuoc S20 | nhom b: rut {n_bo} tu "
      f"{len(ung_b)} bo gen cu khong thuoc S20 co it nhat mot o khang (S20 cu co "
      f"{int((S20 & cu & co_R).sum())} tren {n_bo} bo gen mang o khang)")
rng = np.random.default_rng(20261208)
for ten, ung in (("a", ung_a), ("b", ung_b)):
    kq = []
    for _ in range(20):
        bo = np.zeros(len(genomes), bool)
        bo[rng.choice(ung, size=n_bo, replace=False)] = True
        tot = np.zeros(3, int)
        for d in PRIMARY:
            tr = np.where(OK[d] & cu & ~bo)[0]
            tot += dem_sach(KW1, d, "kiem_moi", tr, YI[d][tr])
        kq.append(tot)
    kq = np.array(kq)
    print(f"     nhom {ten}: o bo sot sach o ngan sach, 20 lan rut: {sorted(kq[:, 0].tolist())} | trung vi "
          f"{np.median(kq[:, 0]):.1f} | tu {kq[:, 0].min()} toi {kq[:, 0].max()} | so lan <= 36: "
          f"{int((kq[:, 0] <= 36).sum())} | so lan <= 39: {int((kq[:, 0] <= 39).sum())}")
    print(f"              o bao nham sach o 0,5 (V0 {b0}, V1 {b1}): trung vi {np.median(kq[:, 2]):.1f}, tu "
          f"{kq[:, 2].min()} toi {kq[:, 2].max()} | o bo sot sach o 0,5 (V0 "
          f"{tong('L1', 'V0', 'FN05_sach', 'kiem_moi')}, V1 {tong('L1', 'V1', 'FN05_sach', 'kiem_moi')}): "
          f"trung vi {np.median(kq[:, 1]):.1f}, tu {kq[:, 1].min()} toi {kq[:, 1].max()}")

print("\nH12. Ti le bo sot sach gop (870 o khang sach) va khoang Wilson 95%, L1 o ngan sach bang luat so voi luat:")


def wilson(k, n, zz=1.96):
    ph = k / n
    mau = 1 + zz * zz / n
    tam = ph + zz * zz / (2 * n)
    nua = zz * np.sqrt(ph * (1 - ph) / n + zz * zz / (4 * n * n))
    return max(0.0, (tam - nua) / mau), min(1.0, (tam + nua) / mau)


R_gop = tong("L1", "V0", "R_sach")
for ten, k_ in (("luat tra gene", tong("L1", "V0", "luat_FN_sach")), ("L1 V0", v0), ("L1 V1", v1), ("L1 V2", v2),
                ("L2 V0", tong("L2", "V0", "FNk_sach")), ("L2 V1", tong("L2", "V1", "FNk_sach")),
                ("L2 V2", tong("L2", "V2", "FNk_sach"))):
    lo_, hi_ = wilson(k_, R_gop)
    print(f"    {ten}: {k_} tren {R_gop} = {k_ / R_gop:.4f} [{lo_:.4f}; {hi_:.4f}]")
R_m = tong("L1", "V0", "R_sach", "kiem_moi")
for ten, k_ in (("luat tra gene", tong("L1", "V0", "luat_FN_sach", "kiem_moi")), ("L1 V0", a2_0), ("L1 V1", a2),
                ("L1 V2", a2_2)):
    lo_, hi_ = wilson(k_, R_m)
    print(f"    chieu huan luyen cu, {ten}: {k_} tren {R_m} = {k_ / R_m:.4f} [{lo_:.4f}; {hi_:.4f}]")

print("\nGHI CHU: nhanh ngau nhien (5 phan x 10 hat) KHONG lam o ban kiem lai doc lap nay, theo phan cong;")
print("         ca sau du doan AP1 toi AP6 deu nam o nhanh khac thoi ky.")
print(f"\nxong sau {time.time() - T0:.0f} giay")
