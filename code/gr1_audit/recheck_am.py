# -*- coding: utf-8 -*-
"""Kiem lai DOC LAP dot AM (sua loi cua dot AK, lap lai tren nua nhan `kieu_hinh`, nua `MIC`, va gop).

  /c/Python313/python.exe -B code/gr1_audit/recheck_am.py > results/gr1_audit_20261208/recheck_am_console.txt

Dac ta duy nhat: results/gr1_catalog_20261208/PREREGISTRATION_AM.md.
Duong tinh nay KHONG import cat.py, common.py, cohort.py; KHONG mo part_am.py, part_am_console.txt,
am_*.csv. Moi so tinh tu tep tho:
  results/gr1_reannot_20261120/unified_family_amr.csv            (30 cot ho gene, hai cohort)
  results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv         (nhan ngoai)
  results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv  (nguon tung o)
  results/seqgraph_data/external_meta.csv                        (serovar, nam)
  results/gr1_evidence_20261129/external_amr_raw.csv             (ban ghi BV-BRC tho, cho AM7)
  data/gr1_gcn/source_samples.csv, SAMN2GCA.txt, accessory_original.npz
  results/gr1_gcn/lineage_20261116/folds.csv
  results/seqgraph_data/external_labels.csv                      (bang nhan CU, chi dung o muc hau nghiem H0)
Ghi ra (chi cac tep recheck_am_*): recheck_am_console.txt (stdout), recheck_am_by_drug.csv,
recheck_am_loso.csv, recheck_am_fn_kieu_hinh.csv.
canon.py chi duoc import de DOC FAM_DRUG (danh muc goc). Danh muc sua duoc GHI CUNG tu danh muc goc
(bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN), sau do so lai voi mot phep
do tu viet theo loi van cua PREREGISTRATION.md (dot J).

Khac biet co y ve cach tinh so voi cach cua part_ak.py va cat.py (de hai duong thuc su doc lap):
  - moi phep dem di qua MOT BANG O dang dai (mot dong = mot bo gen x mot thuoc), noi bang khoa chuoi,
    khong di qua vi tri dong cua ma tran;
  - luat tra gene tinh bang phep hop tap hop (tap bo gen mang tung ho), khong bang max tren ma tran;
  - ti le khang cua serovar (bo chinh bo gen dang xet) tinh bang cong thuc dong (nR - 1) / (n - 1),
    roi doi chieu voi vong lap truc tiep;
  - nguong cua tung du doan duoc so bang phan so chinh xac (fractions.Fraction), khong bang so thuc.
Khoa bo gen ngoai (dang 590.12230) LUON doc bang dtype=str.
"""
import sys

sys.dont_write_bytecode = True          # khong sinh __pycache__ khi import canon.py
sys.stdout.reconfigure(encoding="utf-8")

import math                              # noqa: E402
import warnings                          # noqa: E402
from fractions import Fraction           # noqa: E402
from pathlib import Path                 # noqa: E402

import numpy as np                       # noqa: E402
import pandas as pd                      # noqa: E402
from scipy import stats                  # noqa: E402

warnings.filterwarnings("ignore")
pd.set_option("display.width", 260)
pd.set_option("display.max_columns", 90)
pd.set_option("display.max_rows", 600)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_audit_20261208"
P_UNI = ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv"
P_LAB = ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv"
P_SRC = ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv"
P_META = ROOT / "results/seqgraph_data/external_meta.csv"
P_RAW = ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv"
P_INT = ROOT / "data/gr1_gcn/source_samples.csv"
P_MAP = ROOT / "data/gr1_gcn/SAMN2GCA.txt"
P_ACC = ROOT / "data/gr1_gcn/accessory_original.npz"
P_FOLD = ROOT / "results/gr1_gcn/lineage_20261116/folds.csv"

TEN = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET", "CIP", "NAL", "GEN"]
SEVEN = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
SIX = ["AMP", "AXO", "CHL", "FIS", "FOX", "TET"]        # sau thuoc chung cua moi con so gop
Z = 1.96                                                  # quy uoc Wilson cua du an

LOI = []          # cac phep kiem that bai (in lai o cuoi)


def banner(t):
    print("\n" + "=" * 110)
    print(t)
    print("=" * 110)


def kiem(ten, ok, chi_tiet=""):
    """In mot phep kiem; ghi nho neu that bai (khong dung chuong trinh, tru loi nen tang)."""
    print(f"  [kiem] {ten}: {'OK' if ok else 'LOI'}{(' | ' + chi_tiet) if chi_tiet else ''}")
    if not ok:
        LOI.append(ten)
    return ok


def wilson(k, n, z=Z):
    """Khoang Wilson 95 phan tram, tu viet."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    mau = 1.0 + z * z / n
    giua = (p + z * z / (2.0 * n)) / mau
    nua = z * math.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n)) / mau
    return (max(0.0, giua - nua), min(1.0, giua + nua))


def tl(k, n):
    return k / n if n else float("nan")


def dong_ti_le(k, n):
    lo, hi = wilson(k, n)
    return f"{k} tren {n} = {tl(k, n):.4f} [{lo:.4f}; {hi:.4f}]"


def mwu_nho_hon(x, y):
    """Mann Whitney mot phia, H1: x nho hon y. Tu viet: U dem cap truc tiep, p xap xi chuan co hieu
    chinh hoa va hieu chinh lien tuc. Tra ve (U cua x, p)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return (float("nan"), float("nan"))
    lon = (x[:, None] > y[None, :]).sum()
    hoa = (x[:, None] == y[None, :]).sum()
    U = float(lon) + 0.5 * float(hoa)
    N = n1 + n2
    _, c = np.unique(np.concatenate([x, y]), return_counts=True)
    var = n1 * n2 / 12.0 * ((N + 1) - float((c.astype(float) ** 3 - c).sum()) / (N * (N - 1)))
    if var <= 0:
        return (U, float("nan"))
    zz = (U - n1 * n2 / 2.0 + 0.5) / math.sqrt(var)
    return (U, float(stats.norm.cdf(zz)))


# ====================================================================================================
banner("0. KIEM LAI DOC LAP DOT AM | recheck_am.py | khong dung cat.py, common.py, cohort.py")
print("dac ta: results/gr1_catalog_20261208/PREREGISTRATION_AM.md")
print(f"python {sys.version.split()[0]} | numpy {np.__version__} | pandas {pd.__version__}")

# ====================================================================================================
banner("1. NAP COHORT NGOAI TU TEP THO, KIEM KHOA VA HINH DANG")

uni = pd.read_csv(P_UNI, dtype=str, keep_default_na=False)
FAMS = [c for c in uni.columns if c not in ("cohort", "key")]
print(f"unified_family_amr.csv: {uni.shape[0]} dong, {len(FAMS)} cot ho gene; cohort: "
      f"{uni.cohort.value_counts().to_dict()}")
kiem("ma tran ho co dung 30 cot", len(FAMS) == 30, f"{len(FAMS)} cot")
gia_tri = sorted(set(pd.unique(uni[FAMS].to_numpy().ravel())))
kiem("ma tran ho chi chua '0' va '1' (khong rong, khong NaN)", gia_tri == ["0", "1"], f"gia tri {gia_tri}")
ue = uni[uni.cohort == "external"]
ui = uni[uni.cohort == "internal"]
kiem("khoa ngoai la chuoi", all(isinstance(k, str) for k in ue.key), f"vi du {list(ue.key[:2])}")
kiem("khoa ngoai trong ma tran ho khong trung", not ue.key.duplicated().any(), f"{len(ue)} khoa")
Xe_all = ue.set_index("key")[FAMS].astype(np.int64)

lab = pd.read_csv(P_LAB, dtype=str, keep_default_na=False)
src = pd.read_csv(P_SRC, dtype=str, keep_default_na=False)
meta = pd.read_csv(P_META, dtype=str, keep_default_na=False)
labS = lab.set_index(lab.columns[0])
srcS = src.set_index(src.columns[0])
metaS = meta.set_index(meta.columns[0])
print(f"bang nhan {lab.shape}, bang nguon {src.shape}, bang meta {meta.shape}")
for ten, fr in (("nhan", labS), ("nguon", srcS), ("meta", metaS)):
    kiem(f"bang {ten}: khoa la chuoi va khong trung",
         all(isinstance(k, str) for k in fr.index) and not fr.index.duplicated().any(),
         f"{len(fr)} khoa")
    so = pd.Series(fr.index).astype(float)
    print(f"         bay da biet: neu doc khoa bang so thuc thi {int(so.duplicated(keep=False).sum())} dong "
          f"cua bang {ten} sap vao nhau ({int(so.duplicated().sum())} cap); o day doc bang chuoi nen khong sap")
kiem("bang nhan va bang nguon cung khoa, cung thu tu", list(labS.index) == list(srcS.index))
kiem("bang nhan va bang nguon cung 10 cot thuoc", list(labS.columns) == TEN and list(srcS.columns) == TEN,
     f"{list(labS.columns)}")
gt_nhan = sorted(set(pd.unique(labS[TEN].to_numpy().ravel())))
gt_nguon = sorted(set(pd.unique(srcS[TEN].to_numpy().ravel())))
kiem("nhan chi la '', '0.0', '1.0'", set(gt_nhan) <= {"", "0.0", "1.0"}, f"{gt_nhan}")
kiem("nguon chi la '', 'MIC', 'kieu_hinh'", set(gt_nguon) <= {"", "MIC", "kieu_hinh"}, f"{gt_nguon}")

# tap bo gen: giao cua ba bang (ma tran ho, nhan, meta), giu thu tu cua ma tran ho
tap_nhan, tap_meta = set(labS.index), set(metaS.index)
idx = [k for k in Xe_all.index if k in tap_nhan and k in tap_meta]
kiem("giao ba bang = 2.518 bo gen", len(idx) == 2518, f"{len(idx)} bo gen "
     f"(ma tran ho {len(Xe_all)}, nhan {len(labS)}, meta {len(metaS)})")
Xe = Xe_all.loc[idx]
kiem("sau khi loc, ma tran ho khong nhan ban dong", Xe.shape == (len(idx), 30), f"{Xe.shape}")
n_ho = Xe.sum(axis=1)
trong_set = set(n_ho.index[n_ho == 0])
print(f"bo gen trong ho gene (tong 30 cot bang 0): {len(trong_set)} tren {len(idx)} "
      f"({len(trong_set) / len(idx):.1%})")
serovar = metaS.loc[idx, "serovar"]
nam = pd.to_numeric(metaS.loc[idx, "year"].replace("", np.nan), errors="coerce")
kiem("moi bo gen co serovar (khong rong)", bool((serovar != "").all()),
     f"{serovar.value_counts().to_dict()}")
print(f"bo gen co nam: {int(nam.notna().sum())} tren {len(idx)}")

# bang ban ghi BV-BRC tho: nap som de kiem nguon goc tung o nhan (muc 3) va cho AM7 (muc 10)
raw = pd.read_csv(P_RAW, dtype=str, keep_default_na=False)
print(f"external_amr_raw.csv {raw.shape}")
kiem("bang tho: khoa genome_id la chuoi", all(isinstance(k, str) for k in raw.genome_id[:1000]),
     f"vi du {list(raw.genome_id[:2])}")
kiem("moi bo gen cua cohort (2.518) co mat trong bang tho", set(idx) <= set(raw.genome_id),
     f"thieu {len(set(idx) - set(raw.genome_id))}")
AB = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO",
      "chloramphenicol": "CHL", "sulfisoxazole": "FIS", "cefoxitin": "FOX", "tetracycline": "TET",
      "ciprofloxacin": "CIP", "nalidixic acid": "NAL", "gentamicin": "GEN"}
raw["thuoc"] = raw.antibiotic.map(AB)
print("  evidence:", raw.evidence.value_counts().to_dict())

# nhat quan nhan <-> nguon tren TOAN bang (2.675 dong) va tren 2.518 bo gen
co_nhan_full = (labS[TEN] != "")
co_nguon_full = (srcS[TEN] != "")
kiem("toan bang: o co nguon <=> o co nhan", bool((co_nhan_full == co_nguon_full).to_numpy().all()),
     f"lech {int((co_nhan_full != co_nguon_full).to_numpy().sum())} o")
print("so o `kieu_hinh` tren toan bang nguon (2.675 dong, 10 thuoc): "
      f"{int((srcS[TEN] == 'kieu_hinh').to_numpy().sum())}  (ban chot truoc ghi 6.446 o)")
print("so o `kieu_hinh` tren 2.518 bo gen: 10 thuoc "
      f"{int((srcS.loc[idx, TEN] == 'kieu_hinh').to_numpy().sum())}, 7 thuoc chinh "
      f"{int((srcS.loc[idx, SEVEN] == 'kieu_hinh').to_numpy().sum())}, 6 thuoc chung "
      f"{int((srcS.loc[idx, SIX] == 'kieu_hinh').to_numpy().sum())}")

# ====================================================================================================
banner("2. DANH MUC: GOC (doc tu canon.FAM_DRUG) VA SUA 08/12 (ghi cung)")
sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon  # noqa: E402   (chi de doc FAM_DRUG)

GOC = {d: list(v) for d, v in canon.FAM_DRUG.items()}
kiem("danh muc goc co du 10 thuoc", sorted(GOC) == sorted(TEN), f"{sum(len(v) for v in GOC.values())} cap")
kiem("bon dong sua ap duoc len danh muc goc",
     "blaHERA" in GOC["AXO"] and "gyrA" in GOC["CIP"] and "aph" in GOC["GEN"] and "ant" not in GOC["GEN"])
SUA = {d: list(v) for d, v in GOC.items()}
SUA["AXO"].remove("blaHERA")
SUA["CIP"].remove("gyrA")
SUA["GEN"].remove("aph")
SUA["GEN"].append("ant")
for d in TEN:
    vang = [f for f in SUA[d] if f not in FAMS]
    print(f"  {d}: sua = {SUA[d]}" + (f" | khong co cot trong ma tran: {vang}" if vang else ""))
print("  khac danh muc goc:", {d: (sorted(set(GOC[d]) - set(SUA[d])), sorted(set(SUA[d]) - set(GOC[d])))
                               for d in TEN if set(GOC[d]) != set(SUA[d])})

# tap bo gen mang tung ho, va tap bo gen ma luat goi la khang (hop tap hop)
MANG = {f: set(Xe.index[Xe[f].to_numpy() > 0]) for f in FAMS}


def tap_goi(danh_muc, d):
    out = set()
    for f in danh_muc[d]:
        out |= MANG.get(f, set())
    return out


GOI_SUA = {d: tap_goi(SUA, d) for d in TEN}
GOI_GOC = {d: tap_goi(GOC, d) for d in TEN}
kiem("khong bo gen trong ho gene nao bi luat goi la khang",
     all(len(GOI_SUA[d] & trong_set) == 0 and len(GOI_GOC[d] & trong_set) == 0 for d in TEN))

# ====================================================================================================
banner("3. BANG O DANG DAI (mot dong = mot bo gen x mot thuoc), HAI NUA NGUON")
manh = []
for d in TEN:
    manh.append(pd.DataFrame({"genome": idx, "thuoc": d,
                              "nhan": labS.loc[idx, d].to_numpy(),
                              "nguon": srcS.loc[idx, d].to_numpy()}))
tat_ca = pd.concat(manh, ignore_index=True)
kiem("bang o: 2.518 x 10 dong", len(tat_ca) == 2518 * 10, f"{len(tat_ca)} dong")
a_ = int(((tat_ca.nguon == "MIC") & (tat_ca.nhan == "")).sum())
b_ = int(((tat_ca.nguon == "kieu_hinh") & (tat_ca.nhan == "")).sum())
c_ = int(((tat_ca.nguon == "") & (tat_ca.nhan != "")).sum())
kiem("khong o nao co nguon ma nhan rong, hay co nhan ma nguon rong", a_ + b_ + c_ == 0,
     f"MIC ma rong {a_}, kieu_hinh ma rong {b_}, co nhan ma khong nguon {c_}")
print("  => dinh nghia 'nua MIC = o co nguon MIC' (khong kem dieu kien nhan) trung voi 'nguon MIC va nhan "
      "khong rong'" if a_ == 0 else "  => CHU Y: co o nguon MIC ma nhan rong; chung khong vao phep dem nao")
cells = tat_ca[tat_ca.nhan != ""].copy()
cells["khang"] = (cells.nhan == "1.0")
kiem("moi o co nhan la '0.0' hoac '1.0'", bool(cells.nhan.isin(["0.0", "1.0"]).all()))
cells["serovar"] = cells.genome.map(serovar)
cells["nam"] = cells.genome.map(nam)
cells["n_ho"] = cells.genome.map(n_ho).astype(int)
cells["trong"] = cells.n_ho == 0
cells["luat"] = [g in GOI_SUA[d] for g, d in zip(cells.genome, cells.thuoc)]
cells["luat_goc"] = [g in GOI_GOC[d] for g, d in zip(cells.genome, cells.thuoc)]
kiem("khong dong nao trung (bo gen, thuoc)", not cells.duplicated(["genome", "thuoc"]).any(),
     f"{len(cells)} o co nhan")
print("\nso o co nhan theo thuoc va nguon (2.518 bo gen):")
print(pd.crosstab(cells.thuoc, cells.nguon).reindex(TEN).to_string())
# moi bo gen thuoc mot nua duy nhat?
ng6 = cells[cells.thuoc.isin(SIX)].groupby("genome").nguon.agg(lambda v: "+".join(sorted(set(v))))
print("\nbo gen theo nguon nhan (sau thuoc):", ng6.value_counts().to_dict(),
      f"| khong nhan nao trong sau thuoc: {len(idx) - len(ng6)}")
TRON = int((ng6 == "MIC+kieu_hinh").sum())
kiem("khong bo gen nao tron hai nguon trong sau thuoc (hai nua roi nhau o muc bo gen)", TRON == 0,
     f"{TRON} bo gen tron")

print("\nkiem NGUON GOC tung o nhan trong bang tho (tien de cua dot AM: ca hai nua deu la du lieu phong thi "
      "nghiem, khong nua nao la du doan cua mo hinh):")
r10 = raw[raw.thuoc.notna()]
la_may = (r10.evidence == "Computational Method")
co_sr = r10.resistant_phenotype.isin(["Resistant", "Susceptible"])
phieu = r10[~la_may & co_sr].assign(y=lambda v: (v.resistant_phenotype == "Resistant").astype(int)) \
    .groupby(["genome_id", "thuoc"]).y.mean().to_dict()                 # ti le phieu Resistant cua lab
phieu_lm = r10[(r10.evidence == "Laboratory Method") & co_sr] \
    .assign(y=lambda v: (v.resistant_phenotype == "Resistant").astype(int)) \
    .groupby(["genome_id", "thuoc"]).y.mean().to_dict()                 # nhu tren, chi evidence = Laboratory Method
gt_do = pd.to_numeric(r10.measurement_value.replace("", np.nan), errors="coerce")
mic_lab = r10[(r10.evidence == "Laboratory Method") & (r10.measurement_unit == "mg/L") & gt_do.notna()]
CAP_MIC_LAB = set(zip(mic_lab.genome_id, mic_lab.thuoc))
CAP_LAB_BAT_KY = set(zip(r10[~la_may].genome_id, r10[~la_may].thuoc))
kq = dict(kh=0, kh_co_phieu=0, kh_trung_da_so=0, kh_chi_evidence_rong=0, mic=0, mic_co_mic_lab=0,
          mic_co_kieu_hinh_lab=0, khong_co_ban_ghi_lab=0)
for g, d, ng, nh in zip(cells.genome, cells.thuoc, cells.nguon, cells.nhan):
    if (g, d) not in CAP_LAB_BAT_KY:
        kq["khong_co_ban_ghi_lab"] += 1
    v = phieu.get((g, d))
    if ng == "kieu_hinh":
        kq["kh"] += 1
        if v is not None and v != 0.5:
            kq["kh_co_phieu"] += 1
            kq["kh_trung_da_so"] += int((v > 0.5) == (nh == "1.0"))
        if (g, d) not in phieu_lm:
            kq["kh_chi_evidence_rong"] += 1
    else:
        kq["mic"] += 1
        kq["mic_co_mic_lab"] += int((g, d) in CAP_MIC_LAB)
        kq["mic_co_kieu_hinh_lab"] += int(v is not None and v != 0.5)
print("  ", kq)
kiem("moi o `kieu_hinh` (10 thuoc) co ban ghi KHONG phai Computational Method mang chu Resistant/Susceptible, "
     "va nhan trung da so cac ban ghi ay", kq["kh"] == kq["kh_co_phieu"] == kq["kh_trung_da_so"],
     f"{kq['kh_trung_da_so']} tren {kq['kh']} o")
kiem("moi o `MIC` (10 thuoc) co ban ghi Laboratory Method mang nong do mg/L, va khong co kieu hinh lab ghi san",
     kq["mic"] == kq["mic_co_mic_lab"] and kq["mic_co_kieu_hinh_lab"] == 0,
     f"{kq['mic_co_mic_lab']} tren {kq['mic']} o; co kieu hinh lab {kq['mic_co_kieu_hinh_lab']}")
kiem("khong o co nhan nao chi dua tren ban ghi Computational Method", kq["khong_co_ban_ghi_lab"] == 0,
     f"{kq['khong_co_ban_ghi_lab']} o")
ev_rong = raw[raw.evidence == ""]
kiem("moi ban ghi co cot evidence RONG deu co laboratory_typing_method (tuc van la phong thi nghiem)",
     bool((ev_rong.laboratory_typing_method != "").all()),
     f"{len(ev_rong)} ban ghi: {ev_rong.laboratory_typing_method.value_counts().to_dict()}")
print(f"   (ghi chu: {kq['kh_chi_evidence_rong']} o `kieu_hinh` khong co ban ghi nao mang evidence = 'Laboratory "
      "Method' kem chu S/R; chung dua tren cac ban ghi co cot evidence rong vua kiem o tren)")

c6 = cells[cells.thuoc.isin(SIX)]
NUA = {"kieu_hinh": c6[c6.nguon == "kieu_hinh"], "MIC": c6[c6.nguon == "MIC"], "gop": c6}
kiem("hai nua phu kin bang gop va khong chong nhau",
     len(NUA["kieu_hinh"]) + len(NUA["MIC"]) == len(NUA["gop"]),
     f"{len(NUA['kieu_hinh'])} + {len(NUA['MIC'])} = {len(NUA['gop'])}")


def theo_thuoc(sub, thuoc_ds):
    r = []
    for d in thuoc_ds:
        s_ = sub[sub.thuoc == d]
        r.append(dict(thuoc=d, o=len(s_), R=int(s_.khang.sum()),
                      R_trong=int((s_.khang & s_.trong).sum()),
                      FN=int((s_.khang & ~s_.luat).sum()),
                      FN_trong=int((s_.khang & ~s_.luat & s_.trong).sum()),
                      FP=int((~s_.khang & s_.luat).sum()),
                      S=int((~s_.khang).sum())))
    return pd.DataFrame(r)


def tom_tat(sub):
    """Cac so dem gop tren mot tap o (sau thuoc)."""
    R = int(sub.khang.sum())
    Rt = int((sub.khang & sub.trong).sum())
    FN = int((sub.khang & ~sub.luat).sum())
    FNt = int((sub.khang & ~sub.luat & sub.trong).sum())
    FP = int((~sub.khang & sub.luat).sum())
    S = int((~sub.khang).sum())
    g_nhan = set(sub.genome)
    g_khang = set(sub.genome[sub.khang])
    g_khang_trong = g_khang & trong_set
    g_kk = g_nhan - g_khang
    return dict(o=len(sub), R=R, R_trong=Rt, FN=FN, FN_trong=FNt, FP=FP, S=S,
                bg_nhan=len(g_nhan), bg_khang=len(g_khang), bg_khang_trong=len(g_khang_trong),
                bg_khong_khang=len(g_kk), bg_khong_khang_trong=len(g_kk & trong_set),
                tap_khang=g_khang, tap_khang_trong=g_khang_trong)


TT = {k: tom_tat(v) for k, v in NUA.items()}
BT = {k: theo_thuoc(v, SIX) for k, v in NUA.items()}

# ====================================================================================================
banner("4. BANG HAI NUA CANH NHAU VA BANG GOP (danh muc sua, sau thuoc AMP AXO CHL FIS FOX TET)")
for k in ("kieu_hinh", "MIC", "gop"):
    print(f"\ntheo thuoc, {('nua ' + k) if k != 'gop' else 'GOP hai nua (moi nhan lab)'}:")
    print(BT[k].to_string(index=False))
    t = TT[k]
    kiem(f"{k}: moi o khang cua bo gen trong ho gene deu la o bo sot (R_trong = FN_trong)",
         t["R_trong"] == t["FN_trong"], f"R_trong {t['R_trong']}, FN_trong {t['FN_trong']}")
bang = []
for k in ("kieu_hinh", "MIC", "gop"):
    t = TT[k]
    truoc = tl(t["FN"], t["R"])
    sau = tl(t["FN"] - t["FN_trong"], t["R"] - t["R_trong"])
    bang.append(dict(tap=k, o=t["o"], o_khang=t["R"], o_bo_sot=t["FN"], o_bo_sot_bg_trong=t["FN_trong"],
                     phan_bg_trong=round(tl(t["FN_trong"], t["FN"]), 4),
                     bo_sot_truoc=round(truoc, 4), bo_sot_sau=round(sau, 4),
                     giam=round(1 - sau / truoc, 4) if truoc else np.nan,
                     o_bao_nham=t["FP"],
                     bg_co_nhan=t["bg_nhan"], bg_co_khang=t["bg_khang"], bg_khang_trong=t["bg_khang_trong"],
                     ti_le_bg=round(tl(t["bg_khang_trong"], t["bg_khang"]), 4)))
B = pd.DataFrame(bang)
print("\nBANG HAI NUA CANH NHAU + GOP:")
print(B.to_string(index=False))
for k in ("kieu_hinh", "MIC", "gop"):
    t = TT[k]
    print(f"\n  [{k}] luat bo sot {dong_ti_le(t['FN'], t['R'])}")
    print(f"  [{k}] trong so ay {t['FN_trong']} o thuoc bo gen trong ho gene"
          + (f" ({t['FN_trong'] / t['FN']:.1%})" if t["FN"] else ""))
    print(f"  [{k}] dat sang mot ben: {dong_ti_le(t['FN'] - t['FN_trong'], t['R'] - t['R_trong'])}")
    print(f"  [{k}] bao nham {dong_ti_le(t['FP'], t['S'])}")
    print(f"  [{k}] bo gen co nhan {t['bg_nhan']}; co khang it nhat mot trong sau thuoc {t['bg_khang']}; "
          f"trong so ay mang 0 ho gene: {dong_ti_le(t['bg_khang_trong'], t['bg_khang'])}")
    a, b = t["bg_khang_trong"], t["bg_khang"]
    c, e = t["bg_khong_khang_trong"], t["bg_khong_khang"]
    ft = stats.fisher_exact([[a, b - a], [c, e - c]], alternative="less")[1]
    print(f"  [{k}] bo gen khong khang gi: {e}, trong so ay mang 0 ho gene {c} ({tl(c, e):.1%}); "
          f"Fisher mot phia (khang it trong hon): p = {ft:.3g}")
kiem("gop = kieu_hinh + MIC o moi cot dem o",
     all(TT["gop"][c] == TT["kieu_hinh"][c] + TT["MIC"][c] for c in ("o", "R", "R_trong", "FN", "FN_trong", "FP", "S")))
kiem("gop = kieu_hinh + MIC o cac cot dem bo gen (vi khong bo gen nao tron nguon)",
     all(TT["gop"][c] == TT["kieu_hinh"][c] + TT["MIC"][c] for c in ("bg_nhan", "bg_khang", "bg_khang_trong")),
     f"gop {TT['gop']['bg_khang_trong']}/{TT['gop']['bg_khang']}")

print("\nDOI CHIEU nua MIC voi console cua dot AK (part_ak_console.txt, da doc truoc): ")
ak_cu = dict(o=[1409, 1408, 1390, 1298, 1398, 1401], R=[394, 117, 47, 187, 106, 659],
             R_trong=[3, 2, 0, 4, 1, 7], FN=[7, 6, 0, 5, 1, 14], FN_trong=[3, 2, 0, 4, 1, 7],
             FP=[5, 3, 1, 7, 4, 9])
for c, v in ak_cu.items():
    kiem(f"nua MIC, cot {c} trung dot AK", list(BT["MIC"][c]) == v, f"{list(BT['MIC'][c])}")
kiem("nua MIC: 9 tren 805 bo gen co khang mang 0 ho; 17 tren 33 o bo sot; 1.409 bo gen co nhan",
     (TT["MIC"]["bg_khang_trong"], TT["MIC"]["bg_khang"], TT["MIC"]["FN_trong"], TT["MIC"]["FN"],
      TT["MIC"]["bg_nhan"]) == (9, 805, 17, 33, 1409))

print("\nAUG (chi co o nua kieu_hinh, bao rieng, KHONG gop):")
aug = cells[cells.thuoc == "AUG"]
print("  nguon cua o AUG:", aug.nguon.value_counts().to_dict())
print(theo_thuoc(aug[aug.nguon == "kieu_hinh"], ["AUG"]).to_string(index=False))

print("\nDOI CHIEU voi muc 'da biet truoc khi chay' (dem 06/12, muc D2: danh muc GOC, BAY thuoc chinh):")
c7 = cells[cells.thuoc.isin(SEVEN)]
for k, mong in (("kieu_hinh", (633, 21, 20)), ("MIC", (1510, 33, 51))):
    s_ = c7[c7.nguon == k]
    R = int(s_.khang.sum())
    FN = int((s_.khang & ~s_.luat_goc).sum())
    FP = int((~s_.khang & s_.luat_goc).sum())
    kiem(f"nua {k}, danh muc goc, 7 thuoc: (o khang, bo sot, bao nham) = {mong}", (R, FN, FP) == mong,
         f"tinh lai ({R}, {FN}, {FP}), ti le bo sot {tl(FN, R):.4f}")
    FNs = int((s_.khang & ~s_.luat).sum())
    FPs = int((~s_.khang & s_.luat).sum())
    print(f"         cung tap ay, danh muc SUA, 7 thuoc: bo sot {FNs}, bao nham {FPs}")

# ====================================================================================================
banner("5. AM1 va AM2 (nua kieu_hinh): o luat bo sot thuoc ve dau")
t = TT["kieu_hinh"]
FN, FNt, R, Rt = t["FN"], t["FN_trong"], t["R"], t["R_trong"]
print(f"luat bo sot {dong_ti_le(FN, R)}")
VERDICT = {}
if FN > 0:
    f1 = Fraction(FNt, FN)
    ok1 = f1 >= Fraction(1, 2)
    print(f"trong so ay {FNt} o ({float(f1):.4f} = {float(f1):.1%}) thuoc bo gen trong ho gene")
    print(f"AM1 du doan: TU mot nua so o bo sot thuoc bo gen trong ho gene (>= 0,5) -> {FNt} tren {FN} = "
          f"{float(f1):.4f} -> {'dat' if ok1 else 'TRUOT'}")
    VERDICT["AM1"] = ("dat" if ok1 else "TRUOT", f"{FNt} tren {FN} = {float(f1):.4f}")
    truoc = Fraction(FN, R)
    sau = Fraction(FN - FNt, R - Rt)
    giam = 1 - sau / truoc
    ok2 = giam >= Fraction(1, 3)
    print(f"dat sang mot ben (bo o ay khoi ca tu so va mau so, nhu AK3): {dong_ti_le(FN - FNt, R - Rt)}")
    print(f"AM2 du doan: ti le bo sot giam IT NHAT mot phan ba (>= 0,3333) -> tu {float(truoc):.4f} xuong "
          f"{float(sau):.4f}, giam {float(giam):.4f} = {float(giam):.1%} -> {'dat' if ok2 else 'TRUOT'}")
    VERDICT["AM2"] = ("dat" if ok2 else "TRUOT",
                      f"{float(truoc):.4f} -> {float(sau):.4f}, giam {float(giam):.4f}")
else:
    print("AM1, AM2: khong co o bo sot nao, khong cham duoc")
    VERDICT["AM1"] = ("khong cham duoc", "FN = 0")
    VERDICT["AM2"] = ("khong cham duoc", "FN = 0")

# ====================================================================================================
banner("6. AM3 va AM4: bo gen co khang ma mang 0 ho gene")
a_kh, b_kh = TT["kieu_hinh"]["bg_khang_trong"], TT["kieu_hinh"]["bg_khang"]
a_mi, b_mi = TT["MIC"]["bg_khang_trong"], TT["MIC"]["bg_khang"]
a_go, b_go = TT["gop"]["bg_khang_trong"], TT["gop"]["bg_khang"]
print(f"nua kieu_hinh: {dong_ti_le(a_kh, b_kh)}")
print(f"nua MIC:       {dong_ti_le(a_mi, b_mi)}")
print(f"gop hai nua:   {dong_ti_le(a_go, b_go)}")
p_kh, p_mi = Fraction(a_kh, b_kh), Fraction(a_mi, b_mi)
ok3 = Fraction(5, 1000) < p_kh < Fraction(4, 100)
ok3_bien = Fraction(5, 1000) <= p_kh <= Fraction(4, 100)
print(f"AM3 du doan: ti le nam GIUA 0,5 va 4 phan tram -> {float(p_kh):.4%} -> {'dat' if ok3 else 'TRUOT'}"
      f"  (doc gom ca hai bien: {'dat' if ok3_bien else 'TRUOT'})")
VERDICT["AM3"] = ("dat" if ok3 else "TRUOT", f"{a_kh} tren {b_kh} = {float(p_kh):.4%}")
ok4 = p_kh > p_mi
ok4_tron = p_kh > Fraction(112, 10000)
print(f"AM4 du doan: ti le nua kieu_hinh CAO HON ti le nua MIC ({a_mi} tren {b_mi} = {float(p_mi):.4%}, "
      f"ban chot truoc ghi 1,12 phan tram) -> {float(p_kh):.4%} so voi {float(p_mi):.4%} -> "
      f"{'dat' if ok4 else 'TRUOT'}  (so voi so da lam tron 1,12%: {'dat' if ok4_tron else 'TRUOT'})")
VERDICT["AM4"] = ("dat" if ok4 else "TRUOT", f"{float(p_kh):.4%} so voi {float(p_mi):.4%}")

# ====================================================================================================
banner("7. COHORT NOI BO, TINH LAI TU TEP THO (cho AM5)")
s = pd.read_csv(P_INT, dtype=str, keep_default_na=False)
mp = pd.read_csv(P_MAP, sep="\t", dtype=str, keep_default_na=False)
print(f"source_samples.csv {s.shape}; SAMN2GCA.txt {mp.shape}")
kiem("SAMN2GCA: BioSample va GenBank khong trung", not mp.BioSample.duplicated().any()
     and not mp.GenBank.duplicated().any())
s["genome"] = s["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
kiem("moi bo gen noi bo co khoa GenBank, khong trung", bool(s.genome.notna().all()) and s.genome.is_unique,
     f"{len(s)} bo gen")
Xi = ui.set_index("key")[FAMS].astype(np.int64)
kiem("khoa ma tran ho noi bo trung tap khoa GenBank", set(Xi.index) == set(s.genome) and Xi.index.is_unique,
     f"{len(Xi)} dong")
z = np.load(P_ACC, allow_pickle=True)
kiem("accessory_original.npz: 1.167 bo gen, cung tap khoa", set(map(str, z["genomes"])) == set(s.genome)
     and z["X"].shape[0] == len(s), f"X {z['X'].shape}")
fo = pd.read_csv(P_FOLD, dtype=str)
kiem("folds.csv: cung tap khoa", set(fo.genome_id) == set(s.genome) and not fo.genome_id.duplicated().any(),
     f"{fo.shape}")
s["nam"] = s["Data Year"].str.rstrip("*").astype(int)
print("  nam:", s.nam.value_counts().sort_index().to_dict())
for d in SIX:
    kiem(f"cot '{d} Concl' chi co S, I, R", set(s[f"{d} Concl"]) <= {"S", "I", "R"},
         f"{s[f'{d} Concl'].value_counts().to_dict()}")
s["n_ho"] = s.genome.map(Xi.sum(axis=1)).astype(int)
s["trong"] = s.n_ho == 0
s["co_khang"] = np.column_stack([(s[f"{d} Concl"] == "R").to_numpy() for d in SIX]).any(axis=1)
s["cu"] = s.nam <= 2016
print(f"bo gen noi bo trong ho gene: {int(s.trong.sum())} tren {len(s)}")
ai, bi = int((s.co_khang & s.trong).sum()), int(s.co_khang.sum())
a15, b15 = int((s.co_khang & s.trong & s.cu).sum()), int((s.co_khang & s.cu).sum())
a17, b17 = int((s.co_khang & s.trong & ~s.cu).sum()), int((s.co_khang & ~s.cu).sum())
print(f"noi bo, co khang it nhat mot trong sau thuoc (Concl = R): {bi}; trong so ay mang 0 ho: "
      f"{dong_ti_le(ai, bi)}")
print(f"noi bo, 2015 toi 2016: {dong_ti_le(a15, b15)}")
print(f"noi bo, 2017 toi 2022: {dong_ti_le(a17, b17)}")
kiem("tinh lai ra dung 15 tren 120 (2015 toi 2016)", (a15, b15) == (15, 120), f"{a15} tren {b15}")
kiem("tinh lai ra dung 1 tren 128 (2017 toi 2022)", (a17, b17) == (1, 128), f"{a17} tren {b17}")
kiem("tinh lai ra dung 16 tren 248 (ca cohort noi bo)", (ai, bi) == (16, 248), f"{ai} tren {bi}")
Ri = sum(int((s[f"{d} Concl"] == "R").sum()) for d in SIX)
Rti = sum(int(((s[f"{d} Concl"] == "R") & s.trong).sum()) for d in SIX)
print(f"noi bo, muc o: {Ri} o khang, {Rti} o khang thuoc bo gen trong ho gene ({tl(Rti, Ri):.4f}) "
      f"(dot AK ghi 850 va 32)")

# ====================================================================================================
banner("8. AM5: bang muc nen cua dot AK, voi muc nen GOP cua cohort ngoai")
print("bang muc nen (ti le bo gen CO KHANG ma mang 0 ho gene, sau thuoc chung):")
for ten, (a, b) in (("ngoai, nua kieu_hinh", (a_kh, b_kh)), ("ngoai, nua MIC", (a_mi, b_mi)),
                    ("ngoai, GOP hai nua", (a_go, b_go)), ("noi bo, ca cohort", (ai, bi)),
                    ("noi bo, 2015 toi 2016", (a15, b15)), ("noi bo, 2017 toi 2022", (a17, b17))):
    print(f"  {ten:24s}: {dong_ti_le(a, b)}")
p_go = Fraction(a_go, b_go)
lo_go, hi_go = wilson(a_go, b_go)
# doi chieu ham Wilson tu viet voi scipy (scipy dung z chinh xac 1,959964, nen so o cung z ay)
z_cx = float(stats.norm.ppf(0.975))
lech_w = 0.0
for k_w, n_w in ((a_go, b_go), (a_kh, b_kh), (a_mi, b_mi), (a15, b15), (a17, b17)):
    ci = stats.binomtest(k_w, n_w).proportion_ci(confidence_level=0.95, method="wilson")
    lo_w, hi_w = wilson(k_w, n_w, z_cx)
    lech_w = max(lech_w, abs(ci.low - lo_w), abs(ci.high - hi_w))
kiem("ham Wilson tu viet khop scipy (cung z chinh xac) tren nam cap so", lech_w < 1e-12, f"lech lon nhat {lech_w:.2e}")
if a_go > 0:
    boi = Fraction(a15, b15) / p_go
    ok5a = boi >= 5
    print(f"\n(i)  noi bo 2015 toi 2016 so voi muc nen gop: {a15}/{b15} chia {a_go}/{b_go} = "
          f"{float(boi):.2f} lan -> {'tu nam lan tro len' if ok5a else 'DUOI nam lan'}")
else:
    ok5a = True
    print("\n(i)  muc nen gop bang 0, ti so vo han")
r17 = a17 / b17
ok5b = lo_go <= r17 <= hi_go
print(f"(ii) noi bo 2017 toi 2022 = {r17:.6f}; khoang Wilson 95 phan tram cua muc nen gop "
      f"[{lo_go:.6f}; {hi_go:.6f}] -> {'nam trong' if ok5b else 'NAM NGOAI'}")
ok5 = ok5a and ok5b
print(f"AM5 du doan: (i) gap it nhat nam lan VA (ii) 1 tren 128 nam trong khoang Wilson cua muc nen gop "
      f"-> (i) {'dat' if ok5a else 'truot'}, (ii) {'dat' if ok5b else 'truot'} -> {'dat' if ok5 else 'TRUOT'}")
VERDICT["AM5"] = ("dat" if ok5 else "TRUOT",
                  f"muc nen gop {a_go}/{b_go} = {float(p_go):.4%} [{lo_go:.4%}; {hi_go:.4%}]; "
                  f"(i) {float(boi) if a_go else float('inf'):.2f} lan; (ii) {r17:.4%} "
                  f"{'trong' if ok5b else 'ngoai'} khoang")
print("\ncung bang, theo giao thuc part_ak2 (ky vong so bo gen noi bo trong ho gene neu muc nen ngoai la that):")
for ten, (a, b) in (("nua kieu_hinh", (a_kh, b_kh)), ("nua MIC", (a_mi, b_mi)), ("GOP", (a_go, b_go))):
    if a == 0:
        print(f"  muc nen {ten}: 0, bo qua")
        continue
    ft = stats.fisher_exact([[ai, bi - ai], [a, b - a]], alternative="greater")[1]
    bt = stats.binomtest(ai, bi, a / b, alternative="greater").pvalue
    print(f"  muc nen {ten} {a}/{b} = {a / b:.4f}: noi bo ky vong {bi * a / b:.1f}, quan sat {ai}, thua "
          f"{ai - bi * a / b:.1f}; Fisher mot phia p = {ft:.3g}; nhi thuc mot phia p = {bt:.3g}; "
          f"2015-16 ky vong {b15 * a / b:.1f} (quan sat {a15}); 2017-22 ky vong {b17 * a / b:.1f} "
          f"(quan sat {a17})")
print("muc o (o khang thuoc bo gen trong ho gene tren o khang):")
for k in ("kieu_hinh", "MIC", "gop"):
    print(f"  ngoai {k:9s}: {TT[k]['R_trong']} tren {TT[k]['R']} = {tl(TT[k]['R_trong'], TT[k]['R']):.4f}")
print(f"  noi bo         : {Rti} tren {Ri} = {tl(Rti, Ri):.4f}")

# ====================================================================================================
banner("9. AM6: ti le khang cua serovar quanh o khong gene so voi o co gene")
print("dinh nghia (AM): ti le khang cua serovar cho mot o = ti le khang thuoc ay trong cung serovar, tinh "
      "tren cac o CUNG NUA NGUON, bo chinh bo gen dang xet.")
print("phan loai o khang (theo part_ak.py): khong_gene = bo gen trong ho gene (luat im); co_gene = luat "
      "goi khang; khac = luat im nhung bo gen co mang ho gene nao do.")


def bang_serovar(sub):
    """Moi o khang cua tap `sub`: so o cung thuoc cung serovar cung tap (bo chinh no), ti le khang."""
    g = sub.groupby(["thuoc", "serovar"]).khang.agg(n="size", nR="sum").reset_index()
    r = sub[sub.khang].merge(g, on=["thuoc", "serovar"], how="left", validate="many_to_one")
    r["n_anh"] = r.n - 1
    r["ti_le"] = np.where(r.n_anh > 0, (r.nR - 1) / r.n_anh.replace(0, np.nan), np.nan)
    r["loai"] = np.where(r.trong & ~r.luat, "khong_gene", np.where(r.luat, "co_gene", "khac"))
    return r


def kiem_vong_lap(sub, r):
    """Doi chieu cong thuc dong voi vong lap truc tiep tren mat na (cach cua ban goc)."""
    lech = 0
    for d in SIX:
        s_ = sub[sub.thuoc == d]
        gv = s_.genome.to_numpy()
        sv_ = s_.serovar.to_numpy()
        kv = s_.khang.to_numpy()
        rd = r[r.thuoc == d].set_index("genome")
        for i in np.where(kv)[0]:
            anh = (sv_ == sv_[i]) & (gv != gv[i])
            n = int(anh.sum())
            v = float(kv[anh].mean()) if n else float("nan")
            w = rd.at[gv[i], "ti_le"]
            if n != int(rd.at[gv[i], "n_anh"]) or not (abs(v - w) < 1e-12 or (math.isnan(v) and math.isnan(w))):
                lech += 1
    return lech


def phep_mw(r, toi_thieu):
    q = r[r.n_anh >= toi_thieu]
    kg = q[q.loai == "khong_gene"].ti_le.to_numpy()
    cg = q[q.loai == "co_gene"].ti_le.to_numpy()
    if len(kg) == 0 or len(cg) == 0:
        return dict(n_kg=len(kg), n_cg=len(cg), p=float("nan"), p_tc=float("nan"), p_tay=float("nan"),
                    U=float("nan"), U_tay=float("nan"), med_kg=float("nan"), med_cg=float("nan"), q=q)
    res = stats.mannwhitneyu(kg, cg, alternative="less")                      # mac dinh, nhu part_ak.py
    res_tc = stats.mannwhitneyu(kg, cg, alternative="less", method="asymptotic")
    U, p_tay = mwu_nho_hon(kg, cg)
    return dict(n_kg=len(kg), n_cg=len(cg), p=float(res.pvalue), p_tc=float(res_tc.pvalue), p_tay=p_tay,
                U=float(res.statistic), U_tay=U, med_kg=float(np.median(kg)), med_cg=float(np.median(cg)),
                q=q)


SV = {}
for k in ("kieu_hinh", "MIC", "gop"):
    SV[k] = bang_serovar(NUA[k])
    kiem(f"{k}: cong thuc dong khop vong lap truc tiep tren moi o khang", kiem_vong_lap(NUA[k], SV[k]) == 0,
         f"{len(SV[k])} o khang")
print("\nchu y: voi tap 'gop', 'cung nua nguon' khong con nghia; o day ti le tinh tren moi o co nhan cua "
      "serovar (chi de tham khao, khong phai so chot truoc).")

r = SV["kieu_hinh"]
print(f"\nnua kieu_hinh: {len(r)} o khang; so o cung serovar cung thuoc (bo chinh no): nho nhat "
      f"{int(r.n_anh.min())}, trung vi {int(r.n_anh.median())}; o co duoi 10 o anh em: {int((r.n_anh < 10).sum())}; "
      f"o khong co o anh em nao: {int((r.n_anh == 0).sum())}")
print(r.groupby("loai").ti_le.agg(n="size", trung_vi="median", q25=lambda v: v.quantile(.25),
                                  q75=lambda v: v.quantile(.75)).round(4).to_string())
m_lit = phep_mw(r, 1)        # theo dung loi van AM: khong co nguong toi thieu (chi can ti le xac dinh)
m_ak = phep_mw(r, 10)        # theo part_ak.py: bo o co duoi 10 o anh em
print(f"\n(A) theo loi van ban chot truoc AM (khong nguong so o anh em, chi can it nhat 1): "
      f"n {m_lit['n_kg']} so voi {m_lit['n_cg']}; trung vi {m_lit['med_kg']:.4f} so voi {m_lit['med_cg']:.4f}; "
      f"Mann Whitney mot phia p = {m_lit['p']:.3g} (tu viet: {m_lit['p_tay']:.3g})")
print(f"(B) theo giao thuc part_ak.py (bo o co duoi 10 o anh em): "
      f"n {m_ak['n_kg']} so voi {m_ak['n_cg']}; trung vi {m_ak['med_kg']:.4f} so voi {m_ak['med_cg']:.4f}; "
      f"Mann Whitney mot phia p = {m_ak['p']:.3g} (tu viet: {m_ak['p_tay']:.3g})")
for ten_, m_ in (("A", m_lit), ("B", m_ak)):
    if not math.isnan(m_["p"]):
        kiem(f"({ten_}) U cua scipy khop U dem cap truc tiep; p tiem can cua scipy khop p tu viet",
             abs(m_["U"] - m_["U_tay"]) < 1e-6 and abs(m_["p_tc"] - m_["p_tay"]) <= 1e-12 + 1e-6 * m_["p_tc"],
             f"U {m_['U']:.1f} / {m_['U_tay']:.1f}; p mac dinh {m_['p']:.6g}, tiem can {m_['p_tc']:.6g}, "
             f"tu viet {m_['p_tay']:.6g}")


def cham6(m_):
    if math.isnan(m_["p"]):
        return "khong cham duoc"
    return "dat" if m_["p"] < 0.01 else "TRUOT"


print(f"AM6 du doan: Mann Whitney mot phia p DUOI 0,01 -> (A) p = {m_lit['p']:.3g} -> {cham6(m_lit)} | "
      f"(B) p = {m_ak['p']:.3g} -> {cham6(m_ak)}")
VERDICT["AM6"] = (cham6(m_lit), f"(A, loi van AM) p = {m_lit['p']:.3g}, n {m_lit['n_kg']} so voi {m_lit['n_cg']}; "
                                f"(B, giao thuc AK, tu 10 o anh em) p = {m_ak['p']:.3g}, n {m_ak['n_kg']} so voi "
                                f"{m_ak['n_cg']}")
if cham6(m_lit) != cham6(m_ak):
    print("  CHU Y: hai cach doc cho hai ket qua cham KHAC NHAU. Xem muc mo ho.")
print("\ntheo thuoc, trung vi ti le khang cua serovar (nua kieu_hinh, cach A):")
print(r[r.n_anh >= 1].pivot_table(index="thuoc", columns="loai", values="ti_le", aggfunc="median")
      .round(4).to_string())
print("so o theo thuoc va loai (nua kieu_hinh, cach A):")
print(pd.crosstab(r[r.n_anh >= 1].thuoc, r[r.n_anh >= 1].loai).to_string())

print("\nDOI CHIEU nua MIC voi dot AK (AK4: n 17 so voi 1477, khac 16, p = 0,00027; trung vi 0,0332 / 0,4746):")
rm = SV["MIC"]
mm = phep_mw(rm, 10)
print(f"  nua MIC, giao thuc AK: n {mm['n_kg']} so voi {mm['n_cg']}, khac "
      f"{int(((rm.n_anh >= 10) & (rm.loai == 'khac')).sum())}; trung vi {mm['med_kg']:.4f} so voi "
      f"{mm['med_cg']:.4f}; p = {mm['p']:.3g} (tu viet {mm['p_tay']:.3g})")
kiem("nua MIC lap lai dung AK4", (mm["n_kg"], mm["n_cg"]) == (17, 1477) and f"{mm['p']:.2g}" == "0.00027"
     and round(mm["med_kg"], 4) == 0.0332 and round(mm["med_cg"], 4) == 0.4746)
mm1 = phep_mw(rm, 1)
print(f"  nua MIC, khong nguong: n {mm1['n_kg']} so voi {mm1['n_cg']}; p = {mm1['p']:.3g}")

# ====================================================================================================
banner("10. AM7: nhom agar dilution co phai noi don cac o bo sot khong")
print("  laboratory_typing_method:", raw.laboratory_typing_method.value_counts().to_dict())
kiem("cach viet 'Agar dilution' la duy nhat (khong co bien the hoa thuong, khoang trang)",
     set(v for v in raw.laboratory_typing_method.unique() if "agar" in v.lower()) == {"Agar dilution"})
agar = raw[(raw.laboratory_typing_method == "Agar dilution") & raw.thuoc.notna()]
print(f"  ban ghi Agar dilution cho 10 thuoc cua du an: {len(agar)} ({agar.genome_id.nunique()} bo gen); "
      f"kieu hinh: {agar.resistant_phenotype.value_counts().to_dict()}; evidence: "
      f"{agar.evidence.value_counts().to_dict()}")
print("  theo thuoc:", agar.thuoc.value_counts().reindex(TEN).fillna(0).astype(int).to_dict())
CAP_AGAR = set(zip(agar.genome_id, agar.thuoc))
BG_AGAR = set(agar.genome_id)
kh = NUA["kieu_hinh"].copy()
kh["agar"] = [(g, d) in CAP_AGAR for g, d in zip(kh.genome, kh.thuoc)]
fn = kh[kh.khang & ~kh.luat]
n_fn, n_fn_agar = len(fn), int(fn.agar.sum())
print(f"\nnua kieu_hinh, sau thuoc: {n_fn} o luat bo sot; trong so ay {n_fn_agar} o thuoc bo gen co ban ghi "
      f"Agar dilution cho chinh thuoc ay")
if n_fn:
    f7 = Fraction(n_fn_agar, n_fn)
    ok7 = f7 < Fraction(1, 2)
    print(f"AM7 du doan: DUOI mot nua so o bo sot thuoc bo gen co ban ghi Agar dilution cho thuoc ay -> "
          f"{n_fn_agar} tren {n_fn} = {float(f7):.4f} -> {'dat' if ok7 else 'TRUOT'}")
    VERDICT["AM7"] = ("dat" if ok7 else "TRUOT", f"{n_fn_agar} tren {n_fn} = {float(f7):.4f}")
else:
    print("AM7: khong co o bo sot, khong cham duoc")
    VERDICT["AM7"] = ("khong cham duoc", "FN = 0")
print("  theo thuoc (o bo sot / trong do co Agar dilution):",
      {d: (int((fn.thuoc == d).sum()), int(((fn.thuoc == d) & fn.agar).sum())) for d in SIX})

# ====================================================================================================
banner("11. BANG AL (bo tung serovar) VOI TEN COT DUNG: moi nhan lab / chi o kieu_hinh / chi o suy tu MIC")
print("ca hai nguon deu la phong thi nghiem: `kieu_hinh` = lab ghi san S hay R; `MIC` = lab do nong do, du an "
      "xep lop theo CLSI. Khong nguon nao la du doan cua mo hinh.")
Xb = Xe.to_numpy().astype(bool)
COT = {f: j for j, f in enumerate(FAMS)}
YN = {d: pd.to_numeric(labS.loc[idx, d].replace("", np.nan)).to_numpy(dtype=float) for d in TEN}
NG = {d: srcS.loc[idx, d].to_numpy() for d in TEN}
sv_arr = serovar.to_numpy()
for d in TEN:
    assert int(np.isfinite(YN[d]).sum()) == int((cells.thuoc == d).sum())


def do_danh_muc(giu, danh_muc):
    """Phep do cua dot J, viet lai tu loi van PREREGISTRATION.md.
    Tap don cua (f, d): bo gen co nhan d, mang f, khong mang ho nao KHAC dang duoc liet cho d.
    Nen cua d: bo gen co nhan d, khong mang ho nao duoc liet cho d.
    liet sai: f trong danh muc, tap don tu 10, p_don khong qua 0,25.
    thieu: f ngoai danh muc, tap don tu 10, p_don tu 0,75, p_nen duoi 0,25."""
    liet_sai, thieu = [], []
    for d in TEN:
        co = giu & np.isfinite(YN[d])
        if not co.any():
            continue
        y = YN[d][co] > 0.5
        M = Xb[co]
        cot_liet = [COT[f] for f in danh_muc[d] if f in COT]
        so_liet = M[:, cot_liet].sum(axis=1) if cot_liet else np.zeros(len(y), int)
        nen = so_liet == 0
        n_nen, k_nen = int(nen.sum()), int(y[nen].sum())
        for f in FAMS:
            mang_f = M[:, COT[f]]
            if f in danh_muc[d]:
                don = mang_f & (so_liet == 1)          # f la ho duoc liet duy nhat no mang
                n, k = int(don.sum()), int(y[don].sum())
                if n >= 10 and 4 * k <= n:
                    liet_sai.append((d, f, n, k))
            else:
                don = mang_f & (so_liet == 0)          # mang f va khong mang ho duoc liet nao
                n, k = int(don.sum()), int(y[don].sum())
                if n >= 10 and 4 * k >= 3 * n and n_nen > 0 and 4 * k_nen < n_nen:
                    thieu.append((d, f, n, k))
    return liet_sai, thieu


def sua_danh_muc(danh_muc, liet_sai, thieu):
    moi = {d: list(v) for d, v in danh_muc.items()}
    for d, f, _, _ in liet_sai:
        if f in moi[d]:
            moi[d].remove(f)
    for d, f, _, _ in thieu:
        if f not in moi[d]:
            moi[d].append(f)
    return moi


def khac(a, b):
    out = []
    for d in TEN:
        out += [(d, f, "bo") for f in set(a[d]) - set(b[d])]
        out += [(d, f, "them") for f in set(b[d]) - set(a[d])]
    return sorted(out)


tat = np.ones(len(idx), bool)
ls, th = do_danh_muc(tat, GOC)
print("phep do tu viet tren CA cohort ngoai: liet sai", [(d, f, f"{k}/{n}") for d, f, n, k in ls],
      "| thieu", [(d, f, f"{k}/{n}") for d, f, n, k in th])
SUA_DO = sua_danh_muc(GOC, ls, th)
kiem("danh muc sua GHI CUNG trung danh muc do phep do tu viet suy ra",
     all(set(SUA_DO[d]) == set(SUA[d]) for d in TEN), f"khac goc o {khac(GOC, SUA_DO)}")


def goi(danh_muc, d):
    cot = [COT[f] for f in danh_muc[d] if f in COT]
    return Xb[:, cot].any(axis=1) if cot else np.zeros(len(idx), bool)


def cham(danh_muc, hang, nguon=None):
    fn_ = fp_ = R_ = n_ = 0
    for d in TEN:
        co = hang & np.isfinite(YN[d])
        if nguon is not None:
            co = co & (NG[d] == nguon)
        if not co.any():
            continue
        y = YN[d] > 0.5
        p = goi(danh_muc, d)
        fn_ += int((co & y & ~p).sum())
        fp_ += int((co & ~y & p).sum())
        R_ += int((co & y).sum())
        n_ += int(co.sum())
    return dict(FN=fn_, FP=fp_, sai=fn_ + fp_, R=R_, n=n_)


dong_loso, hang_loso = {}, []
for s_ in sorted(set(sv_arr)):
    te = sv_arr == s_
    tr = ~te
    ls_, th_ = do_danh_muc(tr, GOC)
    cat_lo = sua_danh_muc(GOC, ls_, th_)
    dong_loso[s_] = khac(GOC, cat_lo)
    r_ = dict(serovar=s_, n_bo_gen=int(te.sum()), n_dong=len(dong_loso[s_]))
    for hau, nguon in (("lab", None), ("kh", "kieu_hinh"), ("mic", "MIC")):
        for ten, cat_ in (("goc", GOC), ("boS", cat_lo), ("trong_mau", SUA)):
            v = cham(cat_, te, nguon)
            r_[f"sai_{ten}_{hau}"] = v["sai"]
            r_[f"FN_{ten}_{hau}"] = v["FN"]
            r_[f"FP_{ten}_{hau}"] = v["FP"]
            r_[f"n_o_{hau}"] = v["n"]
            r_[f"R_{hau}"] = v["R"]
    hang_loso.append(r_)
AL = pd.DataFrame(hang_loso)
AL.to_csv(OUT / "recheck_am_loso.csv", index=False)
for hau, ten in (("lab", "MOI NHAN LAB (kieu_hinh + MIC)"), ("kh", "CHI O KIEU_HINH (lab ghi san S hay R)"),
                 ("mic", "CHI O SUY TU MIC (du an xep lop theo CLSI)")):
    print(f"\n--- {ten}, muoi thuoc")
    cot = ["serovar", "n_bo_gen", f"n_o_{hau}", f"R_{hau}", "n_dong", f"sai_goc_{hau}", f"sai_boS_{hau}",
           f"sai_trong_mau_{hau}", f"FN_goc_{hau}", f"FN_boS_{hau}", f"FN_trong_mau_{hau}", f"FP_goc_{hau}",
           f"FP_boS_{hau}", f"FP_trong_mau_{hau}"]
    print(AL[cot].to_string(index=False))
    g = AL[[c for c in cot if c not in ("serovar", "n_dong")]].sum()
    cai_tm = int(g[f"sai_goc_{hau}"] - g[f"sai_trong_mau_{hau}"])
    cai_lo = int(g[f"sai_goc_{hau}"] - g[f"sai_boS_{hau}"])
    print(f"gop tam serovar: goc {int(g[f'sai_goc_{hau}'])} o sai | bo serovar {int(g[f'sai_boS_{hau}'])} | "
          f"trong mau {int(g[f'sai_trong_mau_{hau}'])} (tren {int(g[f'n_o_{hau}'])} o, {int(g[f'R_{hau}'])} o "
          f"khang); bo serovar lay lai {cai_lo} tren {cai_tm} o cai thien"
          + (f" = {cai_lo / cai_tm:.1%}" if cai_tm else ""))
    te_di = AL[AL[f"sai_boS_{hau}"] > AL[f"sai_goc_{hau}"]]
    print(f"serovar bi te di so voi danh muc goc: {list(te_di.serovar) if len(te_di) else 'khong'}")
tong = AL.sum(numeric_only=True)
kiem("bang AL, moi nhan lab: trung dot AL (goc 598 | bo serovar 184 | trong mau 164; 16.660 o, 2.464 o khang)",
     (int(tong.sai_goc_lab), int(tong.sai_boS_lab), int(tong.sai_trong_mau_lab), int(tong.n_o_lab),
      int(tong.R_lab)) == (598, 184, 164, 16660, 2464))
kiem("bang AL, chi o suy tu MIC: trung dot AL (goc 348 | bo serovar 110 | trong mau 90)",
     (int(tong.sai_goc_mic), int(tong.sai_boS_mic), int(tong.sai_trong_mau_mic)) == (348, 110, 90))
kiem("bang AL: kieu_hinh + MIC = moi nhan lab o ca ba danh muc",
     all(int(tong[f"sai_{t_}_kh"] + tong[f"sai_{t_}_mic"]) == int(tong[f"sai_{t_}_lab"])
         for t_ in ("goc", "boS", "trong_mau")))
bon = khac(GOC, SUA)
print("\nbon dong cua danh muc sua, so lan duoc de nghi khi bo tung serovar:")
for t_ in bon:
    co = [s_ for s_ in dong_loso if t_ in dong_loso[s_]]
    print(f"  {t_[2]} {t_[1]} {t_[0]}: {len(co)} tren {len(dong_loso)} lan"
          + ("" if len(co) == len(dong_loso) else f" (thieu khi bo {sorted(set(dong_loso) - set(co))})"))
la = {t_ for s_ in dong_loso for t_ in dong_loso[s_]} - set(bon)
print(f"dong la (khong co trong danh muc sua trong mau): {sorted(la) if la else 'khong'}")

# ====================================================================================================
banner("12. KIEM CHEO BANG PYTHON THUAN (module csv, khong pandas, khong numpy) CHO CAC SO CHINH")
import csv  # noqa: E402


def doc_csv(path, delim=","):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rd = csv.reader(fh, delimiter=delim)
        dau = next(rd)
        return dau, [row for row in rd]


dau, rows = doc_csv(P_UNI)
jc, jk = dau.index("cohort"), dau.index("key")
jf = [j for j, c in enumerate(dau) if c not in ("cohort", "key")]
ho_p = {"external": {}, "internal": {}}
for row in rows:
    ho_p[row[jc]][row[jk]] = {dau[j] for j in jf if row[j] == "1"}       # tap ho ma bo gen mang
dau, rows = doc_csv(P_LAB)
nhan_p = {row[0]: dict(zip(dau[1:], row[1:])) for row in rows}
dau, rows = doc_csv(P_SRC)
nguon_p = {row[0]: dict(zip(dau[1:], row[1:])) for row in rows}
dau, rows = doc_csv(P_META)
sero_p = {row[0]: row[dau.index("serovar")] for row in rows}
gen_p = [g for g in ho_p["external"] if g in nhan_p and g in sero_p]
kiem("python thuan: 2.518 bo gen ngoai", len(gen_p) == 2518 and len(set(gen_p)) == 2518, f"{len(gen_p)}")


def dem_py(nua):
    R = FN = FNt = 0
    gk = set()
    for g in gen_p:
        ho = ho_p["external"][g]
        for d in SIX:
            if nhan_p[g][d] == "" or (nua is not None and nguon_p[g][d] != nua):
                continue
            if nhan_p[g][d] == "1.0":
                R += 1
                gk.add(g)
                if not (ho & set(SUA[d])):
                    FN += 1
                    FNt += int(len(ho) == 0)
    return (R, FN, FNt, len(gk), sum(1 for g in gk if len(ho_p["external"][g]) == 0))


for k, nua_ in (("kieu_hinh", "kieu_hinh"), ("MIC", "MIC"), ("gop", None)):
    v = dem_py(nua_)
    w = (TT[k]["R"], TT[k]["FN"], TT[k]["FN_trong"], TT[k]["bg_khang"], TT[k]["bg_khang_trong"])
    kiem(f"python thuan, {k}: (o khang, o bo sot, o bo sot bg trong, bg co khang, bg khang trong) trung duong pandas",
         v == w, f"{v}")
dau, rows = doc_csv(P_INT)
with open(P_MAP, encoding="utf-8-sig") as fh:
    dong = [ln.rstrip("\r\n").split("\t") for ln in fh if ln.strip()]
anh_xa = {a: b for a, b in dong[1:]}
jacc, jnam = dau.index("NCBI Accession Number"), dau.index("Data Year")
jcon = [dau.index(f"{d} Concl") for d in SIX]
dem_i = {"cu": [0, 0], "moi": [0, 0]}
for row in rows:
    g = anh_xa[row[jacc]]
    if any(row[j] == "R" for j in jcon):
        ky = "cu" if int(row[jnam].rstrip("*")) <= 2016 else "moi"
        dem_i[ky][1] += 1
        dem_i[ky][0] += int(len(ho_p["internal"][g]) == 0)
kiem("python thuan, noi bo: 2015-2016 va 2017-2022 trung duong pandas",
     tuple(dem_i["cu"]) == (a15, b15) and tuple(dem_i["moi"]) == (a17, b17),
     f"{dem_i['cu'][0]} tren {dem_i['cu'][1]}; {dem_i['moi'][0]} tren {dem_i['moi'][1]}")

# ====================================================================================================
banner("13. BANG CHAM (cham theo dung loi van)")
for k in ("AM1", "AM2", "AM3", "AM4", "AM5", "AM6", "AM7"):
    print(f"  {k}: {VERDICT[k][0]:16s} | {VERDICT[k][1]}")
khac_ro = VERDICT["AM1"][0] != "dat" or VERDICT["AM3"][0] != "dat"
print("\ncau phai noi theo ban chot truoc: " + (
    "AM1 hoac AM3 TRUOT -> hai nua khac nhau ro; phep lap cua dot AK chi dung cho nua nhan thuan hon (MIC), "
    "khong duoc chon nua nao dep hon." if khac_ro else
    "AM1 va AM3 deu dat -> hai nua khong khac nhau ro theo tieu chi da chot."))
print(f"so phep kiem that bai: {len(LOI)}" + (f" -> {LOI}" if LOI else ""))

# ====================================================================================================
banner("14. HAU NGHIEM (post hoc): cac cach doc khac va phan mo ta. KHONG phai so chot truoc.")

print("H0. cau chuyen 75,9 phan tram: ti le o cua BANG NHAN CU (seqgraph_data/external_labels.csv) khong co "
      "kieu hinh lab")
cu = pd.read_csv(ROOT / "results/seqgraph_data/external_labels.csv", dtype=str, keep_default_na=False)
cu = cu.set_index(cu.columns[0])
tong_cu = co_lab_cu = 0
for d in [c for c in cu.columns if c in TEN]:
    for g, v in zip(cu.index, cu[d]):
        if v != "":
            tong_cu += 1
            w = phieu.get((g, d))
            co_lab_cu += int(w is not None and w != 0.5)
print(f"    bang nhan cu: {tong_cu} o co nhan (2.675 bo gen, 10 thuoc); co kieu hinh lab {co_lab_cu}; chi co nhan "
      f"may {tong_cu - co_lab_cu} = {(tong_cu - co_lab_cu) / tong_cu:.4f}")
print(f"    so o `kieu_hinh` cua bang nhan moi (toan bang): {int((srcS[TEN] == 'kieu_hinh').to_numpy().sum())}; "
      "bang moi khong chua o nao chi co nhan may (xem phep kiem nguon goc o muc 3)")

print("\nH0b. hai nua co khac nhau ve muc nen khong (Fisher hai phia, bo gen co khang mang 0 ho)")
ft2 = stats.fisher_exact([[a_kh, b_kh - a_kh], [a_mi, b_mi - a_mi]], alternative="two-sided")[1]
print(f"    {a_kh}/{b_kh} so voi {a_mi}/{b_mi}: p = {ft2:.3g}")
f1h = stats.fisher_exact([[TT['kieu_hinh']['FN_trong'], TT['kieu_hinh']['FN'] - TT['kieu_hinh']['FN_trong']],
                          [TT['MIC']['FN_trong'], TT['MIC']['FN'] - TT['MIC']['FN_trong']]])[1]
print(f"    phan o bo sot thuoc bo gen trong: {TT['kieu_hinh']['FN_trong']}/{TT['kieu_hinh']['FN']} so voi "
      f"{TT['MIC']['FN_trong']}/{TT['MIC']['FN']}: Fisher hai phia p = {f1h:.3g}")
lo1, hi1 = wilson(TT['kieu_hinh']['FN_trong'], TT['kieu_hinh']['FN'])
print(f"    khoang Wilson cua 8 tren 20 (AM1): [{lo1:.4f}; {hi1:.4f}]")
print()

print("H1. AM2, cach doc khac cua 'dat sang mot ben': chi bo o ay khoi TU so, giu nguyen mau so")
t = TT["kieu_hinh"]
if t["FN"]:
    alt = Fraction(t["FN"] - t["FN_trong"], t["R"])
    g_alt = 1 - alt / Fraction(t["FN"], t["R"])
    print(f"    {t['FN'] - t['FN_trong']} tren {t['R']} = {float(alt):.4f}; giam {float(g_alt):.4f} -> "
          f"{'dat' if g_alt >= Fraction(1, 3) else 'TRUOT'}")

print("\nH2. AM5, do nhay voi cach lay khoang va voi z")
for ten, zz in (("z = 1,96 (quy uoc du an)", 1.96), ("z = 1,959964 (chinh xac)", 1.959963984540054)):
    lo_, hi_ = wilson(a_go, b_go, zz)
    print(f"    Wilson {ten}: [{lo_:.6f}; {hi_:.6f}] -> 1/128 = {a17 / b17:.6f} "
          f"{'nam trong' if lo_ <= a17 / b17 <= hi_ else 'NAM NGOAI'}")
cp = stats.binomtest(a_go, b_go).proportion_ci(confidence_level=0.95, method="exact")
print(f"    Clopper Pearson: [{cp.low:.6f}; {cp.high:.6f}] -> "
      f"{'nam trong' if cp.low <= a17 / b17 <= cp.high else 'NAM NGOAI'}")
print("    neu 'gop' doc la tung nua rieng:")
for ten, (a, b) in (("nua kieu_hinh", (a_kh, b_kh)), ("nua MIC", (a_mi, b_mi))):
    lo_, hi_ = wilson(a, b)
    boi_ = (a15 / b15) / (a / b) if a else float("inf")
    print(f"      {ten}: {a15}/{b15} gap {boi_:.2f} lan; 1/128 "
          f"{'nam trong' if lo_ <= a17 / b17 <= hi_ else 'NAM NGOAI'} [{lo_:.6f}; {hi_:.6f}]")

print("\nH3. AM6, cac cach doc khac (nua kieu_hinh)")
r = SV["kieu_hinh"]
for toi_thieu in (1, 10):
    q = r[r.n_anh >= toi_thieu]
    x = q[~q.luat].ti_le.to_numpy()
    y = q[q.luat].ti_le.to_numpy()
    if len(x) and len(y):
        p_ = float(stats.mannwhitneyu(x, y, alternative="less").pvalue)
        print(f"    'o khong gene' = MOI o luat bo sot (ca o 'khac'), tu {toi_thieu} o anh em: n {len(x)} so voi "
              f"{len(y)}; trung vi {np.median(x):.4f} so voi {np.median(y):.4f}; p = {p_:.3g}")
    x2 = q[q.trong].ti_le.to_numpy()
    y2 = q[~q.trong].ti_le.to_numpy()
    if len(x2) and len(y2):
        p_ = float(stats.mannwhitneyu(x2, y2, alternative="less").pvalue)
        print(f"    'o khong gene' = bo gen trong ho gene, 'o co gene' = MOI o khang con lai, tu {toi_thieu} o anh "
              f"em: n {len(x2)} so voi {len(y2)}; p = {p_:.3g}")
# ti le tinh tren MOI nhan lab cua serovar (khong tach nua)
rg = SV["gop"]
rg_kh = rg[rg.nguon == "kieu_hinh"]
for toi_thieu in (1, 10):
    q = rg_kh[rg_kh.n_anh >= toi_thieu]
    x = q[q.loai == "khong_gene"].ti_le.to_numpy()
    y = q[q.loai == "co_gene"].ti_le.to_numpy()
    if len(x) and len(y):
        p_ = float(stats.mannwhitneyu(x, y, alternative="less").pvalue)
        print(f"    o cua nua kieu_hinh, nhung ti le serovar tinh tren MOI nhan lab (ca hai nua), tu {toi_thieu} o "
              f"anh em: n {len(x)} so voi {len(y)}; trung vi {np.median(x):.4f} so voi {np.median(y):.4f}; "
              f"p = {p_:.3g}")
# hoan vi: so sanh trung binh hang voi 20000 lan xao tron nhan loai (hat co dinh)
q = r[(r.n_anh >= 1) & r.loai.isin(["khong_gene", "co_gene"])]
if (q.loai == "khong_gene").any() and (q.loai == "co_gene").any():
    hang_ = stats.rankdata(q.ti_le.to_numpy())
    la_kg = (q.loai == "khong_gene").to_numpy()
    obs = hang_[la_kg].sum()
    rng = np.random.default_rng(20261208)
    dem = sum(hang_[rng.permutation(len(hang_))[:int(la_kg.sum())]].sum() <= obs for _ in range(20000))
    print(f"    hoan vi 20.000 lan (tong hang cua nhom khong_gene, cach A): p = {(dem + 1) / 20001:.4g}")
    # phan phoi hoan vi CHINH XAC cua tong hang (co hoa), bang quy hoach dong tren 2 x hang giua
    v2 = np.rint(2 * hang_).astype(int)
    k_ = int(la_kg.sum())
    obs2 = int(v2[la_kg].sum())
    S_ = int(np.sort(v2)[-k_:].sum())
    dp = np.zeros((k_ + 1, S_ + 1))
    dp[0, 0] = 1.0
    for v_ in v2:
        for c_i in range(k_, 0, -1):
            dp[c_i, v_:] += dp[c_i - 1, :S_ + 1 - v_]
    tong_dp = dp[k_].sum()
    p_cx = dp[k_, :obs2 + 1].sum() / tong_dp
    print(f"    hoan vi CHINH XAC (quy hoach dong, {len(v2)} o chon {k_}): p = {p_cx:.5f} "
          f"(kiem: tong so cach {tong_dp:.6e} so voi C(n,k) = {math.comb(len(v2), k_):.6e}) -> "
          f"{'duoi' if p_cx < 0.01 else 'KHONG duoi'} 0,01")
rr = pd.concat([SV["kieu_hinh"], SV["MIC"]], ignore_index=True)
x = rr[rr.loai == "khong_gene"].ti_le.to_numpy()
y = rr[rr.loai == "co_gene"].ti_le.to_numpy()
print(f"    GOP hai nua (moi o dung ti le serovar cua chinh nua no): n {len(x)} so voi {len(y)}; trung vi "
      f"{np.median(x):.4f} so voi {np.median(y):.4f}; p = "
      f"{float(stats.mannwhitneyu(x, y, alternative='less').pvalue):.3g}")
print("    cac bo gen dung sau cac o khong_gene (nua kieu_hinh): "
      f"{r[r.loai == 'khong_gene'].genome.nunique()} bo gen cho {int((r.loai == 'khong_gene').sum())} o "
      "(cac o cung bo gen khong doc lap, phep Mann Whitney coi chung la doc lap)")

print("\nH4. AM7, cac cach doc khac va muc so sanh")
kh7 = cells[(cells.thuoc.isin(SEVEN)) & (cells.nguon == "kieu_hinh")].copy()
kh7["agar"] = [(g, d) in CAP_AGAR for g, d in zip(kh7.genome, kh7.thuoc)]
fn7 = kh7[kh7.khang & ~kh7.luat]
print(f"    tinh ca AUG (bay thuoc): {int(fn7.agar.sum())} tren {len(fn7)} o bo sot co ban ghi Agar dilution")
fn_bg = fn.genome.isin(BG_AGAR)
print(f"    'bo gen co ban ghi Agar dilution cho BAT KY thuoc nao' (sau thuoc): {int(fn_bg.sum())} tren {len(fn)}")
print(f"    muc so sanh, nua kieu_hinh sau thuoc: o co ban ghi Agar dilution cho thuoc ay = "
      f"{int(kh.agar.sum())} tren {len(kh)} o ({kh.agar.mean():.4f}); trong o khang: "
      f"{int((kh.agar & kh.khang).sum())} tren {int(kh.khang.sum())} ({(kh.agar & kh.khang).sum() / max(int(kh.khang.sum()), 1):.4f})")
g_agar = sorted(set(kh.genome[kh.agar]))
print(f"    nhom agar dilution trong nua kieu_hinh: {len(g_agar)} bo gen; serovar "
      f"{serovar.reindex(g_agar).value_counts().to_dict()}; nam tu "
      f"{int(nam.reindex(g_agar).min())} toi {int(nam.reindex(g_agar).max())}")
tb = kh[kh.khang].groupby("agar").apply(lambda v: pd.Series(dict(
    o_khang=len(v), bo_sot=int((~v.luat).sum()), bo_sot_bg_trong=int((~v.luat & v.trong).sum()))))
tb["ti_le_bo_sot"] = (tb.bo_sot / tb.o_khang).round(4)
print("    ti le bo sot theo nhom (agar = o co ban ghi Agar dilution cho thuoc ay):")
print("    " + tb.to_string().replace("\n", "\n    "))
if len(tb) == 2:
    f_ = stats.fisher_exact([[int(tb.loc[True, "bo_sot"]), int(tb.loc[True, "o_khang"] - tb.loc[True, "bo_sot"])],
                             [int(tb.loc[False, "bo_sot"]), int(tb.loc[False, "o_khang"] - tb.loc[False, "bo_sot"])]])
    print(f"    Fisher hai phia (ti le bo sot agar so voi khong agar): OR = {f_[0]:.3g}, p = {f_[1]:.3g}")

print("\nH5. phuong phap do dung sau cac o cua nua kieu_hinh (ban ghi lab co chu Resistant hoac Susceptible)")
labrec = raw[(raw.evidence != "Computational Method") & raw.thuoc.isin(SIX)
             & raw.resistant_phenotype.isin(["Resistant", "Susceptible"])]
pp = labrec.groupby(["genome_id", "thuoc"]).laboratory_typing_method.agg(
    lambda v: "+".join(sorted(set(x if x else "(khong ghi)" for x in v))))
pp_d = pp.to_dict()
kh["phuong_phap"] = [pp_d.get((g, d), "(khong co ban ghi)") for g, d in zip(kh.genome, kh.thuoc)]
tb = kh.groupby("phuong_phap").apply(lambda v: pd.Series(dict(
    o=len(v), o_khang=int(v.khang.sum()), bo_sot=int((v.khang & ~v.luat).sum()),
    bo_sot_bg_trong=int((v.khang & ~v.luat & v.trong).sum()), bao_nham=int((~v.khang & v.luat).sum()),
    bo_gen=v.genome.nunique())))
tb["ti_le_bo_sot"] = (tb.bo_sot / tb.o_khang.clip(lower=1)).round(4)
print(tb.to_string())

print("\nH6. cac o luat bo sot o nua kieu_hinh (sau thuoc): bo gen nao, serovar nao, nam nao")
fn = kh[kh.khang & ~kh.luat].copy()
fn["ho_mang"] = [" ".join(f for f in FAMS if Xe.at[g, f] > 0) or "(trong)" for g in fn.genome]
fn_out = fn[["thuoc", "genome", "serovar", "nam", "n_ho", "trong", "agar", "phuong_phap", "ho_mang"]] \
    .sort_values(["trong", "serovar", "genome", "thuoc"], ascending=[False, True, True, True])
print(fn_out.to_string(index=False))
fn_out.to_csv(OUT / "recheck_am_fn_kieu_hinh.csv", index=False)
print("\n    o bo sot theo serovar x (bo gen trong ho gene hay khong):")
print("    " + pd.crosstab(fn.serovar, fn.trong).to_string().replace("\n", "\n    "))
print("    o bo sot theo nam:", fn.nam.value_counts(dropna=False).sort_index().to_dict())
print(f"    so bo gen dung sau {len(fn)} o bo sot: {fn.genome.nunique()}; trong do bo gen trong ho gene: "
      f"{fn[fn.trong].genome.nunique()}")

print("\nH7. bo gen co khang ma mang 0 ho gene, theo serovar va nam, hai nua")
for k in ("kieu_hinh", "MIC"):
    gs = sorted(TT[k]["tap_khang_trong"])
    print(f"    nua {k}: {len(gs)} bo gen; serovar {serovar.reindex(gs).value_counts().to_dict()}; nam "
          f"{ {('khong ro' if pd.isna(y_) else int(y_)): int(n_) for y_, n_ in nam.reindex(gs).value_counts(dropna=False).sort_index().items()} }")
    if gs:
        vc = nam.reindex(gs).dropna().value_counts()
        if len(vc):
            print(f"      nam dong nhat chiem {vc.max() / vc.sum():.1%} so bo gen co nam (AK5 cua dot AK: khong qua mot nua)")

print("\nH8. muc nen theo serovar (bo gen co khang mang 0 ho / bo gen co khang), hai nua")
hang = []
for k in ("kieu_hinh", "MIC"):
    gk = pd.Series(sorted(TT[k]["tap_khang"]))
    sv_k = gk.map(serovar)
    tr_k = gk.isin(trong_set)
    for s_ in sorted(set(sv_arr)):
        m_ = (sv_k == s_)
        n_nhan = int((pd.Series(sorted(set(NUA[k].genome))).map(serovar) == s_).sum())
        hang.append(dict(nua=k, serovar=s_, bg_co_nhan=n_nhan, bg_khang=int(m_.sum()),
                         bg_khang_trong=int((m_ & tr_k).sum())))
H8 = pd.DataFrame(hang)
print(H8.pivot(index="serovar", columns="nua", values=["bg_co_nhan", "bg_khang", "bg_khang_trong"]).to_string())

print("\nH9. nua kieu_hinh tinh ca AUG (bay thuoc), de biet AUG doi gi")
s7 = cells[(cells.thuoc.isin(SEVEN)) & (cells.nguon == "kieu_hinh")]
t7 = tom_tat(s7)
print(f"    o khang {t7['R']}, bo sot {t7['FN']}, bo sot thuoc bo gen trong {t7['FN_trong']} "
      f"({tl(t7['FN_trong'], t7['FN']):.4f}); bo gen co khang {t7['bg_khang']}, mang 0 ho {t7['bg_khang_trong']} "
      f"({tl(t7['bg_khang_trong'], t7['bg_khang']):.4%})")

print("\nH10. bang theo thuoc, ghi ra tep")
BD = pd.concat([BT[k].assign(tap=k) for k in ("kieu_hinh", "MIC", "gop")]
               + [theo_thuoc(aug[aug.nguon == "kieu_hinh"], ["AUG"]).assign(tap="kieu_hinh_AUG_rieng")],
               ignore_index=True)
BD.to_csv(OUT / "recheck_am_by_drug.csv", index=False)
print("    da ghi recheck_am_by_drug.csv, recheck_am_loso.csv, recheck_am_fn_kieu_hinh.csv")
print("\nXONG.")
