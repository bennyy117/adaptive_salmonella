# -*- coding: utf-8 -*-
"""Kiem tra doc lap dot AN: nalidixic acid (NAL), thuoc ma tinh khang khong mat theo plasmid.

  /c/Python313/python.exe code/gr1_audit/recheck_an.py > results/gr1_audit_20261208/recheck_an_console.txt

Dac ta duy nhat: results/gr1_catalog_20261208/PREREGISTRATION_AN.md.

Duong di doc lap:
  - KHONG import cat.py hay common.py. Tu nap cac file goc, tu viet lai tung dinh nghia theo loi
    van cua ban chot truoc. Co doc ma nguon common.py de hieu S20 va part_a_posthoc.py de hieu
    "lien so mau", nhung khong goi ham nao cua chung.
  - Chi import canon.py de doc FAM_DRUG (danh muc goc). Danh muc sua 08/12 duoc viet cung tu do:
    bo blaHERA khoi AXO, bo gyrA khoi CIP, bo aph khoi GEN, them ant vao GEN.
  - Khong mo part_an.py, part_an_console.txt hay bat ky an_*.csv nao.
  - Muc 8b tinh lai moi con so chot truoc bang mot duong thu hai ngay trong file nay (module csv,
    vong lap thuan, S20 bang regex thay vi so tien to) va so voi duong pandas.
Khong sua file nao co san. Chi tao recheck_an_* trong results/gr1_audit_20261208/:
  recheck_an_console.txt (stdout), recheck_an_trong_gene.csv, recheck_an_ngoai_bo_sot.csv,
  recheck_an_ba_luat.csv, recheck_an_predictions.csv.
Moi thu khong chot truoc nam SAU dong banner co chu HAU NGHIEM.
"""
import csv
import math
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact

sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 280)
pd.set_option("display.max_columns", 120)
pd.set_option("display.max_rows", 600)
pd.set_option("display.max_colwidth", 140)

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/gr1_gcn"
OUT = ROOT / "results/gr1_audit_20261208"
OUT.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "code/seqgraph_pipeline"))
import canon  # noqa: E402  (chi de doc FAM_DRUG)

PRIMARY = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
SAI = []          # cac phep kiem that bai (neu co)


def banner(t):
    print("\n" + "=" * 30, t)


def kiem(ten, dieu_kien, chi_tiet="", bat_buoc=True):
    """In mot phep kiem. Phep kiem bat buoc ma sai thi dung han."""
    ok = bool(dieu_kien)
    print(f"  [kiem] {ten}: {'OK' if ok else 'SAI'}{(' | ' + str(chi_tiet)) if chi_tiet != '' else ''}")
    if not ok:
        SAI.append(ten)
        if bat_buoc:
            raise SystemExit(f"DUNG: phep kiem bat buoc that bai: {ten}")
    return ok


def tach_token(x):
    """Tach kieu hinh kieu 'ACSSuTNal' thanh token. Moi token bat dau bang mot chu hoa va keo dai
    qua cac chu thuong lien sau. 'No resistance detected' -> []."""
    if x.startswith("No "):
        return []
    out, cur = [], ""
    for ch in x:
        if ch.isupper():
            if cur:
                out.append(cur)
            cur = ch
        elif ch.islower():
            if not cur:
                raise ValueError(f"kieu hinh bat dau bang chu thuong: {x!r}")
            cur += ch
        else:
            raise ValueError(f"ky tu la trong kieu hinh: {x!r}")
    if cur:
        out.append(cur)
    return out


def tach_det(x):
    """Cot Resistance Determinants: cac allele cach nhau bang khoang trang."""
    return [] if x.startswith("No ") else x.split()


def co_tien_to(tokens, tien_to):
    return any(t.startswith(p) for t in tokens for p in tien_to)


def cot_bool(cot, ham):
    """Ap ham len tung phan tu cua mot cot, tra mang numpy bool (tranh dtype object)."""
    return np.array([bool(ham(v)) for v in cot], dtype=bool)


def wilson(k, n, z=1.96):
    """Khoang Wilson, viet lai tu cong thuc (z = 1,96 nhu quy uoc cua du an)."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    mau = 1 + z * z / n
    tam = p + z * z / (2 * n)
    nua = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (tam - nua) / mau), min(1.0, (tam + nua) / mau))


def pmf(k, n, p):
    """Ham khoi xac suat nhi thuc, viet tay."""
    return math.comb(n, k) * (p ** k) * ((1 - p) ** (n - k))


def doc_khoa(path):
    """Doc bang co cot dau la genome id, GIU khoa la chuoi (bay 590.1223 / 590.12230)."""
    t = pd.read_csv(path, dtype=str, keep_default_na=False)
    t = t.set_index(t.columns[0])
    t.index.name = "genome_id"
    return t


def cham(y, p):
    """y, p: mang bool cung do dai. Tra dict dem o."""
    y = np.asarray(y, bool)
    p = np.asarray(p, bool)
    tp = int((y & p).sum()); fn = int((y & ~p).sum())
    fp = int((~y & p).sum()); tn = int((~y & ~p).sum())
    return dict(n=len(y), R=int(y.sum()), TP=tp, FN=fn, FP=fp, TN=tn,
                bo_sot=round(fn / max(tp + fn, 1), 4), bao_nham=round(fp / max(fp + tn, 1), 4),
                f1=round(2 * tp / max(2 * tp + fn + fp, 1), 4))


# ======================================================================================
banner("0. NAP DU LIEU GOC VA KIEM TRA")
# ---- danh muc
GOC = {d: list(v) for d, v in canon.FAM_DRUG.items()}
SUA = {d: list(v) for d, v in GOC.items()}
SUA["AXO"].remove("blaHERA")
SUA["CIP"].remove("gyrA")
SUA["GEN"].remove("aph")
SUA["GEN"].append("ant")
print("danh muc goc  NAL:", GOC["NAL"], "| CIP:", GOC["CIP"])
print("danh muc sua  NAL:", SUA["NAL"], "| CIP:", SUA["CIP"], "| GEN:", SUA["GEN"], "| AXO:", SUA["AXO"])
kiem("danh muc sua khong doi gi o NAL, va NAL = {qnr, gyrA, parC, oqx}",
     GOC["NAL"] == SUA["NAL"] and set(SUA["NAL"]) == {"qnr", "gyrA", "parC", "oqx"})
NAL_LUAT = list(SUA["NAL"])
BA_LUAT = [("nhu danh muc (qnr gyrA parC oqx)", ["qnr", "gyrA", "parC", "oqx"]),
           ("chi dot bien diem (gyrA parC)", ["gyrA", "parC"]),
           ("dot bien diem + gyrB (gyrA parC gyrB)", ["gyrA", "parC", "gyrB"])]

# ---- bang mau noi bo
src = pd.read_csv(DATA / "source_samples.csv", dtype=str, keep_default_na=False)
kiem("source_samples.csv: 1167 dong", len(src) == 1167, f"{src.shape}")
can = ["Specimen ID", "NCBI Accession Number", "Data Year", "Region Name", "Resistance Pattern",
       "Resistance Determinants", "Predictive Resistance Pattern"] + [f"{d} Concl" for d in PRIMARY]
kiem("du cac cot can dung", all(c in src.columns for c in can))
kiem("khong o rong trong cac cot can dung", int((src[can] == "").to_numpy().sum()) == 0,
     f"so o rong {int((src[can] == '').to_numpy().sum())}")
kiem("Specimen ID khong trung", src["Specimen ID"].is_unique)

mp = pd.read_csv(DATA / "SAMN2GCA.txt", sep="\t", dtype=str, keep_default_na=False)
kiem("SAMN2GCA: cot BioSample, GenBank; khong khoa trung o ca hai phia",
     list(mp.columns) == ["BioSample", "GenBank"] and mp.BioSample.is_unique and mp.GenBank.is_unique,
     f"{mp.shape}")
samn2gca = dict(zip(mp.BioSample, mp.GenBank))
src["genome"] = [samn2gca.get(a) for a in src["NCBI Accession Number"]]
kiem("moi dong noi bo co genome id (GCA...), khong trung",
     src.genome.notna().all() and src.genome.is_unique and src.genome.str.startswith("GCA_").all())

z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
acc_genomes = [str(g) for g in z["genomes"]]
kiem("accessory_original.npz: X la 1167 x so gene, cung tap bo gen voi bang mau",
     z["X"].shape == (1167, len(z["genes"])) and set(acc_genomes) == set(src.genome)
     and len(set(acc_genomes)) == 1167, f"X {z['X'].shape}, genes {len(z['genes'])}")
s = src.set_index("genome").loc[acc_genomes].copy()      # thu tu ma tran accessory, nhu C.load()

fo = pd.read_csv(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", dtype=str, keep_default_na=False)
kiem("folds.csv: 1167 dong, genome_id khong trung, cung tap bo gen",
     len(fo) == 1167 and fo.genome_id.is_unique and set(fo.genome_id) == set(s.index))
fo = fo.set_index("genome_id")
s["k300"] = fo.cluster_L300.astype(int).reindex(s.index).to_numpy()
s["k150"] = fo.cluster_L150.astype(int).reindex(s.index).to_numpy()
kiem("cum k300, k150 khong thieu", s.k300.notna().all() and s.k150.notna().all(),
     f"{s.k300.nunique()} cum k300, {s.k150.nunique()} cum k150")

# ---- ma tran ho
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str,
                  keep_default_na=False)
HO = [c for c in uni.columns if c not in ("cohort", "key")]
kiem("unified_family_amr.csv: 30 cot ho", len(HO) == 30, " ".join(HO))
kiem("gia tri ho chi la '0' hoac '1'", set(np.unique(uni[HO].to_numpy())) <= {"0", "1"})
kiem("cohort chi co internal va external", set(uni.cohort) == {"internal", "external"},
     uni.cohort.value_counts().to_dict())
kiem("du bon ho cua luat NAL va gyrB trong ma tran", all(f in HO for f in NAL_LUAT + ["gyrB"]))
ui = uni[uni.cohort == "internal"]
kiem("ma tran ho noi bo: 1167 dong, khoa khong trung, cung tap bo gen",
     len(ui) == 1167 and ui.key.is_unique and set(ui.key) == set(s.index))
F = ui.set_index("key")[HO].astype(int).loc[s.index]
kiem("ma tran ho noi bo thang hang voi bang mau, khong NaN",
     list(F.index) == list(s.index) and not F.isna().to_numpy().any(), f"{F.shape}")

# ---- cac cot dan xuat
s["year"] = s["Data Year"].str.rstrip("*").astype(int)
kiem("nam nam trong 2015..2022", set(s.year) == set(range(2015, 2023)),
     s.year.value_counts().sort_index().to_dict())
s["tok"] = s["Resistance Pattern"].map(tach_token)
regex_tok = s["Resistance Pattern"].map(
    lambda x: [] if x.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x))
kiem("token tu viet trung voi regex cua ban chot truoc (common.pattern_tokens) tren ca 1167 dong",
     all(a == b for a, b in zip(s.tok, regex_tok)))
s["nal"] = cot_bool(s.tok, lambda t: "Nal" in t)
s["chi_nal"] = cot_bool(s.tok, lambda t: t == ["Nal"])
kiem("token Nal <=> chuoi con 'Nal' trong kieu hinh",
     (s.nal == s["Resistance Pattern"].str.contains("Nal")).all())
dem_tok = pd.Series([t for ts in s.tok for t in ts]).value_counts()
print("  dem token kieu hinh:", dem_tok.to_dict())
kiem("28 bo gen khang NAL (con so ban chot truoc da biet)", int(s.nal.sum()) == 28,
     int(s.nal.sum()), bat_buoc=False)
kiem("cot du doan cua NARMS: 'Nal' 8 va 'Cip(I/R)' 40 (con so ban chot truoc da biet)",
     int(s["Predictive Resistance Pattern"].str.contains("Nal").sum()) == 8
     and int(s["Predictive Resistance Pattern"].str.contains(r"Cip\(I/R\)").sum()) == 40,
     f"Nal {int(s['Predictive Resistance Pattern'].str.contains('Nal').sum())}, "
     f"Cip(I/R) {int(s['Predictive Resistance Pattern'].str.contains(r'Cip\(I/R\)').sum())}",
     bat_buoc=False)
for d in PRIMARY:
    if not set(s[f"{d} Concl"]) <= {"S", "I", "R"}:
        kiem(f"{d} Concl chi co S/I/R", False, set(s[f"{d} Concl"]))
kiem("bay cot Concl chi co S/I/R", True,
     {d: s[f"{d} Concl"].value_counts().to_dict() for d in PRIMARY})
Rm = pd.DataFrame({d: (s[f"{d} Concl"] == "R").to_numpy() for d in PRIMARY}, index=s.index)
s["nR7"] = Rm.sum(axis=1).to_numpy()
s["khang7"] = s.nR7 > 0
s["n_ho"] = F.sum(axis=1).to_numpy()
s["det"] = s["Resistance Determinants"].map(tach_det)
mm = s["Specimen ID"].str.extract(r"^(\d{4}[A-Z]+)-(\d+)")
kiem("moi Specimen ID khop regex ^(\\d{4}[A-Z]+)-(\\d+) cua part_a_posthoc", mm.notna().all().all())
s["pre"] = mm[0].to_numpy()
s["num"] = mm[1].astype(int).to_numpy()
lech = s[s.pre.str[:4].astype(int) != s.year]
print(f"  ghi chu: {len(lech)} bo gen co nam trong tien to so mau khac Data Year:",
      [(r_["Specimen ID"], int(r_.year)) for _, r_ in lech.iterrows()])
print("  tien to so mau:", s.pre.value_counts().sort_index().to_dict())

# ======================================================================================
banner("1. CONG KIEM G0: NAL co duoc do moi nam khong")
s["gyrA_parC"] = (F[["gyrA", "parC"]].sum(axis=1) > 0).to_numpy()
g0 = pd.DataFrame({"n_bo_gen": s.groupby("year").size(),
                   "khang_NAL": s.groupby("year").nal.sum(),
                   "mang_gyrA_hoac_parC": s.groupby("year").gyrA_parC.sum()}).astype(int)
print(g0.to_string())
print(f"tong: {int(g0.n_bo_gen.sum())} bo gen | khang NAL {int(g0.khang_NAL.sum())} | "
      f"mang gyrA hoac parC {int(g0.mang_gyrA_hoac_parC.sum())}")
nam = sorted(g0.index)
khoi = []
for y in reversed(nam):                       # khoi nam lien nhau O CUOI co 0 bo gen khang NAL
    if g0.loc[y, "khang_NAL"] == 0:
        khoi.append(y)
    else:
        break
khoi = sorted(khoi)
if khoi:
    mang_khoi = int(g0.loc[khoi, "mang_gyrA_hoac_parC"].sum())
    G0_CAT = mang_khoi >= 3
    print(f"khoi nam o cuoi co 0 bo gen khang NAL: {khoi} | so bo gen mang gyrA hoac parC trong khoi: "
          f"{mang_khoi} (nguong tu 3)")
else:
    G0_CAT = False
    print(f"khoi nam o cuoi co 0 bo gen khang NAL: KHONG CO (nam cuoi {nam[-1]} co "
          f"{int(g0.loc[nam[-1], 'khang_NAL'])} bo gen khang NAL)")
nam_0 = [int(y) for y in nam if g0.loc[y, "khang_NAL"] == 0]
print(f"nam co 0 bo gen khang NAL (o bat ky dau): {nam_0} | so bo gen mang gyrA hoac parC o cac nam ay: "
      f"{[int(g0.loc[y, 'mang_gyrA_hoac_parC']) for y in nam_0]}")
if G0_CAT:
    giu = ~s.year.isin(khoi).to_numpy()
    print(f"G0 -> NAL coi nhu KHONG do o {khoi}; moi con so duoi day chi tinh tren cac nam con lai "
          f"({int(giu.sum())} bo gen)")
else:
    giu = np.ones(len(s), bool)
    print("G0 -> NAL duoc do moi nam theo tieu chi chot truoc; moi con so duoi day tinh tren ca "
          f"{int(giu.sum())} bo gen")
s_all, F_all = s, F                 # giu ban day du de doi chieu
s = s.loc[giu].copy()
F = F.loc[giu].copy()
Rm = Rm.loc[giu].copy()
N = len(s)

# ======================================================================================
banner("2. LUAT NAL TREN NOI BO VA CAC BO GEN KHANG NAL TRONG GENE")
luat = (F[NAL_LUAT].sum(axis=1) > 0).to_numpy()
nal = s.nal.to_numpy()
c0 = cham(nal, luat)
print("luat nhu danh muc (qnr, gyrA, parC, oqx):", c0)
kiem("khop con so ban chot truoc da biet (dot L): R 28, bat 21, bo sot 7, bao nham 20",
     (c0["R"], c0["TP"], c0["FN"], c0["FP"]) == (28, 21, 7, 20),
     (c0["R"], c0["TP"], c0["FN"], c0["FP"]), bat_buoc=False)
trong = nal & ~luat                 # khang NAL trong gene
T = s.index[trong]
nT = len(T)
print(f"so bo gen khang NAL trong gene (khang NAL, khong mang qnr/gyrA/parC/oqx): {nT}")

# ======================================================================================
banner("3. S20, Z16, NHOM CHO, MUC NEN, k, TI SO HOP LY")
# S20: viet lai C.cells / C.genome_table bang phep so tien to tren allele cua cot determinant
ampR, axoR = Rm.AMP.to_numpy(), Rm.AXO.to_numpy()
g_amp = cot_bool(s.det, lambda t: co_tien_to(t, ["bla"]))
g_axo = cot_bool(s.det, lambda t: co_tien_to(t, ["blaCMY", "blaCTX", "blaSHV", "blaFOX"]))
kiem("cac mang co/khong gene la bool, dung do dai",
     g_amp.dtype == bool and g_axo.dtype == bool and len(g_amp) == len(s) and ampR.dtype == bool)
fn6 = pd.DataFrame(index=s.index)
fn6["BL"] = (ampR & ~g_amp) | (axoR & ~g_axo)
fn6["C"] = Rm.CHL.to_numpy() & ~cot_bool(s.det, lambda t: co_tien_to(t, ["floR", "cmlA", "catA"]))
fn6["Su"] = Rm.FIS.to_numpy() & ~cot_bool(s.det, lambda t: co_tien_to(t, ["sul"]))
fn6["T"] = Rm.TET.to_numpy() & ~cot_bool(s.det, lambda t: co_tien_to(t, ["tet("]))
fn6["Gen"] = cot_bool(s.tok, lambda t: "Gen" in t) & ~cot_bool(s.det, lambda t: co_tien_to(t, ["aac(3)", "ant(2'')"]))
fn6["Cot"] = cot_bool(s.tok, lambda t: "Cot" in t) & ~cot_bool(s.det, lambda t: co_tien_to(t, ["dfrA"]))
s["nFN"] = fn6.sum(axis=1).to_numpy()
s["FNset"] = [" ".join(c for c in fn6.columns if fn6.at[i, c]) for i in s.index]
s["S20"] = s.nFN > 0
nS20 = int(s.S20.sum())
print(f"S20 (nFN > 0, sau lop BL C Su T Gen Cot): {nS20} bo gen | theo nam "
      f"{s[s.S20].year.value_counts().sort_index().to_dict()} | so o FN theo lop {fn6.sum().to_dict()}")
kiem("S20 co dung 20 bo gen", nS20 == 20, nS20, bat_buoc=False)
nodet = cot_bool(s["Resistance Determinants"], lambda x: x.startswith("No "))
kiem("17 tren 20 bo gen S20 co cot determinant trong hoan toan (cau AH7 da in)",
     int((s.S20 & nodet).sum()) == 17, int((s.S20 & nodet).sum()), bat_buoc=False)
a1 = ROOT / "results/gr1_residual_20261206/a1_discordant_genomes.csv"
if a1.exists():                     # doi chieu, KHONG dung lam dau vao
    t1 = pd.read_csv(a1, dtype=str, keep_default_na=False)
    cu = set(t1.genome_id[t1.FN != ""])
    kiem("S20 tu viet trung tap co cot FN khac rong trong a1_discordant_genomes.csv (dem 06/12)",
         cu == set(s.index[s.S20]), f"file cu {len(cu)}, tu viet {nS20}, chung {len(cu & set(s.index[s.S20]))}",
         bat_buoc=False)

# Z16
s["Z"] = s.khang7 & (s.n_ho == 0)
nZ = int(s.Z.sum())
print(f"Z (khang it nhat mot trong bay thuoc chinh theo Concl == R, va mang 0 tren 30 ho): {nZ} bo gen "
      f"(ban chot truoc goi la Z16) | theo nam {s[s.Z].year.value_counts().sort_index().to_dict()}")
if nZ != 16:
    print(f"  !! so dem KHONG ra 16: ban chot truoc 16, dem that {nZ}; dung so dem that {nZ}")
print(f"  Z giao S20: {int((s.Z & s.S20).sum())} | Z ngoai S20: {int((s.Z & ~s.S20).sum())} | "
      f"S20 ngoai Z: {int((s.S20 & ~s.Z).sum())}")

# nhom cho
s["cho"] = s.khang7 & ~s.S20
cu_mask = s.year.isin([2015, 2016]).to_numpy()
n_cho_tat = int(s.cho.sum()); r_cho_tat = int((s.cho & s.nal).sum())
n_cho_cu = int((s.cho & cu_mask).sum()); r_cho_cu = int((s.cho & s.nal & cu_mask).sum())
q_tat = r_cho_tat / n_cho_tat
q_cu = r_cho_cu / n_cho_cu
print(f"nhom cho (khang it nhat mot thuoc chinh, khong thuoc S20): ca cohort {n_cho_tat} bo gen, "
      f"khang NAL {r_cho_tat} -> q_tat = {q_tat:.6f}")
print(f"                                                          2015 va 2016 {n_cho_cu} bo gen, "
      f"khang NAL {r_cho_cu} -> q_cu  = {q_cu:.6f}")
print(f"  khoang Wilson 95%: q_tat [{wilson(r_cho_tat, n_cho_tat)[0]:.4f}; {wilson(r_cho_tat, n_cho_tat)[1]:.4f}]"
      f" | q_cu [{wilson(r_cho_cu, n_cho_cu)[0]:.4f}; {wilson(r_cho_cu, n_cho_cu)[1]:.4f}]")

# muc nen
nen = (s.n_ho == 0) & ~s.khang7
n_nen = int(nen.sum()); r_nen = int((nen & s.nal).sum())
b = r_nen / n_nen
b_lo, b_hi = wilson(r_nen, n_nen)
print(f"muc nen b (mang 0 ho va khong khang thuoc chinh nao): {r_nen} tren {n_nen} = {b:.6f} "
      f"| Wilson 95% [{b_lo:.6f}; {b_hi:.6f}]")
if r_nen == 0:
    b_dung = b_hi
    print(f"  b bang 0 -> thay bang can tren Wilson 95%: {b_dung:.6f}")
else:
    b_dung = b
    print(f"  b khac 0 -> dung chinh b = {b_dung:.6f} (khong thay bang can Wilson)")

# k va LR
k = int((s.Z & s.nal).sum())
print(f"k (so bo gen khang NAL trong Z): {k} tren |Z| = {nZ}")
p_qt_cu = pmf(k, nZ, q_cu); p_qt_tat = pmf(k, nZ, q_tat); p_mp = pmf(k, nZ, b_dung)
kiem("pmf nhi thuc viet tay trung scipy.stats.binom.pmf",
     all(abs(a_ - b_) < 1e-12 for a_, b_ in ((p_qt_cu, binom.pmf(k, nZ, q_cu)),
                                             (p_qt_tat, binom.pmf(k, nZ, q_tat)),
                                             (p_mp, binom.pmf(k, nZ, b_dung)))))
LR_cu = p_qt_cu / p_mp if p_mp > 0 else float("inf")
LR_tat = p_qt_tat / p_mp if p_mp > 0 else float("inf")
print(f"P(k={k} | quan the khac, q_cu = {q_cu:.4f})  = {p_qt_cu:.6f}")
print(f"P(k={k} | quan the khac, q_tat = {q_tat:.4f}) = {p_qt_tat:.6f}")
print(f"P(k={k} | mat plasmid, b = {b_dung:.6f})       = {p_mp:.6f}")
print(f"LR voi q_cu  = {LR_cu:.4f}")
print(f"LR voi q_tat = {LR_tat:.4f}")
print(f"so ky vong bo gen khang NAL trong Z duoi quan the khac: q_cu {nZ * q_cu:.3f}, q_tat {nZ * q_tat:.3f} "
      f"| duoi mat plasmid {nZ * b_dung:.3f}")
if k >= 2 and LR_cu >= 10:
    doc_kq = "k tu 2 tro len va LR tu 10: mat plasmid KHONG the la loi giai thich duy nhat"
elif k >= 2:
    doc_kq = f"k tu 2 tro len nhung LR {LR_cu:.2f} duoi 10: luat doc khong co nhanh cho truong hop nay, chi bao so"
elif k == 1:
    doc_kq = "k bang 1: goi y, bao LR, khong ket luan"
else:
    doc_kq = "k bang 0: gan nhu khong co thong tin -> 'khong tach duoc', kem LR; KHONG viet 'ung ho mat plasmid'"
print("luat doc ket qua (chot truoc):", doc_kq)

# ======================================================================================
banner("4. LIEN SO MAU VOI S20, TI LE KHANG NAL CUA DONG")
pre = s.pre.to_numpy(); num = s.num.to_numpy()
iS20 = np.where(s.S20.to_numpy())[0]
pos = {g: i for i, g in enumerate(s.index)}
lien, lien_voi = {}, {}
for g in T:
    i = pos[g]
    ung = [j for j in iS20 if j != i and pre[j] == pre[i] and abs(int(num[j]) - int(num[i])) <= 2]
    lien[g] = len(ung) > 0
    lien_voi[g] = " ".join(s["Specimen ID"].iloc[j] for j in ung)
k300 = s.k300.to_numpy()
tl_dong, n_dong, r_dong = {}, {}, {}
for g in T:
    i = pos[g]
    cung = (k300 == k300[i])
    cung[i] = False                        # bo chinh bo gen dang xet
    n_dong[g] = int(cung.sum()); r_dong[g] = int((cung & nal).sum())
    tl_dong[g] = (r_dong[g] / n_dong[g]) if n_dong[g] else float("nan")
print("dinh nghia lien so mau (part_a_posthoc): cung tien to ^(NNNN + chu hoa), so hieu lech khong qua 2, khac bo gen")
print("so mau cua S20:", sorted(s.loc[s.S20, "Specimen ID"]))
for g in T:
    i = pos[g]
    cung_tt = [j for j in iS20 if j != i and pre[j] == pre[i]]
    gan = min(cung_tt, key=lambda j: abs(int(num[j]) - int(num[i]))) if cung_tt else None
    print(f"  {s['Specimen ID'].iloc[i]}: bo gen S20 gan nhat cung tien to = "
          f"{(s['Specimen ID'].iloc[gan] + ', lech ' + str(abs(int(num[gan]) - int(num[i])))) if gan is not None else 'khong co'}"
          f" -> lien so mau: {lien[g]} | cum k300 {int(k300[i])}: {n_dong[g]} ho hang, {r_dong[g]} khang NAL")

# ======================================================================================
banner("5. BANG TUNG BO GEN KHANG NAL TRONG GENE (phai bao)")
rows = []
for g in T:
    r_ = s.loc[g]
    rows.append(dict(genome=g, so_mau=r_["Specimen ID"], nam=int(r_.year), vung=r_["Region Name"],
                     k300=int(r_.k300), k150=int(r_.k150), kieu_hinh=r_["Resistance Pattern"],
                     chi_Nal=bool(r_.chi_nal), nR7=int(r_.nR7), n_ho=int(r_.n_ho),
                     ho=" ".join(h for h in HO if F.at[g, h] > 0) or "(khong ho nao)",
                     gyrB=int(F.at[g, "gyrB"]), S20=bool(r_.S20), Z=bool(r_.Z),
                     lien_S20=lien[g], lien_voi=lien_voi[g] or "-",
                     n_cung_dong=n_dong[g], khang_NAL_cung_dong=r_dong[g],
                     ti_le_NAL_dong=(round(tl_dong[g], 4) if n_dong[g] else np.nan)))
TB = pd.DataFrame(rows)
print(TB.drop(columns="genome").to_string(index=False))
print("\nma tran 30 ho cua tung bo gen ay (1 = mang):")
print(F.loc[T].assign(so_mau=s.loc[T, "Specimen ID"].to_numpy()).set_index("so_mau").to_string())
print("\ngenome id:", list(T))
TB.to_csv(OUT / "recheck_an_trong_gene.csv", index=False)

# ======================================================================================
banner("6. DU DOAN AN1 .. AN9 (noi bo)")
KQ = []


def ghi(ma, mo_ta, gia_tri, dat, so):
    v = "dat" if dat else "TRUOT"
    print(f"{ma} du doan: {mo_ta} -> {gia_tri} -> {v}")
    KQ.append(dict(ma=ma, du_doan=mo_ta, quan_sat=gia_tri, ket_qua=v, so=so))


ghi("AN1", "q_tat duoi 0,10", f"q_tat = {r_cho_tat}/{n_cho_tat} = {q_tat:.4f}", q_tat < 0.10, q_tat)
ghi("AN2", "k bang 0", f"k = {k} (tren |Z| = {nZ})", k == 0, k)
n3 = int(s.loc[T, "S20"].sum())
ghi("AN3", "khong qua 1 bo gen khang NAL trong gene thuoc S20", f"{n3} tren {nT}", n3 <= 1, n3)
n4 = int(s.loc[T, "year"].isin([2015, 2016]).sum())
n4_pre = int(s.loc[T, "pre"].str[:4].isin(["2015", "2016"]).sum())
kv4 = nT * float(cu_mask.mean())
ghi("AN4", "tu 2 toi 4 tren 7 thuoc 2015 va 2016",
    f"{n4} tren {nT} (ky vong neu rai theo co thoi ky {kv4:.2f}; dem theo tien to so mau: {n4_pre})",
    2 <= n4 <= 4, n4)
print(f"     theo nam: {s.loc[T, 'year'].value_counts().sort_index().to_dict()} | co thoi ky 2015-2016: "
      f"{int(cu_mask.sum())} tren {N} bo gen = {cu_mask.mean():.4f}")
n5 = int((F.loc[T, "gyrB"] > 0).sum())
ghi("AN5", "duoi 3 tren 7 bo gen ay mang gyrB", f"{n5} tren {nT}", n5 < 3, n5)
n6 = int(sum(lien[g] for g in T))
ghi("AN6", "khong qua 1 bo gen khang NAL trong gene nam lien so mau voi mot bo gen cua S20",
    f"{n6} tren {nT}", n6 <= 1, n6)
n7 = int(s.loc[T, "chi_nal"].sum())
n7_concl = int((s.loc[T, "chi_nal"] & (s.loc[T, "nR7"] == 0)).sum())
ghi("AN7", "tu 4 tren 7 bo gen ay co kieu hinh chi mot chu Nal, khong khang gi khac",
    f"{n7} tren {nT} (trong do {n7_concl} cung khong co Concl == R nao o bay thuoc chinh)", n7 >= 4, n7)
bn = ~nal & luat                    # o bao nham cua NAL
n_bn = int(bn.sum())
qnr_rieng = ((F.qnr > 0) & (F.gyrA == 0) & (F.parC == 0)).to_numpy()
n8 = int((bn & qnr_rieng).sum())
ghi("AN8", "tu 18 tren 20 o bao nham cua NAL la bo gen mang qnr ma khong mang gyrA hay parC",
    f"{n8} tren {n_bn} o bao nham", n8 >= 18, n8)
print("     o bao nham theo to hop ho (qnr gyrA parC oqx):",
      F.loc[bn, NAL_LUAT].astype(str).agg("".join, axis=1).value_counts().to_dict())
tl = np.array([tl_dong[g] for g in T], float)
n_nan = int(np.isnan(tl).sum())
med9 = float(np.nanmedian(tl)) if n_nan < len(tl) else float("nan")
ghi("AN9", "trung vi ti le khang NAL cua dong (cung cum k300, bo chinh no) duoi 0,10",
    f"trung vi = {med9:.4f} (cac gia tri {[round(float(v), 4) for v in tl]}; "
    f"{n_nan} bo gen khong co ho hang cung cum)", med9 < 0.10, med9)
tl0 = np.where(np.isnan(tl), 0.0, tl)
tl1 = np.where(np.isnan(tl), 1.0, tl)
print(f"     dinh nghia khong noi gi ve cum chi co mot bo gen (ti le 0/0). Cach doc sat chu nhat: bo cac bo gen ay "
      f"khoi trung vi ({len(tl) - n_nan} bo gen con lai) -> {med9:.4f}. Cach doc khac: coi la 0 -> "
      f"{float(np.median(tl0)):.4f}; coi la 1 -> {float(np.median(tl1)):.4f}. Ket qua cham "
      f"{'KHONG doi' if (med9 < 0.10) == (float(np.median(tl0)) < 0.10) == (float(np.median(tl1)) < 0.10) else 'CO DOI'} "
      f"giua ba cach doc.")

# ======================================================================================
banner("7. COHORT NGOAI: AN10")
ue = uni[uni.cohort == "external"]
kiem("ma tran ho ngoai: khoa la chuoi, khong trung", ue.key.is_unique and all(isinstance(x, str) for x in ue.key),
     f"{len(ue)} dong")
Fe = ue.set_index("key")[HO].astype(int)
lab = doc_khoa(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv")
ngu = doc_khoa(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi_source.csv")
meta = doc_khoa(ROOT / "results/seqgraph_data/external_meta.csv")
for ten, t in (("nhan", lab), ("nguon", ngu), ("meta", meta)):
    va = int(pd.Series(t.index).astype(float).duplicated().sum())
    kiem(f"bang {ten}: khoa chuoi khong trung", t.index.is_unique and all(isinstance(x, str) for x in t.index),
         f"{len(t)} dong; neu doc khoa thanh so thuc se co {va} khoa dung nhau")
kiem("bang nhan va bang nguon cung khoa, cung thu tu", list(lab.index) == list(ngu.index))
tap_lab, tap_meta = set(lab.index), set(meta.index)
idx = [g for g in Fe.index if g in tap_lab and g in tap_meta]
kiem("giao ma tran ho x nhan x meta = 2518 bo gen ngoai", len(idx) == 2518, len(idx), bat_buoc=False)
Fe = Fe.loc[idx]
yn = lab.loc[idx, "NAL"]; sn = ngu.loc[idx, "NAL"]
kiem("nhan NAL chi la '', '0.0', '1.0'", set(yn) <= {"", "0.0", "1.0"}, yn.value_counts().to_dict())
kiem("nguon NAL chi la '', 'MIC', 'kieu_hinh'", set(sn) <= {"", "MIC", "kieu_hinh"}, sn.value_counts().to_dict())
kiem("o NAL co nhan <=> o co ghi nguon", ((yn != "") == (sn != "")).all())
co = (yn != "").to_numpy()
yR = (yn == "1.0").to_numpy()
pe = (Fe[NAL_LUAT].sum(axis=1) > 0).to_numpy()
ce = cham(yR[co], pe[co])
print("luat nhu danh muc tren cohort ngoai, moi nhan lab (ca hai nguon):", ce)
kiem("khop con so ban chot truoc da biet (j0): 1839 o co nhan, 54 khang, bo sot 5, bao nham 6",
     (ce["n"], ce["R"], ce["FN"], ce["FP"]) == (1839, 54, 5, 6), (ce["n"], ce["R"], ce["FN"], ce["FP"]),
     bat_buoc=False)
fn_e = [g for g, c_, y_, p_ in zip(idx, co, yR, pe) if c_ and y_ and not p_]
n_ho_e = Fe.sum(axis=1)
rows = []
for g in fn_e:
    rows.append(dict(genome=g, serovar=meta.at[g, "serovar"], nam=meta.at[g, "year"], mlst=meta.at[g, "mlst"],
                     nguon_nhan=sn[g], n_ho=int(n_ho_e[g]),
                     ho=" ".join(h for h in HO if Fe.at[g, h] > 0) or "(khong ho nao)",
                     gyrB=int(Fe.at[g, "gyrB"])))
TE = pd.DataFrame(rows)
print(TE.to_string(index=False))
TE.to_csv(OUT / "recheck_an_ngoai_bo_sot.csv", index=False)
n10 = int((TE.n_ho == 0).sum()) if len(TE) else 0
ghi("AN10", "trong 5 o NAL ma luat bo sot o cohort ngoai (moi nhan lab), tu 3 o thuoc bo gen trong ho gene",
    f"{n10} tren {len(TE)} o bo sot", n10 >= 3, n10)

# ======================================================================================
banner("8. NAL CHAM LAI VOI BA LUAT, TREN CA HAI COHORT (mo ta, khong co du doan)")
rows = []
for ten, ho in BA_LUAT:
    rows.append(dict(cohort="noi bo", luat=ten, **cham(nal, (F[ho].sum(axis=1) > 0).to_numpy())))
for ten, ho in BA_LUAT:
    rows.append(dict(cohort="ngoai", luat=ten, **cham(yR[co], (Fe[ho].sum(axis=1) > 0).to_numpy()[co])))
B3 = pd.DataFrame(rows)
print(B3.to_string(index=False))
B3.to_csv(OUT / "recheck_an_ba_luat.csv", index=False)
print("so bo gen mang tung ho quinolone: noi bo",
      {h: int(F[h].sum()) for h in ["qnr", "gyrA", "parC", "oqx", "gyrB", "aac6Ib-cr"]},
      "| ngoai (co nhan NAL)", {h: int(Fe.loc[co, h].sum()) for h in ["qnr", "gyrA", "parC", "oqx", "gyrB", "aac6Ib-cr"]})
print("dinh chinh deck 63 slide 7, so de doi chieu: danh muc goc cua CIP =", GOC["CIP"], "va cua NAL =",
      GOC["NAL"], f"-> CO liet gyrA va parC; NAL cohort ngoai: F1 {ce['f1']}, bo sot {ce['FN']} tren {ce['R']}, "
      f"bao nham {ce['FP']}")

# ======================================================================================
banner("8b. KIEM CHEO: DUONG THU HAI (module csv va vong lap thuan, khong pandas; S20 bang regex)")
with open(DATA / "source_samples.csv", newline="", encoding="utf-8") as fh:
    R2 = list(csv.DictReader(fh))
with open(DATA / "SAMN2GCA.txt", newline="", encoding="utf-8") as fh:
    M2 = {r_["BioSample"]: r_["GenBank"] for r_ in csv.DictReader(fh, delimiter="\t")}
H2i, H2e = {}, {}
with open(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8") as fh:
    for r_ in csv.DictReader(fh):
        (H2i if r_["cohort"] == "internal" else H2e)[r_["key"]] = frozenset(h for h in HO if r_[h] == "1")
REGEX = {"AMP": r"^bla", "AXO": r"^blaCMY|^blaCTX|^blaSHV|^blaFOX", "C": r"^floR|^cmlA|^catA",
         "Su": r"^sul", "T": r"^tet\(", "Gen": r"^aac\(3\)|^ant\(2''\)", "Cot": r"^dfrA"}
QN = {"qnr", "gyrA", "parC", "oqx"}
g2 = []
for r_ in R2:
    y_ = int(r_["Data Year"].rstrip("*"))
    if G0_CAT and y_ in khoi:
        continue
    gid = M2[r_["NCBI Accession Number"]]
    ho_ = H2i[gid]
    pat_ = r_["Resistance Pattern"]
    toks = [] if pat_.startswith("No ") else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", pat_)
    dets = [] if r_["Resistance Determinants"].startswith("No ") else r_["Resistance Determinants"].split()
    co_g = {c_: any(re.search(rg, t_) for t_ in dets) for c_, rg in REGEX.items()}
    R7 = {d: r_[f"{d} Concl"] == "R" for d in PRIMARY}
    nfn = sum([(R7["AMP"] and not co_g["AMP"]) or (R7["AXO"] and not co_g["AXO"]),
               R7["CHL"] and not co_g["C"], R7["FIS"] and not co_g["Su"], R7["TET"] and not co_g["T"],
               ("Gen" in toks) and not co_g["Gen"], ("Cot" in toks) and not co_g["Cot"]])
    mt = re.match(r"^(\d{4}[A-Z]+)-(\d+)", r_["Specimen ID"])
    g2.append(dict(gid=gid, sid=r_["Specimen ID"], year=y_, nal="Nal" in toks, luat=bool(ho_ & QN), ho=ho_,
                   r7=any(R7.values()), s20=nfn > 0, chi_nal=(pat_ == "Nal"), pre=mt.group(1),
                   num=int(mt.group(2))))
T2 = [x for x in g2 if x["nal"] and not x["luat"]]
S20_2 = [x for x in g2 if x["s20"]]
Z_2 = [x for x in g2 if x["r7"] and not x["ho"]]
cho2 = [x for x in g2 if x["r7"] and not x["s20"]]
cho2_cu = [x for x in cho2 if x["year"] in (2015, 2016)]
nen2 = [x for x in g2 if (not x["ho"]) and (not x["r7"])]
bn2 = [x for x in g2 if (not x["nal"]) and x["luat"]]
k2 = sum(x["nal"] for x in Z_2)
lien2 = sum(any(y["gid"] != x["gid"] and y["pre"] == x["pre"] and abs(y["num"] - x["num"]) <= 2 for y in S20_2)
            for x in T2)
kiem("duong hai: khang NAL, luat bat / bo sot / bao nham",
     (sum(x["nal"] for x in g2), sum(x["nal"] and x["luat"] for x in g2), len(T2), len(bn2))
     == (c0["R"], c0["TP"], c0["FN"], c0["FP"]),
     (sum(x["nal"] for x in g2), sum(x["nal"] and x["luat"] for x in g2), len(T2), len(bn2)), bat_buoc=False)
kiem("duong hai: cung tap bo gen khang NAL trong gene", {x["gid"] for x in T2} == set(T), len(T2), bat_buoc=False)
kiem("duong hai: cung tap S20 (regex cua common.GENE so voi phep so tien to)",
     {x["gid"] for x in S20_2} == set(s.index[s.S20]), len(S20_2), bat_buoc=False)
kiem("duong hai: cung tap Z", {x["gid"] for x in Z_2} == set(s.index[s.Z]), len(Z_2), bat_buoc=False)
kiem("duong hai: nhom cho, q_tat, q_cu",
     (len(cho2), sum(x["nal"] for x in cho2), len(cho2_cu), sum(x["nal"] for x in cho2_cu))
     == (n_cho_tat, r_cho_tat, n_cho_cu, r_cho_cu),
     (len(cho2), sum(x["nal"] for x in cho2), len(cho2_cu), sum(x["nal"] for x in cho2_cu)), bat_buoc=False)
kiem("duong hai: muc nen b", (sum(x["nal"] for x in nen2), len(nen2)) == (r_nen, n_nen),
     (sum(x["nal"] for x in nen2), len(nen2)), bat_buoc=False)
kiem("duong hai: k", k2 == k, k2, bat_buoc=False)
kiem("duong hai: AN3, AN4, AN5, AN6, AN7, AN8",
     (sum(x["s20"] for x in T2), sum(x["year"] in (2015, 2016) for x in T2), sum("gyrB" in x["ho"] for x in T2),
      lien2, sum(x["chi_nal"] for x in T2),
      sum(("qnr" in x["ho"]) and ("gyrA" not in x["ho"]) and ("parC" not in x["ho"]) for x in bn2))
     == (n3, n4, n5, n6, n7, n8),
     (sum(x["s20"] for x in T2), sum(x["year"] in (2015, 2016) for x in T2), sum("gyrB" in x["ho"] for x in T2),
      lien2, sum(x["chi_nal"] for x in T2),
      sum(("qnr" in x["ho"]) and ("gyrA" not in x["ho"]) and ("parC" not in x["ho"]) for x in bn2)),
     bat_buoc=False)
# AN9 duong hai
cl2 = {}
with open(ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", newline="", encoding="utf-8") as fh:
    for r_ in csv.DictReader(fh):
        cl2[r_["genome_id"]] = r_["cluster_L300"]
tl2 = []
for x in T2:
    anh = [y for y in g2 if y["gid"] != x["gid"] and cl2[y["gid"]] == cl2[x["gid"]]]
    if anh:
        tl2.append(sum(y["nal"] for y in anh) / len(anh))
tl2.sort()
med2 = (tl2[len(tl2) // 2] if len(tl2) % 2 else (tl2[len(tl2) // 2 - 1] + tl2[len(tl2) // 2]) / 2) if tl2 else float("nan")
kiem("duong hai: AN9 trung vi (bo cac bo gen khong co ho hang cung cum)", abs(med2 - med9) < 1e-12,
     f"{med2:.6f} tren {len(tl2)} bo gen co ho hang", bat_buoc=False)
# AN10 duong hai
with open(ROOT / "results/gr1_residual_20261206/external_labels_lab_plus_mic_clsi.csv", newline="",
          encoding="utf-8") as fh:
    rd = csv.reader(fh)
    dau = next(rd)
    jn = dau.index("NAL")
    L2 = {row[0]: row[jn] for row in rd}
with open(ROOT / "results/seqgraph_data/external_meta.csv", newline="", encoding="utf-8") as fh:
    rd = csv.reader(fh)
    next(rd)
    ME2 = {row[0] for row in rd}
e2 = [(g_, float(L2[g_]) == 1.0, bool(ho_ & QN), len(ho_)) for g_, ho_ in H2e.items()
      if g_ in L2 and g_ in ME2 and L2[g_] != ""]
fn2 = [x for x in e2 if x[1] and not x[2]]
kiem("duong hai, cohort ngoai: o co nhan, khang, bo sot, bao nham",
     (len(e2), sum(x[1] for x in e2), len(fn2), sum((not x[1]) and x[2] for x in e2))
     == (ce["n"], ce["R"], ce["FN"], ce["FP"]),
     (len(e2), sum(x[1] for x in e2), len(fn2), sum((not x[1]) and x[2] for x in e2)), bat_buoc=False)
kiem("duong hai, cohort ngoai: cung 5 bo gen bi bo sot va cung so bo gen trong ho gene (AN10)",
     {x[0] for x in fn2} == set(fn_e) and sum(x[3] == 0 for x in fn2) == n10,
     f"{sum(x[3] == 0 for x in fn2)} tren {len(fn2)}", bat_buoc=False)

# ======================================================================================
banner("9. BANG TOM TAT (moi con so chot truoc)")
print(f"G0: khoi nam cuoi co 0 khang NAL = {khoi if khoi else 'khong co'} -> cat nam: {G0_CAT} | tinh tren {N} bo gen")
print(f"khang NAL {int(nal.sum())} | luat bat {c0['TP']}, bo sot {c0['FN']}, bao nham {c0['FP']} | "
      f"khang NAL trong gene {nT}")
print(f"|S20| = {nS20} | |Z| = {nZ} | nhom cho {n_cho_tat} (2015-2016: {n_cho_cu})")
print(f"q_cu = {r_cho_cu}/{n_cho_cu} = {q_cu:.4f} | q_tat = {r_cho_tat}/{n_cho_tat} = {q_tat:.4f} | "
      f"b = {r_nen}/{n_nen} = {b:.6f} (dung {b_dung:.6f}) | k = {k}")
print(f"LR(q_cu) = {LR_cu:.4f} | LR(q_tat) = {LR_tat:.4f} | {doc_kq}")
K = pd.DataFrame(KQ)
print(K[["ma", "quan_sat", "ket_qua"]].to_string(index=False))
print(f"dat {int((K.ket_qua == 'dat').sum())} tren {len(K)} du doan; truot: {list(K.ma[K.ket_qua != 'dat'])}")
K.to_csv(OUT / "recheck_an_predictions.csv", index=False)
print(f"so phep kiem that bai: {len(SAI)} {SAI if SAI else ''}")

# ======================================================================================
# ======================================================================================
banner("HAU NGHIEM (post hoc): moi thu duoi dong nay KHONG chot truoc, chi de doc cho dung")

print("\n-- H1. cot determinant va cot du doan cua chinh NARMS cho cac bo gen khang NAL trong gene")
print(s.loc[T, ["Specimen ID", "year", "Resistance Pattern", "Resistance Determinants",
                "Predictive Resistance Pattern"]].to_string(index=False))

print("\n-- H2. ma tran ho co khop voi cot determinant cua NARMS o cac ho quinolone khong (ca cohort)")
for h, tien_to in (("qnr", ["qnr"]), ("gyrA", ["gyrA"]), ("parC", ["parC"]), ("oqx", ["oqx"]), ("gyrB", ["gyrB"])):
    tu_det = cot_bool(s_all["Resistance Determinants"], lambda x: co_tien_to(tach_det(x), tien_to))
    tu_ho = (F_all[h] > 0).to_numpy()
    print(f"  {h}: ma tran ho {int(tu_ho.sum())} | cot determinant {int(tu_det.sum())} | lech {int((tu_det != tu_ho).sum())}")

print("\n-- H3. ti le khang NAL theo to hop ho quinolone (noi bo)")
combo = F[["qnr", "gyrA", "parC", "oqx", "gyrB"]].apply(
    lambda r_: " ".join(h for h in ["qnr", "gyrA", "parC", "oqx", "gyrB"] if r_[h] > 0) or "(khong)", axis=1)
t3 = pd.DataFrame({"n": combo.value_counts(), "khang_NAL": combo[nal].value_counts()}).fillna(0).astype(int)
t3["ti_le"] = (t3.khang_NAL / t3.n).round(4)
print(t3.sort_values("n", ascending=False).to_string())

print("\n-- H4. Z va S20 la hai tap nao, va token Nal trong chung")
zz = s[s.Z | s.S20]
print(zz.assign(Z=zz.Z.map(int), S20=zz.S20.map(int), nal=zz.nal.map(int))[
    ["Specimen ID", "year", "k300", "Resistance Pattern", "Resistance Determinants", "n_ho", "nR7", "nFN",
     "FNset", "Z", "S20", "nal"]].sort_values(["year", "Specimen ID"]).to_string(index=False))
print(f"  khang NAL trong S20: {int((s.S20 & s.nal).sum())} tren {nS20} | trong Z: {k} tren {nZ} | "
      f"trong S20 hop Z: {int(((s.S20 | s.Z) & s.nal).sum())} tren {int((s.S20 | s.Z).sum())}")

print("\n-- H5. do nhay cua LR theo cach chon tap va muc nen")
for ten, tap in (("Z (chot truoc)", s.Z), ("S20", s.S20), ("S20 hop Z", s.S20 | s.Z),
                 ("Z chi 2015-2016", s.Z & cu_mask)):
    n_ = int(tap.sum()); k_ = int((tap & s.nal).sum())
    for tq, q in (("q_cu", q_cu), ("q_tat", q_tat)):
        pa = pmf(k_, n_, q)
        print(f"  {ten}: n {n_}, k {k_} | {tq} {q:.4f}: P(k|quan the khac) {pa:.4f} | "
              f"LR voi b can Wilson ({b_hi:.5f}) {pa / pmf(k_, n_, b_hi):.3f} | "
              f"LR voi b diem ({b:.5f}) {(pa / pmf(k_, n_, b)) if pmf(k_, n_, b) > 0 else float('inf'):.3f}")
print(f"  xac suat thay 0 bo gen khang NAL trong {nZ} bo gen: q_cu -> {(1 - q_cu) ** nZ:.4f}, "
      f"q_tat -> {(1 - q_tat) ** nZ:.4f}, b can Wilson -> {(1 - b_hi) ** nZ:.4f}, b diem -> {(1 - b) ** nZ:.4f}")
print(f"  LR nho nhat co the dat khi k = 0 (khi b -> 0 thi mau so -> 1): {(1 - q_cu) ** nZ:.4f} voi q_cu, "
      f"{(1 - q_tat) ** nZ:.4f} voi q_tat")
print("  ghi chu: bo gen khang NAL duy nhat cua S20 la", list(s.loc[s.S20 & s.nal, "Specimen ID"]), "mang",
      [" ".join(h for h in HO if F.at[g, h] > 0) for g in s.index[s.S20 & s.nal]],
      "-> no khang NAL CO dot bien, vao S20 vi o Cot; dong 'S20' o tren khong phai phep thu cua ban chot truoc")
for nam_ in (2015, 2016):
    m_ = (s.cho & (s.year == nam_)).to_numpy()
    n_ = int(m_.sum()); r_ = int((m_ & nal).sum())
    print(f"  q rieng nam {nam_}: {r_}/{n_} = {r_ / n_:.4f} -> P(k={k}) = {pmf(k, nZ, r_ / n_):.4f}, "
          f"LR = {pmf(k, nZ, r_ / n_) / p_mp:.4f}")

print("\n-- H6. AN4: phan bo theo thoi ky cua cac bo gen khang NAL trong gene")
p_cu = float(cu_mask.mean())
print(f"  quan sat {n4} tren {nT} o 2015-2016; neu rai theo co thoi ky (p = {p_cu:.4f}): "
      f"P(X >= {n4}) = {sum(pmf(i, nT, p_cu) for i in range(n4, nT + 1)):.4f}, "
      f"P(X <= {n4}) = {sum(pmf(i, nT, p_cu) for i in range(0, n4 + 1)):.4f}")
nal_cu = int((nal & cu_mask).sum())
p2 = nal_cu / int(nal.sum())
print(f"  trong {int(nal.sum())} bo gen khang NAL, {nal_cu} thuoc 2015-2016 (p = {p2:.4f}); neu rai theo ti le ay: "
      f"P(X >= {n4}) = {sum(pmf(i, nT, p2) for i in range(n4, nT + 1)):.4f}")
for ten, m_ in (("2015-2016", cu_mask), ("2017-2022", ~cu_mask)):
    c_ = cham(nal[m_], luat[m_])
    print(f"  luat NAL, {ten}: n {c_['n']}, khang {c_['R']}, bo sot {c_['FN']} ({c_['bo_sot']}), bao nham {c_['FP']}")

print("\n-- H7. AN6: lien so mau, cac cua so khac va cac tap khac")
iZ = np.where(s.Z.to_numpy())[0]
iR7 = np.where(s.khang7.to_numpy())[0]
for cua_so in (2, 5, 10):
    for ten, tap in (("S20", iS20), ("Z", iZ), ("bat ky bo gen khang thuoc chinh", iR7)):
        dem = 0; ai = []
        for g in T:
            i = pos[g]
            ung = [j for j in tap if j != i and pre[j] == pre[i] and abs(int(num[j]) - int(num[i])) <= cua_so]
            if ung:
                dem += 1; ai.append(s["Specimen ID"].iloc[i])
        print(f"  cua so {cua_so:>2}, lien voi {ten}: {dem} tren {nT} {ai if ai else ''}")
# muc nen cua phep dem AN6: ti le bo gen cua ca cohort (khong thuoc S20) nam lien so mau voi mot bo gen S20
dem = 0
ngoai_S20 = np.where(~s.S20.to_numpy())[0]
for i in ngoai_S20:
    if any(pre[j] == pre[i] and abs(int(num[j]) - int(num[i])) <= 2 for j in iS20):
        dem += 1
print(f"  muc nen: {dem} tren {len(ngoai_S20)} bo gen ngoai S20 nam lien so mau (cua so 2) voi mot bo gen S20 "
      f"= {dem / len(ngoai_S20):.4f}")
print("  so mau cua cac bo gen khang NAL trong gene:", [s.at[g, 'Specimen ID'] for g in T])
for g in T:
    i = pos[g]
    cung = np.where(pre == pre[i])[0]
    gan = cung[np.argsort(np.abs(num[cung] - num[i]))][1:4]
    print(f"    {s['Specimen ID'].iloc[i]}: ba so mau gan nhat trong cohort "
          f"{[(s['Specimen ID'].iloc[j], s['Resistance Pattern'].iloc[j], 'S20' if s.S20.iloc[j] else '') for j in gan]}")

print("\n-- H8. AN9: ti le khang NAL cua dong, cac cach doc khac")
tl150 = []
k150 = s.k150.to_numpy()
for g in T:
    i = pos[g]
    cung = (k150 == k150[i]); cung[i] = False
    tl150.append((int((cung & nal).sum()), int(cung.sum())))
print("  k300 (chot truoc):", [(r_dong[g], n_dong[g]) for g in T], f"-> trung vi {med9:.4f}")
print("  k150            :", tl150, "-> trung vi",
      round(float(np.nanmedian([a_ / b_ if b_ else np.nan for a_, b_ in tl150])), 4))
print(f"  ti le khang NAL ca cohort: {int(nal.sum())}/{N} = {nal.mean():.4f}")
cl = pd.DataFrame({"n": s.groupby("k300").size(), "khang_NAL": s.groupby("k300").nal.sum(),
                   "trong_gene": pd.Series(trong, index=s.index).groupby(s.k300).sum()}).astype(int)
cl["ti_le"] = (cl.khang_NAL / cl.n).round(4)
print("  cac cum k300 co bo gen khang NAL:")
print(cl[cl.khang_NAL > 0].sort_values("khang_NAL", ascending=False).to_string())

print("\n-- H9. AN7 va AN8: kieu hinh cua 28 bo gen khang NAL, va o bao nham")
t9 = pd.DataFrame({"kieu_hinh": s.loc[nal, "Resistance Pattern"], "luat": np.where(luat[nal], "bat", "bo sot")})
print(pd.crosstab(t9.kieu_hinh, t9.luat).to_string())
chi_nal = s.chi_nal.to_numpy()
print(f"  kieu hinh chi mot chu Nal: {int(chi_nal.sum())} bo gen ca cohort; "
      f"trong do luat bat {int((chi_nal & luat).sum())}, bo sot {int((chi_nal & ~luat).sum())}")
print("  o bao nham cua NAL (nhay NAL ma luat duong):")
print(s.loc[bn, ["Specimen ID", "year", "Resistance Pattern", "Resistance Determinants"]].assign(
    ho_quinolone=[" ".join(h for h in NAL_LUAT + ["gyrB"] if F.at[g, h] > 0) for g in s.index[bn]]
).sort_values("Specimen ID").to_string(index=False))

print("\n-- H10. cohort ngoai: NAL theo nguon nhan, va ban ghi goc cua 5 o bo sot")
for nguon in ("kieu_hinh", "MIC"):
    m_ = (sn == nguon).to_numpy()
    print(f"  nguon {nguon}:", cham(yR[m_], pe[m_]))
print("  o bao nham cua cohort ngoai (nhay NAL ma luat duong):")
fp_e = [g for g, c_, y_, p_ in zip(idx, co, yR, pe) if c_ and not y_ and p_]
print(pd.DataFrame([dict(genome=g, serovar=meta.at[g, "serovar"], nam=meta.at[g, "year"], nguon=sn[g],
                         ho=" ".join(h for h in HO if Fe.at[g, h] > 0)) for g in fp_e]).to_string(index=False))
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str, keep_default_na=False)
kiem("external_amr_raw.csv: genome_id la chuoi", all(isinstance(x, str) for x in raw.genome_id.head(1000)),
     f"{raw.shape}", bat_buoc=False)
rn = raw[(raw.antibiotic == "nalidixic acid") & raw.genome_id.isin(fn_e)]
print("  ban ghi nalidixic acid trong external_amr_raw.csv cua 5 bo gen bi bo sot:")
print(rn[["genome_id", "evidence", "resistant_phenotype", "measurement_sign", "measurement_value",
          "measurement_unit", "laboratory_typing_method", "testing_standard", "vendor"]]
      .sort_values(["genome_id", "evidence"]).to_string(index=False))
# cac thuoc quinolone khac cua 5 bo gen ay (chi ban ghi phong thi nghiem)
rq = raw[raw.antibiotic.isin(["ciprofloxacin", "pefloxacin", "ofloxacin"]) & raw.genome_id.isin(fn_e)
         & (raw.evidence == "Laboratory Method")]
print("  ban ghi phong thi nghiem cua cac quinolone khac o 5 bo gen ay:")
print(rq[["genome_id", "antibiotic", "resistant_phenotype", "measurement_sign", "measurement_value",
          "laboratory_typing_method", "testing_standard"]].sort_values(["genome_id", "antibiotic"])
      .to_string(index=False) if len(rq) else "    (khong co)")
print("  54 o khang NAL cua cohort ngoai theo serovar va to hop ho quinolone:")
i_R = [g for g, c_, y_ in zip(idx, co, yR) if c_ and y_]
tq = pd.DataFrame({"serovar": [meta.at[g, "serovar"] for g in i_R],
                   "ho": [" ".join(h for h in NAL_LUAT + ["gyrB"] if Fe.at[g, h] > 0) or "(khong)" for g in i_R]})
print(pd.crosstab(tq.serovar, tq.ho).to_string())

print("\n-- H11. dong ma ban chot truoc noi da lo nhin thay (tam dong dau cua source_samples.csv)")
d8 = src.head(8)
print(d8[["Specimen ID", "Data Year", "Resistance Pattern", "Resistance Determinants"]].to_string(index=False))
lo = d8[(d8["Resistance Pattern"] == "Nal") & d8["Resistance Determinants"].str.startswith("No ")]
print(f"  so dong 'Nal' + 'No determinants detected' trong tam dong dau: {len(lo)} "
      f"{list(lo['Specimen ID'])}; co thuoc cac bo gen khang NAL trong gene: "
      f"{[x in set(s.loc[T, 'Specimen ID']) for x in lo['Specimen ID']]}")

print("\n-- H12. co che cua 28 bo gen khang NAL: dot bien diem tren nhiem sac the hay gene thu nhan (qnr/oqx)")
dbd = (F[["gyrA", "parC"]].sum(axis=1) > 0).to_numpy()
pmq = (F[["qnr", "oqx"]].sum(axis=1) > 0).to_numpy() & ~dbd
lop = np.where(dbd, "1 dot bien diem gyrA/parC", np.where(pmq, "2 chi qnr/oqx (gene thu nhan)",
                                                           "3 khong ho quinolone nao"))
era = np.where(cu_mask, "2015-2016", "2017-2022")
print(pd.crosstab(pd.Series(lop[nal], name="co che"), pd.Series(era[nal], name="thoi ky"), margins=True).to_string())
print("  ti le khang NAL theo co che (ca cohort):")
for l_ in sorted(set(lop)):
    m_ = lop == l_
    print(f"    {l_}: {int((m_ & nal).sum())} tren {int(m_.sum())} = {(m_ & nal).sum() / m_.sum():.4f}")
cho_np = s.cho.to_numpy()
for ten, m_ in (("nhom cho ca cohort", cho_np), ("nhom cho 2015-2016", cho_np & cu_mask)):
    n_ = int(m_.sum())
    r1 = int((m_ & nal & dbd).sum()); r2 = int((m_ & nal & pmq).sum()); r3 = int((m_ & nal & ~dbd & ~pmq).sum())
    print(f"  {ten} ({n_} bo gen): khang NAL do dot bien diem {r1}, chi qnr/oqx {r2}, khong ho quinolone nao {r3}"
          f" | q chi tinh dot bien diem = {r1 / n_:.4f} -> P(k={k}) = {pmf(k, nZ, r1 / n_):.4f}, "
          f"LR = {pmf(k, nZ, r1 / n_) / p_mp:.4f}")
print("  (qnr va oqx la gene thu nhan, thuong nam tren plasmid: phan khang NAL do chung KHONG thuoc loai")
print("   'khong mat theo plasmid' ma ban chot truoc gia dinh cho ca thuoc)")

print("\n-- H13. 11 bo gen co kieu hinh chi mot chu Nal")
print(s.loc[chi_nal, ["Specimen ID", "year", "k300", "Resistance Determinants", "Predictive Resistance Pattern",
                      "n_ho"]].assign(ho_quinolone=[" ".join(h for h in NAL_LUAT + ["gyrB"] if F.at[g, h] > 0) or "-"
                                                    for g in s.index[chi_nal]],
                                      luat=np.where(luat[chi_nal], "bat", "bo sot"))
      .sort_values(["year", "Specimen ID"]).to_string(index=False))

print("\n-- H14. muc nen b theo thoi ky; Fisher cho su don vao 2015-2016")
nen_np = nen.to_numpy()
b_era = {}
for ten, m_ in (("2015-2016", cu_mask), ("2017-2022", ~cu_mask)):
    n_ = int((nen_np & m_).sum()); r_ = int((nen_np & m_ & nal).sum())
    lo_, hi_ = wilson(r_, n_)
    b_era[ten] = (r_, n_)
    print(f"  b {ten}: {r_} tren {n_} = {r_ / n_:.6f} [{lo_:.6f}; {hi_:.6f}]")
print(f"  Fisher hai phia, muc nen theo thoi ky: p = "
      f"{fisher_exact([[b_era['2015-2016'][0], b_era['2015-2016'][1] - b_era['2015-2016'][0]], [b_era['2017-2022'][0], b_era['2017-2022'][1] - b_era['2017-2022'][0]]])[1]:.4f}")
b_cu = b_era["2015-2016"][0] / b_era["2015-2016"][1]
print(f"  LR neu dung muc nen cua chinh 2015-2016 (b = {b_cu:.6f}): q_cu -> {p_qt_cu / pmf(k, nZ, b_cu):.4f}, "
      f"q_tat -> {p_qt_tat / pmf(k, nZ, b_cu):.4f}")
a_ = int((trong & cu_mask).sum()); b2_ = int((nal & luat & cu_mask).sum())
c_ = int((trong & ~cu_mask).sum()); d_ = int((nal & luat & ~cu_mask).sum())
print(f"  trong 28 bo gen khang NAL, (bo sot, bat) x (2015-2016, 2017-2022) = [[{a_}, {b2_}], [{c_}, {d_}]] -> "
      f"Fisher hai phia p = {fisher_exact([[a_, b2_], [c_, d_]])[1]:.4f}")
a_ = int((trong & cu_mask).sum()); c_ = int((trong & ~cu_mask).sum())
print(f"  tren ca cohort, (khang NAL trong gene, con lai) x thoi ky = [[{a_}, {int(cu_mask.sum()) - a_}], "
      f"[{c_}, {int((~cu_mask).sum()) - c_}]] -> Fisher hai phia p = "
      f"{fisher_exact([[a_, int(cu_mask.sum()) - a_], [c_, int((~cu_mask).sum()) - c_]])[1]:.4f}")
print(f"  de so: S20 theo thoi ky {int((s.S20.to_numpy() & cu_mask).sum())} tren {nS20} o 2015-2016; "
      f"Z {int((s.Z.to_numpy() & cu_mask).sum())} tren {nZ}")

print("\n-- H15. nam 2020 co 0 bo gen khang NAL (khong o cuoi nen G0 khong xet): co dau hieu khong do khong")
m20 = (s.year == 2020).to_numpy()
p_ngoai = float(nal[~m20].mean())
print(f"  2020: {int(m20.sum())} bo gen, khang NAL {int((nal & m20).sum())}; cac nam khac {int(nal[~m20].sum())}/"
      f"{int((~m20).sum())} = {p_ngoai:.4f} -> P(0 trong {int(m20.sum())} | ti le ay) = {(1 - p_ngoai) ** int(m20.sum()):.4f}")
kv = 0.0; p0 = 1.0
for l_ in sorted(set(lop)):
    m_ = lop == l_
    r_ = float((m_ & ~m20 & nal).sum() / max(int((m_ & ~m20).sum()), 1))
    n_ = int((m_ & m20).sum())
    kv += n_ * r_; p0 *= (1 - r_) ** n_
    print(f"    {l_}: 2020 co {n_} bo gen; ti le khang NAL cua lop nay o cac nam khac {r_:.4f}")
print(f"  ky vong so bo gen khang NAL nam 2020 theo kieu gene: {kv:.3f}; P(0) = {p0:.4f}")
n_ = int((cho_np & ~m20).sum()); r_ = int((cho_np & ~m20 & nal).sum())
nb_ = int((nen_np & ~m20).sum()); rb_ = int((nen_np & ~m20 & nal).sum())
print(f"  neu bo han 2020: q_tat = {r_}/{n_} = {r_ / n_:.4f}, b = {rb_}/{nb_} = {rb_ / nb_:.6f}, q_cu va k khong doi -> "
      f"LR(q_cu) = {p_qt_cu / pmf(k, nZ, rb_ / nb_):.4f}, LR(q_tat) = {pmf(k, nZ, r_ / n_) / pmf(k, nZ, rb_ / nb_):.4f}")
print("  theo nam: so bo gen mang qnr, so bo gen luat NAL duong, so bo gen khang NAL trong gene:")
print(pd.DataFrame({"mang_qnr": (F.qnr > 0).groupby(s.year).sum(),
                    "luat_NAL_duong": pd.Series(luat, index=s.index).groupby(s.year).sum(),
                    "khang_NAL_trong_gene": pd.Series(trong, index=s.index).groupby(s.year).sum()}).astype(int).T.to_string())
print("  token theo nam (kieu hinh):")
print(pd.DataFrame({t_: cot_bool(s.tok, lambda v, t_=t_: t_ in v) for t_ in ["Nal", "Cip", "A", "T", "S", "Gen", "Cot"]},
                   index=s.index).groupby(s.year).sum().T.to_string())

print("\n-- H16. ma tran ho (AMRFinderPlus cua NCBI) so voi cot determinant cua NARMS")
tu_det = cot_bool(s_all["Resistance Determinants"], lambda x: co_tien_to(tach_det(x), ["qnr"]))
tu_ho = (F_all.qnr > 0).to_numpy()
print("  bo gen lech o qnr:")
print(s_all.loc[tu_det != tu_ho, ["Specimen ID", "Data Year", "Resistance Pattern", "Resistance Determinants",
                                  "Predictive Resistance Pattern"]].to_string(index=False))
nodet_all = cot_bool(s_all["Resistance Determinants"], lambda x: x.startswith("No "))
print("  bang cheo (mang 0 tren 30 ho) x (cot determinant ghi 'No determinants detected'):")
print(pd.crosstab(pd.Series((F_all.sum(axis=1) == 0).to_numpy(), name="0 ho"),
                  pd.Series(nodet_all, name="No determinants")).to_string())

print("\n-- H17. bay bo gen khang NAL trong gene co bat dong chieu nguoc lai khong (co gene ma kieu hinh nhay)")
g_c = cot_bool(s.det, lambda t: co_tien_to(t, ["floR", "cmlA", "catA"]))
g_su = cot_bool(s.det, lambda t: co_tien_to(t, ["sul"]))
g_t = cot_bool(s.det, lambda t: co_tien_to(t, ["tet("]))
g_gen = cot_bool(s.det, lambda t: co_tien_to(t, ["aac(3)", "ant(2'')"]))
g_cot = cot_bool(s.det, lambda t: co_tien_to(t, ["dfrA"]))
fp6 = pd.DataFrame(index=s.index)
fp6["BL"] = (g_amp & ~ampR) | (g_axo & ~axoR)
fp6["C"] = g_c & ~Rm.CHL.to_numpy()
fp6["Su"] = g_su & ~Rm.FIS.to_numpy()
fp6["T"] = g_t & ~Rm.TET.to_numpy()
fp6["Gen"] = g_gen & ~cot_bool(s.tok, lambda t: "Gen" in t)
fp6["Cot"] = g_cot & ~cot_bool(s.tok, lambda t: "Cot" in t)
print(f"  ca cohort: {int((fp6.sum(axis=1) > 0).sum())} bo gen co it nhat mot o 'co gene ma nhay' (sau lop), "
      f"{int(((fp6.sum(axis=1) > 0) & (s.nFN > 0)).sum())} trong do cung thuoc S20")
for g in T:
    print(f"    {s.at[g, 'Specimen ID']}: kieu hinh {s.at[g, 'Resistance Pattern']} | determinant "
          f"{s.at[g, 'Resistance Determinants'].strip()} | lop thieu gene (sau lop): {s.at[g, 'FNset'] or '-'} | "
          f"lop co gene ma nhay: {' '.join(c for c in fp6.columns if fp6.at[g, c]) or '-'}")
print(f"  so bo gen trong bay bo gen ay co o 'co gene ma nhay': {int((fp6.loc[T].sum(axis=1) > 0).sum())} tren {nT}")

print("\nXONG.")
