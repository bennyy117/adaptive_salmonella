"""Kiem toan dot AL, phan 3: muc trung gian (I) va nhan CIP, o ca hai cohort; dong ant o muc allele.

  /c/Python313/python.exe code/gr1_audit/audit_al_3_cip.py > results/gr1_audit_20261208/al_3_cip_console.txt

(I)   Noi bo: token trong 'Resistance Pattern' la R hay la I/R? Doi chieu voi 7 thuoc co cot Concl.
      Roi xem 29 bo gen mang mot minh qnr: NARMS tu du doan gi cho chung.
(II)  Ngoai: 694 nhan CIP den tu dau, MIC do that noi gi ve bo gen mang gyrA / qnr, va phep do cho CIP
      ra sao neu ap chinh bang CLSI cua du an (S <= 0,06; R >= 1; I bo) nhu da lam cho 8 thuoc kia.
(III) 157 bo gen co nhan nhung khong noi duoc vao ma tran ho: mat bao nhieu o khang CIP.
(IV)  Dong ant vao GEN o muc allele, ngoai va noi bo.
(V)   Cac cap sat nguong cua phep do.
"""
import csv
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

import audit_al_lib as L
from audit_al_lib import (BON, GOC, MI, MX, NB, NB_ROWS, NG, SUA, SV, THO, THUOC, TOK, cham, do_dm,
                          dong_khac, lay, nguon, nhan, nhan_nb, sua_dm, sv, tieu_de)

L.utf8()
ROOT, OUT = L.ROOT, L.OUT
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.max_rows", 400)
SUA_Q = {d: list(v) for d, v in SUA.items()}
SUA_Q["CIP"].remove("qnr")
LIET_CIP = set(GOC["CIP"])

# ------------------------------------------------------------------ (I) noi bo
tieu_de("(I) NOI BO: TOKEN KIEU HINH LA 'R' HAY LA 'I/R'")
TOKEN = {"AMP": "A", "AUG": "Au", "AXO": "Cx", "CHL": "C", "FIS": "Su", "FOX": "Fox", "TET": "T"}
tong = Counter()
for d, t in TOKEN.items():
    c = Counter((NB_ROWS[k][f"{d} Concl"], t in TOK[k]) for k in NB)
    print(f"  {d} (token {t:3s}): R co token {c[('R', True)]:4d}, R khong token {c[('R', False)]}, "
          f"I co token {c[('I', True)]}, I khong token {c[('I', False)]:3d}, S co token {c[('S', True)]}, S khong token {c[('S', False)]}")
    for kk, v in c.items():
        tong[kk] += v
print(f"  gop 7 thuoc: R co token {tong[('R', True)]}, R khong token {tong[('R', False)]}, I co token {tong[('I', True)]}, "
      f"I khong token {tong[('I', False)]}, S co token {tong[('S', True)]}")
print("  -> token xuat hien DUNG khi Concl = R. 91 o I khong o nao co token. Vay token 'Cip' = R (MIC >= 1), va moi")
print("     bo gen CIP muc I (0,12 toi 0,5) roi vao nhan 0. Nhan CIP / NAL / GEN noi bo khong co o trong nao:")
print("     so o co nhan:", {d: len(nhan_nb[d]) for d in ("CIP", "NAL", "GEN")}, "tren 1167; trong khi 7 thuoc co MIC bo",
      sum(1 for d in TOKEN for k in NB if NB_ROWS[k][f"{d} Concl"] == "I"), "o I.")
print("     (cat.load_internal dong 72 ghi 'I bo, nhu cohort ngoai' cho 7 thuoc; dong 73-74 gan 0 cho moi bo gen khong co token.)")


def du_doan(k):
    x = NB_ROWS[k]["Predictive Resistance Pattern"]
    return [] if (not x or x.startswith("No ")) else re.findall(r"Cip\(I/R\)|[A-Z][a-z]*", x)


pCip = {k: "Cip(I/R)" in du_doan(k) for k in NB}
print(f"\n  cot 'Predictive Resistance Pattern' cua NARMS ghi Cip(I/R) o {sum(pCip.values())} bo gen; token kieu hinh 'Cip' o "
      f"{sum(nhan_nb['CIP'].values())} bo gen")
print("  bang cheo (NARMS du doan Cip(I/R)) x (token Cip) x (token Nal):",
      dict(Counter((pCip[k], bool(nhan_nb["CIP"][k]), bool(nhan_nb["NAL"][k])) for k in NB)))
khac = LIET_CIP - {"qnr"}
qsolo = [k for k in NB if "qnr" in MI[k] and not (MI[k] & khac)]
print(f"\n  {len(qsolo)} bo gen noi bo mang mot minh qnr (tap don cua qnr/CIP):")
print(f"     token Cip (R): {sum(nhan_nb['CIP'][k] for k in qsolo)} | NARMS du doan Cip(I/R): {sum(pCip[k] for k in qsolo)}"
      f" | token Nal (R): {sum(nhan_nb['NAL'][k] for k in qsolo)}")
al = Counter(a for k in qsolo for a in THO["internal"][k]["allele"] if a.lower().startswith("qnr"))
print("     allele qnr:", dict(al))
for k in qsolo:
    r = NB_ROWS[k]
    print(f"       {r['Specimen ID']:12s} {r['Data Year']:5s} kieu hinh {r['Resistance Pattern']:24s} du doan NARMS {r['Predictive Resistance Pattern']:34s}"
          f" qnr: {[a for a in THO['internal'][k]['allele'] if a.lower().startswith('qnr')]}")
gsolo = [k for k in NB if "gyrA" in MI[k] and not (MI[k] & (LIET_CIP - {"gyrA"}))]
print(f"  {len(gsolo)} bo gen noi bo mang mot minh gyrA: token Cip {sum(nhan_nb['CIP'][k] for k in gsolo)}, "
      f"NARMS du doan Cip(I/R) {sum(pCip[k] for k in gsolo)}, token Nal {sum(nhan_nb['NAL'][k] for k in gsolo)}")
print("  -> khong co MIC CIP noi bo (source_samples.csv chi co Rslt cho 7 thuoc), nen KHONG tach duoc I voi S o day.")
print("     Neu coi cac bo gen NARMS du doan Cip(I/R) ma khong co token Cip la I va bo chung nhu 7 thuoc kia:")
nh2 = {d: dict(v) for d, v in nhan_nb.items()}
for k in NB:
    if pCip[k] and not nhan_nb["CIP"][k]:
        del nh2["CIP"][k]
b2, bo2, them2 = do_dm(NB, nh2, MI, GOC, thuoc=["CIP"])
r = lay(b2, "CIP", "qnr")
print(f"     qnr/CIP: n_don {r['n_don'] if r else 0}, R_don {r['R_don'] if r else 0} -> de nghi bo: {('CIP', 'qnr') in bo2}"
      f" | o CIP con nhan {len(nh2['CIP'])}, khang {sum(nh2['CIP'].values())}")
for ten, dm in (("giu qnr", SUA), ("bo qnr", SUA_Q)):
    _, t = cham(NB, nh2, MI, dm, thuoc=["CIP"])
    print(f"     {ten}: bo sot {t['CIP']['FN']}, bao nham {t['CIP']['FP']}")

# ------------------------------------------------------------------ (II) ngoai
tieu_de("(II) NGOAI: 694 NHAN CIP DEN TU DAU, VA MIC DO THAT NOI GI")
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
c = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence == "Laboratory Method")].copy()
c["mic"] = pd.to_numeric(c.measurement_value, errors="coerce")
c["sign"] = c.measurement_sign.fillna("=")
print(f"ban ghi lab cua ciprofloxacin: {len(c)} | co kieu hinh ghi san: {int(c.resistant_phenotype.notna().sum())} "
      f"| co MIC mg/L: {int((c.mic.notna() & (c.measurement_unit == 'mg/L')).sum())}")


def lop_clsi(sign, mic, smax=0.06, rmin=1.0):
    lo = mic * 2 if sign == ">" else (0.0 if sign in ("<=", "<") else mic)
    hi = np.inf if sign in (">", ">=") else (mic / 2 if sign == "<" else mic)
    if lo >= rmin:
        return "R"
    if hi <= smax:
        return "S"
    if lo > smax and hi < rmin:
        return "I"
    return "?"


# (1) dung lai nhan kieu_hinh tu ban ghi tho, doi chieu voi bang nhan
ph = defaultdict(set)
for g, p in zip(c.genome_id, c.resistant_phenotype):
    if isinstance(p, str):
        ph[g].add(p)
kh = {}
for g, s_ in ph.items():
    s2 = s_ & {"Susceptible", "Resistant"}
    if len(s2) == 1:
        kh[g] = 1 if "Resistant" in s2 else 0
lech = sum(1 for k in NG if (k in nhan["CIP"]) != (k in kh) or (k in kh and kh[k] != nhan["CIP"][k]))
print(f"nhan CIP dung lai tu cot resistant_phenotype cua ban ghi lab: {sum(1 for k in NG if k in kh)} bo gen trong cohort; "
      f"lech voi bang nhan: {lech} o  (=> 694 nhan CIP deu la kieu hinh nguoi nop ghi, khong o nao la MIC xep theo CLSI)")
cl = c[c.genome_id.isin([k for k in NG if k in nhan["CIP"]]) & c.resistant_phenotype.notna()]
print("phuong phap dang sau 694 o co nhan (ban ghi co kieu hinh):")
print(cl.groupby([cl.laboratory_typing_method.fillna("-"), cl.testing_standard.fillna("-"),
                  cl.testing_standard_year.fillna("-"), cl.mic.notna().map({True: "co gia tri MIC", False: "khong co gia tri"}),
                  cl.resistant_phenotype]).size().to_string())

# (2) lop CLSI cua MIC do that, theo bo gen
m = c[c.mic.notna() & (c.measurement_unit == "mg/L")].copy()
m["lop"] = [lop_clsi(s_, v) for s_, v in zip(m.sign, m.mic)]
lop_g = m.groupby("genome_id").lop.agg(lambda x: x.iloc[0] if x.nunique() == 1 else "xung dot").to_dict()
mic_g = m.groupby("genome_id").mic.median().to_dict()
co_mic = [k for k in NG if k in lop_g]
print(f"\nbo gen trong cohort co MIC CIP do that: {len(co_mic)} | lop CLSI: {dict(Counter(lop_g[k] for k in co_mic))}")


def nhom_gen(k):
    h = MX[k] & LIET_CIP
    return "khong ho nao" if not h else "+".join(sorted(h))


bang = defaultdict(Counter)
for k in co_mic:
    bang[nhom_gen(k)][lop_g[k]] += 1
print("lop CLSI cua MIC do that, theo to hop ho duoc liet cho CIP (toan bo bo gen co MIC, co nhan hay khong):")
for g in sorted(bang, key=lambda x: -sum(bang[x].values())):
    t = bang[g]
    print(f"   {g:14s}: n {sum(t.values()):5d} | S {t['S']:5d} | I {t['I']:3d} | R {t['R']:3d} | khac {t['?'] + t['xung dot']}")
print("gia tri MIC cua bo gen mang gyrA / qnr / parC (moi ban ghi lab co MIC):")
for f in ("gyrA", "qnr", "parC"):
    ks = [k for k in co_mic if f in MX[k]]
    print(f"   {f}: {len(ks)} bo gen | MIC (trung vi theo bo gen): {dict(sorted(Counter(mic_g[k] for k in ks).items()))}")

# (3) o co nhan ma cung co MIC: nguoi nop ghi gi, CLSI noi gi
print("\no CIP co nhan VA co MIC do that: kieu hinh ghi san x lop CLSI x to hop ho")
cc = Counter((nhan["CIP"][k], lop_g[k], nhom_gen(k)) for k in co_mic if k in nhan["CIP"])
for kk, v in sorted(cc.items()):
    print(f"   nhan {kk[0]} | CLSI {kk[1]} | {kk[2]:14s}: {v}")
fa = [k for k in NG if k in nhan["CIP"] and nhan["CIP"][k] == 0 and (MX[k] & LIET_CIP)]
print(f"97 o bao nham cua danh muc goc: co MIC do that {sum(1 for k in fa if k in lop_g)}; lop CLSI cua chung: "
      f"{dict(Counter(lop_g[k] for k in fa if k in lop_g))}; khong co gia tri MIC nao: {sum(1 for k in fa if k not in lop_g)}")
fa4 = [k for k in fa if "qnr" in MX[k]]
for k in fa4:
    rr = c[c.genome_id == k]
    print(f"   o bao nham qnr {k:12s} {sv[k]:11s}: " + "; ".join(
        f"{a}/{b}/{y_}/MIC {v}/{p}" for a, b, y_, v, p in zip(rr.laboratory_typing_method, rr.testing_standard,
                                                             rr.testing_standard_year, rr.measurement_value, rr.resistant_phenotype)))

# (4) phep do cho CIP duoi cac cach dung nhan
print("\nphep do va gia cua dong qnr cho CIP, duoi cac cach dung nhan (chi thuoc CIP, cohort ngoai 2518 bo gen):")
bien = {}
bien["V0 nhu tai lieu: chi kieu hinh ghi san"] = dict(nhan["CIP"])
v1 = dict(nhan["CIP"])
for k in co_mic:
    if k not in v1 and lop_g[k] in ("S", "R"):
        v1[k] = int(lop_g[k] == "R")
bien["V1 quy tac cua du an cho 8 thuoc kia: kieu hinh truoc, thieu thi MIC theo CLSI, I bo"] = v1
bien["V2 chi MIC theo CLSI, I bo"] = {k: int(lop_g[k] == "R") for k in co_mic if lop_g[k] in ("S", "R")}
v3 = {k: int(lop_g[k] == "R") for k in co_mic if lop_g[k] in ("S", "R")}
for k, y in nhan["CIP"].items():
    if k not in lop_g:
        v3[k] = y
bien["V3 MIC theo CLSI truoc (I bo), thieu MIC thi kieu hinh ghi san"] = v3
bien["V4 chi MIC, I tinh la NHAY (cach nhan ghi san dang lam)"] = {k: int(lop_g[k] == "R") for k in co_mic if lop_g[k] in ("S", "I", "R")}
bien["V5 chi MIC, I tinh la KHANG (khong nhay, DSC)"] = {k: int(lop_g[k] in ("I", "R")) for k in co_mic if lop_g[k] in ("S", "I", "R")}
ghi = []
for ten, nh_cip in bien.items():
    nh = {d: {} for d in THUOC}
    nh["CIP"] = nh_cip
    b, bo, them = do_dm(NG, nh, MX, GOC, thuoc=["CIP"])
    print(f"-- {ten}: {len(nh_cip)} o, {sum(nh_cip.values())} khang")
    row = dict(bien_the=ten, n=len(nh_cip), R=sum(nh_cip.values()))
    for f in ("gyrA", "qnr"):
        r = lay(b, "CIP", f)
        if r:
            print(f"     tap don {f}: n_don {r['n_don']:3d}, R_don {r['R_don']:2d}, p_don {r['p_don']:.3f} -> phep do de nghi bo: {('CIP', f) in bo}")
            row.update({f"{f}_n_don": r["n_don"], f"{f}_R_don": r["R_don"], f"{f}_bo": ("CIP", f) in bo})
        else:
            print(f"     tap don {f}: rong")
            row.update({f"{f}_n_don": 0, f"{f}_R_don": 0, f"{f}_bo": False})
    for tdm, dm in (("goc", GOC), ("sua (bo gyrA)", SUA), ("sua va bo qnr", SUA_Q)):
        _, t = cham(NG, nh, MX, dm, thuoc=["CIP"])
        print(f"     danh muc {tdm:14s}: bo sot {t['CIP']['FN']:2d} tren {t['CIP']['R']:2d} o khang, bao nham {t['CIP']['FP']:3d}")
        row.update({f"FN_{tdm}": t["CIP"]["FN"], f"FP_{tdm}": t["CIP"]["FP"]})
    ghi.append(row)
pd.DataFrame(ghi).to_csv(OUT / "al_3_cip_bien_the_nhan.csv", index=False)

# ------------------------------------------------------------------ (III) 157 bo gen roi khoi ma tran
tieu_de("(III) 157 BO GEN CO NHAN NHUNG KHONG CO TRONG MA TRAN HO THONG NHAT")
roi = sorted(set(L.bang_nhan) - set(MX))
print(f"bang nhan co {len(L.bang_nhan)} bo gen; ma tran ho thong nhat co {len(MX)}; roi {len(roi)}")
print("  theo serovar:", dict(Counter(L.bang_meta[k]["serovar"] for k in roi)))
print("  MLST nhieu nhat:", Counter(L.bang_meta[k]["mlst"].split(".")[-1] for k in roi).most_common(4))
for d in THUOC:
    a = [L.bang_nhan[k][d] for k in roi if L.bang_nhan[k][d] != ""]
    b_all = [L.bang_nhan[k][d] for k in L.bang_nhan if L.bang_nhan[k][d] != ""]
    print(f"  {d}: bang nhan day du {len(b_all):4d} o, {sum(v == '1.0' for v in b_all):3d} khang | trong 157 bo gen roi: "
          f"{len(a):3d} o, {sum(v == '1.0' for v in a):3d} khang | con lai trong cohort: {len(nhan[d]):4d} o, {sum(nhan[d].values()):3d} khang")
print("  -> CIP: 87 o khang trong bang nhan, 86 nam trong 157 bo gen roi; cohort phan tich chi con 1.")
det = pd.read_csv(ROOT / "results/seqgraph_data/external_determ.csv", dtype=str)
det = det.set_index(det.columns[0])
det = det.apply(pd.to_numeric, errors="coerce").fillna(0)
cq = ["gyrA", "parC", "qnrS", "Quinolone"]
print("  chu giai NDARO cu (external_determ.csv) cho 157 bo gen roi, nhan CIP x dau quinolone:")
t = Counter()
for k in roi:
    y = L.bang_nhan[k]["CIP"]
    if y == "":
        continue
    t[(int(float(y)), "+".join(q for q in cq if det.at[k, q] > 0) or "khong")] += 1
for kk, v in sorted(t.items()):
    print(f"     nhan CIP {kk[0]} | {kk[1]:22s}: {v}")
print("  luat CIP tren 104 o CIP cua 157 bo gen roi, theo chu giai NDARO cu (Quinolone va qnrS -> qnr nhu canon.canon):")
for ten, cols in (("goc: qnr, gyrA, parC", ["gyrA", "parC", "qnrS", "Quinolone"]),
                  ("sua: qnr, parC", ["parC", "qnrS", "Quinolone"]), ("sua va bo qnr: parC", ["parC"])):
    fn = fp = R = n = 0
    for k in roi:
        y = L.bang_nhan[k]["CIP"]
        if y == "":
            continue
        y = int(float(y)); g = any(det.at[k, q] > 0 for q in cols)
        n += 1; R += y; fn += int(y and not g); fp += int((not y) and g)
    print(f"     {ten:22s}: {n} o, {R} khang, bo sot {fn}, bao nham {fp}")
dong_y = sum(1 for k in NG if (det.at[k, "gyrA"] > 0) == ("gyrA" in MX[k]))
dong_p = sum(1 for k in NG if (det.at[k, "parC"] > 0) == ("parC" in MX[k]))
print(f"  (do tin cua chu giai cu: tren 2518 bo gen noi duoc, gyrA trung ma tran thong nhat {dong_y}/2518, parC {dong_p}/2518;"
      f" NDARO cu co gyrA {int((det.loc[NG, 'gyrA'] > 0).sum())} va parC {int((det.loc[NG, 'parC'] > 0).sum())}, thong nhat co "
      f"{sum('gyrA' in MX[k] for k in NG)} va {sum('parC' in MX[k] for k in NG)})")

# ------------------------------------------------------------------ (IV) ant o muc allele
tieu_de("(IV) DONG ant VAO GEN O MUC ALLELE")
for coh, keys, mg in (("ngoai", NG, MX), ("noi bo", NB, MI)):
    cnt = Counter(a.split("=")[0] for k in keys for a in THO["external" if coh == "ngoai" else "internal"][k]["allele"]
                  if a.lower().startswith("ant"))
    print(f"  allele ho ant o cohort {coh}: {dict(cnt)} | bo gen co cot ant = 1: {sum('ant' in mg[k] for k in keys)}")
liet = set(GOC["GEN"])
don = [k for k in NG if k in nhan["GEN"] and "ant" in MX[k] and not (MX[k] & liet)]
print("  24 bo gen ngoai mang mot minh ant: allele", dict(Counter(a for k in don for a in THO["external"][k]["allele"] if a.lower().startswith("ant"))))
g = raw[(raw.antibiotic == "gentamicin") & (raw.evidence == "Laboratory Method")].copy()
g["mic"] = pd.to_numeric(g.measurement_value, errors="coerce")
gm = g[g.mic.notna() & (g.measurement_unit == "mg/L")]
gmic = gm.groupby("genome_id").apply(lambda x: sorted(set(zip(x.measurement_sign.fillna("="), x.mic)))).to_dict()
print("     MIC gentamicin do that cua 24 bo gen ay (dau, gia tri) x nhan:",
      dict(Counter((str(gmic.get(k, "khong MIC")), nhan["GEN"][k]) for k in don)))
print("     theo BioSample:", len({THO['external'][k]['biosample'] for k in don}), "chung; Heidelberg:",
      [(k, THO["external"][k]["biosample"], nhan["GEN"][k], nguon["GEN"][k]) for k in don if sv[k] == "Heidelberg"])
don_nb = [k for k in NB if "ant" in MI[k] and not (MI[k] & liet)]
print(f"  {len(don_nb)} bo gen noi bo mang mot minh ant:")
for k in don_nb:
    r = NB_ROWS[k]
    print(f"     {r['Specimen ID']:12s} {r['Data Year']:5s} kieu hinh {r['Resistance Pattern']:18s} (token Gen: {'Gen' in TOK[k]}) "
          f"ant: {[a for a in THO['internal'][k]['allele'] if a.lower().startswith('ant')]} | du doan NARMS: {r['Predictive Resistance Pattern']}")
tat_nb = [k for k in NB if "ant" in MI[k]]
print(f"  moi bo gen noi bo mang ant: {len(tat_nb)}, token Gen {sum(nhan_nb['GEN'][k] for k in tat_nb)}; "
      f"theo (aac, aph, Gen): {dict(Counter((('aac' in MI[k]), ('aph' in MI[k]), nhan_nb['GEN'][k]) for k in tat_nb))}")
# Fisher chinh xac: ngoai (theo chung) so voi noi bo
from math import comb   # noqa: E402
bs_don = {}
for k in don:
    bs_don[THO["external"][k]["biosample"]] = nhan["GEN"][k]
a_R = sum(bs_don.values()); a_n = len(bs_don)
b_R = sum(nhan_nb["GEN"][k] for k in don_nb); b_n = len(don_nb)
N = a_n + b_n; Kr = a_R + b_R


def hyper(x):   # P(noi bo co dung x o khang)
    return comb(Kr, x) * comb(N - Kr, b_n - x) / comb(N, b_n)


p_obs = hyper(b_R)
p2 = sum(hyper(x) for x in range(0, min(b_n, Kr) + 1) if hyper(x) <= p_obs + 1e-12)
print(f"  ti le khang cua tap don ant: ngoai {a_R}/{a_n} chung ({a_R / a_n:.3f}), noi bo {b_R}/{b_n} ({b_R / max(b_n, 1):.3f}); "
      f"Fisher chinh xac hai phia p = {p2:.4f}")
print("  (nhan GEN noi bo la token 'Gen' = R; muc I roi vao nhan 0, nen 0/3 nghia la 'khong R', chua chac la nhay)")

# ------------------------------------------------------------------ (V) cap sat nguong
tieu_de("(V) CAC CAP SAT NGUONG CUA PHEP DO TREN TOAN BO COHORT NGOAI")
b, bo, them = do_dm(NG, nhan, MX, GOC)
print("  cap DANG trong danh muc, p_don <= 0,40, moi co tap don:")
for r in sorted([x for x in b if x["trong"] and x["p_don"] <= 0.40], key=lambda x: (x["thuoc"], x["ho"])):
    print(f"     {r['ho']:10s} {r['thuoc']}: n_don {r['n_don']:3d}, R_don {r['R_don']:3d}, p_don {r['p_don']:.3f}"
          f" {'<- de nghi bo' if (r['thuoc'], r['ho']) in bo else ''}")
print("  cap NGOAI danh muc, p_don >= 0,60, tap don tu 3:")
for r in sorted([x for x in b if (not x["trong"]) and x["p_don"] >= 0.60 and x["n_don"] >= 3], key=lambda x: (x["thuoc"], x["ho"])):
    print(f"     {r['ho']:10s} {r['thuoc']}: n_don {r['n_don']:3d}, R_don {r['R_don']:3d}, p_don {r['p_don']:.3f}, p_nen {r['p_nen']:.3f}"
          f" {'<- de nghi them' if (r['thuoc'], r['ho']) in them else ''}")
print("\nXONG PHAN 3")
