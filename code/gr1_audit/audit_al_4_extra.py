"""Kiem toan dot AL, phan 4: cac phep kiem bo sung sau khi da thay ket qua phan 1 toi 3.

  /c/Python313/python.exe code/gr1_audit/audit_al_4_extra.py > results/gr1_audit_20261208/al_4_extra_console.txt

(1) 93 bo gen mang mot minh gyrA co nhan CIP = 0: chung co khang nalidixic acid khong (dau hieu cua dot
    bien QRDR that), allele gyrA nao, va mo hinh MIC cua chinh co so du lieu doan MIC bao nhieu.
(2) 24 bo gen mang mot minh ant: tung bo gen, MIC gentamicin, nguon nhan, BioSample.
(3) Ket luan AL2 / AL5 co dua vao CIP khong: tinh lai sau khi bo han thuoc CIP ra khoi phep cham.
(4) Hai o CIP ma nhan dung lai tu ban ghi lab lech voi bang nhan.
(5) Con so '33 lan bao nham' va ty le bo sot CIP theo o khang.
"""
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

import audit_al_lib as L
from audit_al_lib import (BON, GOC, MI, MX, NB, NB_ROWS, NG, SUA, SV, THO, THUOC, cham, do_dm, dong_khac,
                          lay, loso, nguon, nhan, nhan_nb, sv, tieu_de)

L.utf8()
ROOT, OUT = L.ROOT, L.OUT
LIET_CIP = set(GOC["CIP"])
raw = pd.read_csv(ROOT / "results/gr1_evidence_20261129/external_amr_raw.csv", dtype=str)
raw["mic"] = pd.to_numeric(raw.measurement_value, errors="coerce")

# ------------------------------------------------------------------ (1)
tieu_de("(1) 93 BO GEN MANG MOT MINH gyrA, NHAN CIP = 0")
g93 = [k for k in NG if k in nhan["CIP"] and "gyrA" in MX[k] and not (MX[k] & (LIET_CIP - {"gyrA"}))]
print("so bo gen:", len(g93), "| nhan CIP:", dict(Counter(nhan["CIP"][k] for k in g93)))
print("nhan NAL cua chung:", dict(Counter(nhan["NAL"].get(k, "khong nhan") for k in g93)),
      "| nguon nhan NAL:", dict(Counter(nguon["NAL"].get(k, "-") for k in g93)))
al = Counter(a for k in g93 for a in THO["external"][k]["allele"] if a.lower().startswith("gyra"))
print("allele gyrA (AMRFinderPlus):", dict(al))
cm = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence == "Computational Method") & raw.genome_id.isin(g93)]
pm = cm[cm.mic.notna()].groupby("genome_id").mic.median()
ps = cm[cm.resistant_phenotype.notna()].groupby("genome_id").resistant_phenotype.agg(lambda x: "/".join(sorted(set(x))))
print("mo hinh MIC cua co so du lieu (Computational Method) doan cho 93 bo gen ay:",
      dict(sorted(Counter(pm.reindex(g93).round(5).fillna(-1)).items())))
print("   trong do MIC doan >= 0,12 (tuc muc I tro len theo CLSI Salmonella):", int((pm.reindex(g93) >= 0.12).sum()), "tren", int(pm.reindex(g93).notna().sum()))
print("   va mo hinh SIR cua co so du lieu goi chung la:", dict(Counter(ps.reindex(g93).fillna("-"))))
lab_cip = raw[(raw.antibiotic == "ciprofloxacin") & (raw.evidence == "Laboratory Method")]
t = lab_cip[lab_cip.genome_id.isin(g93) & lab_cip.resistant_phenotype.notna()]
print("ban ghi lab mang kieu hinh cua 93 bo gen ay:")
print(t.groupby([t.laboratory_typing_method.fillna("-"), t.testing_standard.fillna("-"), t.testing_standard_year.fillna("-"),
                 t.measurement_value.fillna("khong co gia tri"), t.resistant_phenotype]).size().to_string())
print("theo serovar va nam:", dict(Counter((sv[k], L.bang_meta[k]["year"]) for k in g93).most_common(12)))
# moi bo gen mang gyrA trong cohort, co nhan NAL
gall = [k for k in NG if "gyrA" in MX[k]]
print(f"moi bo gen mang gyrA: {len(gall)}; nhan NAL: {dict(Counter(nhan['NAL'].get(k, 'khong nhan') for k in gall))}")

# ------------------------------------------------------------------ (2)
tieu_de("(2) 24 BO GEN MANG MOT MINH ant (ant(2'')-Ia), TUNG BO GEN")
liet = set(GOC["GEN"])
don = [k for k in NG if k in nhan["GEN"] and "ant" in MX[k] and not (MX[k] & liet)]
gl = raw[(raw.antibiotic == "gentamicin") & (raw.evidence == "Laboratory Method")]
for k in sorted(don, key=lambda x: (sv[x], THO["external"][x]["biosample"])):
    rr = gl[gl.genome_id == k]
    rec = "; ".join(f"{a}|{s_ if isinstance(s_, str) else '='}{v}|{p}" for a, s_, v, p in
                    zip(rr.laboratory_typing_method, rr.measurement_sign, rr.measurement_value, rr.resistant_phenotype))
    print(f"  {k:12s} {sv[k]:10s} {THO['external'][k]['biosample']} nam {L.bang_meta[k]['year']:5s} nhan {nhan['GEN'][k]} nguon {nguon['GEN'][k]:9s} | {rec}")
bs = defaultdict(list)
for k in don:
    bs[THO["external"][k]["biosample"]].append(k)
print("theo chung (BioSample):", len(bs), "| chung xuat hien 2 lan:", {b: ks for b, ks in bs.items() if len(ks) > 1})
print("  CLSI gentamicin: S <= 4, I = 8, R >= 16. Trong 21 o khang cua tap don, MIC dung bang 16 (gia tri R thap nhat):",
      sum(1 for k in don if nhan["GEN"][k] == 1 and ((gl[gl.genome_id == k].mic == 16)
                                                      & (gl[gl.genome_id == k].measurement_sign.fillna("=") == "=")).any()),
      "tren", sum(nhan["GEN"][k] for k in don), "o (theo khoa)")

# ------------------------------------------------------------------ (3)
tieu_de("(3) BO HAN THUOC CIP RA KHOI PHEP CHAM: AL2 / AL5 CO CON DUNG KHONG")
dm_tm, dong, g, h = L.LOSO_GOC
hang = []
for s_ in SV:
    te = [k for k in NG if sv[k] == s_]
    tr = [k for k in NG if sv[k] != s_]
    _, bo, them = do_dm(tr, nhan, MX, GOC)
    dm_s = L.sua_dm(GOC, bo, them)
    r = dict(serovar=s_)
    for ten, dm in (("goc", GOC), ("boS", dm_s), ("tm", SUA)):
        t_, th = cham(te, nhan, MX, dm)
        r[f"sai_{ten}"] = t_["sai"] - th["CIP"]["FN"] - th["CIP"]["FP"]
        r[f"FN_{ten}"] = t_["FN"] - th["CIP"]["FN"]
        r[f"cip_{ten}"] = th["CIP"]["FN"] + th["CIP"]["FP"]
    hang.append(r)
G = {c: sum(r[c] for r in hang) for c in hang[0] if c != "serovar"}
print("  o sai KHONG tinh CIP: goc", G["sai_goc"], "| bo serovar", G["sai_boS"], "| trong mau", G["sai_tm"],
      f"| lay lai {G['sai_goc'] - G['sai_boS']}/{G['sai_goc'] - G['sai_tm']} = {100 * (G['sai_goc'] - G['sai_boS']) / (G['sai_goc'] - G['sai_tm']):.1f} phan tram")
print("  o sai rieng CIP: goc", G["cip_goc"], "| bo serovar", G["cip_boS"], "| trong mau", G["cip_tm"],
      f"-> CIP chiem {G['cip_goc'] - G['cip_boS']} tren 414 o cai thien ngoai mau = {100 * (G['cip_goc'] - G['cip_boS']) / 414:.1f} phan tram")
print("  serovar te hon goc khi khong tinh CIP:", [r["serovar"] for r in hang if r["sai_boS"] > r["sai_goc"]])
for r in hang:
    print(f"     {r['serovar']:12s} khong CIP: goc {r['sai_goc']:3d} | bo serovar {r['sai_boS']:3d} | trong mau {r['sai_tm']:3d} || rieng CIP: {r['cip_goc']:2d} | {r['cip_boS']:2d} | {r['cip_tm']:2d}")

# ------------------------------------------------------------------ (4)
tieu_de("(4) HAI O CIP MA NHAN DUNG LAI TU BAN GHI 'Laboratory Method' LECH VOI BANG NHAN")
ph = defaultdict(set)
for gid, p in zip(lab_cip.genome_id, lab_cip.resistant_phenotype):
    if isinstance(p, str):
        ph[gid].add(p)
for k in NG:
    s2 = ph.get(k, set()) & {"Susceptible", "Resistant"}
    mine = (1 if "Resistant" in s2 else 0) if len(s2) == 1 else None
    tab = nhan["CIP"].get(k)
    if mine != tab:
        rr = raw[(raw.antibiotic == "ciprofloxacin") & (raw.genome_id == k)]
        print(f"  {k} ({sv[k]}): bang nhan {tab} | tu ban ghi lab {mine} | ho CIP {sorted(MX[k] & LIET_CIP)}")
        print(rr[["evidence", "laboratory_typing_method", "testing_standard", "measurement_sign", "measurement_value",
                  "resistant_phenotype"]].to_string(index=False))

# ------------------------------------------------------------------ (5)
tieu_de("(5) GIA CUA DONG qnr, VIET LAI THEO TY LE")
SUA_Q = {d: list(v) for d, v in SUA.items()}
SUA_Q["CIP"].remove("qnr")
tong_fp_truoc = tong_fp_sau = tong_fn_truoc = tong_fn_sau = tong_R = 0
for ten, keys, nh, mg in (("ngoai", NG, nhan, MX), ("noi bo", NB, nhan_nb, MI)):
    _, a = cham(keys, nh, mg, SUA, thuoc=["CIP"])
    _, b = cham(keys, nh, mg, SUA_Q, thuoc=["CIP"])
    print(f"  {ten}: o khang {a['CIP']['R']}; giu qnr bat {a['CIP']['TP']}/{a['CIP']['R']}; bo qnr bat {b['CIP']['TP']}/{b['CIP']['R']}"
          f" | bao nham {a['CIP']['FP']} -> {b['CIP']['FP']}")
    tong_fp_truoc += a["CIP"]["FP"]; tong_fp_sau += b["CIP"]["FP"]
    tong_fn_truoc += a["CIP"]["FN"]; tong_fn_sau += b["CIP"]["FN"]; tong_R += a["CIP"]["R"]
print(f"  hai cohort gop: bao nham {tong_fp_truoc} -> {tong_fp_sau} (bot {tong_fp_truoc - tong_fp_sau}, tai lieu viet 'doi 33 lan bao nham');"
      f" bo sot {tong_fn_truoc} -> {tong_fn_sau} tren {tong_R} o khang (do nhay {tong_R - tong_fn_truoc}/{tong_R} -> {tong_R - tong_fn_sau}/{tong_R})")
print("\nXONG PHAN 4")
