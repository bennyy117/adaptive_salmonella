"""Dem thu nam muoi mot: cham GL1 toi GL3 theo PREREGISTRATION_GL.md.

  /c/Python313/python.exe -P code/gr1_era/part_gl.py > results/csdl_sai_goi_20270108/part_gl_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/csdl_sai_goi_20270108"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}
V = pd.concat([pd.read_csv(OUT / "gl_chon.csv", dtype=str), pd.read_csv(OUT / "gl_chon_them.csv", dtype=str)]).drop_duplicates("genome_id")
A = pd.concat([pd.read_csv(OUT / "gl_bvbrc_amr.csv", dtype=str), pd.read_csv(OUT / "gl_bvbrc_amr_them.csv", dtype=str)])
for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
    if c not in A.columns:
        A[c] = None
A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()]


def goi(r):
    ph = str(r.resistant_phenotype).lower()
    if ph in ("resistant", "intermediate"):
        return 1
    if ph == "susceptible":
        return 0
    try:
        v = float(r.measurement_value)
    except (TypeError, ValueError):
        return None
    if str(r.measurement_sign) in ("<=", "<"):
        return 0
    return int(v * (2 if str(r.measurement_sign) == ">" else 1) >= NG[r.thuoc])


A["goi"] = [goi(r) for r in A.itertuples()]
kh = {}
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh.setdefault(g, {})[d] = v.pop()
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "gl_gene_tung").glob("*.csv"))])
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen)
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
gen_cua = {g: (x.ho.tolist(), x.lop.tolist()) for g, x in Gn.groupby("bo_gen")}


def luat(g):
    ten, lop = gen_cua.get(g, ([], []))
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if str(t).startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}


ENA292661 = set(pd.read_csv(ROOT / "results/lech_mot_20261229/fw_ena_prjna292661.tsv", sep="\t", dtype=str).run_accession)
rows = []
for r in V.itertuples():
    g = r.genome_id
    p = kh.get(g, {})
    du = g in da_tim and len(p) >= 5
    if not du:
        rows.append(dict(genome_id=g, nhom=r.nhom, du=False)); continue
    lu = luat(g)
    sai = [t for t in THUOC if t in p and lu[t] != p[t]]
    rows.append(dict(genome_id=g, nhom=r.nhom, du=True, bioproject=r.bioproject_accession, luot=r.luot, sv=r.sv, ss=r.ss,
                     co_o_sai=bool(sai), o_sai=len(sai), bao_nham=sum(1 for t in sai if lu[t] == 1), bo_sot=sum(1 for t in sai if lu[t] == 0),
                     du_an_su_co=(str(r.bioproject_accession) in ("PRJNA292661", "PRJNA284276", "PRJNA817369")) or (str(r.luot) in ENA292661)))
R = pd.DataFrame(rows)
R.to_csv(OUT / "gl_ket_qua_ban_ghi.csv", index=False)
D = R[R.du].copy()
# cot bool bi luu thanh object vi co dong du=False thieu gia tri; dau ~ tren object cho -1/-2, deu la that.
for _c in ("co_o_sai", "du_an_su_co"):
    D[_c] = D[_c].astype(bool)
print(f"du du lieu: trai {int((D.nhom == 'trai').sum())} tren {int((R.nhom == 'trai').sum())} | doi chung {int((D.nhom == 'doi_chung').sum())} tren {int((R.nhom == 'doi_chung').sum())}")


def so(df, ten):
    a = int(((df.nhom == "trai") & df.co_o_sai).sum()); b = int(((df.nhom == "trai") & ~df.co_o_sai).sum())
    c = int(((df.nhom == "doi_chung") & df.co_o_sai).sum()); d = int(((df.nhom == "doi_chung") & ~df.co_o_sai).sum())
    o, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"{ten}: trai co o sai {a}/{a + b} ({a / max(a + b, 1):.3f}) | doi chung {c}/{c + d} ({c / max(c + d, 1):.3f}) | OR {o:.2f} | p mot phia {p:.2e}")
    return a + b, c + d, o, p


kq = {}
nt, nd, o1, p1 = so(D, "GL1, moi ban ghi")
kq["GL1"] = "KHONG PHAI PHEP THU" if (nt < 150 or nd < 400) else ("DAT" if (o1 >= 2 and p1 < 0.01) else "TRUOT")
D2 = D[~D.du_an_su_co]
nt2, nd2, o2, p2 = so(D2, "GL2, bo ba du an co su co")
kq["GL2"] = "KHONG PHAI PHEP THU" if nt2 < 80 else ("DAT" if (o2 >= 1.5 and p2 < 0.05) else "TRUOT")
bt, st_ = int(D[D.nhom == "trai"].bao_nham.sum()), int(D[D.nhom == "trai"].bo_sot.sum())
bd, sd = int(D[D.nhom == "doi_chung"].bao_nham.sum()), int(D[D.nhom == "doi_chung"].bo_sot.sum())
o3, p3 = fisher_exact([[bt, st_], [bd, sd]], alternative="greater")
print(f"GL3: o sai o nhom trai: bao nham {bt}, bo sot {st_} ({bt / max(bt + st_, 1):.3f}) | doi chung: bao nham {bd}, bo sot {sd} ({bd / max(bd + sd, 1):.3f}) | OR {o3:.2f} | p {p3:.4f}")
kq["GL3"] = "KHONG PHAI PHEP THU" if (nt < 150 or nd < 400) else ("DAT" if p3 < 0.05 else "TRUOT")
print("\nmo ta: theo du an (nhom trai, 10 du an nhieu nhat):")
T = D[D.nhom == "trai"].copy(); T["bp"] = T.bioproject.fillna("(trong)")
print(T.groupby("bp").agg(so=("genome_id", "size"), co_o_sai=("co_o_sai", "sum")).sort_values("so", ascending=False).head(10).to_string())
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gl_ket_qua.csv", header=["ket_qua"])
