"""Dem thu bon muoi chin: cham GJ1, GJ2 theo PREREGISTRATION_GJ.md.

  /c/Python313/python.exe -P code/gr1_era/part_gj.py > results/doi_tac_20270106/part_gj_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/doi_tac_20270106"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
Xe, Ye, _ = K.load_external()
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}
Z = ["590.12350", "590.14838", "590.15276", "590.16068", "590.16138", "590.13676", "590.15818"]
L = pd.read_csv(OUT / "gj_lang_gieng.csv", dtype=str)
Gn = pd.read_csv(OUT / "gj_gene.csv", dtype=str)
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen); Gn = Gn[Gn.ho != "_DA_TIM"]
A = pd.read_csv(OUT / "gj_bvbrc_amr.csv", dtype=str)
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


def luat(g):
    h = Gn[Gn.bo_gen == g]
    ten, lop = h.ho.tolist(), h.lop.tolist()
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if t.startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}, [t for t in ten if t not in ("mdsA", "mdsB")]


du_lieu = [g for g in L.genome_id.unique() if g in da_tim and kh.get(g)]
lech_bn = {g: any(luat(g)[0][t] == 1 and kh[g].get(t) == 0 for t in THUOC) for g in du_lieu}
f = float(np.mean(list(lech_bn.values()))) if lech_bn else np.nan
print(f"lang gieng du gene va khang sinh do: {len(du_lieu)} | ti le co o 'gene co, nhay': f = {f:.3f}")
rows = []
for z in Z:
    khang = [t for t in THUOC if pd.notna(Ys.at[z, t]) and Ys.at[z, t] == 1]
    lg = [g for g in L[L.bo_gen_z == z].genome_id.unique() if g in du_lieu]
    ben_kia = []
    for g in lg:
        lu, ten = luat(g)
        if all(lu[t] for t in khang) and any(lu[t] == 1 and kh[g].get(t) == 0 for t in khang):
            ben_kia.append((g, L[(L.bo_gen_z == z) & (L.genome_id == g)].lech.iloc[0], " ".join(ten), "".join("R" if kh[g].get(t) == 1 else ("S" if kh[g].get(t) == 0 else "?") for t in THUOC)))
    rows.append(dict(bo_gen_z=z, khang=" ".join(khang), lang_gieng_du=len(lg), ben_kia=len(ben_kia), p=1 - (1 - f) ** len(lg), chi_tiet=ben_kia))
R = pd.DataFrame(rows)
print(R.drop(columns=["chi_tiet"]).to_string(index=False))
for r in R.itertuples():
    for b in r.chi_tiet:
        print(f"  {r.bo_gen_z} (khang {r.khang}): ben kia {b}  [kieu hinh theo {' '.join(THUOC)}]")
du = R[R.lang_gieng_du >= 5]
kq = {}
if len(du) < 4:
    kq["GJ1"] = kq["GJ2"] = "KHONG PHAI PHEP THU"
else:
    k = int((du.ben_kia > 0).sum()); E = float(du.p.sum())
    d = np.zeros(len(du) + 1); d[0] = 1.0
    for pp in du.p.values:
        d[1:] = d[1:] * (1 - pp) + d[:-1] * pp; d[0] *= (1 - pp)
    pt = float(d[k:].sum())
    print(f"\nbo gen Z du dieu kien {len(du)}, co ben kia {k}, ky vong co hoi {E:.2f}, p mot phia {pt:.4f}")
    kq["GJ1"] = "DAT" if k >= 1 else "TRUOT"
    kq["GJ2"] = "DAT" if pt < 0.05 else "TRUOT"
print("\nTONG KET:", kq)
R.to_csv(OUT / "gj_ket_qua_z.csv", index=False)
pd.Series(kq).to_csv(OUT / "gj_ket_qua.csv", header=["ket_qua"])
