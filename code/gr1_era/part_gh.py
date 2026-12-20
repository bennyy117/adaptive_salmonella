"""Dem thu bon muoi bay: cham GH1 toi GH3 theo PREREGISTRATION_GH.md.

  /c/Python313/python.exe -P code/gr1_era/part_gh.py > results/kiem_ung_vien_20270104/part_gh_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/kiem_ung_vien_20270104"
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
A = pd.read_csv(OUT / "gh_bvbrc_amr.csv", dtype=str)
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
    if str(r.measurement_sign) == ">":
        v *= 2
    return int(v >= NG[r.thuoc])


A["goi"] = [goi(r) for r in A.itertuples()]
kh = {}
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh.setdefault(g, {})[d] = v.pop()
Gn = pd.read_csv(OUT / "gh_gene.csv", dtype=str)
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen)
Gn = Gn[Gn.ho != "_DA_TIM"]


def luat(g):
    h = Gn[Gn.bo_gen == g]
    ten, lop = h.ho.tolist(), h.lop.tolist()
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if t.startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}, [t for t in ten if t not in ("mdsA", "mdsB")]


def ks(g):
    p = kh.get(g, {})
    return "".join("R" if p.get(t) == 1 else ("S" if p.get(t) == 0 else "?") for t in THUOC)


kq = {}
l1, g1 = luat("590.17313")
print(f"GH1: bo gen 590.17313 (da tim gene: {'590.17313' in da_tim}) mang {g1}; kieu hinh ban ghi 590.17313: {ks('590.17313')} ({' '.join(THUOC)})")
kq["GH1"] = "KHONG PHAI PHEP THU" if "590.17313" not in da_tim else ("DAT" if (l1["FIS"] and l1["TET"]) else "TRUOT")
p92 = kh.get("590.12692", {})
print(f"GH2: kieu hinh ban ghi 590.12692: {ks('590.12692')}; gene cua bo gen 590.12692: {luat('590.12692')[1]}; gene cua bo gen 590.12690: {luat('590.12690')[1]}; "
      f"kieu hinh 590.12690: {ks('590.12690')}")
kq["GH2"] = "KHONG PHAI PHEP THU" if not ("FIS" in p92 and "TET" in p92) else ("DAT" if (p92["FIS"] == 1 and p92["TET"] == 1) else "TRUOT")
P = pd.read_csv(OUT / "gh_cap_prjna817369.csv", dtype=str)
rows = []
for c in P.itertuples():
    if c.a not in da_tim or c.b not in da_tim:
        continue
    la, ga = luat(c.a); lb, gb = luat(c.b); pa, pb = kh.get(c.a, {}), kh.get(c.b, {})
    for t in THUOC:
        if t in pa and t in pb and pa[t] != pb[t]:
            rows.append(dict(a=c.a, b=c.b, thuoc=t, khop_ban_kia=int(la[t] == pb[t]) + int(lb[t] == pa[t]), khop_chinh=int(la[t] == pa[t]) + int(lb[t] == pb[t])))
R = pd.DataFrame(rows)
n_o = len(R)
print(f"\nGH3: cap PRJNA817369 {len(P)}, o khac nhau {n_o}")
if n_o:
    print(R.groupby("thuoc")[["khop_ban_kia", "khop_chinh"]].sum().to_string())
if n_o < 6:
    kq["GH3"] = "KHONG PHAI PHEP THU"
else:
    kb, kc = int(R.khop_ban_kia.sum()), int(R.khop_chinh.sum())
    print(f"  tong: khop ban kia {kb}, khop chinh no {kc}")
    kq["GH3"] = "DAT" if kc > kb else "TRUOT"
R.to_csv(OUT / "gh3_o_khac_nhau.csv", index=False)
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gh_ket_qua.csv", header=["ket_qua"])
