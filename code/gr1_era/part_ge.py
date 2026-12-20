"""Dem thu bon muoi bon: cham GE1, GE2 theo PREREGISTRATION_GE.md.

  /c/Python313/python.exe -P code/gr1_era/part_ge.py > results/trao_20270101/part_ge_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/trao_20270101"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NGUONG_I = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")

T = pd.read_csv(OUT / "ge_cap.csv", dtype=str)
A = pd.read_csv(OUT / "ge_bvbrc_amr.csv", dtype=str)
Gn = pd.read_csv(OUT / "ge_gene.csv", dtype=str)
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {}
for fam, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family"):
    ceph[fam] = float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean())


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
    dau = str(r.measurement_sign)
    if dau in ("<=", "<"):
        return 0
    if dau == ">":
        v *= 2
    return int(v >= NGUONG_I[r.thuoc])


A["thuoc"] = A.antibiotic.str.lower().map(TEN)
A = A[A.thuoc.notna()].copy()
A["goi"] = [goi(r) for r in A.itertuples()]
kh = {}
mau_thuan = []
for (g, d), x in A.groupby(["genome_id", "thuoc"]):
    v = set(x.goi.dropna().astype(int))
    if len(v) == 1:
        kh[(g, d)] = v.pop()
    elif len(v) > 1:
        mau_thuan.append((g, d))
print("o kieu hinh mau thuan giua cac dong (bo ra):", mau_thuan)


def luat(g):
    h = Gn[Gn.bo_gen == g]
    ten, lop = h.ho.tolist(), h.lop.tolist()
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if t.startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}, ten


rows = []
for i, d in T.groupby("cap"):
    a, b = d[d.vai == "A"].iloc[0], d[d.vai == "B"].iloc[0]
    la, ga = luat(a.bo_gen); lb, gb = luat(b.bo_gen)
    print(f"\ncap {i}: {a.luot} ({a.bo_gen}) gene {ga} | {b.luot} ({b.bo_gen}) gene {gb}")
    print("   kieu hinh A:", "".join("R" if kh.get((a.bo_gen, t)) == 1 else ("S" if kh.get((a.bo_gen, t)) == 0 else "?") for t in THUOC),
          " kieu hinh B:", "".join("R" if kh.get((b.bo_gen, t)) == 1 else ("S" if kh.get((b.bo_gen, t)) == 0 else "?") for t in THUOC), f"({' '.join(THUOC)})")
    for t in THUOC:
        pa, pb = kh.get((a.bo_gen, t)), kh.get((b.bo_gen, t))
        if pa is None or pb is None or pa == pb:
            continue
        for ten_, lu, own, kia in (("A", la, pa, pb), ("B", lb, pb, pa)):
            rows.append(dict(cap=i, thuoc=t, bo_gen_cua=ten_, luat=lu[t], kieu_hinh_chinh=own, kieu_hinh_ban_kia=kia, khop_ban_kia=int(lu[t] == kia), khop_chinh=int(lu[t] == own)))
R = pd.DataFrame(rows)
print("\nO KHAC NHAU:")
print(R.to_string(index=False) if len(R) else "(khong co)")
n_o = R[["cap", "thuoc"]].drop_duplicates().shape[0] if len(R) else 0
kq = {}
if n_o < 4:
    kq["GE1"] = kq["GE2"] = "KHONG PHAI PHEP THU"
else:
    kb, kc = int(R.khop_ban_kia.sum()), int(R.khop_chinh.sum())
    kq["GE1"] = "DAT" if kb > kc else "TRUOT"
    kq["GE2"] = "DAT" if kb / (kb + kc) >= 0.8 else "TRUOT"
    print(f"\nso o khac nhau: {n_o} | lan so: {kb + kc} | khop ban kia {kb}, khop chinh minh {kc} ({kb / (kb + kc):.3f})")
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "ge_ket_qua.csv", header=["ket_qua"])
