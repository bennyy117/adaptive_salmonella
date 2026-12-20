"""Mo ta hau nghiem dem 55 (KHONG phai phep thu): ban ghi trai cua PRJNA183848 co o sai nhieu hon phan con lai khong, va
co hop mot ban ghi xa hon (toi muoi vi tri) khong.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gp_hau_nghiem.py > results/du_an_moi_20270112/part_gp_hau_nghiem_console.txt
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/du_an_moi_20270112"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
_s = importlib.util.spec_from_file_location("pg", ROOT / "code/gr1_era/part_gp.py")
# nap lai cac bang da tinh trong part_gp bang cach chay lai phan dau cua no la thua; thay vao do tinh lai gon o day.
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}
P = pd.read_csv(OUT / "gp_ban_ghi.csv", dtype=str); P["so_i"] = pd.to_numeric(P["so"], errors="coerce")
A = pd.read_csv(OUT / "gp_bvbrc_amr.csv", dtype=str)
for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
    if c not in A.columns:
        A[c] = None
A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()].copy()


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
        kh.setdefault(str(g), {})[d] = v.pop()
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "gp_gene_tung").glob("*.csv"))])
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
gen_cua = {str(g): (x.ho.tolist(), x.lop.tolist()) for g, x in Gn.groupby("bo_gen")}


def luat(g):
    ten, lop = gen_cua.get(g, ([], []))
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if str(t).startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}


print("MO TA HAU NGHIEM, KHONG PHAI PHEP THU\n")
P["trai_b"] = P.trai == "True"
du5 = {g for g in P.genome_id if len(kh.get(g, {})) >= 5}
sai = {g for g in P.genome_id if g in du5 and any(luat(g)[t] != kh[g][t] for t in THUOC if t in kh[g])}
a = len([g for g in P[P.trai_b].genome_id if g in du5 and g in sai]); b = len([g for g in P[P.trai_b].genome_id if g in du5]) - a
c = len([g for g in P[~P.trai_b].genome_id if g in du5 and g in sai]); d = len([g for g in P[~P.trai_b].genome_id if g in du5]) - c
o, p = fisher_exact([[a, b], [c, d]], alternative="greater")
print(f"1. trong chinh du an: ban ghi trai co o sai {a}/{a + b} ({a / max(a + b, 1):.3f}) | khop {c}/{c + d} ({c / max(c + d, 1):.3f}) | "
      f"ti so chenh {o:.2f} | p mot phia {p:.2e}")
print("\n2. hop mot ban ghi xa hon (toi muoi vi tri), chi cac ban ghi TRAI")
vi = {g: s for g, s in zip(P.genome_id, P.so_i) if pd.notna(s)}
theo = {}
for g, s in vi.items():
    theo.setdefault(s, []).append(g)
dong = []
for g in P[P.trai_b].genome_id:
    if g not in vi or not kh.get(g):
        continue
    lu = luat(g); tot = None
    for dd in list(range(-10, 0)) + list(range(1, 11)):
        for h in theo.get(vi[g] + dd, []):
            lg = kh.get(h, {})
            ocell = [t for t in THUOC if t in kh[g] and t in lg and kh[g][t] != lg[t]]
            if len(ocell) >= 2 and all(lu[t] == lg[t] for t in ocell):
                if tot is None or len(ocell) > tot[1]:
                    tot = (h, len(ocell), dd)
    if tot:
        dong.append(dict(bo_gen=g, hang_xom=tot[0], o_phan_biet=tot[1], lech=tot[2]))
H = pd.DataFrame(dong)
print(f"   ban ghi trai hop mot ban ghi trong vong muoi vi tri o moi o phan biet: {len(H)} tren {int(P.trai_b.sum())}")
if len(H):
    print(H.sort_values("o_phan_biet", ascending=False).to_string(index=False))
    print(f"   phan bo khoang lech: {H.lech.value_counts().sort_index().to_dict()}")
print("\n3. de so sanh, cung phep ay tren ban ghi KHOP serovar cua du an")
rng = np.random.default_rng(555)
khop_ids = [g for g in P[~P.trai_b].genome_id if g in vi and kh.get(g)]
mau = list(rng.choice(khop_ids, size=min(100, len(khop_ids)), replace=False))
n_hop = 0
for g in mau:
    lu = luat(g)
    for dd in list(range(-10, 0)) + list(range(1, 11)):
        if any(len([t for t in THUOC if t in kh[g] and t in kh.get(h, {}) and kh[g][t] != kh[h][t]]) >= 2
               and all(lu[t] == kh[h][t] for t in [t for t in THUOC if t in kh[g] and t in kh.get(h, {}) and kh[g][t] != kh[h][t]])
               for h in theo.get(vi[g] + dd, [])):
            n_hop += 1
            break
print(f"   {n_hop} tren {len(mau)} ban ghi khop serovar (mau ngau nhien) cung hop mot ban ghi trong vong muoi vi tri")
