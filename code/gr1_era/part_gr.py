"""Dem thu nam muoi bay: cham GR1 toi GR4 theo PREREGISTRATION_GR.md, tren PRJNA183847. Lap lai phat hien hau nghiem cua dem 55.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gr.py > results/lap_lai_du_an_20270114/part_gr_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/lap_lai_du_an_20270114"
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
P = pd.read_csv(OUT / "gr_ban_ghi.csv", dtype=str); P["so_i"] = pd.to_numeric(P["so"], errors="coerce"); P["trai_b"] = P.trai == "True"
A = pd.read_csv(OUT / "gr_bvbrc_amr.csv", dtype=str)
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
Gn = pd.concat([pd.read_csv(f, dtype=str) for f in sorted((OUT / "gr_gene_tung").glob("*.csv"))])
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen)
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
gen_cua = {str(g): (x.ho.tolist(), x.lop.tolist()) for g, x in Gn.groupby("bo_gen")}


def luat(g):
    ten, lop = gen_cua.get(g, ([], []))
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if str(t).startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}


bg = [g for g in P.genome_id if g in da_tim]
print(f"ban ghi: {len(P)} | quet duoc gene: {len(bg)} | trai serovar: {int(P.trai_b.sum())}")
vi = {g: s for g, s in zip(P.genome_id, P.so_i) if pd.notna(s)}
theo = {}
for g, s in vi.items():
    theo.setdefault(s, []).append(g)
lu = {g: luat(g) for g in bg}
kq = {}
# GR1
du5 = [g for g in bg if len(kh.get(g, {})) >= 5]
trai5 = [g for g in du5 if bool(P.set_index("genome_id").loc[g, "trai_b"])]
khop5 = [g for g in du5 if g not in trai5]
sai = {g for g in du5 if any(lu[g][t] != kh[g][t] for t in THUOC if t in kh[g])}
a = len([g for g in trai5 if g in sai]); b = len(trai5) - a
c = len([g for g in khop5 if g in sai]); d = len(khop5) - c
print(f"\nGR1: trai co o sai {a}/{len(trai5)} ({a / max(len(trai5), 1):.3f}) | khop {c}/{len(khop5)} ({c / max(len(khop5), 1):.3f})")
if len(trai5) >= 10 and len(khop5) >= 100:
    o, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    ty = (a / len(trai5)) / max(c / max(len(khop5), 1), 1e-9)
    print(f"     ti so ti le {ty:.2f} | ti so chenh {o:.2f} | p mot phia {p:.3e}")
    kq["GR1"] = "DAT" if (ty >= 2 and p < 0.01) else "TRUOT"
else:
    print("     khong du"); kq["GR1"] = "KHONG PHAI PHEP THU"


def hop_gan(g):
    """Tra ve (hang xom, so o phan biet, lech) neu hop mot ban ghi trong muoi vi tri o moi o phan biet, voi it nhat hai o."""
    me = kh.get(g, {})
    if not me or g not in vi:
        return None
    tot = None
    for dd in list(range(-10, 0)) + list(range(1, 11)):
        for h in theo.get(vi[g] + dd, []):
            lg = kh.get(h, {})
            o = [t for t in THUOC if t in me and t in lg and me[t] != lg[t]]
            if len(o) >= 2 and all(lu[g][t] == lg[t] for t in o):
                if tot is None or len(o) > tot[1]:
                    tot = (h, len(o), dd)
    return tot


trai_bg = [g for g in bg if bool(P.set_index("genome_id").loc[g, "trai_b"])]
hop = {g: hop_gan(g) for g in trai_bg}
co = {g: v for g, v in hop.items() if v}
print(f"\nGR2: bo gen trai quet duoc {len(trai_bg)} | hop mot ban ghi trong muoi vi tri o moi o phan biet: {len(co)} ({len(co) / max(len(trai_bg), 1):.3f})")
for g, v in sorted(co.items()):
    print(f"     {g} | hang xom {v[0]} (lech {v[2]:+d}) | o phan biet {v[1]}")
kq["GR2"] = ("KHONG PHAI PHEP THU" if len(trai_bg) < 10 else ("DAT" if len(co) / len(trai_bg) >= 0.15 else "TRUOT"))
khop_bg = [g for g in bg if g not in trai_bg]
rng = np.random.default_rng(57)
mau = list(rng.choice(khop_bg, size=min(100, len(khop_bg)), replace=False)) if khop_bg else []
n_hop_dc = sum(1 for g in mau if hop_gan(g))
print(f"\nGR3: doi chung {len(mau)} ban ghi khop: {n_hop_dc} ban hop mot ban ghi gan do")
kq["GR3"] = "KHONG PHAI PHEP THU" if len(mau) < 100 else ("DAT" if n_hop_dc <= 2 else "TRUOT")
if len(co) >= 5:
    chieu = pd.Series([v[2] for v in co.values()]).value_counts()
    print(f"\nGR4: phan bo khoang lech {chieu.to_dict()} | chieu nhieu nhat {chieu.iloc[0]}/{len(co)}")
    kq["GR4"] = "DAT" if chieu.iloc[0] / len(co) < 2 / 3 else "TRUOT"
else:
    print(f"\nGR4: khong du ca hop ({len(co)})"); kq["GR4"] = "KHONG PHAI PHEP THU"
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gr_ket_qua.csv", header=["ket_qua"])
pd.DataFrame([dict(bo_gen=g, hang_xom=v[0], o_phan_biet=v[1], lech=v[2]) for g, v in sorted(co.items())]).to_csv(OUT / "gr_hop_gan.csv", index=False)
