"""Dem thu bon muoi tam: cham GI1, GI2 theo PREREGISTRATION_GI.md.

  /c/Python313/python.exe -P code/gr1_era/part_gi.py > results/z_lang_gieng_20270105/part_gi_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/z_lang_gieng_20270105"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_era"))
import cat as K      # noqa: E402
import ngoai30 as N  # noqa: E402

K.utf8()
pd.set_option("display.width", 230)
ALS, SV, nam, Xe, Ye, cat_noi, cat_ngoai, Xi, Yi = N.nap()
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}
Ys = Ye.copy(); Ys.index = [str(k) for k in Ye.index]
Xs = Xe.copy(); Xs.index = [str(k) for k in Xe.index]
Z = ["590.12350", "590.14838", "590.15276", "590.16068", "590.16138", "590.13676", "590.15818"]
L = pd.read_csv(OUT / "gi_lang_gieng.csv", dtype=str)
Gn = pd.read_csv(OUT / "gi_gene.csv", dtype=str) if (OUT / "gi_gene.csv").exists() else pd.DataFrame(columns=["bo_gen", "ho", "lop"])
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen); Gn = Gn[Gn.ho != "_DA_TIM"]
A = pd.read_csv(OUT / "gi_bvbrc_amr.csv", dtype=str) if (OUT / "gi_bvbrc_amr.csv").stat().st_size > 5 else pd.DataFrame(columns=["genome_id", "antibiotic"])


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


kh = {}
if len(A):
    A["thuoc"] = A.antibiotic.str.lower().map(TEN); A = A[A.thuoc.notna()]
    for c in ("resistant_phenotype", "measurement_sign", "measurement_value"):
        if c not in A.columns:
            A[c] = None
    A["goi"] = [goi(r) for r in A.itertuples()]
    for (g, d), x in A.groupby(["genome_id", "thuoc"]):
        v = set(x.goi.dropna().astype(int))
        if len(v) == 1:
            kh.setdefault(g, {})[d] = v.pop()


def luat_screen(g):
    h = Gn[Gn.bo_gen == g]
    ten, lop = h.ho.tolist(), h.lop.tolist()
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if t.startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}, [t for t in ten if t not in ("mdsA", "mdsB")]


def luat_cohort(g):
    return {t: int(Xs.loc[g, [f for f in cat_noi[t] if f in Xs.columns]].gt(0).any()) for t in THUOC}


BV = pd.read_csv(ROOT / "results/gr1_era_20261223/fm_bvbrc_meta.csv", dtype=str).drop_duplicates("genome_id").set_index("genome_id")
coh = [k for k in Xs.index]
bp_coh = {k: (BV.at[k, "bioproject_accession"] if k in BV.index else "") for k in coh}
rows = []
for z in Z:
    khang = [t for t in THUOC if pd.notna(Ys.at[z, t]) and Ys.at[z, t] == 1]
    bp = bp_coh.get(z, "")
    cung = [k for k in coh if bp_coh.get(k) == bp and k != z] if isinstance(bp, str) and bp else coh
    q = float(np.mean([all(luat_cohort(k)[t] for t in khang) for k in cung])) if cung else np.nan
    lg = L[L.bo_gen_z == z]
    tim = [g for g in lg.genome_id.unique() if g in da_tim]
    giai = []
    for g in tim:
        lu, ten = luat_screen(g)
        if all(lu[t] for t in khang):
            giai.append((g, lg[lg.genome_id == g].lech.iloc[0], " ".join(ten), "".join("R" if kh.get(g, {}).get(t) == 1 else ("S" if kh.get(g, {}).get(t) == 0 else "?") for t in THUOC)))
    p = 1 - (1 - q) ** len(tim) if tim else np.nan
    rows.append(dict(bo_gen_z=z, khang=" ".join(khang), bioproject=bp, lang_gieng_co_ban_ghi=lg.genome_id.nunique(), da_tim_gene=len(tim), q=round(q, 3), p=p,
                     giai_thich=bool(giai), chi_tiet=giai))
R = pd.DataFrame(rows)
print(R.drop(columns=["chi_tiet"]).to_string(index=False))
for r in R.itertuples():
    if r.giai_thich:
        print(f"  {r.bo_gen_z} (khang {r.khang}): lang gieng giai thich {r.chi_tiet}  [kieu hinh lang gieng theo thu tu {' '.join(THUOC)}]")
du = R[R.da_tim_gene > 0]
kq = {}
if len(du) < 4:
    kq["GI1"] = kq["GI2"] = "KHONG PHAI PHEP THU"
else:
    k = int(du.giai_thich.sum()); E = float(du.p.sum())
    d = np.zeros(len(du) + 1); d[0] = 1.0
    for pp in du.p.values:
        d[1:] = d[1:] * (1 - pp) + d[:-1] * pp; d[0] *= (1 - pp)
    pt = float(d[k:].sum())
    print(f"\nbo gen Z du dieu kien {len(du)}, duoc giai thich {k}, ky vong co hoi {E:.2f}, p mot phia {pt:.4f}")
    kq["GI1"] = "DAT" if k >= 2 else "TRUOT"
    kq["GI2"] = "DAT" if pt < 0.05 else "TRUOT"
print("\nTONG KET:", kq)
R.to_csv(OUT / "gi_ket_qua_z.csv", index=False)
pd.Series(kq).to_csv(OUT / "gi_ket_qua.csv", header=["ket_qua"])
