"""Dem thu nam muoi lam: cham GP1 toi GP4 theo PREREGISTRATION_GP.md, tren PRJNA183848.

  /c/Users/naryl/anaconda3/python.exe -P code/gr1_era/part_gp.py > results/du_an_moi_20270112/part_gp_console.txt
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/du_an_moi_20270112"
sys.stdout.reconfigure(encoding="utf-8")
pd.set_option("display.width", 230)
TM = Path(r"C:\Users\naryl\AppData\Local\Temp\claude\s\620942994165\scratchpad")
THUOC = ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]
TEN = {"ampicillin": "AMP", "amoxicillin/clavulanic acid": "AUG", "ceftriaxone": "AXO", "chloramphenicol": "CHL", "sulfisoxazole": "FIS",
       "cefoxitin": "FOX", "tetracycline": "TET"}
NG = {"AMP": 16, "AUG": 16, "AXO": 2, "CHL": 16, "FIS": 512, "FOX": 16, "TET": 8}
AMPC = ("blaCMY", "blaFOX", "blaDHA", "blaACC", "blaMOX", "blaACT", "blaMIR")
DA_BIET = ["590.13762", "590.15405", "590.15759", "590.16236", "590.16351"]
cat = pd.read_csv(TM / "csdl_amr" / "ReferenceGeneCatalog.txt", sep="\t", dtype=str)
ceph = {f: float(d.subclass.fillna("").str.contains("CEPHALOSPORIN").mean()) for f, d in cat[cat["class"] == "BETA-LACTAM"].groupby("gene_family")}
P = pd.read_csv(OUT / "gp_ban_ghi.csv", dtype=str)
P["so_i"] = pd.to_numeric(P["so"], errors="coerce")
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
da_tim = set(Gn[Gn.ho == "_DA_TIM"].bo_gen)
Gn = Gn[~Gn.ho.isin(["_DA_TIM", "_KHONG_CO_LAP_RAP"])]
gen_cua = {str(g): (x.ho.tolist(), x.lop.tolist()) for g, x in Gn.groupby("bo_gen")}


def luat_cua(g):
    ten, lop = gen_cua.get(g, ([], []))
    bl = [t for t, l in zip(ten, lop) if l == "BETA-LACTAM"]
    ampc = [t for t in bl if str(t).startswith(AMPC)]
    cep = [t for t in bl if ceph.get(t, 0) >= 0.9]
    return {"AMP": int(bool(bl)), "AUG": int(bool(ampc)), "FOX": int(bool(ampc)), "AXO": int(bool(ampc or cep)),
            "CHL": int("PHENICOL" in lop), "FIS": int("SULFONAMIDE" in lop), "TET": int("TETRACYCLINE" in lop)}


bg = [g for g in P.genome_id if g in da_tim]
print(f"ban ghi: {len(P)} | quet duoc gene: {len(bg)} | co kieu hinh it nhat mot thuoc: {sum(1 for g in bg if kh.get(g))}")
vi_tri = {g: s for g, s in zip(P.genome_id, P.so_i) if pd.notna(s)}
luat = {g: luat_cua(g) for g in bg}
theo_vi = {}
for g in bg:
    if g in vi_tri:
        theo_vi.setdefault(vi_tri[g], []).append(g)


# Cap (ban ghi, hang xom) co it nhat hai o phan biet. O phan biet chi phu thuoc kieu hinh nen khong doi khi hoan vi bo gen.
CAP = []
for g in bg:
    me = kh.get(g, {})
    if not me or g not in vi_tri:
        continue
    for d in (-2, -1, 1, 2):
        for h in theo_vi.get(vi_tri[g] + d, []):
            lg = kh.get(h, {})
            o = [t for t in THUOC if t in me and t in lg and me[t] != lg[t]]
            if len(o) >= 2:
                CAP.append((g, h, d, o))
ids = [g for g in bg if g in vi_tri and kh.get(g)]
chi_so = {g: i for i, g in enumerate(ids)}
R = np.array([[luat[g][t] for t in THUOC] for g in ids], dtype=np.int8)
CAP = [c for c in CAP if c[0] in chi_so]
mat_na = np.zeros((len(CAP), 7), bool); dich = np.zeros((len(CAP), 7), np.int8); chu = np.array([chi_so[c[0]] for c in CAP])
for i, (g, h, d, o) in enumerate(CAP):
    for t in o:
        j = THUOC.index(t); mat_na[i, j] = True; dich[i, j] = kh[h][t]


def dem_ung_vien(hoan_vi=None):
    """So ban ghi co it nhat mot cap hop hang xom o MOI o phan biet (dung nguyen van quy tac da dang ky)."""
    Rg = R[hoan_vi[chu]] if hoan_vi is not None else R[chu]
    ok = ((Rg == dich) | ~mat_na).all(axis=1)
    return {CAP[i][0] for i in np.flatnonzero(ok)}


co_hai_o = sorted({c[0] for c in CAP})
tap_ung = dem_ung_vien()
ung = sorted(tap_ung)
print(f"\ncap co it nhat hai o phan biet: {len(CAP)}")
print(f"ban ghi co it nhat hai o phan biet voi mot hang xom: {len(co_hai_o)}")
print(f"ung vien (hop hang xom moi o phan biet): {len(ung)} | trong do da biet tu dem 54: {sorted(set(ung) & set(DA_BIET))}")
moi = [g for g in ung if g not in DA_BIET]
print(f"ung vien moi (bo nam ban ghi da biet): {len(moi)}")
tot = {}
for i, (g, h, d, o) in enumerate(CAP):
    if bool(((R[chi_so[g]] == dich[i]) | ~mat_na[i]).all()):
        if g not in tot or len(o) > tot[g][0]:
            tot[g] = (len(o), h, d)
for g in sorted(moi):
    o, h, d = tot[g]
    print(f"  {g} | hang xom {h} (lech {d:+d}) | o phan biet {o}, hop ca {o}")

kq = {}
if len(co_hai_o) < 20:
    print(f"\nGP1: khong du ({len(co_hai_o)} ban ghi co hai o phan biet)"); kq["GP1"] = "KHONG PHAI PHEP THU"
else:
    rng = np.random.default_rng(55)
    dem = 0
    hv = np.arange(len(ids))
    for _ in range(20000):
        rng.shuffle(hv)
        n2 = len(dem_ung_vien(hv) - set(DA_BIET))
        dem += int(n2 >= len(moi))
    p1 = (dem + 1) / 20001
    print(f"\nGP1: ung vien moi {len(moi)} | p hoan vi {p1:.5f}")
    kq["GP1"] = "DAT" if p1 < 0.01 else "TRUOT"
if len(ung) >= 5:
    chieu = pd.Series([tot[g][2] for g in ung]).value_counts()
    print(f"GP2: chieu lech cua {len(ung)} ung vien: {chieu.to_dict()}")
    kq["GP2"] = "DAT" if chieu.iloc[0] / len(ung) >= 2 / 3 and chieu.index[0] in (1, -1) else "TRUOT"
else:
    print(f"GP2: khong du ung vien ({len(ung)})"); kq["GP2"] = "KHONG PHAI PHEP THU"
if len(bg) >= 50:
    noi = {}
    for g in bg:
        me = kh.get(g, {})
        if not me or g not in vi_tri:
            continue
        for h in theo_vi.get(vi_tri[g] + 1, []):
            lg = kh.get(h, {})
            o = [t for t in THUOC if t in me and t in lg and me[t] != lg[t]]
            if o and all(luat[g][t] == lg[t] for t in o):
                noi[vi_tri[g]] = vi_tri[h]
    dai = 0
    for s in list(noi):
        n, cur = s, 0
        while n in noi:
            n = noi[n]; cur += 1
        dai = max(dai, cur + 1)
    print(f"GP3: chuoi dai nhat (so ban ghi lien tiep moi ban hop ban ke tiep): {dai}")
    kq["GP3"] = "DAT" if dai >= 3 else "TRUOT"
else:
    kq["GP3"] = "KHONG PHAI PHEP THU"
du5 = [g for g in bg if len(kh.get(g, {})) >= 5]
if len(du5) >= 100:
    sai = [g for g in du5 if any(luat[g][t] != kh[g][t] for t in THUOC if t in kh[g])]
    tl = len(sai) / len(du5)
    print(f"GP4: ban ghi co o sai {len(sai)}/{len(du5)} = {tl:.4f} | nguong 1,5 lan 0,130 = {0.130 * 1.5:.4f}")
    print(f"     da lam tron de doi chieu: {tl * 100:.1f} phan tram so voi 13,0 phan tram cua doi chung dem 51")
    kq["GP4"] = "DAT" if tl >= 0.130 * 1.5 else "TRUOT"
else:
    print(f"GP4: khong du ({len(du5)})"); kq["GP4"] = "KHONG PHAI PHEP THU"
print("\nTONG KET:", kq)
pd.Series(kq).to_csv(OUT / "gp_ket_qua.csv", header=["ket_qua"])
pd.DataFrame([dict(bo_gen=g, o_phan_biet=v[0], hang_xom=v[1], lech=v[2]) for g, v in sorted(tot.items())]).to_csv(OUT / "gp_ung_vien.csv", index=False)
