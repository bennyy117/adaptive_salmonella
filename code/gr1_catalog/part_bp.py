"""Dot BP: hai luat con thieu cua danh muc may (dem thu muoi ba).

  python code/gr1_catalog/part_bp.py > results/gr1_catalog_20261208/part_bp_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BP.md.
"""
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
T16 = [d for d in K.DRUGS if d != "CIP"] + ["TIO", "CTX", "SXT", "TMP", "AZM", "KAN", "STR"]
T17 = T16 + ["SPT"]
Xe, Ye, sv = K.load_external()
keys = Xe.index
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
B = pd.read_csv(OUT / "av_bang_allele.csv")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
al_by = {k: {re.sub(r"=.*$", "", t.strip().strip('"'))
             for t in str(x if isinstance(x, str) else "").strip('"').split(",") if t.strip()}
         for k, x in zip(rc.key, rc.AMR_genotypes)}


def goc(x):
    return re.sub(r"-?\d+$", "", str(x))


v1 = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(B.allele, B.thuoc)}
v2 = {a: set(t) for a, t in v1.items()}
them_spt, bo_azm = [], []
for a, sc, c in zip(B.allele, B.Subclass.fillna(""), B.Class.fillna("")):
    scu = str(sc).upper(); ccu = str(c).upper()
    if "STREPTOMYCIN" in scu and goc(a) in ("aadA", "ant(3'')"):
        if "SPT" not in v2[a]:
            v2[a].add("SPT"); them_spt.append(a)
    if "AZM" in v2[a] and not ("AZITHROMYCIN" in scu or "ERYTHROMYCIN" in scu):
        v2[a].discard("AZM"); bo_azm.append(a)
print(f"luat v2 them SPT cho {len(them_spt)} allele: {', '.join(sorted(them_spt))}")
print(f"luat v2 bo AZM khoi {len(bo_azm)} allele: {', '.join(sorted(bo_azm))}")

lab = pd.DataFrame(index=keys, dtype=float)
for d in T17:
    lab[d] = Ye[d].reindex(keys) if d in K.DRUGS else pd.to_numeric(AW[d].reindex(keys), errors="coerce")


def cham(ver, cols):
    out = []
    for d in cols:
        y = lab[d].dropna(); t = y.to_numpy() > 0
        p = np.array([any(d in ver.get(a, set()) for a in al_by.get(k, set())) for k in y.index])
        out.append(dict(thuoc=d, n=len(t), R=int(t.sum()), FN=int((t & ~p).sum()), FP=int((~t & p).sum())))
    r = pd.DataFrame(out); r["sai"] = r.FN + r.FP
    return r


A = cham(v1, T17).set_index("thuoc"); Bv = cham(v2, T17).set_index("thuoc")
cmp_ = pd.DataFrame({"o_nhan": A.n, "khang": A.R, "FN_v1": A.FN, "FN_v2": Bv.FN,
                     "FP_v1": A.FP, "FP_v2": Bv.FP, "sai_v1": A.sai, "sai_v2": Bv.sai})
cmp_["doi"] = cmp_.sai_v2 - cmp_.sai_v1
cmp_.to_csv(OUT / "bp_v1_v2.csv")
print("\n" + "=" * 30, "v1 so voi v2, muoi bay thuoc (muoi sau cua dot BA cong spectinomycin)")
print(cmp_.to_string())
m16 = cmp_.loc[T16]
print(f"\ngop muoi sau thuoc cua dot BA: o sai {int(m16.sai_v1.sum())} sang {int(m16.sai_v2.sum())} "
      f"({int(m16.sai_v2.sum() - m16.sai_v1.sum()):+d})")
print(f"gop muoi bay thuoc (cong SPT): {int(cmp_.sai_v1.sum())} sang {int(cmp_.sai_v2.sum())} "
      f"({int(cmp_.sai_v2.sum() - cmp_.sai_v1.sum()):+d})")

# ------------------------------------------------------------------ giu lai mot serovar
print("\n" + "=" * 30, "theo serovar (luat khong hoc tu nhan, day chi la cach chia de nhin)")
rows = []
for s_ in sorted(sv.dropna().unique()):
    m = (sv == s_).reindex(keys).fillna(False)
    tot = {"v1": 0, "v2": 0}
    for d in T17:
        y = lab[d][m].dropna(); t = y.to_numpy() > 0
        for ten, ver in (("v1", v1), ("v2", v2)):
            p = np.array([any(d in ver.get(a, set()) for a in al_by.get(k, set())) for k in y.index], dtype=bool)
            tot[ten] += int((t & ~p).sum()) + int((~t & p).sum())
    rows.append(dict(serovar=s_, sai_v1=tot["v1"], sai_v2=tot["v2"], doi=tot["v2"] - tot["v1"]))
SV = pd.DataFrame(rows)
print(SV.to_string(index=False))

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
sp = cmp_.loc["SPT"]
bn = sp.FP_v2 / max(sp.o_nhan - sp.khang, 1)
print(f"BP1 du doan: ti le bao nham spectinomycin khong qua 0,10 -> {bn:.4f} ({int(sp.FP_v2)} tren "
      f"{int(sp.o_nhan - sp.khang)} o nhay) -> {'dat' if bn <= 0.10 else 'TRUOT'}")
print(f"BP2 du doan (duoc thong tin san): o bo sot spectinomycin con khong qua 2 -> {int(sp.FN_v2)} "
      f"(v1 la {int(sp.FN_v1)}) -> {'dat' if sp.FN_v2 <= 2 else 'TRUOT'}")
az = cmp_.loc["AZM"]
print(f"BP3 du doan: siet macrolide bo it nhat 3 o bao nham AZM, khong them bo sot -> bao nham "
      f"{int(az.FP_v1)} sang {int(az.FP_v2)}, bo sot {int(az.FN_v1)} sang {int(az.FN_v2)} -> "
      f"{'dat' if (az.FP_v1 - az.FP_v2) >= 3 and az.FN_v2 <= az.FN_v1 else 'TRUOT'}")
giam = int(m16.sai_v1.sum() - m16.sai_v2.sum())
print(f"BP4 du doan: tong o sai tren muoi sau thuoc giam it nhat 10 -> {giam:+d} -> "
      f"{'dat' if giam >= 10 else 'TRUOT'}")
n5 = int((SV.doi <= 0).sum())
print(f"BP5 du doan: it nhat 6 tren 8 serovar giam hoac giu nguyen -> {n5} -> {'dat' if n5 >= 6 else 'TRUOT'}")
st = cmp_.loc["STR"]
print(f"BP6 du doan: cot streptomycin khong doi mot o nao -> {int(st.sai_v1)} sang {int(st.sai_v2)} -> "
      f"{'dat' if st.sai_v1 == st.sai_v2 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
y = lab["SPT"].dropna(); t = y.to_numpy() > 0
co_aad = np.array([any(goc(a) in ("aadA", "ant(3'')") for a in al_by.get(k, set())) for k in y.index])
print(f"(a) spectinomycin: {len(y)} o co nhan, {int(t.sum())} khang. Bo gen mang aadA hoac ant(3''): "
      f"{int(co_aad.sum())}; trong so ay {int((co_aad & t).sum())} khang.")
print(f"    tuc luat moi goi duong {int(co_aad.sum())} o, dung {int((co_aad & t).sum())}, "
      f"sai {int((co_aad & ~t).sum())}")
print("(b) cac allele bi bo khoi AZM va so o bao nham tung gay:")
for a in sorted(bo_azm):
    n = sum(1 for k in keys if a in al_by.get(k, set()))
    print(f"    {a}: {n} bo gen mang")
print("(c) o sai theo thuoc, chenh v2 tru v1 (chi cac thuoc doi):")
print(cmp_[cmp_.doi != 0][["sai_v1", "sai_v2", "doi"]].to_string())
