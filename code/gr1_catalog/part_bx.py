"""Dot BX: cho lech giua hai phien ban chu giai la phan mem hay la lo (dem thu muoi sau).

  /c/Python313/python.exe code/gr1_catalog/part_bx.py > results/gr1_catalog_20261208/part_bx_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BX.md. Bo gen, nhan, luat va "bo gen co o
sai" chep tu part_bj.py; phai ra lai dung 144 tren 2.246 va 29 tren 272.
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
Xe, Ye, sv = K.load_external()
keys = Xe.index
AW = pd.read_csv(OUT / "aw_nhan.csv", dtype=str).set_index("Unnamed: 0")
BT = pd.read_csv(OUT / "av_bang_allele.csv")
thuoc_of = {a: (set(t.split()) if isinstance(t, str) else set()) for a, t in zip(BT.allele, BT.thuoc)}
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def toks(s):
    return [t.strip().strip('"') for t in str(s if isinstance(s, str) else "").strip('"').split(",") if t.strip()]


rc["al"] = rc.AMR_genotypes.map(toks).map(lambda ts: {re.sub(r"=.*$", "", t) for t in ts})
NEN = {"mdsA", "mdsB"}
R = rc.set_index("key")
al_by = dict(zip(rc.key, rc.al))
ver = R.amrfinder_version.reindex(keys)
svs = pd.Series(np.asarray(sv), index=keys)
lab = pd.DataFrame(index=keys, dtype=float)
for d in T16:
    lab[d] = Ye[d].reindex(keys) if d in K.DRUGS else pd.to_numeric(AW[d].reindex(keys), errors="coerce")
L = lab.notna(); T = lab > 0


def doan(al_map):
    return pd.DataFrame({d: [any(d in thuoc_of.get(a, set()) for a in al_map.get(k, set())) for k in keys]
                         for d in T16}, index=keys)


pred = doan(al_by)
sot = (L & T & ~pred).sum(axis=1); nham = (L & ~T & pred).sum(axis=1)
o_sai = (sot + nham) > 0
v7 = (ver == "4.2.7"); v5 = (ver == "4.2.5")
print(f"kiem nhat quan voi BJ: 4.2.5 co o sai {int(o_sai[v5].sum())} tren {int(v5.sum())} | 4.2.7 {int(o_sai[v7].sum())} tren {int(v7.sum())}")
assert int(o_sai[v5].sum()) == 144 and int(o_sai[v7].sum()) == 29

# ---------------------------------------------------------------- bang theo serovar
n_al = pd.Series({k: len(al_by.get(k, set()) - NEN) for k in keys})
tab = []
for s_ in sorted(svs.unique()):
    m = svs == s_
    for v, mv in (("4.2.5", v5), ("4.2.7", v7)):
        q = m & mv
        tab.append(dict(serovar=s_, ban=v, bo_gen=int(q.sum()), co_o_sai=int(o_sai[q].sum()),
                        ti_le=float(o_sai[q].mean()) if q.sum() else np.nan,
                        allele_tb=float(n_al[q].mean()) if q.sum() else np.nan,
                        bo_sot=int(sot[q].sum()), bao_nham=int(nham[q].sum())))
TB = pd.DataFrame(tab)
TB.round(4).to_csv(OUT / "bx_theo_serovar.csv", index=False)
print("\n" + "=" * 30, "theo serovar")
print(TB.round(4).to_string(index=False))

# ---------------------------------------------------------------- BX1 Mantel Haenszel
num = den = 0.0
for s_ in svs.unique():
    m = svs == s_
    a = int((m & v7 & o_sai).sum()); b = int((m & v7 & ~o_sai).sum())
    c = int((m & v5 & o_sai).sum()); d = int((m & v5 & ~o_sai).sum())
    n = a + b + c + d
    if (a + b) == 0 or (c + d) == 0:
        continue
    num += a * d / n; den += b * c / n
or_mh = num / den if den else np.inf
a_, b_ = int((v7 & o_sai).sum()), int((v7 & ~o_sai).sum()); c_, d_ = int((v5 & o_sai).sum()), int((v5 & ~o_sai).sum())
or_tho = (a_ * d_) / (b_ * c_)
print(f"\nti so chenh tho {or_tho:.3f} | Mantel Haenszel theo serovar {or_mh:.3f}")

# ---------------------------------------------------------------- BX2 ti phan bao nham
f5 = nham[v5].sum() / (sot[v5].sum() + nham[v5].sum()); f7 = nham[v7].sum() / (sot[v7].sum() + nham[v7].sum())
print(f"ti phan bao nham trong o sai: 4.2.5 {f5:.4f} ({int(nham[v5].sum())} tren {int(sot[v5].sum() + nham[v5].sum())})"
      f" | 4.2.7 {f7:.4f} ({int(nham[v7].sum())} tren {int(sot[v7].sum() + nham[v7].sum())})")

# ---------------------------------------------------------------- BX3 allele chi cua 4.2.7
k5_all = set(rc.loc[rc.amrfinder_version == "4.2.5", "key"]); k7 = set(keys[v7.to_numpy()])
seen5_all = set().union(*[al_by[k] for k in k5_all])
seen5_ext = set().union(*[al_by[k] for k in keys[v5.to_numpy()]])
seen7 = set().union(*[al_by[k] for k in k7])
chi7 = sorted(seen7 - seen5_all); chi7_ext = sorted(seen7 - seen5_ext)
print(f"\nallele chi cua 4.2.7 (vang mat o moi bo gen 4.2.5, ca noi bo): {len(chi7)} | chi so voi 4.2.5 ngoai cohort: {len(chi7_ext)}")
for a in chi7:
    nk = sum(a in al_by[k] for k in k7)
    print(f"   {a:22s} so bo gen 4.2.7 mang {nk:3d} | thuoc trong danh muc may: {sorted(thuoc_of.get(a, set()))}")


def bo(al_set):
    alt = {k: (al_by.get(k, set()) - al_set if k in k7 else al_by.get(k, set())) for k in keys}
    p2 = doan(alt)
    s2 = (L & T & ~p2).sum(axis=1); n2 = (L & ~T & p2).sum(axis=1)
    return ((s2 + n2) > 0), s2, n2


o2, s2, n2 = bo(set(chi7))
r7_moi = float(o2[v7].mean())
print(f"bo allele chi cua 4.2.7: ti le co o sai 4.2.7 {float(o_sai[v7].mean()):.4f} -> {r7_moi:.4f} | 4.2.5 {float(o_sai[v5].mean()):.4f}")
o3, _, _ = bo(set(chi7_ext))
print(f"   (cach doc khac, chi so voi 4.2.5 ngoai cohort: {float(o3[v7].mean()):.4f})")
n_al2 = pd.Series({k: len((al_by.get(k, set()) - set(chi7) if k in k7 else al_by.get(k, set())) - NEN) for k in keys})

# ---------------------------------------------------------------- BX4 so allele phan tang
w_sum = d_sum = d_sum2 = 0.0
for s_ in svs.unique():
    m = svs == s_
    if (m & v7).sum() == 0 or (m & v5).sum() == 0:
        continue
    w = float((m & v7).sum())
    d_sum += w * (n_al[m & v7].mean() - n_al[m & v5].mean())
    d_sum2 += w * (n_al2[m & v7].mean() - n_al2[m & v5].mean())
    w_sum += w
print(f"\nso allele moi bo gen, chenh 4.2.7 tru 4.2.5: tho {n_al[v7].mean() - n_al[v5].mean():.3f} | phan tang theo serovar "
      f"{d_sum / w_sum:.3f} | phan tang, da bo allele chi cua 4.2.7 {d_sum2 / w_sum:.3f}")

print("\n" + "=" * 30, "cham du doan")
print(f"BX1 du doan: Mantel Haenszel tu 1,3 -> {or_mh:.3f} -> {'dat' if or_mh >= 1.3 else 'TRUOT'}")
print(f"BX2 du doan: ti phan bao nham cao hon o 4.2.7 -> {f7:.4f} so voi {f5:.4f} -> {'dat' if f7 > f5 else 'TRUOT'}")
print(f"BX3 du doan: bo allele chi cua 4.2.7 xoa it nhat mot nua phan chenh (xuong nhieu nhat 0,0854) -> {r7_moi:.4f} -> "
      f"{'dat' if r7_moi <= 0.0854 else 'TRUOT'}")
print(f"BX4 du doan: phan tang theo serovar, chenh it nhat 0,5 allele -> {d_sum / w_sum:.3f} -> {'dat' if d_sum / w_sum >= 0.5 else 'TRUOT'}")

print("\n" + "=" * 30, "HAU NGHIEM (sau khi cham): bo gen 4.2.7 mang o bao nham, de doi chieu voi phong thi nghiem")
ds = []
for k in keys[v7.to_numpy()]:
    for d in T16:
        if L.at[k, d] and not T.at[k, d] and pred.at[k, d]:
            gay = sorted(a for a in al_by.get(k, set()) if d in thuoc_of.get(a, set()))
            ds.append(dict(khoa=k, serovar=svs[k], thuoc=d, allele_gay=" ".join(gay)))
DS = pd.DataFrame(ds)
DS.to_csv(OUT / "bx_bao_nham_4_2_7.csv", index=False)
print(f"{len(DS)} o bao nham tren {DS.khoa.nunique()} bo gen 4.2.7 | theo serovar: {DS.serovar.value_counts().to_dict()}")
print("theo thuoc:", DS.thuoc.value_counts().to_dict())
print("allele gay nhieu nhat:", pd.Series(" ".join(DS.allele_gay).split()).value_counts().head(8).to_dict())
