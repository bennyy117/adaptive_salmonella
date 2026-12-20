"""Dot BJ: lap rap vun va phien ban chu giai co giai thich duoc sai so khong (dem thu muoi mot).

  python code/gr1_catalog/part_bj.py > results/gr1_catalog_20261208/part_bj_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_BJ.md.
"""
import re
import sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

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


rc["tok"] = rc.AMR_genotypes.map(toks)
rc["al"] = rc.tok.map(lambda ts: {re.sub(r"=.*$", "", t) for t in ts})
rc["hau"] = rc.tok.map(lambda ts: [t.split("=", 1)[1] for t in ts if "=" in t])
rc["vun"] = rc.hau.map(lambda h: any(x.startswith("PARTIAL") for x in h))
rc["mds_partial"] = rc.tok.map(lambda ts: any(t.startswith(("mdsA=", "mdsB=")) for t in ts))
rc["co_mdsA"] = rc.al.map(lambda a: "mdsA" in a)
rc["co_mdsB"] = rc.al.map(lambda a: "mdsB" in a)
rc["n_al"] = rc.al.map(lambda a: len(a - {"mdsA", "mdsB"}))
R = rc.set_index("key")
NEN = {"mdsA", "mdsB"}
al_by = dict(zip(rc.key, rc.al))
print(f"bang goi allele: {len(rc)} bo gen | co loi goi PARTIAL {int(rc.vun.sum())} | "
      f"co mdsA {int(rc.co_mdsA.sum())} | co mdsB {int(rc.co_mdsB.sum())}")
print(f"ban AMRFinder: {dict(rc.amrfinder_version.value_counts())}")
print(f"co so du lieu refgene: {dict(rc.refgene_db_version.value_counts())}")

lab = pd.DataFrame(index=keys, dtype=float)
for d in T16:
    lab[d] = Ye[d].reindex(keys) if d in K.DRUGS else pd.to_numeric(AW[d].reindex(keys), errors="coerce")
pred = pd.DataFrame({d: [any(d in thuoc_of.get(a, set()) for a in al_by.get(k, set())) for k in keys]
                     for d in T16}, index=keys)
L = lab.notna(); T = lab > 0
sot = (L & T & ~pred).sum(axis=1)
nham = (L & ~T & pred).sum(axis=1)
trong = pd.Series({k: not (al_by.get(k, set()) - NEN) for k in keys})
vun = R.vun.reindex(keys).fillna(False)
khang = (L & T).sum(axis=1) > 0


def bang(x, y, nx, ny):
    m = np.array([[int((x & y).sum()), int((x & ~y).sum())],
                  [int((~x & y).sum()), int((~x & ~y).sum())]])
    orr, p = fisher_exact(m)
    print(f"\n{nx} nhan {ny}")
    print(pd.DataFrame(m, index=[f"co {nx}", f"khong {nx}"],
                       columns=[f"co {ny}", f"khong {ny}"]).to_string())
    print(f"  ti so chenh {orr:.3f} | p Fisher {p:.5f} | ti le co {ny}: "
          f"{m[0, 0] / max(m[0].sum(), 1):.4f} so voi {m[1, 0] / max(m[1].sum(), 1):.4f}")
    return orr, p


print("\n" + "=" * 30, "BJ1: vun co du doan bo sot khong (bo gen MANG allele)")
m1 = ~trong
or1, p1 = bang(vun[m1], (sot > 0)[m1], "loi goi PARTIAL", "o bo sot")

print("\n" + "=" * 30, "BJ2 va BJ3: nhom TRONG allele, chat luong lap rap do bang mdsA va mdsB")
m2 = trong
mdsp = R.mds_partial.reindex(keys).fillna(False)
thieu = ~(R.co_mdsA.reindex(keys).fillna(False) & R.co_mdsB.reindex(keys).fillna(False))
or2, p2 = bang(khang[m2], mdsp[m2], "nhan khang", "mdsA hay mdsB bi goi PARTIAL")
or3, p3 = bang(khang[m2], thieu[m2], "nhan khang", "thieu mdsA hoac mdsB")
print(f"\ntrong nhom trong allele: {int(m2.sum())} bo gen, {int(khang[m2].sum())} co nhan khang, "
      f"{int(mdsp[m2].sum())} co mds PARTIAL, {int(thieu[m2].sum())} thieu mdsA hoac mdsB")
print(f"de so: nhom MANG allele co {int(mdsp[~trong].sum())}/{int((~trong).sum())} mds PARTIAL va "
      f"{int(thieu[~trong].sum())}/{int((~trong).sum())} thieu mds")

print("\n" + "=" * 30, "BJ4 va BJ5: phien ban chu giai")
ver = R.amrfinder_version.reindex(keys)
o_sai = (sot + nham) > 0
print(pd.DataFrame({"bo_gen": ver.value_counts(),
                    "co_o_sai": ver[o_sai].value_counts(),
                    "trong_allele": ver[trong].value_counts()}).fillna(0).astype(int).to_string())
v1, v2 = ver.value_counts().index[:2]
or4, p4 = bang(ver == v1, o_sai, f"ban {v1}", "o sai")
nal = R.n_al.reindex(keys)
db = R.refgene_db_version.reindex(keys)
d1, d2 = db.value_counts().index[:2]
m_a, m_b = float(nal[db == d1].mean()), float(nal[db == d2].mean())
u, pu = mannwhitneyu(nal[db == d1].dropna(), nal[db == d2].dropna())
print(f"\nso allele trung binh moi bo gen: {d1} {m_a:.3f} (n {int((db == d1).sum())}) | "
      f"{d2} {m_b:.3f} (n {int((db == d2).sum())}) | chenh {abs(m_a - m_b):.3f} | Mann Whitney p {pu:.5f}")

print("\n" + "=" * 30, "BJ6: vun co du doan bao nham khong (bo gen MANG allele)")
or6, p6 = bang(vun[m1], (nham > 0)[m1], "loi goi PARTIAL", "o bao nham")

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
print(f"BJ1 du doan: vun du doan bo sot, p duoi 0,05 -> ti so chenh {or1:.3f}, p {p1:.5f} -> "
      f"{'dat' if p1 < 0.05 and or1 > 1 else 'TRUOT'}")
print(f"BJ2 du doan: trong nhom trong allele, nhan khang KHONG khac ve mds PARTIAL (p tu 0,05) -> "
      f"p {p2:.5f} -> {'dat' if p2 >= 0.05 else 'TRUOT'}")
print(f"BJ3 du doan: cung the voi thieu mdsA hoac mdsB (p tu 0,05) -> p {p3:.5f} -> "
      f"{'dat' if p3 >= 0.05 else 'TRUOT'}")
print(f"BJ4 du doan: ti le o sai KHONG khac giua hai ban AMRFinder (p tu 0,05) -> p {p4:.5f} -> "
      f"{'dat' if p4 >= 0.05 else 'TRUOT'}")
print(f"BJ5 du doan: so allele trung binh khac khong qua 1,0 giua hai ban refgene -> {abs(m_a - m_b):.3f} -> "
      f"{'dat' if abs(m_a - m_b) <= 1.0 else 'TRUOT'}")
print(f"BJ6 du doan: vun KHONG du doan bao nham (p tu 0,05) -> p {p6:.5f} -> "
      f"{'dat' if p6 >= 0.05 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) hau to theo cohort:")
print(pd.DataFrame({c: Counter(x for h in g.hau for x in h) for c, g in rc.groupby("cohort")}).fillna(0)
      .astype(int).to_string())
print(f"(b) nhom trong allele: {int(trong.sum())} bo gen, trong do {int((trong & khang).sum())} co nhan "
      f"khang. Ca nhom co {int(R.co_mdsA.reindex(keys)[trong].sum())} bo co mdsA va "
      f"{int(R.co_mdsB.reindex(keys)[trong].sum())} bo co mdsB.")
print(f"(c) so bo gen khong co MOT loi goi nao (ke ca mdsA, mdsB): "
      f"{int((R.al.reindex(keys).map(len) == 0).sum())}")
print("(d) so o bo sot va bao nham theo co vun hay khong (bo gen mang allele):")
print(pd.DataFrame({"bo_gen": vun[m1].value_counts(), "tong_bo_sot": sot[m1].groupby(vun[m1]).sum(),
                    "tong_bao_nham": nham[m1].groupby(vun[m1]).sum()}).to_string())
print("(e) so allele trung binh theo co vun hay khong: " +
      ", ".join(f"{a} {b:.2f}" for a, b in nal[m1].groupby(vun[m1]).mean().items()))
