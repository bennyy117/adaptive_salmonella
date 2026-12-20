"""Kiem toan era_pu, buoc 0: kiem tra du lieu tho truoc khi tinh bat ky claim nao.

  /c/Python313/python.exe code/gr1_audit/audit_era_pu_00_data.py > results/gr1_audit_20261208/era_pu_00_data_console.txt

Kiem: so dong, khoa lap, gia tri la cua cot Concl, muc trung gian (I) theo thoi ky, Concl co khop
MIC va diem cat CLSI khong, bo gen co ma tran accessory trung nhau, ho gene co mat trong cohort noi bo.
"""
import sys
from collections import Counter
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
D = L.load()
old = D["old"]
print("=" * 30, "khoa va trung lap")
print("Specimen ID duy nhat:", len(set(D["specimen"])), "| BioSample duy nhat:", len(set(D["samn"])),
      "| genome id duy nhat:", len(set(D["ids"])))

print("=" * 30, "gia tri cot Concl va so o theo thoi ky")
print("thuoc | gia tri | n_cu co nhan (R,S,I) | n_moi co nhan (R,S,I)")
tot_R = {"cu": 0, "moi": 0}
for d in L.PRIMARY:
    c = D["concl"][d]
    vals = Counter(c.tolist())
    a = Counter(c[old].tolist()); b = Counter(c[~old].tolist())
    tot_R["cu"] += a.get("R", 0); tot_R["moi"] += b.get("R", 0)
    print(f"  {d}: {dict(vals)} | cu R {a.get('R', 0)} S {a.get('S', 0)} I {a.get('I', 0)} "
          f"-> co nhan {a.get('R', 0) + a.get('S', 0)} | moi R {b.get('R', 0)} S {b.get('S', 0)} "
          f"I {b.get('I', 0)} -> co nhan {b.get('R', 0) + b.get('S', 0)}")
print("tong o khang 7 thuoc chinh: cu", tot_R["cu"], "| moi", tot_R["moi"])

print("=" * 30, "Concl co khop MIC va diem cat CLSI khong (R khi MIC >= diem cat)")
CLSI_R = {"AMP": 32, "AUG": 32, "AXO": 4, "CHL": 32, "FIS": 512, "FOX": 32, "TET": 16}
for d in L.PRIMARY:
    mic = D["mic"][d]; c = D["concl"][d]
    bad = 0; unparsed = Counter()
    for m, cc in zip(mic, c):
        try:
            v = float(m)
        except ValueError:
            unparsed[m] += 1
            continue
        if (v >= CLSI_R[d]) != (cc == "R"):
            bad += 1
    print(f"  {d}: o lech giua Concl va (MIC >= {CLSI_R[d]}): {bad} | MIC khong doc duoc: {dict(unparsed)}")

print("=" * 30, "bo gen co hang accessory giong het nhau (dai 4.073 cot)")
Xb = D["X"][:, D["band"]]
keys = [r.tobytes() for r in np.ascontiguousarray(Xb)]
cnt = Counter(keys)
dup_groups = [k for k, v in cnt.items() if v > 1]
n_in_dup = sum(cnt[k] for k in dup_groups)
print(f"so nhom trung: {len(dup_groups)} | so bo gen nam trong nhom trung: {n_in_dup} tren {len(keys)}")
# nhom trung co vat ngang hai thoi ky khong, va nhan co khac nhau khong
key_arr = np.array([hash(k) for k in keys])
cross = 0; discord = Counter()
for k in dup_groups:
    m = np.array([kk == k for kk in keys])
    if old[m].any() and (~old[m]).any():
        cross += 1
    for d in L.PRIMARY:
        y = D["Y"][d][m]
        y = y[~np.isnan(y)]
        if len(y) and 0 < y.sum() < len(y):
            discord[d] += 1
print(f"nhom trung vat ngang hai thoi ky: {cross} | nhom trung co nhan trai nhau, theo thuoc: {dict(discord)}")

print("=" * 30, "ho gene: tan suat trong cohort noi bo, theo thoi ky")
for j, f in enumerate(D["fam"]):
    n = int(D["F"][:, j].sum())
    if n:
        print(f"  {f}: {n} bo gen | cu {int(D['F'][old, j].sum())} | moi {int(D['F'][~old, j].sum())}")
print("ho khong co bo gen noi bo nao:", [f for j, f in enumerate(D["fam"]) if D["F"][:, j].sum() == 0])
print("ho trong danh muc nhung khong co cot trong bang 30 ho:",
      sorted({f for v in L.CAT_GOC.values() for f in v if f not in D["fam"]}))
print("so bo gen trong ho gene (khong mang ho nao): cu", int((D["F"][old].sum(axis=1) == 0).sum()),
      "| moi", int((D["F"][~old].sum(axis=1) == 0).sum()))

print("=" * 30, "ti le khang theo thoi ky (I bo ra khoi mau so)")
for d in L.PRIMARY:
    y = D["Y"][d]
    a = y[old & ~np.isnan(y)]; b = y[~old & ~np.isnan(y)]
    print(f"  {d}: cu {a.mean():.4f} (n {len(a)}) | moi {b.mean():.4f} (n {len(b)}) | chenh {abs(a.mean() - b.mean()):.4f}")
