"""Dot DJ: bang tra co vung qua phep lay mau lai khong (dem thu hai muoi ba).

  /c/Python313/python.exe code/gr1_era/part_dj.py > results/gr1_era_20261210/part_dj_console.txt

Moi dinh nghia chep tu results/gr1_era_20261210/PREREGISTRATION_DJ.md.
"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261210"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
REPS, HAT = 1000, 20261210
Xe, Ye, sv = K.load_external()
Xi, Yi, _, _ = K.load_internal()
GOC = {d: set(v) for d, v in K.CN.FAM_DRUG.items()}
CAP_GOC = {(d, h) for d, v in GOC.items() for h in v}
CAT_DAY = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DOI_DAY = ({(d, h) for d, v in GOC.items() for h in v if h not in CAT_DAY[d]} |
           {(d, h) for d in CAT_DAY for h in CAT_DAY[d] if h not in GOC.get(d, set())})
print(f"danh muc goc co {len(CAP_GOC)} cap; tren toan cohort ngoai co {len(DOI_DAY)} cho doi: {sorted(DOI_DAY)}")


def cham_noi_bo(cat):
    t = K.score(Xi, Yi, cat, drugs=K.PRIMARY)
    return int(t.FN.sum()), int(t.FP.sum())


fn0, fp0 = cham_noi_bo(CAT_DAY)
print(f"luat voi danh muc tren toan cohort, cham o cohort noi bo bay thuoc: bo sot {fn0}, bao nham {fp0}")

rng = np.random.default_rng(HAT)
bo = Counter(); them = Counter(); fns = []; fps = []; n_doi = []
for r in range(REPS):
    idx = rng.integers(0, len(Xe), len(Xe))
    Xb = Xe.iloc[idx].reset_index(drop=True)
    Yb = Ye.iloc[idx].reset_index(drop=True)
    cat = K.revise(K.audit(Xb, Yb, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
    d_bo = {(d, h) for d, v in GOC.items() for h in v if h not in cat[d]}
    d_them = {(d, h) for d in cat for h in cat[d] if h not in GOC.get(d, set())}
    bo.update(d_bo); them.update(d_them); n_doi.append(len(d_bo) + len(d_them))
    f1, f2 = cham_noi_bo(cat); fns.append(f1); fps.append(f2)
fns = np.asarray(fns); fps = np.asarray(fps)
rows = [dict(thuoc=d, ho=h, kieu="bo", so_lan=n, ti_le=n / REPS) for (d, h), n in bo.items()]
rows += [dict(thuoc=d, ho=h, kieu="them", so_lan=n, ti_le=n / REPS) for (d, h), n in them.items()]
T = pd.DataFrame(rows).sort_values("so_lan", ascending=False)
T["tren_toan_cohort"] = [(r.thuoc, r.ho) in DOI_DAY for r in T.itertuples()]
T.round(4).to_csv(OUT / "dj_on_dinh_danh_muc.csv", index=False)
pd.set_option("display.width", 200)
print("\nmoi cho doi thay trong 1.000 lan rut:\n" + T.to_string(index=False))
print(f"\nso cho doi moi lan rut: trung binh {np.mean(n_doi):.2f}, nho nhat {min(n_doi)}, lon nhat {max(n_doi)}")
q_fn = np.percentile(fns, [2.5, 50, 97.5]); q_fp = np.percentile(fps, [2.5, 50, 97.5])
pd.DataFrame(dict(FN=fns, FP=fps)).to_csv(OUT / "dj_luat_noi_bo.csv", index=False)
print(f"\nluat o cohort noi bo qua 1.000 danh muc rut duoc:")
print(f"  bo sot: trung vi {q_fn[1]:.0f}, khoang 95 phan tram {q_fn[0]:.0f} toi {q_fn[2]:.0f}, bien do {q_fn[2]-q_fn[0]:.0f}")
print(f"  bao nham: trung vi {q_fp[1]:.0f}, khoang 95 phan tram {q_fp[0]:.0f} toi {q_fp[2]:.0f}, bien do {q_fp[2]-q_fp[0]:.0f}")

print("\n" + "=" * 30, "cham du doan")
tl = [bo[c] / REPS if c in bo else them[c] / REPS if c in them else 0.0 for c in sorted(DOI_DAY)]
print(f"DJ1 du doan: ca bon cho doi xuat hien o it nhat 80 phan tram so lan rut -> "
      f"{dict(zip([f'{a} {b}' for a, b in sorted(DOI_DAY)], [round(x, 3) for x in tl]))} -> "
      f"{'dat' if all(x >= 0.80 for x in tl) else 'TRUOT'}")
khac = [(k, v / REPS) for k, v in list(bo.items()) + list(them.items()) if k not in DOI_DAY and v / REPS >= 0.05]
print(f"DJ2 du doan: it nhat ba cap khac doi o it nhat 5 phan tram -> {len(khac)} cap {sorted((f'{a} {b}', round(p,3)) for (a,b),p in khac)} -> "
      f"{'dat' if len(khac) >= 3 else 'TRUOT'}")
print(f"DJ3 du doan: bien do bo sot nhieu nhat 5 o -> {q_fn[2]-q_fn[0]:.0f} -> {'dat' if q_fn[2]-q_fn[0] <= 5 else 'TRUOT'}")
print(f"DJ4 du doan: bien do bao nham nhieu nhat 15 o -> {q_fp[2]-q_fp[0]:.0f} -> {'dat' if q_fp[2]-q_fp[0] <= 15 else 'TRUOT'}")
