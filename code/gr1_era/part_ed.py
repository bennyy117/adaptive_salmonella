"""Dot ED: co khong can nhan co them duoc gi cho co hau kiem khong (dem thu hai muoi sau).

  /c/Python313/python.exe code/gr1_era/part_ed.py > results/gr1_era_20261213/part_ed_console.txt

Moi dinh nghia chep tu results/gr1_era_20261213/PREREGISTRATION_ED.md.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261213"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
BO = {"mdsA", "mdsB"}
_re = re.compile(r"=.*$")
rc = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)


def tap(x):
    if not isinstance(x, str):
        return ""
    return " ".join(sorted({_re.sub("", t.strip().strip('"')) for t in x.strip('"').split(",") if t.strip()} - BO))


ALS = dict(zip(rc.key.astype(str), rc.AMR_genotypes.map(tap)))
DIEM = pd.read_csv(OUT / "ec_diem_khong_can_nhan.csv", dtype={"bo_gen": str}).set_index("bo_gen").diem
Xi, Yi, _, _ = K.load_internal()
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)

o = []
for d in K.PRIMARY:
    y = Yi[d].dropna(); ids = list(y.index)
    yv = y.to_numpy() > 0
    lu = K.rule_pred(Xi.loc[ids], CAT, d)
    g = {}
    for i, k in enumerate(ids):
        g.setdefault(ALS.get(str(k), ""), []).append(i)
    fl = np.zeros(len(ids), bool)
    for v in g.values():
        if yv[v].any() and (~yv[v]).any():
            fl[v] = True
    for i, k in enumerate(ids):
        o.append(dict(bo_gen=k, thuoc=d, co_allele=bool(ALS.get(str(k), "")), luat_goi=bool(lu[i]),
                      khang=bool(yv[i]), sai=bool(yv[i] != lu[i]), co_hau_kiem=bool(fl[i]),
                      diem=float(DIEM.get(k, np.nan))))
O = pd.DataFrame(o)
O.to_csv(OUT / "ed_o.csv", index=False)
han = O[O.co_allele]
ngan_sach = int((han.co_hau_kiem).sum())
print(f"tong o noi bo bay thuoc: {len(O)}; o cua bo gen co mang allele: {len(han)}")
print(f"ngan sach lay tu co hau kiem ban han che: {ngan_sach} o, trong do o sai cua luat: {int(han[han.co_hau_kiem].sai.sum())}")

am = O[~O.luat_goi].copy()          # mo hinh EC cham tren nhom luat goi am
am = am[am.diem.notna()]
cach = {}
cach["(a) co hau kiem ban han che"] = han[han.co_hau_kiem]
b = am.sort_values("diem", ascending=False).head(ngan_sach)
cach["(b) xep hang theo mo hinh EC"] = b
nua = ngan_sach // 2
tron = pd.concat([han[han.co_hau_kiem].head(nua),
                  am.sort_values("diem", ascending=False).head(ngan_sach - nua)]).drop_duplicates(["bo_gen", "thuoc"])
cach["(c) tron, nua moi ben"] = tron
rows = []
for ten, q in cach.items():
    rows.append(dict(cach=ten, so_o_do_lai=len(q), o_sai_bat_duoc=int(q.sai.sum()),
                     bo_sot_bat_duoc=int((q.sai & q.khang).sum()), bao_nham_bat_duoc=int((q.sai & ~q.khang).sum())))
T = pd.DataFrame(rows)
T.to_csv(OUT / "ed_ba_cach.csv", index=False)
pd.set_option("display.width", 220)
print("\n" + T.to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
a_ = int(T[T.cach.str.startswith("(a)")].o_sai_bat_duoc.iloc[0])
b_ = int(T[T.cach.str.startswith("(b)")].o_sai_bat_duoc.iloc[0])
c_ = int(T[T.cach.str.startswith("(c)")].o_sai_bat_duoc.iloc[0])
print(f"ED1 du doan: cach (b) bat it hon cach (a) -> {b_} so {a_} -> {'dat' if b_ < a_ else 'TRUOT'}")
print(f"ED2 du doan: cach (c) khong bat nhieu hon cach (a) -> {c_} so {a_} -> {'dat' if c_ <= a_ else 'TRUOT'}")
print(f"ED3 du doan: cach (b) bat duoc it nhat mot o sai -> {b_} -> {'dat' if b_ >= 1 else 'TRUOT'}")
print(f"ED4 du doan: cach (a) tot nhat trong ba cach -> {a_} so {b_} va {c_} -> "
      f"{'dat' if a_ >= b_ and a_ >= c_ else 'TRUOT'}")
