"""Dot AH, phan nam: bon o con lai deu la AUG va deu mang blaCARB. Co nen them mot dong danh muc?

  python code/gr1_catalog/part_ah5.py > results/gr1_catalog_20261208/part_ah5_console.txt

Khong co du doan chot truoc. Day la phep tinh gia cho nguoi giu canon.py: them blaCARB vao cot AUG
thi duoc bao nhieu o va mat bao nhieu lan bao nham, noi bo va ngoai cohort.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
Xe, Ye, serovar = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
print("cot AUG cua danh muc sua:", sorted(cat_sua["AUG"]))
print("blaCARB co trong cot AMP khong:", "blaCARB" in cat_sua["AMP"])

for ten, Xf, Yf in (("noi bo (1.167 Typhimurium)", Xfam, Y), ("ngoai cohort (2.518)", Xe, Ye)):
    print("\n" + "=" * 30, ten)
    if "blaCARB" not in Xf.columns:
        print("  khong co cot blaCARB"); continue
    carb = Xf["blaCARB"].to_numpy() > 0
    print(f"  mang blaCARB: {int(carb.sum())} bo gen")
    for d in ("AMP", "AUG", "AXO", "FOX"):
        yv = Yf[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int) == 1
        a = ok & carb; b = ok & ~carb
        lo, hi = K.wilson(int((y & a).sum()), int(a.sum())) if a.sum() else (np.nan, np.nan)
        print(f"  {d}: trong bo gen mang blaCARB {int((y & a).sum())}/{int(a.sum())} "
              f"= {(y & a).sum() / max(a.sum(), 1):.4f} [{lo:.4f}; {hi:.4f}] khang; "
              f"ngoai ra {int((y & b).sum())}/{int(b.sum())} = {(y & b).sum() / max(b.sum(), 1):.4f}")

print("\n" + "=" * 30, "them blaCARB vao cot AUG: duoc may o, mat may lan bao nham")
for ten, Xf, Yf in (("noi bo", Xfam, Y), ("ngoai cohort", Xe, Ye)):
    yv = Yf["AUG"]; ok = yv.notna().to_numpy()
    y = np.where(ok, yv.to_numpy(), 0).astype(int) == 1
    r0 = K.rule_pred(Xf, cat_sua, "AUG")
    cat2 = {k: set(v) for k, v in cat_sua.items()}
    cat2["AUG"] = cat2["AUG"] | {"blaCARB"}
    r1 = K.rule_pred(Xf, cat2, "AUG")
    t = ok & y
    print(f"  {ten}: {int(ok.sum())} bo gen co nhan, {int(t.sum())} khang")
    print(f"    truoc: bo sot {int((t & ~r0).sum())}, bao nham {int((ok & ~y & r0).sum())}")
    print(f"    sau:   bo sot {int((t & ~r1).sum())}, bao nham {int((ok & ~y & r1).sum())}")
    them = (r1 & ~r0) & ok
    print(f"    {int(them.sum())} bo gen doi tu nhay sang khang; trong so ay "
          f"{int((them & y).sum())} dung, {int((them & ~y).sum())} sai")
