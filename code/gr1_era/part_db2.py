"""Dot DB, phan lam sau: blaCARB song o dai trung gian cua AUG, nen nhan S/R khong hoi duoc dieu treo so 20.

Khong co du doan chot truoc; day la phan lam sau cua dem thu hai muoi hai, va cung la noi in cac con so co so
ma deck 82 trich (co cohort, bang Concl voi blaCARB).

  /c/Python313/python.exe code/gr1_era/part_db2.py > results/gr1_era_20261209/part_db2_console.txt
"""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xi, Yi, _, _ = K.load_internal()
Xi = Xi.reindex(s.index)
Xe, Ye, sv = K.load_external()
print(f"co cohort: noi bo {len(Xi)} bo gen Typhimurium, ngoai cohort {len(Xe)} bo gen, {sv.nunique()} serovar")
print("serovar ngoai cohort:", sv.value_counts().to_dict())
carb = Xi["blaCARB"].to_numpy() > 0
T = pd.crosstab(s["AUG_c"].reindex(Xi.index), pd.Series(carb, index=Xi.index, name="mang_blaCARB"))
T = T.reindex(index=["S", "I", "R"], columns=[False, True]).fillna(0).astype(int)
T.columns = ["khong mang", "mang blaCARB"]
print("\nAUG, cot ket luan cua NARMS, theo chuyen mang blaCARB:\n" + T.to_string())
print(f"\nti le mang blaCARB trong nhom trung gian: {T.loc['I', 'mang blaCARB'] / T.loc['I'].sum():.4f}")
print(f"ti le trong nhom khang: {T.loc['R', 'mang blaCARB'] / T.loc['R'].sum():.4f}; "
      f"nhom nhay: {T.loc['S', 'mang blaCARB'] / T.loc['S'].sum():.4f}")
print("\n=> nhan cohort ngoai bo trung gian, nen no loai dung cai o ma blaCARB nam; dieu treo so 20 can gia tri MIC.")
