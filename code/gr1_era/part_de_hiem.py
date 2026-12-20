"""Dot DE, phan lam sau thu nam: mo hinh hong o ho CO CHE hiem trong tap huan luyen (dem thu hai muoi hai).

Khong co du doan chot truoc. Tep nay thay cach giai thich "pha loang do gop trung binh" ma em viet truoc do trong
chinh dem nay: phep do bo gen tong hop (part_de_tong_hop2.py) cho thay giu mot ho co che va cong them 29 ho ngoai
danh muc gan nhu khong lam tut diem, nen pha loang khong giai thich duoc cho cat hong.

  /c/Python313/python.exe code/gr1_era/part_de_hiem.py > results/gr1_era_20261209/part_de_hiem_console.txt
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K  # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
Xe, Ye, sv = K.load_external()
Xi, _, _, _ = K.load_internal()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
HO = list(Xi.columns)
G = np.load(DATA / "graphs.npz", allow_pickle=False)
splits = json.loads((DATA / "splits.json").read_text())

rows, chi_tiet = [], []
for d in GD:
    tr = G["genomes"][np.asarray(splits[d]["train"], dtype=int)]
    dem_tr = (Xi.reindex(tr).to_numpy() > 0).sum(axis=0)
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y = g.y.to_numpy() > 0; p = g.probability.to_numpy()
    X = Xe.loc[g.key]
    lu = K.rule_pred(X, CAT, d)
    cols = [c for c in HO if c in CAT[d]]
    thap = y & lu & (p < 0.5); cao = y & lu & (p >= 0.5)
    for ten, m in (("diem duoi 0,5", thap), ("diem tu 0,5", cao)):
        dem = Counter(c for i in np.where(m)[0] for c in cols if X.iloc[i][c] > 0)
        for ho, n in dem.most_common():
            chi_tiet.append(dict(thuoc=d, nhom=ten, ho=ho, so_bo_gen=n, so_bo_gen_huan_luyen=int(dem_tr[HO.index(ho)])))
    tv_thap = np.median([dem_tr[HO.index(c)] for i in np.where(thap)[0] for c in cols if X.iloc[i][c] > 0]) if thap.any() else np.nan
    tv_cao = np.median([dem_tr[HO.index(c)] for i in np.where(cao)[0] for c in cols if X.iloc[i][c] > 0]) if cao.any() else np.nan
    rows.append(dict(thuoc=d, R_mang_ho_danh_muc=int((y & lu).sum()), diem_duoi_05=int(thap.sum()),
                     trung_vi_huan_luyen_nhom_thap=tv_thap, trung_vi_huan_luyen_nhom_cao=tv_cao))
T = pd.DataFrame(rows); D = pd.DataFrame(chi_tiet)
T.round(2).to_csv(OUT / "de_ho_hiem.csv", index=False)
D.to_csv(OUT / "de_ho_hiem_chi_tiet.csv", index=False)
pd.set_option("display.width", 240)
print(T.to_string(index=False))
print("\nho co che cua tung nhom (so bo gen ngoai cohort, va so bo gen huan luyen mang ho ay):")
print(D.to_string(index=False))
print("\nso bo gen huan luyen mang tung ho danh muc, theo thuoc:")
for d in GD:
    tr = G["genomes"][np.asarray(splits[d]["train"], dtype=int)]
    dem_tr = (Xi.reindex(tr).to_numpy() > 0).sum(axis=0)
    print(f"  {d}: " + ", ".join(f"{c} {int(dem_tr[HO.index(c)])}" for c in HO if c in CAT[d]))
print("\n=> doc: mo hinh goi dung o ho co che no gap nhieu khi huan luyen, va hong o ho co che hiem.")

# ------------------------------------------------------------------ them: dem roi rac, khong trung lap bo gen
print("\ndem roi rac (mot bo gen chi tinh mot lan):")
for d in GD:
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y = g.y.to_numpy() > 0; p = g.probability.to_numpy(); X = Xe.loc[g.key]
    lu = K.rule_pred(X, CAT, d)
    tr = G["genomes"][np.asarray(splits[d]["train"], dtype=int)]
    dem_tr = (Xi.reindex(tr).to_numpy() > 0).sum(axis=0)
    hiem = [c for c in HO if c in CAT[d] and dem_tr[HO.index(c)] <= 5]
    if not hiem:
        print(f"  {d}: khong co ho danh muc nao hiem (tu 5 bo gen huan luyen tro xuong)")
        continue
    co_hiem = (X[hiem].to_numpy() > 0).any(axis=1)
    thap = y & lu & (p < 0.5)
    print(f"  {d}: ho danh muc hiem {hiem} | ca khang mang ho hiem {int((y & lu & co_hiem).sum())}, "
          f"trong do diem duoi 0,5: {int((thap & co_hiem).sum())} | ca diem thap khong mang ho hiem: "
          f"{int((thap & ~co_hiem).sum())}")
