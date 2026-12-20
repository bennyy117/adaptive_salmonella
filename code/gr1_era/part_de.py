"""Dot DE: mo hinh bo sot bo gen ngoai cohort vi no mang ho gene nao (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_de.py > results/gr1_era_20261209/part_de_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DE.md. Ngan sach va danh muc chep tu part_da.py.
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
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
DO = pd.read_csv(OUT / "dd_do_mot_ho.csv")
Xi, _, _, _ = K.load_internal()
G = np.load(DATA / "graphs.npz", allow_pickle=False)
splits = json.loads((DATA / "splits.json").read_text())
HO = list(Xi.columns)

rows, chi_tiet = [], []
for d in GD:
    do = DO[DO.thuoc == d].set_index("ho")
    train_ids = G["genomes"][np.asarray(splits[d]["train"], dtype=int)]
    dem_train = (Xi.reindex(train_ids).to_numpy() > 0).sum(axis=0)
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y = (g.y.to_numpy() > 0); p = g.probability.to_numpy(); keys = g.key.to_numpy()
    lu = K.rule_pred(Xe.loc[keys], CAT, d); k = int(lu.sum())
    thu_tu = np.lexsort((keys, -p)); goi = np.zeros(len(keys), bool); goi[thu_tu[:k]] = True
    sot = np.where(y & ~goi)[0]
    Xm = Xe.loc[keys].to_numpy() > 0
    for i in sot:
        ho_mang = [HO[j] for j in np.flatnonzero(Xm[i])]
        pm = [float(do.at[h, "xac_suat"]) for h in ho_mang] or [0.0]
        chi_tiet.append(dict(thuoc=d, khoa=keys[i], serovar=g.serovar[i], diem=float(p[i]),
                             ho_mang=" ".join(ho_mang) if ho_mang else "(khong ho nao)",
                             do_lon_nhat=max(pm), trong_danh_muc=any(h in CAT[d] for h in ho_mang)))
    S = pd.DataFrame([r for r in chi_tiet if r["thuoc"] == d])
    dem = Counter(h for r in chi_tiet if r["thuoc"] == d for h in r["ho_mang"].split() if h in HO)
    hay = dem.most_common(1)[0] if dem else ("(khong)", 0)
    ho_sot = sorted(dem)
    cao = [h for h in HO if h in do.index and do.at[h, "xac_suat"] >= 0.5]
    rows.append(dict(thuoc=d, R=int(y.sum()), ngan_sach=k, bo_sot=len(S),
                     do_trung_vi=float(S.do_lon_nhat.median()) if len(S) else np.nan,
                     ti_trong_danh_muc=float(S.trong_danh_muc.mean()) if len(S) else np.nan,
                     ho_hay_gap=hay[0], lan=hay[1],
                     do_cua_ho_hay_gap=float(do.at[hay[0], "xac_suat"]) if hay[0] in do.index else np.nan,
                     train_tv_ho_sot=float(np.median([dem_train[HO.index(h)] for h in ho_sot])) if ho_sot else np.nan,
                     train_tv_ho_cao=float(np.median([dem_train[HO.index(h)] for h in cao])) if cao else np.nan,
                     ho_cao=" ".join(cao)))
T = pd.DataFrame(rows); D = pd.DataFrame(chi_tiet)
T.round(4).to_csv(OUT / "de_bo_sot_ngoai.csv", index=False)
D.round(4).to_csv(OUT / "de_bo_gen_bo_sot.csv", index=False)
pd.set_option("display.width", 260)
print(T.round(3).to_string(index=False))
print("\nserovar cua cac ca bo sot:\n" + D.groupby(["thuoc", "serovar"]).size().to_string())
print("\nho gene hay gap trong cac ca bo sot, theo thuoc:")
for d in GD:
    dem = Counter(h for r in chi_tiet if r["thuoc"] == d for h in r["ho_mang"].split() if h in HO)
    do = DO[DO.thuoc == d].set_index("ho")
    print(f"  {d}: " + ", ".join(f"{h} {n} lan (do {do.at[h,'xac_suat']:.3f})" for h, n in dem.most_common(6)))
print("\nvai ca bo sot, de doc:\n" + D.sort_values("diem").head(8).round(4).to_string(index=False))

print("\n" + "=" * 30, "cham du doan")
tv = float(D.do_lon_nhat.median())
print(f"DE1 du doan: trung vi xac suat do lon nhat trong cac ca bo sot duoi 0,50 -> {tv:.4f} -> {'dat' if tv < 0.50 else 'TRUOT'}")
ti = float(D.trong_danh_muc.mean())
print(f"DE2 du doan: it nhat mot nua ca bo sot mang ho trong danh muc -> {ti:.4f} -> {'dat' if ti >= 0.50 else 'TRUOT'}")
n3 = int(((T.do_cua_ho_hay_gap < 0.5) | T.do_cua_ho_hay_gap.isna()).sum())
print(f"DE3 du doan: ho hay gap nhat co xac suat do duoi 0,50 -> {n3}/5 thuoc "
      f"({dict(zip(T.thuoc, T.do_cua_ho_hay_gap.round(3)))}) -> {'dat' if n3 >= 3 else 'TRUOT'}")
a = float(np.nanmedian(T.train_tv_ho_sot)); b = float(np.nanmedian(T.train_tv_ho_cao))
print(f"DE4 du doan: ho giai thich ca bo sot it gap hon trong tap huan luyen -> trung vi {a:.1f} so {b:.1f} -> "
      f"{'dat' if a < b else 'TRUOT'}")
