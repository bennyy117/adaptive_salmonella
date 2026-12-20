"""Dot DH: mo hinh hong o cac to hop ho gene no chua tung thay khong (dem thu hai muoi hai).

  /c/Python313/python.exe code/gr1_era/part_dh.py > results/gr1_era_20261209/part_dh_console.txt

Moi dinh nghia chep tu results/gr1_era_20261209/PREREGISTRATION_DH.md.
"""
import json
import sys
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
    Mt = Xi.reindex(tr).to_numpy() > 0
    thay = {tuple(np.flatnonzero(r)) for r in Mt}
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()].reset_index(drop=True)
    y = g.y.to_numpy() > 0; p = g.probability.to_numpy(); keys = g.key.to_numpy()
    lu = K.rule_pred(Xe.loc[keys], CAT, d); k = int(lu.sum())
    o = np.lexsort((keys, -p)); goi = np.zeros(len(keys), bool); goi[o[:k]] = True
    Xm = Xe.loc[keys].to_numpy() > 0
    la = np.array([tuple(np.flatnonzero(Xm[i])) not in thay for i in range(len(keys))])
    sot = y & ~goi
    r = dict(thuoc=d, so_to_hop_huan_luyen=len(thay), R=int(y.sum()), bo_sot=int(sot.sum()),
             sot_to_hop_la=int((sot & la).sum()), ti_sot_la=float((sot & la).sum() / max(sot.sum(), 1)),
             R_da_thay=int((y & ~la).sum()), sot_da_thay=int((sot & ~la).sum()),
             R_la=int((y & la).sum()), sot_la=int((sot & la).sum()))
    r["ti_bo_sot_da_thay"] = r["sot_da_thay"] / max(r["R_da_thay"], 1)
    r["ti_bo_sot_la"] = r["sot_la"] / max(r["R_la"], 1)
    rows.append(r)
    for i in np.where(sot)[0]:
        chi_tiet.append(dict(thuoc=d, khoa=keys[i], serovar=g.serovar[i], diem=float(p[i]),
                             to_hop=" ".join(HO[j] for j in np.flatnonzero(Xm[i])) or "(khong ho nao)", to_hop_la=bool(la[i])))
T = pd.DataFrame(rows); D = pd.DataFrame(chi_tiet)
T.round(4).to_csv(OUT / "dh_to_hop_la.csv", index=False)
D.to_csv(OUT / "dh_ca_bo_sot.csv", index=False)
pd.set_option("display.width", 260)
print(T.round(3).to_string(index=False))
print("\nto hop hay gap nhat trong cac ca bo sot:")
print(D.groupby(["to_hop_la", "to_hop"]).size().sort_values(ascending=False).head(10).to_string())

R_t = int(T.R_da_thay.sum()); s_t = int(T.sot_da_thay.sum()); R_l = int(T.R_la.sum()); s_l = int(T.sot_la.sum())
ti_t = s_t / max(R_t, 1); ti_l = s_l / max(R_l, 1)
print(f"\ngop: to hop da thay {s_t} bo sot tren {R_t} ca khang ({ti_t:.4f}); "
      f"to hop la {s_l} tren {R_l} ({ti_l:.4f}); so to hop huan luyen nhieu nhat {int(T.so_to_hop_huan_luyen.max())}")
print("\n" + "=" * 30, "cham du doan")
ti1 = float(D.to_hop_la.mean())
print(f"DH1 du doan: it nhat mot nua ca bo sot co to hop la -> {ti1:.4f} ({int(D.to_hop_la.sum())}/{len(D)}) -> "
      f"{'dat' if ti1 >= 0.50 else 'TRUOT'}")
print(f"DH2 du doan: ti le bo sot nhom to hop da thay duoi 0,10 -> {ti_t:.4f} -> {'dat' if ti_t < 0.10 else 'TRUOT'}")
g3 = ti_l / ti_t if ti_t > 0 else np.inf
print(f"DH3 du doan: nhom to hop la cao gap it nhat ba lan -> {g3:.2f} lan -> {'dat' if g3 >= 3 else 'TRUOT'}")
mx = int(T.so_to_hop_huan_luyen.max())
print(f"DH4 du doan: so to hop khac nhau trong tap huan luyen duoi 60 -> nhieu nhat {mx} -> {'dat' if mx < 60 else 'TRUOT'}")
