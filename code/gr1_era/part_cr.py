"""Dot CR: bang tra gene doan MIC so voi GCN hoi quy cua GR1 (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_cr.py > results/gr1_era_20261208/part_cr_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CR.md. Luat chep tu part_bv.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, _, _ = C.load()
Xfam, _, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index)
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
MIC = pd.read_csv(DATA / "mic.csv", index_col=0)
SP = json.load(open(DATA / "splits.json"))
G = np.load(DATA / "graphs.npz", allow_pickle=True); genomes = G["genomes"]
DA_BAO = {"AMP": (9.4371, 5.0492), "AUG": (6.3052, 3.3697), "AXO": (3.9566, 1.2944), "CHL": (6.0922, 3.8729), "FOX": (5.6798, 2.8495)}
rows = []
for d in GD:
    luat = pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index)
    tr = genomes[np.asarray(SP[d]["train"], dtype=int)]; te = genomes[np.asarray(SP[d]["test"], dtype=int)]
    g = pd.read_csv(ROOT / f"results/gr1_gcn/regression_{d}_test_predictions.csv").set_index("genome_id").reindex(te)
    y = MIC[d].reindex(te).to_numpy(float)
    assert np.allclose(g.MIC.to_numpy(), y)
    pg = g.prediction_MIC.to_numpy(float)
    rmse_g = float(np.sqrt(((pg - y) ** 2).mean())); mae_g = float(np.abs(pg - y).mean())
    assert abs(rmse_g - DA_BAO[d][0]) < 5.1e-5 and abs(mae_g - DA_BAO[d][1]) < 5.1e-5, (d, rmse_g, mae_g)   # khop so da cong bo
    ytr = MIC[d].reindex(tr).to_numpy(float); ltr = luat.reindex(tr).to_numpy(); lte = luat.reindex(te).to_numpy()
    mu = {v: ytr[ltr == v].mean() for v in (False, True)}; me = {v: np.median(ytr[ltr == v]) for v in (False, True)}
    p_mu = np.where(lte, mu[True], mu[False]); p_me = np.where(lte, me[True], me[False])
    rmse_l = float(np.sqrt(((p_mu - y) ** 2).mean())); mae_l = float(np.abs(p_me - y).mean())
    r2 = lambda p: float(1 - ((p - y) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    rows.append(dict(thuoc=d, n_kiem=len(te), luat_goi_kiem=int(lte.sum()), muc_khong=mu[False], muc_khang=mu[True],
                     rmse_gcn=rmse_g, rmse_luat=rmse_l, mae_gcn=mae_g, mae_luat=mae_l, r2_gcn=r2(pg), r2_luat=r2(p_mu),
                     phan_tan_gcn=float(pg.std() / y.std())))
T = pd.DataFrame(rows).set_index("thuoc")
T.round(4).to_csv(OUT / "cr_hoi_quy.csv")
pd.set_option("display.width", 220)
print("kiem nhat quan: RMSE va MAE cua GCN tinh lai khop so da cong bo o ca nam thuoc")
print(T.round(4).to_string())

print("\n" + "=" * 30, "cham du doan")
n1 = int((T.rmse_luat < T.rmse_gcn).sum()); n2 = int((T.mae_luat < T.mae_gcn).sum()); n3 = int((T.phan_tan_gcn <= 0.5).sum())
print(f"CR1 du doan: bo doan hai muc RMSE thap hon GCN o it nhat 4 tren 5 -> {n1}/5 -> {'dat' if n1 >= 4 else 'TRUOT'}")
print(f"CR2 du doan: bo doan hai muc MAE thap hon GCN o it nhat 4 tren 5 -> {n2}/5 -> {'dat' if n2 >= 4 else 'TRUOT'}")
print(f"CR3 du doan: do phan tan GCN nhieu nhat 0,5 o it nhat 3 tren 5 -> {T.phan_tan_gcn.round(3).to_dict()} -> {n3}/5 -> {'dat' if n3 >= 3 else 'TRUOT'}")
