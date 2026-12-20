"""Dot Q: GCN duoi cach chia theo thoi ky, doc ket qua cua train_era.py.

  python code/gr1_era/part_q.py > results/gr1_era_20261208/part_q_console.txt

Kien truc, optimizer, so epoch, nguong 0,5 deu giu nguyen cua code/gr1_gcn/train.py. Chi doi cach
chia: tap kiem la tron mot thoi ky, tap huan luyen va kiem tra la thoi ky kia chia 90 va 10.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K    # noqa: E402
import common as C  # noqa: E402

K.utf8()
DRUGS = ["AMP", "AUG", "AXO", "CHL", "FOX"]
DIRS = {"train_moi_kiem_cu": "cu", "train_cu_kiem_moi": "moi"}
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.values <= 2016
band = C.band(Xacc)
Xe, Ye, _ = K.load_external()
cat_sua = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)


def met(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return dict(R=int(t.sum()), FN=fn, FP=fp, TP=tp, bo_sot=fn / max(tp + fn, 1),
                f1=2 * tp / max(2 * tp + fn + fp, 1))


rows = []
for direction, era_te in DIRS.items():
    d_out = OUT / ("gcn_" + direction)
    for drug in DRUGS:
        f = d_out / f"classification_{drug}_test_predictions.csv"
        if not f.exists():
            print(f"THIEU {f}")
            continue
        g = pd.read_csv(f, dtype={"genome_id": str}).set_index("genome_id")
        idx = g.index
        t = g.y.to_numpy() > 0.5
        rows.append(dict(nhanh="GCN khac thoi ky", thuoc=drug, thoi_ky=era_te,
                         **met(t, g.probability.to_numpy() >= 0.5)))
        # luat tra gene tren dung cac bo gen do
        rows.append(dict(nhanh="luat tra gene", thuoc=drug, thoi_ky=era_te,
                         **met(t, K.rule_pred(Xfam.loc[idx], cat_sua, drug))))
        # LR accessory khac thoi ky tren dung cac bo gen do
        yv = Y[drug]; ok = yv.notna().to_numpy()
        yall = np.where(ok, yv.to_numpy(), 0).astype(int)
        te_pos = np.array([s.index.get_loc(i) for i in idx])
        tr_pos = np.where(ok & (old if era_te == "moi" else ~old))[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(Xacc[tr_pos][:, band], yall[tr_pos]) \
            .predict_proba(Xacc[te_pos][:, band])[:, 1]
        rows.append(dict(nhanh="LR accessory khac thoi ky", thuoc=drug, thoi_ky=era_te, **met(t, p >= 0.5)))
Q = pd.DataFrame(rows)
Q.round(4).to_csv(OUT / "q_gcn_by_era.csv", index=False)
print("theo thuoc:"); print(Q.round(4).to_string(index=False))

print("\n" + "=" * 30, "gop 5 thuoc")
g = Q.groupby(["nhanh", "thoi_ky"]).agg(R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
g["bo_sot_gop"] = (g.FN / g.R).round(4)
g["f1_gop"] = (2 * g.TP / (2 * g.TP + g.FN + g.FP)).round(4)
print(g.to_string())
g.to_csv(OUT / "q_gcn_pooled.csv")

print("\n" + "=" * 30, "doi chieu: GCN da cong bo, chia ngau nhien, 234 bo gen tap kiem")
rows = []
for drug in DRUGS:
    f = ROOT / f"results/gr1_gcn/classification_{drug}_test_predictions.csv"
    if not f.exists():
        continue
    p = pd.read_csv(f, dtype={"genome_id": str}).set_index("genome_id")
    is_old = pd.Series(old, index=s.index).reindex(p.index).to_numpy()
    for e, m in (("cu", is_old), ("moi", ~is_old)):
        if m.sum() == 0 or (p.y.to_numpy()[m] > 0.5).sum() == 0:
            continue
        rows.append(dict(nhanh="GCN da cong bo, chia ngau nhien", thuoc=drug, thoi_ky=e, n=int(m.sum()),
                         **met(p.y.to_numpy()[m] > 0.5, p.probability.to_numpy()[m] >= 0.5)))
P = pd.DataFrame(rows)
print(P.round(4).to_string(index=False)); P.round(4).to_csv(OUT / "q_gcn_published_by_era.csv", index=False)
gp = P.groupby("thoi_ky").agg(R=("R", "sum"), FN=("FN", "sum"), FP=("FP", "sum"), TP=("TP", "sum"))
gp["bo_sot_gop"] = (gp.FN / gp.R).round(4)
gp["f1_gop"] = (2 * gp.TP / (2 * gp.TP + gp.FN + gp.FP)).round(4)
print(gp.to_string())
print("\nCHU Y: tap kiem khac nhau. GCN da cong bo chi duoc cham tren 234 bo gen (98 cu, 136 moi),")
print("con nhanh khac thoi ky duoc cham tren tron mot thoi ky (454 hoac 713). Khong duoc tru hai")
print("con so gop cho nhau; chi doc chung nhu hai phep do rieng.")
