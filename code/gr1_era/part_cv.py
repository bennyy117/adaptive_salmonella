"""Dot CV: GCN co ho gene lam nut (CL, hat 7) dua vao gene nao (dem thu hai muoi mot).

  /c/Python313/python.exe code/gr1_era/part_cv.py > results/gr1_era_20261208/part_cv_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CV.md. Doc mo hinh tot nhat cua cl_identity_amr_seed7/,
bo tung nut ho gene khoi do thi tap kiem, do muc tut dien tich ROC.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
MO = OUT / "cl_identity_amr_seed7"
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import train as T                 # noqa: E402
import train_identity as TI       # noqa: E402
import train_identity_amr as TA   # noqa: E402
import cat as K                   # noqa: E402

K.utf8()
torch.set_num_threads(2)
data = T.GraphDataset()
ids_all, n_nodes = TI.node_ids(data)
Xfam, _, _, _ = K.load_internal()
FAM = list(Xfam.columns)
fam = (Xfam.reindex(data.ids).to_numpy() > 0)
splits = json.loads((T.DATA / "splits.json").read_text())
crit = nn.BCEWithLogitsLoss()
rows = []
for drug in ["AMP", "AUG", "AXO", "CHL", "FOX"]:
    ck = torch.load(MO / f"{drug}_best.pt", weights_only=False)
    train, val, test = [np.asarray(splits[drug][k], dtype=int) for k in ["train", "val", "test"]]
    B = TA.Batcher(data, ids_all, n_nodes, fam.copy()); B.prepare(train)
    y = data.y[:, list(data.drugs).index(drug)]
    model = TI.GR1Identity(n_nodes + len(FAM)); model.load_state_dict(ck["state_dict"]); model.eval()

    def auc_with(f_mat):
        B.fam = f_mat
        _, pr = TA.inference(model, B, test, y, crit)
        return roc_auc_score(y[test], pr)

    full = auc_with(fam.copy())
    saved = pd.read_csv(MO / f"{drug}_test_predictions.csv")
    assert abs(roc_auc_score(saved.y, saved.probability) - full) < 1e-6, drug     # khop du doan da luu cua hat 7
    for j, f in enumerate(FAM):
        n_te = int(fam[test, j].sum())
        if n_te == 0:
            rows.append(dict(thuoc=drug, ho=f, bo_gen_kiem_mang=0, muc_quan_trong=0.0)); continue
        fm = fam.copy(); fm[:, j] = False
        rows.append(dict(thuoc=drug, ho=f, bo_gen_kiem_mang=n_te, muc_quan_trong=full - auc_with(fm)))
    rows.append(dict(thuoc=drug, ho="BO HET", bo_gen_kiem_mang=int(fam[test].any(axis=1).sum()),
                     muc_quan_trong=full - auc_with(np.zeros_like(fam))))
    rows.append(dict(thuoc=drug, ho="DU", bo_gen_kiem_mang=len(test), muc_quan_trong=full))
    print(f"   ... {drug} xong, dien tich ROC du {full:.4f}", flush=True)
R = pd.DataFrame(rows)
R.round(5).to_csv(OUT / "cv_bo_nut.csv", index=False)
pd.set_option("display.width", 200)
top = {}
for drug, q in R[~R.ho.isin(["BO HET", "DU"])].groupby("thuoc"):
    q = q.sort_values("muc_quan_trong", ascending=False)
    print(f"\n{drug}: ba ho quan trong nhat\n" + q.head(3)[["ho", "bo_gen_kiem_mang", "muc_quan_trong"]].round(4).to_string(index=False))
    mx = q.muc_quan_trong.max(); top[drug] = (set(q[q.muc_quan_trong == mx].ho), list(q.ho.head(2)))
bh = R[R.ho == "BO HET"].set_index("thuoc").muc_quan_trong
print("\nbo het ho gene, muc tut theo thuoc:", bh.round(4).to_dict(), "| trung binh", round(float(bh.mean()), 4))

print("\n" + "=" * 30, "cham du doan")
c1 = "blaCMY" in top["AXO"][0] and "blaCMY" in top["FOX"][0]
print(f"CV1 du doan: blaCMY dung dau o AXO va FOX -> AXO {sorted(top['AXO'][0])}, FOX {sorted(top['FOX'][0])} -> {'dat' if c1 else 'TRUOT'}")
print(f"CV2 du doan: floR dung dau o CHL -> {sorted(top['CHL'][0])} -> {'dat' if 'floR' in top['CHL'][0] else 'TRUOT'}")
c3 = bool(top["AMP"][0] & {"blaTEM", "blaCARB", "blaCMY"})
print(f"CV3 du doan: AMP dung dau la blaTEM, blaCARB hoac blaCMY -> {sorted(top['AMP'][0])} -> {'dat' if c3 else 'TRUOT'}")
print(f"CV4 du doan: bo het ho gene tut it nhat 0,05 -> {bh.mean():.4f} -> {'dat' if bh.mean() >= 0.05 else 'TRUOT'}")
print(f"CV5 du doan: blaCARB trong hai ho dau o AUG -> {top['AUG'][1]} -> {'dat' if 'blaCARB' in top['AUG'][1] else 'TRUOT'}")
