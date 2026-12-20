"""Dot CM: GCN cua GR1 da cong bo, huan luyen lau hon (dem thu hai muoi mot).

  /c/Python313/python.exe code/gr1_era/part_cm.py > results/gr1_era_20261208/part_cm_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CM.md. Doc ket qua cua train_long.py (cm_long/), so voi
ket qua goc, do trong dong nhu dot BZ, dem don vi an chet nhu measure_collapse.py cua thang 11.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
CM = OUT / "cm_long"
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import train as T   # noqa: E402
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
torch.set_num_threads(2)
s, _, _ = C.load()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
GOC = {"AMP": 0.7891, "AUG": 0.8346, "AXO": 0.6692, "CHL": 0.8478, "FOX": 0.6494}
data = T.GraphDataset()
splits = json.loads((T.DATA / "splits.json").read_text())


def trong_cum(y, sc, cl):
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k
        r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]
            hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


def don_vi_chet(path, drug):
    """So don vi an cua dau phan loai co dau ra ReLU bang 0 o moi do thi trong 1.167 do thi (nhu measure_collapse.py)."""
    train = np.asarray(splits[drug]["train"], dtype=int)
    data.prepare(train)
    ck = torch.load(path, weights_only=False)
    m = T.GR1GCN(); m.load_state_dict(ck["state_dict"]); m.eval()
    pooled = []
    with torch.no_grad():
        for start in range(0, len(data.y), 32):
            ix = np.arange(start, min(start + 32, len(data.y)))
            ax, adj, sizes = data.batch(ix)
            h = torch.relu(ax @ m.w1 + m.b1)
            h = torch.relu(torch.sparse.mm(adj, h) @ m.w2 + m.b2)
            pooled.append(torch.stack([p.mean(dim=0) for p in torch.split(h, sizes)]))
    z = torch.cat(pooled).numpy()
    pre = z @ m.head[0].weight.detach().numpy().T + m.head[0].bias.detach().numpy()
    return int((~(pre > 0).any(axis=0)).sum())


assert don_vi_chet(ROOT / "results/gr1_gcn/models/classification_AMP_best.pt", "AMP") == 41     # khop do dac thang 11
rows = []; hon = cap = 0.0
for d in GD:
    mp = CM / f"{d}_metrics.json"
    if not mp.exists():
        print("chua xong", d); continue
    M = json.loads(mp.read_text())
    g = pd.read_csv(CM / f"{d}_test_predictions.csv"); g2 = pd.read_csv(CM / f"{d}_test_predictions_200.csv")
    y = g.y.to_numpy().astype(int)
    h, c_ = trong_cum(y, g.probability.to_numpy(), s.k150.reindex(g.genome_id).to_numpy()); hon += h; cap += c_
    h2, c2 = trong_cum(y, g2.probability.to_numpy(), s.k150.reindex(g2.genome_id).to_numpy())
    rows.append(dict(thuoc=d, epoch_chay=M["epochs_run"], ck_200=M["200"]["best_epoch"], ck_dai=M["dai"]["best_epoch"],
                     auc_goc=GOC[d], auc_200=roc_auc_score(y, g2.probability), auc_dai=roc_auc_score(y, g.probability),
                     bce_val_200=M["200"]["best_val_loss"], bce_val_dai=M["dai"]["best_val_loss"],
                     trong_dong_200=h2 / c2, trong_dong_dai=h / c_ if c_ else np.nan,
                     chet_200=don_vi_chet(CM / f"{d}_best_200.pt", d), chet_dai=don_vi_chet(CM / f"{d}_best_dai.pt", d)))
    print(f"   ... {d} xong", flush=True)
if not rows:
    sys.exit("chua thuoc nao xong")
R = pd.DataFrame(rows).set_index("thuoc")
R.round(4).to_csv(OUT / "cm_lau_hon.csv")
pd.set_option("display.width", 220)
print(R.round(4).to_string())
lech = (R.auc_200 - R.auc_goc).abs()
print("\nkiem lap lai (khong phai du doan): checkpoint 200 epoch dau trong vong 0,01 cua ket qua goc ->",
      lech.round(4).to_dict(), "->", "dat" if (lech <= 0.01).all() else "KHONG")
if len(R) == 5:
    w = hon / cap
    print(f"trung binh: goc {R.auc_goc.mean():.4f} | 200 epoch {R.auc_200.mean():.4f} | chay dai {R.auc_dai.mean():.4f} | trong dong chay dai {w:.4f}")
    print("\n" + "=" * 30, "cham du doan")
    n1 = int((R.loc[["AMP", "AUG", "CHL", "FOX"], "ck_dai"] > 200).sum())
    print(f"CM1 du doan: it nhat 3 tren 4 thuoc co checkpoint sau epoch 200 -> {n1}/4 -> {'dat' if n1 >= 3 else 'TRUOT'}")
    m2 = R.auc_dai.mean()
    print(f"CM2 du doan: trung binh chay dai cao hon 0,758 it nhat 0,03 -> {m2:.4f} -> {'dat' if m2 >= 0.788 else 'TRUOT'}")
    print(f"CM3 du doan: chay dai van thap hon ban chuan hoa 0,8969 -> {m2:.4f} -> {'dat' if m2 < 0.8969 else 'TRUOT'}")
    print(f"CM4 du doan: trong dong chay dai van duoi 0,5 -> {w:.4f} -> {'dat' if w < 0.5 else 'TRUOT'}")
    c5 = int(R.at["AMP", "chet_dai"])
    print(f"CM5 du doan: AMP van con it nhat 30 tren 64 don vi chet -> {c5} -> {'dat' if c5 >= 30 else 'TRUOT'}")
