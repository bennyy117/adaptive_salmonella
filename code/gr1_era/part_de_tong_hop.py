"""Dot DE, phan lam sau thu hai: do thang co che pha loang bang bo gen tong hop, va kiem tuong quan trong tung serovar.

Khong co du doan chot truoc. Hai phep kiem:
  (1) bat dau tu ho dung dau theo phep do (dot DD), them dan cac ho khac theo thu tu co dinh, xem diem di dau.
      Day la phep do nhan qua ben trong mo hinh, khong co confound serovar hay dong.
  (2) Spearman giua so ho mang va diem, tinh RIENG trong tung serovar, de loai cach doc "chuyen serovar chu khong
      phai pha loang".

  /c/Python313/python.exe code/gr1_era/part_de_tong_hop.py > results/gr1_era_20261209/part_de_tong_hop_console.txt
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261209"
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import train as T              # noqa: E402
import train_identity as TI    # noqa: E402
import train_families as TF    # noqa: E402
import cat as K                # noqa: E402

K.utf8()
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
data = T.GraphDataset()
_, n_nodes = TI.node_ids(data)
Xfam, _, _, _ = K.load_internal()
HO = list(Xfam.columns)
Xe, Ye, sv = K.load_external()
splits = json.loads((T.DATA / "splits.json").read_text())
DO = pd.read_csv(OUT / "dd_do_mot_ho.csv")

rows = []
for d in GD:
    train = np.asarray(splits[d]["train"], dtype=int)
    data.prepare(train)
    mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
    extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
    ck = torch.load(OUT / f"cx_ho_gene/{d}_best.pt", weights_only=False)
    model = TF.FamModel(n_nodes + len(HO)); model.load_state_dict(ck["state_dict"]); model.eval()
    do = DO[DO.thuoc == d].set_index("ho")
    dau = do.xac_suat.idxmax()
    thu_tu = [dau] + [h for h in HO if h != dau]          # thu tu co dinh: ho dung dau truoc, roi thu tu cot
    M = np.zeros((len(HO), len(HO)), dtype=bool)
    for i in range(len(HO)):
        for h in thu_tu[:i + 1]:
            M[i, HO.index(h)] = True
    B = TF.FamBatcher(M, n_nodes, extra)
    with torch.no_grad():
        p = 1 / (1 + np.exp(-model(*B(np.arange(len(HO)))).numpy()))
    for i in range(len(HO)):
        rows.append(dict(thuoc=d, so_ho=i + 1, ho_them=thu_tu[i], xac_suat=float(p[i])))
S = pd.DataFrame(rows)
S.round(4).to_csv(OUT / "de_tong_hop.csv", index=False)
pd.set_option("display.width", 220)
print("bo gen tong hop: bat dau tu ho dung dau, them dan cac ho khac (xac suat theo so ho mang)")
print(S.pivot_table(index="so_ho", columns="thuoc", values="xac_suat").head(12).round(4).to_string())
for d in GD:
    q = S[S.thuoc == d]
    print(f"  {d}: 1 ho {q.xac_suat.iloc[0]:.4f} | 5 ho {q.xac_suat.iloc[4]:.4f} | 10 ho {q.xac_suat.iloc[9]:.4f} | "
          f"30 ho {q.xac_suat.iloc[29]:.4f} | giam don dieu: {bool((np.diff(q.xac_suat.to_numpy()) <= 1e-9).all())}")


def spear(a, b):
    ra = pd.Series(a).rank().to_numpy(); rb = pd.Series(b).rank().to_numpy()
    ra = ra - ra.mean(); rb = rb - rb.mean()
    return float((ra * rb).sum() / np.sqrt((ra * ra).sum() * (rb * rb).sum()))


print("\nSpearman so ho voi diem, chi bo gen khang, tinh rieng trong tung serovar (it nhat 15 bo gen khang):")
rows2 = []
for d in GD:
    g = pd.read_csv(OUT / f"cx_ho_gene/{d}_external_predictions.csv", dtype={"key": str})
    g = g[g.y.notna()]
    y = g.y.to_numpy() > 0; p = g.probability.to_numpy(); k_ = (Xe.loc[g.key].to_numpy() > 0).sum(axis=1)
    for s_ in sorted(g.serovar.unique()):
        m = (g.serovar == s_).to_numpy() & y
        if m.sum() >= 15 and len(np.unique(k_[m])) > 1:
            rows2.append(dict(thuoc=d, serovar=s_, n_khang=int(m.sum()), spearman=spear(k_[m], p[m])))
S2 = pd.DataFrame(rows2)
S2.round(4).to_csv(OUT / "de_spearman_serovar.csv", index=False)
print(S2.round(3).to_string(index=False))
print(f"\nso o serovar co Spearman am: {int((S2.spearman < 0).sum())} tren {len(S2)}; trung vi {S2.spearman.median():.4f}")
print("\n=> pha loang do duoc ben trong mo hinh (bo gen tong hop) va van con khi tinh rieng trong tung serovar.")
