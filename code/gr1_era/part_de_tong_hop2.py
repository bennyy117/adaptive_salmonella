"""Dot DE, phan lam sau thu tu: phep do pha loang dung cach, mot ho co che cong dan cac ho KHONG trong danh muc.

Khong co du doan chot truoc. Lan truoc (part_de_tong_hop.py) em cong dan theo thu tu cot, nen den ho thu bay da
cong them blaCARB va blaCMY, tuc them ca ho co che: diem khong tut la dieu duong nhien. Lan nay giu dung MOT ho
co che va chi cong them cac ho ngoai danh muc cua thuoc ay.

  /c/Python313/python.exe code/gr1_era/part_de_tong_hop2.py > results/gr1_era_20261209/part_de_tong_hop2_console.txt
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
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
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
    trong = [h for h in HO if h in CAT[d]]
    dau = max(trong, key=lambda h: float(do.at[h, "xac_suat"])) if trong else do.xac_suat.idxmax()
    ngoai = [h for h in HO if h not in CAT[d] and h != dau]
    M = np.zeros((len(ngoai) + 1, len(HO)), dtype=bool)
    for i in range(len(ngoai) + 1):
        M[i, HO.index(dau)] = True
        for h in ngoai[:i]:
            M[i, HO.index(h)] = True
    B = TF.FamBatcher(M, n_nodes, extra)
    with torch.no_grad():
        p = 1 / (1 + np.exp(-model(*B(np.arange(len(M)))).numpy()))
    for i in range(len(M)):
        rows.append(dict(thuoc=d, ho_co_che=dau, so_ho=i + 1, them=("" if i == 0 else ngoai[i - 1]), xac_suat=float(p[i])))
S = pd.DataFrame(rows)
S.round(4).to_csv(OUT / "de_tong_hop2.csv", index=False)
pd.set_option("display.width", 220)
P = S.pivot_table(index="so_ho", columns="thuoc", values="xac_suat")
print("giu mot ho co che, cong dan cac ho ngoai danh muc (xac suat theo tong so ho mang):")
print(P.head(14).round(4).to_string())
print("...")
print(P.tail(4).round(4).to_string())
for d in GD:
    q = S[S.thuoc == d]
    v = q.xac_suat.to_numpy()
    print(f"  {d} (ho co che {q.ho_co_che.iloc[0]}): 1 ho {v[0]:.4f} | 5 ho {v[4]:.4f} | 10 ho {v[9]:.4f} | "
          f"het {v[-1]:.4f} ({len(v)} ho) | thap nhat {v.min():.4f} o {int(np.argmin(v))+1} ho")
print("\n=> doc: neu diem tut khi chi cong them ho ngoai danh muc thi pha loang la that; neu khong thi phai bo cach")
print("   giai thich bang phep gop trung binh.")
