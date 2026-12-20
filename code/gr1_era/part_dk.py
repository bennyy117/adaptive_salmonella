"""Dot DK: mo hinh hoc bang gene hay hoc gene (dem thu hai muoi ba, dieu treo so 23).

  /c/Python313/python.exe code/gr1_era/part_dk.py > results/gr1_era_20261210/part_dk_console.txt

Moi dinh nghia chep tu results/gr1_era_20261210/PREREGISTRATION_DK.md.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261210"
sys.path.insert(0, str(ROOT / "code/gr1_gcn")); sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import train as T              # noqa: E402
import train_identity as TI    # noqa: E402
import train_families as TF    # noqa: E402
import cat as K                # noqa: E402

K.utf8()
data = T.GraphDataset()
_, n_nodes = TI.node_ids(data)
Xi, _, _, _ = K.load_internal()
HO = list(Xi.columns)
Xe, Ye, sv = K.load_external()
splits = json.loads((T.DATA / "splits.json").read_text())


def nap(drug, giu="Infantis"):
    data.prepare(np.asarray(splits[drug]["train"], dtype=int))
    mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
    extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
    ck = torch.load(OUT / f"dk_ckpt/{drug}_{giu}_best.pt", weights_only=False)
    m = TF.FamModel(n_nodes + len(HO)); m.load_state_dict(ck["state_dict"]); m.eval()
    return m, extra


def chay(model, extra, M):
    B = TF.FamBatcher(np.asarray(M, dtype=bool), n_nodes, extra)
    out = []
    with torch.no_grad():
        for s in range(0, len(M), 64):
            out.extend(model(*B(np.arange(s, min(s + 64, len(M))))).numpy())
    return 1 / (1 + np.exp(-np.asarray(out)))


def vec(ho):
    v = np.zeros(len(HO), bool)
    for h in ho:
        v[HO.index(h)] = True
    return v


BO = {"chi floR": ["floR"], "floR cong blaCMY": ["floR", "blaCMY"], "floR cong aac aadA": ["floR", "aac", "aadA"],
      "ho so Infantis dien hinh": ["floR", "aph", "sul", "tet", "aac", "aadA"]}
mC, eC = nap("CHL")
pC = chay(mC, eC, [vec(v) for v in BO.values()])
print("mo hinh CHL bo Infantis, bo gen tong hop:")
for (ten, ho), p in zip(BO.items(), pC):
    print(f"  {ten:28s} ({' '.join(ho)}): {p:.4f}")
rows = [dict(mo_hinh="CHL bo Infantis", bo_gen=ten, ho=" ".join(ho), xac_suat=float(p))
        for (ten, ho), p in zip(BO.items(), pC)]

# phan thuc: them blaCMY vao bo gen Infantis that mang floR
lab = Ye["CHL"].dropna()
m_inf = (sv.loc[lab.index].to_numpy() == "Infantis")
X = Xe.loc[lab.index].to_numpy() > 0
fl = X[:, HO.index("floR")]
sel = np.where(m_inf & fl)[0]
goc = chay(mC, eC, X[sel])
X2 = X[sel].copy(); X2[:, HO.index("blaCMY")] = True
moi = chay(mC, eC, X2)
len_tang = int((moi > goc).sum())
print(f"\nphan thuc: {len(sel)} bo gen Infantis that mang floR; them blaCMY lam diem tang o {len_tang} bo gen "
      f"({len_tang/len(sel):.4f}); trung vi {np.median(goc):.4f} len {np.median(moi):.4f}")
pd.DataFrame(dict(key=Xe.loc[lab.index].index[sel], diem_goc=goc, diem_them_blaCMY=moi)).round(4) \
    .to_csv(OUT / "dk_phan_thuc_infantis.csv", index=False)

mA, eA = nap("AMP")
BA = {"chi blaCTX M": ["blaCTX-M"], "blaCTX M cong blaCMY": ["blaCTX-M", "blaCMY"], "chi blaTEM": ["blaTEM"]}
pA = chay(mA, eA, [vec(v) for v in BA.values()])
print("\nmo hinh AMP bo Infantis, bo gen tong hop:")
for (ten, ho), p in zip(BA.items(), pA):
    print(f"  {ten:24s}: {p:.4f}")
rows += [dict(mo_hinh="AMP bo Infantis", bo_gen=ten, ho=" ".join(ho), xac_suat=float(p))
         for (ten, ho), p in zip(BA.items(), pA)]
pd.DataFrame(rows).round(4).to_csv(OUT / "dk_bo_gen_tong_hop.csv", index=False)

print("\n" + "=" * 30, "cham du doan")
print(f"DK1 du doan: chi floR duoi 0,5 -> {pC[0]:.4f} -> {'dat' if pC[0] < 0.5 else 'TRUOT'}")
print(f"DK2 du doan: floR cong blaCMY cao hon chi floR it nhat 0,2 -> {pC[1]-pC[0]:+.4f} -> "
      f"{'dat' if pC[1] - pC[0] >= 0.2 else 'TRUOT'}")
ti = len_tang / len(sel)
print(f"DK3 du doan: them blaCMY lam tang diem o it nhat 80 phan tram bo gen that -> {ti:.4f} -> "
      f"{'dat' if ti >= 0.80 else 'TRUOT'}")
print(f"DK4 du doan: chi blaCTX M duoi 0,5 o mo hinh AMP -> {pA[0]:.4f} -> {'dat' if pA[0] < 0.5 else 'TRUOT'}")
