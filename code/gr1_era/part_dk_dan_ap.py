"""Dot DK, phan lam sau: ho gene nao dan ap diem cua floR o mo hinh CHL bo Infantis (dem thu hai muoi ba).

Khong co du doan chot truoc. Phep do bo gen tong hop vua cho thay floR MOT MINH da cho 1,0000 ma ho so Infantis
dien hinh (floR aph sul tet aac aadA) chi cho 0,0131, nen cach doc "hoc ca bang gene" cua dem truoc sai; phai tim
xem ho nao dan ap.

  /c/Python313/python.exe code/gr1_era/part_dk_dan_ap.py > results/gr1_era_20261210/part_dk_dan_ap_console.txt
"""
import json
import sys
from itertools import combinations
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
splits = json.loads((T.DATA / "splits.json").read_text())
data.prepare(np.asarray(splits["CHL"]["train"], dtype=int))
mean = np.asarray(data.scaler["mean"]); scale = np.asarray(data.scaler["scale"])
extra = torch.from_numpy(((0.0 - mean) / scale).astype(np.float32))
ck = torch.load(OUT / "dk_ckpt/CHL_Infantis_best.pt", weights_only=False)
model = TF.FamModel(n_nodes + len(HO)); model.load_state_dict(ck["state_dict"]); model.eval()


def chay(M):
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


base = ["floR"]
M = [vec(base)] + [vec(base + [h]) for h in HO if h != "floR"]
p = chay(M)
T1 = pd.DataFrame(dict(them=["(khong)"] + [h for h in HO if h != "floR"], xac_suat=p))
T1.round(4).to_csv(OUT / "dk_them_mot_ho.csv", index=False)
pd.set_option("display.width", 200)
print("floR cong dung mot ho khac (xac suat cua mo hinh CHL bo Infantis):")
print(T1.sort_values("xac_suat").head(12).round(4).to_string(index=False))
print("...")
print(f"so ho lam tut xuong duoi 0,5: {int((T1.xac_suat < 0.5).sum())} tren {len(T1) - 1}")

INF = ["floR", "aph", "sul", "tet", "aac", "aadA"]
print("\nmoi tap con cua ho so Infantis dien hinh co chua floR:")
rows = []
for r in range(1, len(INF) + 1):
    for c in combinations([h for h in INF if h != "floR"], r - 1):
        ho = ["floR"] + list(c)
        rows.append((" ".join(ho), len(ho)))
pr = chay([vec(t[0].split()) for t in rows])
T2 = pd.DataFrame(dict(bo_gen=[t[0] for t in rows], so_ho=[t[1] for t in rows], xac_suat=pr))
T2.round(4).to_csv(OUT / "dk_tap_con_infantis.csv", index=False)
print(T2.sort_values("xac_suat").head(10).round(4).to_string(index=False))
print("\nso tap con duoi 0,5:", int((T2.xac_suat < 0.5).sum()), "tren", len(T2))
print("\n=> doc: neu khong ho nao mot minh dan ap duoc ma vai ho cung nhau thi moi dan ap, thi do la tuong tac,")
print("   khong phai 'hoc ca bang gene' nhu em viet dem truoc.")
