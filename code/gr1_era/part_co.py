"""Dot CO: GCN co dinh danh va ho gene (CL) co hon mot hoi quy L1 duoc cung thong tin khong (dem thu hai muoi).

  /c/Python313/python.exe code/gr1_era/part_co.py > results/gr1_era_20261208/part_co_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_CO.md. Cach chon C, khop va cham chep tu part_bw.py.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K     # noqa: E402

K.utf8()
G = np.load(DATA / "graphs.npz", allow_pickle=True); Z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
genomes = G["genomes"]; drugs = list(G["drugs"]); Ylab = G["y"]
SP = json.load(open(DATA / "splits.json"))
nptr = G["node_ptr"]; n_nodes = np.diff(nptr)
mp = pd.read_csv(DATA / "gene_protein_mapping.csv"); mp = mp[mp.status == "accepted"]
nodes = sorted(mp.string_id.unique())
A = pd.DataFrame(Z["X"], index=Z["genomes"], columns=Z["genes"])
PRES = np.column_stack([A[mp.loc[mp.string_id == nd, "feature"]].max(axis=1) for nd in nodes]).astype(float)
assert PRES.shape[1] == 810 and (PRES.sum(axis=1) == n_nodes).all()
Xfam, _, _, _ = K.load_internal()
H = (Xfam.reindex(genomes).to_numpy() > 0).astype(float)
assert H.shape == (len(genomes), 30) and not np.isnan(Xfam.reindex(genomes).to_numpy().astype(float)).any()
PH = np.column_stack([PRES, H])
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
BW = pd.read_csv(OUT / "bw_nguon_thu_tu.csv").set_index("thuoc")


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, random_state=0)


def cv_auc(X, y, tr):
    skf = StratifiedKFold(5, shuffle=True, random_state=20261216)
    best, arg = -1.0, None
    for c in CS:
        p = np.zeros(len(tr))
        for a_, b_ in skf.split(tr, y[tr]):
            p[b_] = l1(c).fit(X[tr[a_]], y[tr[a_]]).predict_proba(X[tr[b_]])[:, 1]
        v = roc_auc_score(y[tr], p)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


rows = []
for j, d in enumerate(drugs):
    y = Ylab[:, j].astype(int)
    tr = np.array(sorted(SP[d]["train"] + SP[d]["val"])); te = np.array(SP[d]["test"])
    out = dict(thuoc=d)
    for nm, X in (("p", PRES), ("h", H), ("p+h", PH)):
        c = cv_auc(X, y, tr)
        out[nm] = roc_auc_score(y[te], l1(c).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]); out["C_" + nm] = c
    assert abs(out["p"] - float(BW.at[d, "nut_dinh_danh"])) < 5.1e-5, (d, out["p"])     # khop dot BW
    for nm, pat in (("CF", OUT / "cf_identity/{}_test_predictions.csv"), ("CL", OUT / "cl_identity_amr/{}_test_predictions.csv")):
        p = Path(str(pat).format(d))
        if p.exists():
            g = pd.read_csv(p).set_index("genome_id").reindex(genomes[te])
            assert (g.y.to_numpy() == y[te]).all()
            out[nm] = roc_auc_score(y[te], g.probability.to_numpy())
    rows.append(out)
    print(f"   ... {d} xong", flush=True)
T = pd.DataFrame(rows).set_index("thuoc")
T.round(4).to_csv(OUT / "co_tuyen_tinh.csv")
pd.set_option("display.width", 200)
print("kiem nhat quan: L1 tren hien dien protein khop dot BW o ca nam thuoc")
print(T.round(4).to_string())
m = T.mean(numeric_only=True)
print("\ntrung binh nam thuoc:", {k: round(float(v), 4) for k, v in m.items() if not k.startswith("C_")})

print("\n" + "=" * 30, "cham du doan")
if "CL" in T and T.CL.notna().all():
    print(f"CO1 du doan: (p+h) it nhat bang CL tru 0,01 -> {m['p+h']:.4f} so voi {m['CL']:.4f} -> {'dat' if m['p+h'] >= m['CL'] - 0.01 else 'TRUOT'}")
else:
    print("CO1: CL chua xong du nam thuoc, chua cham")
print(f"CO2 du doan: (h) it nhat 0,95 -> {m['h']:.4f} -> {'dat' if m['h'] >= 0.95 else 'TRUOT'}")
print(f"CO3 du doan: (p+h) hon (h) duoi 0,01 -> {m['p+h'] - m['h']:+.4f} -> {'dat' if m['p+h'] - m['h'] < 0.01 else 'TRUOT'}")
