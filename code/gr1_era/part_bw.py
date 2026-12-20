"""Dot BW: thu tu cua GCN den tu dau (dem thu muoi sau).

  /c/Python313/python.exe code/gr1_era/part_bw.py > results/gr1_era_20261208/part_bw_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BW.md. Phep chia va nhan la cua GCN da cong bo
(data/gr1_gcn/splits.json, graphs.npz). Tap nut dung lai dung cach cua code/gr1_gcn/prepare_graphs.py va duoc
doi chieu voi so nut da luu truoc khi cham.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
G = np.load(DATA / "graphs.npz", allow_pickle=True)
Z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
genomes = G["genomes"]; assert (genomes == Z["genomes"]).all()
s, Xacc, _ = C.load()
assert (s.index.to_numpy() == genomes).all()
drugs = list(G["drugs"]); Ylab = G["y"]
SP = json.load(open(DATA / "splits.json"))

# ---------------------------------------------------------------- tom tat do thi
nptr, eptr, x = G["node_ptr"], G["edge_ptr"], G["x"]
n_nodes = np.diff(nptr).astype(float)
assert n_nodes.min() > 0
n_edges = (np.diff(eptr) - n_nodes) / 2
st = nptr[:-1]
mean_deg = np.add.reduceat(x[:, 0], st) / n_nodes
mean_sc = np.add.reduceat(x[:, 1], st) / n_nodes
mean_len = np.add.reduceat(x[:, 2], st) / n_nodes
S5 = np.column_stack([n_nodes, n_edges, mean_deg, mean_sc, mean_len])
print(f"{len(genomes)} bo gen | so nut: trung vi {np.median(n_nodes):.0f} (min {n_nodes.min():.0f}, max {n_nodes.max():.0f})"
      f" | so canh trung vi {np.median(n_edges):.0f}")

# ---------------------------------------------------------------- tap nut co dinh danh, dung lai nhu prepare_graphs
mp = pd.read_csv(DATA / "gene_protein_mapping.csv")
mp = mp[mp.status == "accepted"]
nodes = sorted(mp.string_id.unique())
A = pd.DataFrame(Z["X"], index=Z["genomes"], columns=Z["genes"])
PRES = np.column_stack([A[mp.loc[mp.string_id == nd, "feature"]].max(axis=1) for nd in nodes]).astype(float)
assert (PRES.sum(axis=1) == n_nodes).all(), "tap nut dung lai khong khop so nut da luu"
print(f"tap nut dung lai: {PRES.shape[1]} protein, khop so nut cua tung bo gen: co")
M = Xacc[:, C.band(Xacc)]
k300 = s.k300.to_numpy()


def cv_auc(X, y, tr, model):
    skf = StratifiedKFold(5, shuffle=True, random_state=20261216)
    best, arg = -1.0, None
    for c in CS:
        p = np.zeros(len(tr))
        for a_, b_ in skf.split(tr, y[tr]):
            m = model(c).fit(X[tr[a_]], y[tr[a_]])
            p[b_] = m.predict_proba(X[tr[b_]])[:, 1]
        v = roc_auc_score(y[tr], p)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, random_state=0)


def l2(c):
    return LogisticRegression(C=c, max_iter=20000, tol=1e-10)


rows = []
for j, d in enumerate(drugs):
    y = Ylab[:, j].astype(int)
    tr = np.array(sorted(SP[d]["train"] + SP[d]["val"])); te = np.array(SP[d]["test"])
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").set_index("genome_id")
    assert (g.y.reindex(genomes[te]).to_numpy() == y[te]).all()
    auc_gcn = roc_auc_score(y[te], g.probability.reindex(genomes[te]).to_numpy())
    # (i) chi so nut, chieu theo tap hoc
    sg = np.sign(spearmanr(n_nodes[tr], y[tr]).correlation)
    auc_s1 = roc_auc_score(y[te], sg * n_nodes[te])
    # (ii) nam con so tom tat
    mu, sd = S5[tr].mean(0), S5[tr].std(0)
    Z5 = (S5 - mu) / sd
    c5 = cv_auc(Z5, y, tr, l2)
    auc_s5 = roc_auc_score(y[te], l2(c5).fit(Z5[tr], y[tr]).predict_proba(Z5[te])[:, 1])
    # (iii) dong k300
    p0 = y[tr].mean()
    cl = pd.DataFrame({"c": k300[tr], "y": y[tr]}).groupby("c").y.agg(["sum", "count"])
    rate = ((cl["sum"] + p0) / (cl["count"] + 1)).to_dict()
    auc_lin = roc_auc_score(y[te], np.array([rate.get(c, p0) for c in k300[te]]))
    # (iv) nut co dinh danh, (v) accessory
    cn = cv_auc(PRES, y, tr, l1)
    auc_node = roc_auc_score(y[te], l1(cn).fit(PRES[tr], y[tr]).predict_proba(PRES[te])[:, 1])
    ca = cv_auc(M, y, tr, l1)
    auc_acc = roc_auc_score(y[te], l1(ca).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1])
    rows.append(dict(thuoc=d, R_kiem=int(y[te].sum()), GCN=auc_gcn, S1_so_nut=auc_s1, S5=auc_s5, dong_k300=auc_lin,
                     nut_dinh_danh=auc_node, accessory=auc_acc, C_S5=c5, C_nut=cn, C_acc=ca,
                     spearman_so_nut_nhan=float(spearmanr(n_nodes[tr], y[tr]).correlation)))
    print(f"   ... {d} xong", flush=True)
T = pd.DataFrame(rows)
T.round(4).to_csv(OUT / "bw_nguon_thu_tu.csv", index=False)
pd.set_option("display.width", 220)
print("\n" + "=" * 30, "dien tich ROC tren 234 bo gen tap kiem, nhan cua GCN")
print(T.round(4).to_string(index=False))
mean = T[["GCN", "S1_so_nut", "S5", "dong_k300", "nut_dinh_danh", "accessory"]].mean()
print("\ntrung binh nam thuoc:", mean.round(4).to_dict())

print("\n" + "=" * 30, "cham du doan")
print(f"BW1 du doan: S5 trung binh it nhat 0,708 -> {mean.S5:.4f} -> {'dat' if mean.S5 >= 0.708 else 'TRUOT'}")
n2 = int((T.dong_k300 > T.GCN).sum())
print(f"BW2 du doan: dong hon GCN o it nhat 3 tren 5 -> {n2}/5 -> {'dat' if n2 >= 3 else 'TRUOT'}")
n3 = int((T.nut_dinh_danh > T.GCN).sum())
print(f"BW3 du doan: nut co dinh danh hon GCN o it nhat 4 tren 5 -> {n3}/5 -> {'dat' if n3 >= 4 else 'TRUOT'}")
d4 = float(mean.accessory - mean.nut_dinh_danh)
print(f"BW4 du doan: accessory hon nut co dinh danh it nhat 0,05 -> {d4:+.4f} -> {'dat' if d4 >= 0.05 else 'TRUOT'}")

print("\n" + "=" * 30, "SU THAT TRA DUOC (khong phai du doan): gene khang nao la nut cua do thi GCN")
mp_all = pd.read_csv(DATA / "gene_protein_mapping.csv")
print(f"cot accessory: {A.shape[1]} | trang thai anh xa: {mp_all.status.value_counts().to_dict()}")
pat = r"^(bla|tet|sul|floR|cat|cml|aad|aph|ant|aac|str|dfr|qnr|mph|erm|mcr|fos|arr|ere|lnu|oqx|qac)"
ten_khang = [g for g in A.columns if pd.Series([g]).str.match(pat, case=False).iloc[0]]
st = mp_all.set_index("feature").status
print(f"cot mang ten gene khang: {len(ten_khang)} | trong do la nut (accepted): "
      f"{sum(st.get(g) == 'accepted' for g in ten_khang)}")
for g in sorted(ten_khang, key=lambda g: -int(A[g].sum())):
    print(f"   {g:14s} so bo gen mang {int(A[g].sum()):4d} tren {len(A)} | {st.get(g)}")
