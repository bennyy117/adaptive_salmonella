"""Dot BZ: GCN cua GR1 co tin hieu nao ben trong mot dong khong (dem thu muoi bay).

  /c/Python313/python.exe code/gr1_era/part_bz.py > results/gr1_era_20261208/part_bz_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BZ.md. Mo hinh va C chep tu part_bw.py va
bw_nguon_thu_tu.csv, nen diem tap kiem la cua dung cac mo hinh dot BW.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
DATA = ROOT / "data/gr1_gcn"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
G = np.load(DATA / "graphs.npz", allow_pickle=True); Z = np.load(DATA / "accessory_original.npz", allow_pickle=True)
genomes = G["genomes"]; drugs = list(G["drugs"]); Ylab = G["y"]
s, Xacc, _ = C.load(); assert (s.index.to_numpy() == genomes).all()
SP = json.load(open(DATA / "splits.json"))
BW = pd.read_csv(OUT / "bw_nguon_thu_tu.csv").set_index("thuoc")
nptr, eptr, x = G["node_ptr"], G["edge_ptr"], G["x"]
n_nodes = np.diff(nptr).astype(float); st = nptr[:-1]
S5 = np.column_stack([n_nodes, (np.diff(eptr) - n_nodes) / 2, np.add.reduceat(x[:, 0], st) / n_nodes,
                      np.add.reduceat(x[:, 1], st) / n_nodes, np.add.reduceat(x[:, 2], st) / n_nodes])
mp = pd.read_csv(DATA / "gene_protein_mapping.csv"); mp = mp[mp.status == "accepted"]
A = pd.DataFrame(Z["X"], index=Z["genomes"], columns=Z["genes"])
PRES = np.column_stack([A[mp.loc[mp.string_id == nd, "feature"]].max(axis=1) for nd in sorted(mp.string_id.unique())]).astype(float)
M = Xacc[:, C.band(Xacc)]


def l1(c):
    return LogisticRegression(penalty="l1", solver="liblinear", C=c, max_iter=5000, random_state=0)


def l2(c):
    return LogisticRegression(C=c, max_iter=20000, tol=1e-10)


def trong_cum(y, sc, cl):
    """so cap (khang, nhay) cung cum va so cap khang diem cao hon (hoa tinh mot nua)"""
    hon = cap = 0.0
    for k in np.unique(cl):
        m = cl == k
        r = sc[m & (y == 1)]; n_ = sc[m & (y == 0)]
        if len(r) and len(n_):
            d = r[:, None] - n_[None, :]
            hon += (d > 0).sum() + 0.5 * (d == 0).sum(); cap += d.size
    return hon, cap


rows = []; tong = {}
for j, d in enumerate(drugs):
    y = Ylab[:, j].astype(int)
    tr = np.array(sorted(SP[d]["train"] + SP[d]["val"])); te = np.array(SP[d]["test"])
    g = pd.read_csv(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv").set_index("genome_id")
    diem = {"GCN": g.probability.reindex(genomes[te]).to_numpy()}
    mu, sd = S5[tr].mean(0), S5[tr].std(0); Z5 = (S5 - mu) / sd
    diem["S5"] = l2(float(BW.at[d, "C_S5"])).fit(Z5[tr], y[tr]).predict_proba(Z5[te])[:, 1]
    diem["nut_dinh_danh"] = l1(float(BW.at[d, "C_nut"])).fit(PRES[tr], y[tr]).predict_proba(PRES[te])[:, 1]
    diem["accessory"] = l1(float(BW.at[d, "C_acc"])).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
    for nm, sc in diem.items():
        auc = roc_auc_score(y[te], sc)
        assert abs(auc - float(BW.at[d, {"GCN": "GCN", "S5": "S5", "nut_dinh_danh": "nut_dinh_danh", "accessory": "accessory"}[nm]])) < 5.1e-5
        for lev in ("k150", "k300"):
            h, c_ = trong_cum(y[te], sc, s[lev].to_numpy()[te])
            t = tong.setdefault((nm, lev), [0.0, 0.0]); t[0] += h; t[1] += c_
            rows.append(dict(thuoc=d, mo_hinh=nm, cum=lev, auc_toan_bo=auc, cap=c_, auc_trong_cum=h / c_ if c_ else np.nan))
    cl = s.k150.to_numpy()[te]; sc = diem["GCN"]
    keep = np.isin(cl, [k for k in np.unique(cl) if (cl == k).sum() >= 2])
    sst = ((sc[keep] - sc[keep].mean()) ** 2).sum()
    ssb = sum((cl[keep] == k).sum() * (sc[keep][cl[keep] == k].mean() - sc[keep].mean()) ** 2 for k in np.unique(cl[keep]))
    rows.append(dict(thuoc=d, mo_hinh="GCN", cum="eta2_k150", auc_toan_bo=np.nan, cap=int(keep.sum()), auc_trong_cum=ssb / sst))
T = pd.DataFrame(rows); T.round(4).to_csv(OUT / "bz_trong_dong.csv", index=False)
pd.set_option("display.width", 200)
print("kiem nhat quan: dien tich ROC toan bo cua bon mo hinh khop dot BW o ca nam thuoc")
print(T[T.cum == "k150"].pivot_table(index="thuoc", columns="mo_hinh", values="auc_trong_cum").round(4).to_string())
print("\ngop nam thuoc, dien tich ROC trong cum:")
for (nm, lev), (h, c_) in sorted(tong.items()):
    print(f"   {lev} {nm:14s} {h / c_:.4f} ({c_:.0f} cap)")
eta = T[T.cum == "eta2_k150"].set_index("thuoc").auc_trong_cum
print(f"\neta binh phuong cua diem GCN theo cum k150: {eta.round(4).to_dict()} | trung binh {eta.mean():.4f}")

w = {nm: tong[(nm, "k150")][0] / tong[(nm, "k150")][1] for nm in ("GCN", "S5", "nut_dinh_danh", "accessory")}
print("\n" + "=" * 30, "cham du doan")
print(f"BZ1 du doan: GCN trong cum nhieu nhat 0,60 -> {w['GCN']:.4f} -> {'dat' if w['GCN'] <= 0.60 else 'TRUOT'}")
print(f"BZ2 du doan: accessory trong cum it nhat 0,85 -> {w['accessory']:.4f} -> {'dat' if w['accessory'] >= 0.85 else 'TRUOT'}")
print(f"BZ3 du doan: nut co dinh danh hon GCN it nhat 0,10 -> {w['nut_dinh_danh'] - w['GCN']:+.4f} -> "
      f"{'dat' if w['nut_dinh_danh'] - w['GCN'] >= 0.10 else 'TRUOT'}")
print(f"BZ4 du doan: cum giai thich it nhat mot nua phuong sai diem GCN -> {eta.mean():.4f} -> {'dat' if eta.mean() >= 0.5 else 'TRUOT'}")

print("\n" + "=" * 30, "HAU NGHIEM (sau khi cham): dac trung do thi nao dao chieu trong cum k150")
ten5 = ["so_nut", "so_canh", "bac_tb", "diem_STRING_tb", "do_dai_tb"]
for k_, nm in enumerate(ten5):
    h_tot = c_tot = 0.0; h_all = 0.0; n_all = 0
    for j, d in enumerate(drugs):
        y = Ylab[:, j].astype(int); te = np.array(SP[d]["test"])
        h, c_ = trong_cum(y[te], S5[te, k_], s.k150.to_numpy()[te]); h_tot += h; c_tot += c_
    print(f"   {nm:16s} dien tich ROC trong cum (gia tri lon hon thi khang hon): {h_tot / c_tot:.4f}")
