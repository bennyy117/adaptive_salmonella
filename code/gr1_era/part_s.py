"""Dot S (lam sau): khoang cach +0,17 cua P on dinh toi dau khi doi hat chia phan.

  python code/gr1_era/part_s.py > results/gr1_era_20261208/part_s_console.txt

Chay lai nhanh 'ngau nhien' voi 10 hat khac nhau. Nhanh 'khac thoi ky' khong co hat nao (tap huan
luyen la ca thoi ky kia), nen moi dao dong deu den tu nhanh ngau nhien.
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
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
era = np.where(s.year.values <= 2016, "cu", "moi")
band = C.band(Xacc)
Xm = Xacc[:, band]


def fp(tr, te, y, M):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


rows = []
for name, M in (("accessory 4.073 cot", Xm), ("ho gene 30 cot", Xfam.to_numpy())):
    cross = {e: dict(R=0, FN=0) for e in ("cu", "moi")}
    cross_pd = {e: [] for e in ("cu", "moi")}
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        for e in ("cu", "moi"):
            te = np.where(ok & (era == e))[0]; tr = np.where(ok & (era != e))[0]
            p = fp(tr, te, y, M)
            t = y[te] == 1
            cross[e]["R"] += int(t.sum()); cross[e]["FN"] += int((t & (p < 0.5)).sum())
            cross_pd[e].append(int((t & (p < 0.5)).sum()) / max(int(t.sum()), 1))
    for seed in range(10):
        rng = np.random.default_rng(1000 + seed)
        agg = {e: dict(R=0, FN=0) for e in ("cu", "moi")}
        agg_pd = {e: [] for e in ("cu", "moi")}
        for d in K.PRIMARY:
            yv = Y[d]; ok = yv.notna().to_numpy()
            y = np.where(ok, yv.to_numpy(), 0).astype(int)
            idx = np.where(ok)[0]; p = np.full(len(y), np.nan)
            perm = rng.permutation(idx)
            for f in range(5):
                te = perm[f::5]
                p[te] = fp(np.setdiff1d(idx, te), te, y, M)
            for e in ("cu", "moi"):
                m = ok & (era == e); t = (y == 1) & m
                agg[e]["R"] += int(t.sum()); agg[e]["FN"] += int((t & (p < 0.5)).sum())
                agg_pd[e].append(int((t & (p < 0.5)).sum()) / max(int(t.sum()), 1))
        for e in ("cu", "moi"):
            rows.append(dict(dac_trung=name, hat=seed, thoi_ky=e,
                             bo_sot_ngau_nhien=agg[e]["FN"] / agg[e]["R"],
                             bo_sot_khac_thoi_ky=cross[e]["FN"] / cross[e]["R"],
                             khoang_cach=(cross[e]["FN"] - agg[e]["FN"]) / agg[e]["R"],
                             tb_thuoc_ngau_nhien=float(np.mean(agg_pd[e])),
                             tb_thuoc_khac_thoi_ky=float(np.mean(cross_pd[e])),
                             khoang_cach_tb_thuoc=float(np.mean(cross_pd[e]) - np.mean(agg_pd[e]))))
S = pd.DataFrame(rows)
S.round(4).to_csv(OUT / "s_seed_stability.csv", index=False)
g = S.groupby(["dac_trung", "thoi_ky"]).agg(
    ngau_nhien_tb=("bo_sot_ngau_nhien", "mean"), ngau_nhien_min=("bo_sot_ngau_nhien", "min"),
    ngau_nhien_max=("bo_sot_ngau_nhien", "max"), khac_thoi_ky=("bo_sot_khac_thoi_ky", "first"),
    khoang_cach_tb=("khoang_cach", "mean"), khoang_cach_min=("khoang_cach", "min"),
    khoang_cach_max=("khoang_cach", "max"),
    tb_thuoc_ngau_nhien=("tb_thuoc_ngau_nhien", "mean"), tb_thuoc_khac=("tb_thuoc_khac_thoi_ky", "first"),
    khoang_cach_tb_thuoc=("khoang_cach_tb_thuoc", "mean"),
    kc_tb_thuoc_min=("khoang_cach_tb_thuoc", "min"), kc_tb_thuoc_max=("khoang_cach_tb_thuoc", "max")).round(4)
print("bo sot gop 7 thuoc chinh, 10 hat chia phan khac nhau:")
print(g.to_string())
print()
for (f, e), r in g.iterrows():
    print(f"{f}, kiem tren {e}: khoang cach {r.khoang_cach_tb:+.4f} "
          f"(10 hat tu {r.khoang_cach_min:+.4f} toi {r.khoang_cach_max:+.4f})"
          f" | trung binh theo thuoc, khong trong so: {r.khoang_cach_tb_thuoc:+.4f} "
          f"({r.kc_tb_thuoc_min:+.4f} toi {r.kc_tb_thuoc_max:+.4f})")
