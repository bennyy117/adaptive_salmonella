"""Dot BV: GCN cua bai bao khi duoc trao dung ngan sach goi khang cua luat (dem thu muoi lam).

  /c/Python313/python.exe code/gr1_era/part_bv.py > results/gr1_era_20261208/part_bv_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BV.md. Khong huan luyen gi: doc du doan GCN
da luu (results/gr1_gcn va gcn_train_*), diem chia ngau nhien cua L1 tu br_diem.pkl (dot BR).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]
LUAT = {d: pd.Series(K.rule_pred(Xfam, CAT, d), index=s.index) for d in GD}

# diem chia ngau nhien cua L1 (dot BR), dat lai theo genome_id bang dung phep chon te cua part_br.py
L1 = {}
for r in pd.read_pickle(OUT / "br_diem.pkl"):
    if not r["cau_hinh"].startswith("noi bo") or r["thuoc"] not in GD:
        continue
    d = r["thuoc"]; ok = Y[d].notna().to_numpy(); m_ = old if r["thoi_ky"] == "cu" else ~old
    te = np.where(ok & m_)[0]
    assert len(te) == len(r["pn"]) and (Y[d].to_numpy()[te] == r["y_te"]).all()
    L1.setdefault(d, {}).update(dict(zip(s.index[te], r["pn"])))


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


def doc(p):
    g = pd.read_csv(p, dtype={"genome_id": str}).set_index("genome_id")
    assert g.index.isin(s.index).all() and g.index.is_unique
    return g


rows = []
for d in GD:
    sets = {"234 da cong bo": doc(ROOT / f"results/gr1_gcn/classification_{d}_test_predictions.csv"),
            "tron thoi ky cu": doc(OUT / f"gcn_train_moi_kiem_cu/classification_{d}_test_predictions.csv"),
            "tron thoi ky moi": doc(OUT / f"gcn_train_cu_kiem_moi/classification_{d}_test_predictions.csv")}
    for ten, g in sets.items():
        lab = Y[d].reindex(g.index)
        for nhan in ("chi R", "nhan GCN"):
            if nhan == "chi R":
                keep = lab.notna().to_numpy(); t = (lab.to_numpy()[keep] == 1)
            else:
                keep = np.ones(len(g), bool); t = (g.y.to_numpy() == 1)
            ids = g.index[keep]; pg = g.probability.to_numpy()[keep]
            lu = LUAT[d].reindex(ids).to_numpy()
            k = int(lu.sum())
            out = dict(thuoc=d, tap=ten, nhan=nhan, n=int(keep.sum()), R=int(t.sum()), ngan_sach_luat=k,
                       FN_luat=int((t & ~lu).sum()), FP_luat=int((~t & lu).sum()),
                       FN_gcn_ns=fn_q(pg, t, k), FN_gcn_05=int((t & (pg < .5)).sum()),
                       goi_gcn_05=int((pg >= .5).sum()))
            if ten == "234 da cong bo" and nhan == "chi R":
                pl = np.array([L1[d].get(i, np.nan) for i in ids])
                assert not np.isnan(pl).any()
                out["FN_l1_ns"] = fn_q(pl, t, k); out["FN_l1_05"] = int((t & (pl < .5)).sum())
            rows.append(out)
S = pd.DataFrame(rows)
S.round(4).to_csv(OUT / "bv_ngan_sach_luat.csv", index=False)
pd.set_option("display.width", 220)
print(S.round(2).to_string(index=False))

A = S[(S.tap == "234 da cong bo") & (S.nhan == "chi R")]
print("\n" + "=" * 30, "234 bo gen da cong bo, nhan chi R, gop nam thuoc")
print(f"  R {A.R.sum()} | luat: goi {A.ngan_sach_luat.sum()}, bo sot {A.FN_luat.sum()}, bao nham {A.FP_luat.sum()}"
      f" | GCN o ngan sach luat bo sot {A.FN_gcn_ns.sum():.1f} | L1 o ngan sach luat bo sot {A.FN_l1_ns.sum():.1f}"
      f" | GCN o 0,5 bo sot {A.FN_gcn_05.sum()} (goi {A.goi_gcn_05.sum()}), L1 o 0,5 bo sot {A.FN_l1_05.sum()}")
Bn = S[(S.tap == "234 da cong bo") & (S.nhan == "nhan GCN")]
print(f"  (bao kem, nhan GCN gop trung gian vao khang) R {Bn.R.sum()} | luat bo sot {Bn.FN_luat.sum()} | GCN o ngan sach "
      f"luat bo sot {Bn.FN_gcn_ns.sum():.1f}")
E = S[(S.tap != "234 da cong bo") & (S.nhan == "chi R")]
print("\n" + "=" * 30, "tron hai thoi ky, GCN vuot thoi ky, nhan chi R")
for ten in ("tron thoi ky cu", "tron thoi ky moi"):
    q = E[E.tap == ten]
    print(f"  {ten}: R {q.R.sum()} | luat bo sot {q.FN_luat.sum()} (goi {q.ngan_sach_luat.sum()}) | GCN o ngan sach luat "
          f"bo sot {q.FN_gcn_ns.sum():.1f} | GCN o 0,5 bo sot {q.FN_gcn_05.sum()} (goi {q.goi_gcn_05.sum()})")

print("\n" + "=" * 30, "cham du doan")
b1 = (A.FN_gcn_ns > A.FN_luat)
print(f"BV1 du doan: 234 bo gen, GCN bo sot nhieu hon luat o ca nam thuoc -> "
      f"{dict(zip(A.thuoc, zip(A.FN_luat, A.FN_gcn_ns.round(1))))} -> {int(b1.sum())}/5 -> {'dat' if b1.all() else 'TRUOT'}")
r2 = A.FN_gcn_ns.sum() / max(A.FN_luat.sum(), 1e-9)
print(f"BV2 du doan: gop nam thuoc, GCN bo sot it nhat gap ba luat -> {A.FN_gcn_ns.sum():.1f} so voi {A.FN_luat.sum()} "
      f"(gap {r2:.2f}) -> {'dat' if A.FN_gcn_ns.sum() >= 3 * A.FN_luat.sum() else 'TRUOT'}")
b3 = (E.FN_gcn_ns > E.FN_luat)
print(f"BV3 du doan: tron hai thoi ky, GCN bo sot nhieu hon luat o ca muoi o -> {int(b3.sum())}/{len(E)} -> "
      f"{'dat' if b3.all() else 'TRUOT'}")
print(f"BV4 du doan: 234 bo gen, L1 bo sot it hon GCN o ngan sach luat -> {A.FN_l1_ns.sum():.1f} so voi "
      f"{A.FN_gcn_ns.sum():.1f} -> {'dat' if A.FN_l1_ns.sum() < A.FN_gcn_ns.sum() else 'TRUOT'}")
