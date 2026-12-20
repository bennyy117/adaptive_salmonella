"""Dot CC: voi chinh nhan cua bai bao, luat co con thang mo hinh khong (dem thu muoi tam).

  /c/Python313/python.exe code/gr1_catalog/part_cc.py > results/gr1_catalog_20261208/part_cc_console.txt

Moi dinh nghia chep tu results/gr1_catalog_20261208/PREREGISTRATION_CC.md.
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_catalog_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
T0 = time.time()
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
HAT = [20261208, 1, 2]
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
KG = {"accessory": Xacc[:, C.band(Xacc)], "30 ho": Xfam.to_numpy().astype(float)}
Xe, Ye, _ = K.load_external()
CAT = K.revise(K.audit(Xe, Ye, K.CN.FAM_DRUG), K.CN.FAM_DRUG)
GD = ["AMP", "AUG", "AXO", "CHL", "FOX"]


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def fit(X, c, tr, y):
    return LogisticRegression(max_iter=5000, solver="liblinear", penalty="l1", C=c, random_state=0).fit(X[tr], y[tr])


def cv(X, c, idx, y, hat):
    perm = np.random.default_rng(hat).permutation(idx); pr = np.full(len(y), np.nan)
    for f_ in range(5):
        te = perm[f_::5]; pr[te] = fit(X, c, np.setdiff1d(idx, te), y).predict_proba(X[te])[:, 1]
    return pr


def chon_C(X, idx, y):
    best, arg = -1.0, 1.0
    for c in CS:
        pr = cv(X, c, idx, y, 20261213)
        v = f1(y[idx] == 1, pr[idx] >= .5)
        if v > best + 1e-12:
            best, arg = v, c
    return arg


def fn_q(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum())
    s_k = np.sort(p)[::-1][k - 1]; above = p > s_k; tie = p == s_k
    return float(t.sum() - (t & above).sum() - (k - above.sum()) / tie.sum() * (t & tie).sum())


rows = []
for d in GD:
    pl = pd.read_csv(ROOT / f"data/gr1_gcn/{d}_label.csv", index_col=0).iloc[:, 0].reindex(s.index)
    assert pl.notna().all()
    lu = K.rule_pred(Xfam, CAT, d)
    for nhan, yv in (("bai bao", pl), ("du an", Y[d])):
        ok = yv.notna().to_numpy(); y = np.where(ok, yv.to_numpy(), 0).astype(int); idx = np.where(ok)[0]
        t = y[idx] == 1; L = lu[idx]; k = int(L.sum())
        out = dict(thuoc=d, nhan=nhan, n=len(idx), R=int(t.sum()), goi_luat=k,
                   FN_luat=int((t & ~L).sum()), FP_luat=int((~t & L).sum()))
        for kg, X in KG.items():
            c = chon_C(X, idx, y)
            p = np.mean([cv(X, c, idx, y, h)[idx] for h in HAT], axis=0)
            out[f"C {kg}"] = c
            out[f"FN05 {kg}"] = int((t & (p < .5)).sum()); out[f"FP05 {kg}"] = int((~t & (p >= .5)).sum())
            out[f"FNns {kg}"] = fn_q(p, t, k)
        rows.append(out)
    print(f"   ... {d} xong, {time.time()-T0:.0f}s", flush=True)
S = pd.DataFrame(rows); S.to_csv(OUT / "cc_nhan_bai_bao.csv", index=False)
pd.set_option("display.width", 220)
print(S.round(2).to_string(index=False))
G = S.groupby("nhan").sum(numeric_only=True)
print("\n" + "=" * 30, "gop nam thuoc")
for nh in ("du an", "bai bao"):
    g = G.loc[nh]
    print(f"  nhan {nh}: R {int(g.R)} | luat bo sot {int(g.FN_luat)} bao nham {int(g.FP_luat)} (goi {int(g.goi_luat)}) | "
          f"accessory 0,5: {int(g['FN05 accessory'])}/{int(g['FP05 accessory'])}, ngan sach luat bo sot {g['FNns accessory']:.1f} | "
          f"30 ho 0,5: {int(g['FN05 30 ho'])}/{int(g['FP05 30 ho'])}, ngan sach luat bo sot {g['FNns 30 ho']:.1f}")
bb = G.loc["bai bao"]; da = G.loc["du an"]
aug = S[(S.thuoc == "AUG") & (S.nhan == "bai bao")].iloc[0]
print("\n" + "=" * 30, "cham du doan")
print(f"CC1 du doan: nhan bai bao, luat bo sot it nhat gap ba -> {int(bb.FN_luat)} so voi {int(da.FN_luat)} -> "
      f"{'dat' if bb.FN_luat >= 3 * da.FN_luat else 'TRUOT'}")
print(f"CC2 du doan: AUG nhan bai bao, accessory bo sot it hon luat o ngan sach luat -> {aug['FNns accessory']:.1f} so voi "
      f"{int(aug.FN_luat)} -> {'dat' if aug['FNns accessory'] < aug.FN_luat else 'TRUOT'}")
tl = bb.FN_luat + bb.FP_luat; ta = bb["FN05 accessory"] + bb["FP05 accessory"]
print(f"CC3 du doan: nhan bai bao, luat it tong loi hon accessory o 0,5 -> {int(tl)} so voi {int(ta)} -> {'dat' if tl < ta else 'TRUOT'}")
print(f"CC4 du doan: nhan bai bao, 30 ho bo sot it hon luat o ngan sach luat -> {bb['FNns 30 ho']:.1f} so voi {int(bb.FN_luat)} -> "
      f"{'dat' if bb['FNns 30 ho'] < bb.FN_luat else 'TRUOT'}")
print(f"\nxong, {time.time()-T0:.0f}s")

print("\n" + "=" * 30, "HAU NGHIEM (sau khi cham): ca duong AUG theo nhan bai bao ma luat bo sot")
pl = pd.read_csv(ROOT / "data/gr1_gcn/AUG_label.csv", index_col=0).iloc[:, 0].reindex(s.index).to_numpy()
lu = K.rule_pred(Xfam, CAT, "AUG"); miss = (pl == 1) & ~lu
conc = s["AUG_c"].reindex(s.index).to_numpy() if "AUG_c" in s.columns else np.array([""] * len(s))
tem = (Xfam["blaTEM"].to_numpy() > 0) if "blaTEM" in Xfam.columns else np.zeros(len(s), bool)
print(f"bo sot {int(miss.sum())} | ket luan NARMS cua cac ca ay: {pd.Series(conc[miss]).value_counts().to_dict()} | mang blaTEM: "
      f"{int((miss & tem).sum())} | trong ca trung gian AUG noi chung, mang blaTEM: {int(((conc == 'I') & tem).sum())} tren {int((conc == 'I').sum())}")
print("du doan blaTEM cua em sai; xem tung ho beta lactamase trong 68 ca trung gian AUG:")
for f in [c for c in Xfam.columns if c.startswith("bla")]:
    h = Xfam[f].to_numpy() > 0
    print(f"   {f:10s} trung gian AUG mang {int(((conc == 'I') & h).sum()):3d} tren {int((conc == 'I').sum())} | bo sot cua luat mang "
          f"{int((miss & h).sum()):3d} tren {int(miss.sum())} | ca kháng R AUG mang {int(((conc == 'R') & h).sum()):3d} | ca nhay S mang {int(((conc == 'S') & h).sum()):3d}")
print("\nLuat AUG them blaCARB (HAU NGHIEM, cung du lieu, chua kiem ngoai mau), nhan bai bao, gop nam thuoc:")
CAT2 = {d: list(v) for d, v in CAT.items()}; CAT2["AUG"] = CAT2["AUG"] + ["blaCARB"]
fn2 = fp2 = 0
for d in GD:
    pl_ = pd.read_csv(ROOT / f"data/gr1_gcn/{d}_label.csv", index_col=0).iloc[:, 0].reindex(s.index).to_numpy()
    l2_ = K.rule_pred(Xfam, CAT2, d)
    fn2 += int(((pl_ == 1) & ~l2_).sum()); fp2 += int(((pl_ == 0) & l2_).sum())
print(f"   bo sot {fn2}, bao nham {fp2}, tong loi {fn2 + fp2} (luat cu 106; L1 accessory 94; L1 30 ho 49)")
