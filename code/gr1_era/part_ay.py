"""Dot AY: khuyen nghi L1 cua dot U co song khi chon C trung thuc khong (dem thu tam).

  python code/gr1_era/part_ay.py > results/gr1_era_20261208/part_ay_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_AY.md.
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
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Xfam = Xfam.reindex(s.index); Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
M = Xacc[:, C.band(Xacc)]
print(f"{len(s)} bo gen | thoi ky cu {int(old.sum())} | moi {int((~old).sum())} | cot accessory {M.shape[1]}")
CS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
CAU = [(p, c) for p in ("l1", "l2") for c in CS]
HAT = [20261208, 1, 2, 3, 4]


def fit(p, c, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean())), 0
    m = LogisticRegression(max_iter=5000, penalty=p, C=c, solver="liblinear",
                           random_state=0).fit(M[tr], y[tr])
    return m.predict_proba(M[te])[:, 1], int((m.coef_[0] != 0).sum())


def f1(t, p):
    tp = int((t & p).sum()); fn = int((t & ~p).sum()); fp = int((~t & p).sum())
    return 2 * tp / max(2 * tp + fn + fp, 1)


def chon(idx, y, hat):
    """Chon C bang CV 5 phan chi trong idx (tap huan luyen). Hoa thi lay C nho hon."""
    perm = np.random.default_rng(hat).permutation(idx)
    best, arg = -1.0, None
    for p, c in CAU:
        pr = np.full(len(y), np.nan)
        for f in range(5):
            te = perm[f::5]
            pr[te], _ = fit(p, c, np.setdiff1d(idx, te), te, y)
        t = y[idx] == 1
        v = f1(t, pr[idx] >= 0.5)
        if v > best + 1e-12:
            best, arg = v, (p, c)
    return arg


# ------------------------------------------------------------------ quet toan luoi (nhu dot U, cong L2)
rows = []
for p, c in CAU:
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            pc, nc = fit(p, c, tr, te, y)
            t = y[te] == 1
            r = dict(phat=p, C=c, thuoc=d, thoi_ky=e, R=int(t.sum()), n=len(te),
                     FN_kt=int((t & (pc < 0.5)).sum()), FP_kt=int((~t & (pc >= 0.5)).sum()), cot=nc)
            for hat in HAT:
                perm = np.random.default_rng(hat).permutation(idx)
                pr = np.full(len(y), np.nan)
                for f in range(5):
                    tef = perm[f::5]
                    pr[tef], _ = fit(p, c, np.setdiff1d(idx, tef), tef, y)
                r[f"FN_nn_{hat}"] = int((t & (pr[te] < 0.5)).sum())
                r[f"FP_nn_{hat}"] = int((~t & (pr[te] >= 0.5)).sum())
            rows.append(r)
G = pd.DataFrame(rows)
G.to_csv(OUT / "ay_luoi.csv", index=False)
fn_nn = [f"FN_nn_{h}" for h in HAT]
g = G.groupby(["phat", "C", "thoi_ky"]).agg(R=("R", "sum"), FN_kt=("FN_kt", "sum"), FP_kt=("FP_kt", "sum"),
                                            cot=("cot", "mean"), **{c_: (c_, "sum") for c_ in fn_nn})
g["bo_sot_kt"] = (g.FN_kt / g.R).round(4)
for h in HAT:
    g[f"nn_{h}"] = (g[f"FN_nn_{h}"] / g.R).round(4)
g["bo_sot_nn_tb"] = g[[f"nn_{h}" for h in HAT]].mean(axis=1).round(4)
g["nn_bien_do"] = (g[[f"nn_{h}" for h in HAT]].max(axis=1) - g[[f"nn_{h}" for h in HAT]].min(axis=1)).round(4)
BANG = g[["R", "bo_sot_nn_tb", "nn_bien_do", "bo_sot_kt", "FP_kt", "cot"]]
print("\n" + "=" * 30, "quet 14 cau hinh (bo sot gop bay thuoc; nn = chia ngau nhien, tb qua 5 hat)")
print(BANG.to_string())

# ------------------------------------------------------------------ AY6, AY7
print("\n" + "=" * 30, "AY6 va AY7")
l2_1 = g.loc[("l2", 1.0)]
print(f"L2 C=1, khac thoi ky: cu {l2_1.loc['cu', 'bo_sot_kt']} (dot P bao 0,2639; dot U bao 0,2639) | "
      f"moi {l2_1.loc['moi', 'bo_sot_kt']} (dot P bao 0,1654)")
ok6 = abs(l2_1.loc["cu", "bo_sot_kt"] - 0.2639) < 5e-5 and abs(l2_1.loc["moi", "bo_sot_kt"] - 0.1654) < 5e-5
print(f"AY6 du doan: cac o khac thoi ky cua bang dot P tai lap dung -> {'dat' if ok6 else 'TRUOT'}")
bd = float(l2_1.loc["cu", "nn_bien_do"])
print(f"L2 C=1, chia ngau nhien, thoi ky cu, 5 hat: " +
      ", ".join(f"{g.loc[('l2', 1.0, 'cu'), f'nn_{h}']:.4f}" for h in HAT) + f" | bien do {bd:.4f}")
print(f"  (dot P bao 0,1356; dot U bao 0,1477 cho cung o nay)")
print(f"AY7 du doan: bien do qua nam hat khong qua 0,02 -> {bd:.4f} -> {'dat' if bd <= 0.02 else 'TRUOT'}")

# ------------------------------------------------------------------ chon trung thuc
print("\n" + "=" * 30, "chon C trung thuc (CV trong tap huan luyen) va chon theo tap do")
ch = []
for p in ("l1", "l2"):
    CAU_P = [(pp, cc) for pp, cc in CAU if pp == p]
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            t = y[te] == 1
            # trung thuc: CV trong tap huan luyen, trung binh qua 5 hat thi lay C hay duoc chon nhat
            dem = {}
            for hat in HAT:
                perm = np.random.default_rng(hat).permutation(tr)
                best, arg = -1.0, None
                for pp, cc in CAU_P:
                    pr = np.full(len(y), np.nan)
                    for f in range(5):
                        tef = perm[f::5]
                        pr[tef], _ = fit(pp, cc, np.setdiff1d(tr, tef), tef, y)
                    v = f1(y[tr] == 1, pr[tr] >= 0.5)
                    if v > best + 1e-12:
                        best, arg = v, cc
                dem[arg] = dem.get(arg, 0) + 1
            c_tt = sorted(dem.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            pc, nc = fit(p, c_tt, tr, te, y)
            fn_tt, fp_tt = int((t & (pc < 0.5)).sum()), int((~t & (pc >= 0.5)).sum())
            # theo tap do: diem luoi tot nhat do tren chinh thoi ky giu lai (F1)
            best, c_td, fn_td, fp_td, nc_td = -1.0, None, None, None, None
            for pp, cc in CAU_P:
                q, nq = fit(pp, cc, tr, te, y)
                v = f1(t, q >= 0.5)
                if v > best + 1e-12:
                    best, c_td = v, cc
                    fn_td, fp_td, nc_td = int((t & (q < 0.5)).sum()), int((~t & (q >= 0.5)).sum()), nq
            ch.append(dict(phat=p, thuoc=d, thoi_ky=e, R=int(t.sum()), C_trung_thuc=c_tt, so_hat_dong_y=dem[c_tt],
                           FN_tt=fn_tt, FP_tt=fp_tt, cot_tt=nc, C_theo_tap_do=c_td, FN_td=fn_td, FP_td=fp_td,
                           cot_td=nc_td))
CH = pd.DataFrame(ch)
CH.to_csv(OUT / "ay_chon_c.csv", index=False)
print(CH.to_string(index=False))
t2 = CH.groupby(["phat", "thoi_ky"]).agg(R=("R", "sum"), FN_tt=("FN_tt", "sum"), FP_tt=("FP_tt", "sum"),
                                         cot_tt=("cot_tt", "mean"), FN_td=("FN_td", "sum"), FP_td=("FP_td", "sum"))
t2["bo_sot_trung_thuc"] = (t2.FN_tt / t2.R).round(4)
t2["bo_sot_theo_tap_do"] = (t2.FN_td / t2.R).round(4)
t2["lac_quan"] = (t2.bo_sot_trung_thuc - t2.bo_sot_theo_tap_do).round(4)
print("\n" + "=" * 30, "gop bay thuoc, khac thoi ky")
print(t2[["R", "bo_sot_trung_thuc", "bo_sot_theo_tap_do", "lac_quan", "FP_tt", "cot_tt"]].to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
l1c = float(t2.loc[("l1", "cu"), "bo_sot_trung_thuc"]); l2d = float(g.loc[("l2", 1.0, "cu"), "bo_sot_kt"])
print(f"AY1 du doan: L1 chon trung thuc bo sot it hon L2 mac dinh (khac thoi ky, thoi ky cu) -> "
      f"{l1c:.4f} so voi {l2d:.4f} -> {'dat' if l1c < l2d else 'TRUOT'}")
print(f"AY2 du doan: L1 chon trung thuc te hon 0,1259 ma dot U bao -> {l1c:.4f} -> "
      f"{'dat' if l1c > 0.1259 else 'TRUOT'}")
lq = float(t2.loc[("l1", "cu"), "lac_quan"])
print(f"AY3 du doan: do lac quan cua phep chon cho L1 tu 0,02 -> {lq:.4f} -> {'dat' if lq >= 0.02 else 'TRUOT'}")
l2c = float(t2.loc[("l2", "cu"), "bo_sot_trung_thuc"])
print(f"AY4 du doan: L2 chon C bo sot it hon L2 mac dinh tu 0,02 -> {l2c:.4f} so voi {l2d:.4f} "
      f"({l2d - l2c:+.4f}) -> {'dat' if l2d - l2c >= 0.02 else 'TRUOT'}")
ct = float(t2.loc[("l1", "cu"), "cot_tt"])
print(f"AY5 du doan: so cot khac 0 trung binh cua L1 chon trung thuc duoi 200 -> {ct:.1f} -> "
      f"{'dat' if ct < 200 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) luat tra gene, chep tu dot P: bo sot 0,0702 (29 tren 413) o thoi ky cu va 0,0177 (9 tren 508) o moi")
print("(b) khoang cach (khac thoi ky tru chia ngau nhien) cho tung cau hinh, thoi ky cu:")
kc = (g.loc[(slice(None), slice(None), "cu"), ["bo_sot_kt", "bo_sot_nn_tb"]]
      .assign(khoang_cach=lambda x: (x.bo_sot_kt - x.bo_sot_nn_tb).round(4)))
print(kc.to_string())
print("(c) C duoc chon trung thuc, dem theo thuoc:")
print(CH.groupby(["phat", "thoi_ky", "C_trung_thuc"]).size().to_string())
print("(d) C chon theo tap do, dem theo thuoc:")
print(CH.groupby(["phat", "thoi_ky", "C_theo_tap_do"]).size().to_string())

# ------------------------------------------------------------------ in ro so o cho phep soat so deck
print("\n" + "=" * 30, "so o bo sot (khong phai ti le), de phep soat so deck doi chieu duoc")
for p in ("l1", "l2"):
    for c in CS:
        r = g.loc[(p, c)]
        for e in ("cu", "moi"):
            print(f"  {p} C={c} {e}: khac thoi ky {int(r.loc[e, 'FN_kt'])} o | chia ngau nhien theo hat " +
                  " ".join(str(int(r.loc[e, f'FN_nn_{h}'])) for h in HAT) + f" tren {int(r.loc[e, 'R'])} ca khang")
print("tong o bo sot khi chon C: " + " | ".join(
    f"{p} {e} trung thuc {int(t2.loc[(p, e), 'FN_tt'])} o, theo tap do {int(t2.loc[(p, e), 'FN_td'])} o"
    for p in ("l1", "l2") for e in ("cu", "moi")))
