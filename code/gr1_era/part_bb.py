"""Dot BB: muc phat thoi ky la chuyen nguong hay chuyen phat L2 (dem thu chin).

  python code/gr1_era/part_bb.py > results/gr1_era_20261208/part_bb_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BB.md.
"""
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/gr1_era_20261208"
sys.path.insert(0, str(ROOT / "code/gr1_catalog")); sys.path.insert(0, str(ROOT / "code/gr1_residual"))
import cat as K     # noqa: E402
import common as C  # noqa: E402

K.utf8()
s, Xacc, _ = C.load()
Xfam, Y, _, _ = K.load_internal()
Y = Y.reindex(s.index)
old = s.year.to_numpy() <= 2016
M = Xacc[:, C.band(Xacc)]
HAT = [20261208, 1, 2]
CH = pd.read_csv(OUT / "ay_chon_c.csv")
C_TT = {(r.thuoc, r.thoi_ky): r.C_trung_thuc for r in CH[CH.phat == "l1"].itertuples()}
print(f"{len(s)} bo gen | cot {M.shape[1]} | C trung thuc cua L1 (tu dot AY): "
      + ", ".join(f"{d} cu {C_TT[(d, 'cu')]:g} moi {C_TT[(d, 'moi')]:g}" for d in K.PRIMARY))
CAU = ["L2 C=1", "L1 C trung thuc", "L1 C=3"]


def kw(cau, d, e):
    if cau == "L2 C=1":
        return dict(penalty="l2", C=1.0)
    if cau == "L1 C=3":
        return dict(penalty="l1", C=3.0)
    return dict(penalty="l1", C=float(C_TT[(d, e)]))


def fit(k, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    m = LogisticRegression(max_iter=5000, solver="liblinear", random_state=0, **k).fit(M[tr], y[tr])
    return m.predict_proba(M[te])[:, 1]


def cat_phan_vi(p, ty_le):
    """Nguong sao cho ti le du doan duong bang ty_le (cat o phan vi)."""
    if ty_le <= 0:
        return 1.1
    q = float(np.quantile(p, 1 - min(ty_le, 1.0)))
    return q


def f1_tot_nhat(t, p):
    best, thr = -1.0, 0.5
    for q in np.unique(np.round(p, 4)):
        pr = p >= q
        tp = int((t & pr).sum()); fn = int((t & ~pr).sum()); fp = int((~t & pr).sum())
        v = 2 * tp / max(2 * tp + fn + fp, 1)
        if v > best:
            best, thr = v, float(q)
    return thr


# ------------------------------------------------------------------ gom xac suat
P = {}      # (cau, nhanh, thuoc) -> (chi so te, y te, p)
AP = []
for cau in CAU:
    for d in K.PRIMARY:
        yv = Y[d]; ok = yv.notna().to_numpy()
        y = np.where(ok, yv.to_numpy(), 0).astype(int)
        idx = np.where(ok)[0]
        for e, m_ in (("cu", old), ("moi", ~old)):
            te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
            P[(cau, "khac thoi ky", d, e)] = (te, y[te], fit(kw(cau, d, e), tr, te, y))
            acc = []
            for h in HAT:
                perm = np.random.default_rng(h).permutation(idx)
                pr = np.full(len(y), np.nan)
                for f in range(5):
                    tef = perm[f::5]
                    pr[tef] = fit(kw(cau, d, e), np.setdiff1d(idx, tef), tef, y)
                acc.append(pr[te])
            P[(cau, "ngau nhien", d, e)] = (te, y[te], np.mean(acc, axis=0))
            for nh in ("khac thoi ky", "ngau nhien"):
                _, t_, p_ = P[(cau, nh, d, e)]
                if t_.sum() and (~t_.astype(bool)).sum():
                    AP.append(dict(cau=cau, nhanh=nh, thuoc=d, thoi_ky=e, R=int(t_.sum()),
                                   AP=average_precision_score(t_, p_), AUC=roc_auc_score(t_, p_)))
A = pd.DataFrame(AP)
A.to_csv(OUT / "bb_ap_auc.csv", index=False)

# ------------------------------------------------------------------ bon nguong
rows = []
for cau in CAU:
    for nh in ("ngau nhien", "khac thoi ky"):
        for e in ("cu", "moi"):
            for ten in ("0,5", "than", "khop nen huan luyen", "khop nen that"):
                FN = FP = TP = R = N = 0
                for d in K.PRIMARY:
                    te, yt, p = P[(cau, nh, d, e)]
                    t = yt == 1
                    if ten == "0,5":
                        thr = 0.5
                    elif ten == "than":
                        thr = f1_tot_nhat(t, p)
                    elif ten == "khop nen that":
                        thr = cat_phan_vi(p, t.mean())
                    else:
                        yv = Y[d]; ok = yv.notna().to_numpy()
                        tr_mask = ok & (~old if e == "cu" else old)
                        thr = cat_phan_vi(p, float(yv.to_numpy()[tr_mask].mean()))
                    pr = p >= thr
                    TP += int((t & pr).sum()); FN += int((t & ~pr).sum()); FP += int((~t & pr).sum())
                    R += int(t.sum()); N += len(t)
                rows.append(dict(cau=cau, nhanh=nh, thoi_ky=e, nguong=ten, R=R, n=N, TP=TP, FN=FN, FP=FP,
                                 bo_sot=FN / R, bao_nham=FP / (N - R), f1=2 * TP / max(2 * TP + FN + FP, 1)))
T = pd.DataFrame(rows)
T.to_csv(OUT / "bb_nguong.csv", index=False)
pv = T.pivot_table(index=["cau", "thoi_ky", "nguong"], columns="nhanh", values="bo_sot").round(4)
pv["muc_phat"] = (pv["khac thoi ky"] - pv["ngau nhien"]).round(4)
print("\n" + "=" * 30, "bo sot gop bay thuoc va muc phat thoi ky, theo cau hinh va nguong")
print(pv.to_string())
print("\n" + "=" * 30, "bao nham gop va F1")
print(T.pivot_table(index=["cau", "thoi_ky", "nguong"], columns="nhanh", values=["bao_nham", "f1"]).round(4).to_string())


def phat(cau, e, ng):
    return float(pv.loc[(cau, e, ng), "muc_phat"])


print("\n" + "=" * 30, "phan nguong cua muc phat (phat o 0,5 tru phat o nguong than, chia phat o 0,5)")
for cau in CAU:
    for e in ("cu", "moi"):
        p0, pt = phat(cau, e, "0,5"), phat(cau, e, "than")
        print(f"  {cau}, thoi ky {e}: phat {p0:+.4f} -> {pt:+.4f} | phan nguong "
              f"{((p0 - pt) / p0 * 100) if abs(p0) > 1e-9 else float('nan'):.1f} phan tram")

print("\n" + "=" * 30, "AP va AUC gop theo ca (trung binh co trong so so ca khang)")
g = A.assign(w=A.R).groupby(["cau", "nhanh", "thoi_ky"]).apply(
    lambda x: pd.Series({"AP": np.average(x.AP, weights=x.w), "AUC": np.average(x.AUC, weights=x.w)}),
    include_groups=False).round(4)
print(g.to_string())

# ------------------------------------------------------------------ cham du doan
print("\n" + "=" * 30, "cham du doan")
pn = {}
for cau in CAU:
    p0, pt = phat(cau, "cu", "0,5"), phat(cau, "cu", "than")
    pn[cau] = (p0 - pt) / p0 * 100 if abs(p0) > 1e-9 else np.nan
print(f"BB1 du doan: phan nguong cua L1 (C trung thuc) nho hon 75 phan tram cua dot Y -> "
      f"{pn['L1 C trung thuc']:.1f} phan tram (L2 tinh lai {pn['L2 C=1']:.1f}) -> "
      f"{'dat' if pn['L1 C trung thuc'] < 75 else 'TRUOT'}")
b2 = phat("L2 C=1", "cu", "khop nen huan luyen")
print(f"BB2 du doan: cat khop nen huan luyen dua muc phat cua L2 xuong duoi 0,06 -> {b2:+.4f} -> "
      f"{'dat' if b2 < 0.06 else 'TRUOT'}")
b3 = phat("L2 C=1", "cu", "khop nen that")
print(f"BB3 du doan: cat khop nen that dua muc phat cua L2 xuong duoi 0,04 -> {b3:+.4f} -> "
      f"{'dat' if b3 < 0.04 else 'TRUOT'}")
print(f"BB4 (tai lap, khong phai phep thu moi): nguong than bo di it nhat 70 phan tram muc phat cua L2 -> "
      f"{pn['L2 C=1']:.1f} phan tram -> {'dat' if pn['L2 C=1'] >= 70 else 'TRUOT'}")
ap1 = g.loc[("L1 C trung thuc", "ngau nhien", "cu"), "AP"] - g.loc[("L1 C trung thuc", "khac thoi ky", "cu"), "AP"]
ap2 = g.loc[("L2 C=1", "ngau nhien", "cu"), "AP"] - g.loc[("L2 C=1", "khac thoi ky", "cu"), "AP"]
print(f"BB5 du doan: AP cua L1 tut khong qua 0,02 qua ranh gioi thoi ky -> {ap1:.4f} (L2 tut {ap2:.4f}) -> "
      f"{'dat' if ap1 <= 0.02 else 'TRUOT'}")
ok6 = all(float(pv.loc[("L1 C trung thuc", "cu", ng), "khac thoi ky"]) <
          float(pv.loc[("L2 C=1", "cu", ng), "khac thoi ky"])
          for ng in ("0,5", "than", "khop nen huan luyen", "khop nen that"))
print(f"BB6 du doan: o moi nguong, L1 bo sot it hon L2 o thoi ky cu -> " +
      ", ".join(f"{ng}: {float(pv.loc[('L1 C trung thuc', 'cu', ng), 'khac thoi ky']):.4f} so voi "
                f"{float(pv.loc[('L2 C=1', 'cu', ng), 'khac thoi ky']):.4f}"
                for ng in ("0,5", "than", "khop nen huan luyen", "khop nen that")) +
      f" -> {'dat' if ok6 else 'TRUOT'}")
tot = float(T[(T.thoi_ky == "cu")].bo_sot.min())
print(f"BB7 du doan: khong cau hinh nao o nguong nao bo sot it hon luat (0,0702) o thoi ky cu -> "
      f"nho nhat {tot:.4f} -> {'dat' if tot >= 0.0702 else 'TRUOT'}")

# ================================================================== HAU NGHIEM (khong cham)
print("\n" + "=" * 30, "HAU NGHIEM, khong cham")
print("(a) nguong thuc su duoc chon o moi cach cat, thoi ky cu, nhanh khac thoi ky:")
for cau in CAU:
    for d in K.PRIMARY:
        te, yt, p = P[(cau, "khac thoi ky", d, "cu")]
        t = yt == 1
        yv = Y[d]; ok = yv.notna().to_numpy()
        tr_mask = ok & ~old
        print(f"   {cau} {d}: than {f1_tot_nhat(t, p):.3f} | khop nen huan luyen "
              f"{cat_phan_vi(p, float(yv.to_numpy()[tr_mask].mean())):.3f} | khop nen that "
              f"{cat_phan_vi(p, t.mean()):.3f} | ti le khang that {t.mean():.4f} | nen huan luyen "
              f"{float(yv.to_numpy()[tr_mask].mean()):.4f}")
print("(b) ti le du doan duong o nguong 0,5, nhanh khac thoi ky, thoi ky cu:")
for cau in CAU:
    tong = sum(int((P[(cau, 'khac thoi ky', d, 'cu')][2] >= 0.5).sum()) for d in K.PRIMARY)
    n = sum(len(P[(cau, 'khac thoi ky', d, 'cu')][1]) for d in K.PRIMARY)
    r = sum(int(P[(cau, 'khac thoi ky', d, 'cu')][1].sum()) for d in K.PRIMARY)
    print(f"   {cau}: goi duong {tong}/{n} = {tong / n:.4f} | ti le khang that {r / n:.4f}")
