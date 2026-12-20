"""Dot BS: cach chua khong can nhan (Platt trong thoi ky huan luyen, EM, cat o phan vi) tren ba cau hinh moi.

  /c/Python313/python.exe code/gr1_era/part_bs.py > results/gr1_era_20261208/part_bs_console.txt

Moi dinh nghia chep tu results/gr1_era_20261208/PREREGISTRATION_BS.md. Doc diem da luu boi part_br.py
(br_diem.pkl): diem tap kiem cua nhanh vuot thoi ky, du doan CV 5 phan ben trong thoi ky huan luyen.
Khong mot nhan nao cua tap kiem duoc dung de uoc ti le hay dat cho cat.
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
sys.path.insert(0, str(ROOT / "code/gr1_catalog"))
import cat as K    # noqa: E402

K.utf8()
L = pd.read_pickle(OUT / "br_diem.pkl")
print(f"{len(L)} o thuoc nhan cau hinh nhan chieu")


def logit(p):
    p = np.clip(np.asarray(p, float), 1e-9, 1 - 1e-9)
    return np.log(p / (1 - p))


def em(p0, pi0, it=5000, tol=1e-12):
    """Saerens, Latinne, Decaestecker: chi dung diem tap kiem va ti le tap huan luyen"""
    pi = float(np.mean(p0))
    for _ in range(it):
        a = pi / pi0 * p0; b = (1 - pi) / (1 - pi0) * (1 - p0)
        pn = float(np.mean(a / np.maximum(a + b, 1e-300)))
        if abs(pn - pi) < tol:
            return pn
        pi = pn
    return pi


def fn_ky_vong(p, t, k):
    n = len(p); k = int(min(max(k, 0), n))
    if k == 0:
        return float(t.sum()), 0.0
    s_k = np.sort(p)[::-1][k - 1]
    above = p > s_k; tie = p == s_k
    frac = (k - int(above.sum())) / int(tie.sum())
    return float(t.sum() - (t & above).sum() - frac * (t & tie).sum()), float((~t & above).sum() + frac * (~t & tie).sum())


rows = []
for r in L:
    t = r["y_te"] == 1; pk = r["pk"]; ytr = r["y_tr"]; pcv = r["pcv"]
    n = len(t); pi0 = float(ytr.mean()); pi_t = float(t.mean())
    z = logit(pcv)
    if np.std(z) < 1e-9 or len(np.unique(ytr)) < 2:
        pc = np.full(n, pi0); slope = np.nan
    else:
        # tol chat: o tol mac dinh lbfgs dung som ngay ca voi bai toan hai tham so (verify bat duoc, AXO kiem moi
        # n nhan ti le = 43,4994 so voi 43,6685 khi hoi tu, nen so goi khang lam tron lech mot o)
        cal = LogisticRegression(C=1e6, max_iter=100000, tol=1e-12).fit(z.reshape(-1, 1), ytr)
        pc = cal.predict_proba(logit(pk).reshape(-1, 1))[:, 1]; slope = float(cal.coef_[0, 0])
    pi_raw = em(pk, pi0); pi_pl = em(pc, pi0)
    out = dict(cau_hinh=r["cau_hinh"], thuoc=r["thuoc"], thoi_ky=r["thoi_ky"], n=n, R=int(t.sum()),
               pi_train=pi0, pi_that=pi_t, pi_em=pi_raw, pi_platt=pi_pl, slope=slope,
               FN05=int((t & (pk < .5)).sum()), FP05=int((~t & (pk >= .5)).sum()))
    for nm, pi in (("that", pi_t), ("em", pi_raw), ("platt", pi_pl)):
        fn, fp = fn_ky_vong(pk, t, int(round(n * pi)))
        out[f"FN_{nm}"] = fn; out[f"FP_{nm}"] = fp
    rows.append(out)
S = pd.DataFrame(rows)
S.round(4).to_csv(OUT / "bs_khong_nhan.csv", index=False)

S["e_train"] = (S.pi_train - S.pi_that).abs(); S["e_em"] = (S.pi_em - S.pi_that).abs()
S["e_platt"] = (S.pi_platt - S.pi_that).abs()
G = S.groupby(["cau_hinh", "thoi_ky"]).agg(R=("R", "sum"), FN05=("FN05", "sum"), FP05=("FP05", "sum"),
                                           FN_that=("FN_that", "sum"), FP_that=("FP_that", "sum"),
                                           FN_em=("FN_em", "sum"), FP_em=("FP_em", "sum"),
                                           FN_platt=("FN_platt", "sum"), FP_platt=("FP_platt", "sum"),
                                           e_train=("e_train", "mean"), e_em=("e_em", "mean"),
                                           e_platt=("e_platt", "mean"))
G["lay_lai"] = (G.FN05 - G.FN_platt) / (G.FN05 - G.FN_that).where(lambda v: v != 0)
print("\n" + "=" * 30, "sau o cau hinh nhan chieu (cu = chieu ti le tang, moi = chieu ti le giam)")
print(G.round(4).to_string())
G.round(4).to_csv(OUT / "bs_sau_o.csv")
print("\n" + "=" * 30, "ti le theo tung thuoc")
print(S[["cau_hinh", "thuoc", "thoi_ky", "pi_train", "pi_that", "pi_em", "pi_platt", "slope"]].round(4).to_string(index=False))

print("\n" + "=" * 30, "gop hai chieu, tong loi")
H = G.groupby(level=0)[["FN05", "FP05", "FN_platt", "FP_platt", "FN_that", "FP_that"]].sum()
H["tong05"] = H.FN05 + H.FP05; H["tong_platt"] = H.FN_platt + H.FP_platt; H["tong_that"] = H.FN_that + H.FP_that
print(H.round(1).to_string())

print("\n" + "=" * 30, "cham du doan")
cu = G.xs("cu", level=1); moi = G.xs("moi", level=1)
b1 = (cu.FN_platt < cu.FN05)
print(f"BS1 du doan: chieu ti le tang, bo sot giam o ca 3 -> {dict(zip(cu.index, zip(cu.FN05, cu.FN_platt.round(1))))} -> "
      f"{int(b1.sum())}/3 -> {'dat' if b1.all() else 'TRUOT'}")
b2 = (moi.FP_platt >= 1.2 * moi.FP05)
print(f"BS2 du doan: chieu ti le giam, bao nham tang it nhat 20 phan tram o it nhat 2/3 -> "
      f"{dict(zip(moi.index, zip(moi.FP05, moi.FP_platt.round(1))))} -> {int(b2.sum())}/3 -> {'dat' if b2.sum() >= 2 else 'TRUOT'}")
b3 = (H.tong_platt > H.tong05)
print(f"BS3 du doan: gop hai chieu, tong loi tang o it nhat 2/3 -> {dict(zip(H.index, zip(H.tong05, H.tong_platt.round(1))))} -> "
      f"{int(b3.sum())}/3 -> {'dat' if b3.sum() >= 2 else 'TRUOT'}")
b4 = (G.e_platt < G.e_train)
print(f"BS4 du doan: EM sau Platt gan ti le that hon ti le huan luyen o it nhat 5/6 -> "
      f"{int(b4.sum())}/6 | {G[['e_train', 'e_em', 'e_platt']].round(4).to_dict('index')} -> {'dat' if b4.sum() >= 5 else 'TRUOT'}")
