"""Kiem toan doc lap dot AI, buoc 1: huan luyen lai ba nhanh va cham tung dong (phat, thuoc, hat).

  python code/gr1_audit/audit_ai_aj_ai_fit.py 0 10   > results/gr1_audit_20261208/ai_aj_ai_fit_0_10_console.txt
  python code/gr1_audit/audit_ai_aj_ai_fit.py 10 60  > ... (hat phu, khong chot truoc, de xem phu thuoc hat)

Giao thuc chep tu PREREGISTRATION_AI.md va PREREGISTRATION_AC.md (ba nhanh, hat 0 toi 9). De so duoc
tung con so voi ai_branches.csv, thu tu goi bo sinh so ngau nhien phai trung voi ban goc
(default_rng(hat): permutation(idx), roi permutation(te), roi choice() moi lop); day la "ngau nhien
da ghi lai". Moi thu con lai la ma moi: nap tep tho, luat, AP, AUC, precision o recall deu viet tay.

Ghi: results/gr1_audit_20261208/ai_aj_ai_rows_<a>_<b>.csv (khong lam tron).
"""
import sys
import time
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
import audit_ai_aj_common as A  # noqa: E402

warnings.filterwarnings("ignore")
A.utf8()
a, b = int(sys.argv[1]), int(sys.argv[2])
HAT = list(range(a, b))
RECALLS = [0.50, 0.70, 0.80, 0.90, 0.95, 0.99]
MOC = [0.0, 0.5, 0.7, 0.8, 0.9, 1.0]
PHAT = {"L2": dict(penalty="l2", C=1.0, max_iter=3000, random_state=0),
        "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}
NHANH = ["du_co", "cat_co", "vuot"]

t0 = time.time()
s, X, nam, Y, F = A.nap_noi_bo()
cot = A.dai(X)
M = X[:, cot]
cu = nam <= 2016
print(f"{len(s)} bo gen | {M.shape[1]} cot trong dai | cu {int(cu.sum())} | moi {int((~cu).sum())} | "
      f"hat {a} toi {b - 1}")
assert M.shape == (1167, 4073) and cu.sum() == 454


def hoc(tr, te, y, kw):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**kw).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


dong = []
for ten, kw in PHAT.items():
    for d in A.PRIMARY:
        co = Y[d].notna().to_numpy()
        y = np.where(co, Y[d].to_numpy(), 0).astype(int)
        idx = np.where(co)[0]
        te = np.where(co & cu)[0]
        tr_kia = np.where(co & ~cu)[0]
        t = y[te].astype(bool)
        r = A.luat(F, A.CAT_SUA, d)[te]
        ngan_sach = int(r.sum())
        p_vuot = hoc(tr_kia, te, y, kw)
        vi_tri = {g: i for i, g in enumerate(te)}          # chi so bo gen -> vi tri trong te
        for hat in HAT:
            g = np.random.default_rng(hat)
            # nhanh du co: 5 lop tren moi bo gen co nhan
            p_du = np.full(len(y), np.nan); lop_du = np.full(len(y), -1)
            xao = g.permutation(idx)
            for f in range(5):
                tef = xao[f::5]
                p_du[tef] = hoc(np.setdiff1d(idx, tef), tef, y, kw); lop_du[tef] = f
            # nhanh cat co: 5 lop tren bo gen thoi ky cu, tap huan luyen cat ve co cua nhanh vuot
            p_cat = np.full(len(y), np.nan); lop_cat = np.full(len(y), -1)
            xao2 = g.permutation(te)
            n_cu_trong_huan = []
            for f in range(5):
                tef = xao2[f::5]
                be = np.setdiff1d(idx, tef)
                trf = g.choice(be, size=min(len(tr_kia), len(be)), replace=False)
                assert len(np.intersect1d(trf, tef)) == 0
                n_cu_trong_huan.append(int(cu[trf].sum()))
                p_cat[tef] = hoc(trf, tef, y, kw); lop_cat[tef] = f
            assert not np.isnan(p_du[te]).any() and not np.isnan(p_cat[te]).any()
            P = dict(du_co=p_du[te], cat_co=p_cat[te], vuot=p_vuot)
            LOP = dict(du_co=lop_du[te], cat_co=lop_cat[te])
            row = dict(phat=ten, thuoc=d, hat=hat, R=int(t.sum()), n=len(te), n_tr_vuot=len(tr_kia),
                       n_cu_trong_huan_cat=float(np.mean(n_cu_trong_huan)),
                       ngan_sach=ngan_sach, FN_luat=int((t & ~r).sum()))
            for nh in NHANH:
                p = P[nh]
                row[f"ap_{nh}"] = A.ap_tay(t, p)
                row[f"auc_{nh}"] = A.auc_tay(t, p)
                row[f"FN_khop_{nh}"] = int((t & ~A.top_k_goc(p, ngan_sach)).sum())   # pha hoa nhu ban goc
                xau, tot, kv = A.fn_ngan_sach(t, p, ngan_sach)
                row[f"FN_khop_xau_{nh}"] = xau; row[f"FN_khop_tot_{nh}"] = tot
                row[f"FN_khop_kv_{nh}"] = kv
                row[f"n_diem_trung_{nh}"] = int(len(p) - len(np.unique(p)))
                for rc in RECALLS:
                    row[f"pr{int(rc * 100)}_{nh}"] = A.pr_tai(t, p, rc)
                for (lo, hi), v in zip(zip(MOC[:-1], MOC[1:]), A.ap_theo_dai(t, p, MOC)):
                    row[f"apdai_{int(lo * 100)}_{int(hi * 100)}_{nh}"] = v
                # do nhay: ngan sach chia theo tung lop (chi co nghia voi hai nhanh 5 lop)
                if nh in LOP:
                    fn = 0
                    for f in range(5):
                        m = LOP[nh] == f
                        fn += A.fn_ngan_sach(t[m], p[m], int(r[m].sum()))[2]
                    row[f"FN_khop_tunglop_{nh}"] = fn
            dong.append(row)
    print(f"  xong {ten} sau {time.time() - t0:.0f} giay", flush=True)

D = pd.DataFrame(dong)
ra = A.OUT / f"ai_aj_ai_rows_{a}_{b}.csv"
D.to_csv(ra, index=False, float_format="%.10g")
print(f"ghi {ra.name}: {len(D)} dong | tong thoi gian {time.time() - t0:.0f} giay")
print("so bo gen thoi ky cu trung binh trong tap huan luyen cua nhanh cat co, theo thuoc:")
print(D[D.phat == "L2"].groupby("thuoc")[["n_tr_vuot", "n_cu_trong_huan_cat"]].mean().round(1).to_string())
