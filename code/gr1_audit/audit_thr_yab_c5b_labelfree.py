"""Kiem toan thr_yab, C5 phan b: ket luan "ti le khong doan duoc tu du lieu" dua tren MOT cach uoc (EM tren
diem chua hieu chinh). Thu hai cach khac, van KHONG dung nhan nao cua tap kiem (ke ca viec loc o I):
  (1) EM sau khi hieu chinh diem bang Platt, khop tren du doan CV 5 phan BEN TRONG thoi ky huan luyen;
  (2) BBSE (Lipton va cs. 2018): pi = (q - FPR)/(TPR - FPR), q la ti le goi khang tren tap kiem o 0,5,
      TPR va FPR uoc bang CV 5 phan ben trong thoi ky huan luyen.
Voi moi ti le uoc duoc: goi khang round(n * pi) diem cao nhat (cat o phan vi) va dem FN, FP gop 7 thuoc.
Day la phep thu them cua nguoi kiem toan, khong chot truoc.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c5b_labelfree.py > results/gr1_audit_20261208/thr_yab_c5b_labelfree_console.txt
"""
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_thr_yab_load as L      # noqa: E402
import audit_thr_yab_metrics as M   # noqa: E402
import audit_thr_yab_fit as F       # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
T0 = time.time()
D = L.load_raw(verbose=False)
old = D["old"]; Y = D["Y"]
Xm = D["X"][:, D["band"]]
DR = L.DRUGS7
EPS = 1e-6


def logit(p):
    p = np.clip(p, EPS, 1 - EPS)
    return np.log(p / (1 - p))


for e, m_ in (("cu", old), ("moi", ~old)):
    print(f"--- kiem tren {e}")
    print("thuoc | pi_train pi_that | pi_EM  pi_EM_platt pi_BBSE (TPR_cv FPR_cv q) | cat phan vi theo: that FN FP | EM FN FP | EM_platt FN FP | BBSE FN FP | Platt+EM o 0,5 FN FP")
    tot = {k: [0, 0] for k in ("05", "that", "em", "emp", "bbse", "emp05")}
    errs = {k: [] for k in ("train", "em", "emp", "bbse")}
    R_all = 0
    rep = {k: [] for k in ("em", "emp", "bbse")}
    for j, d in enumerate(DR):
        ok, y = F.labels(Y, j)
        tr = np.where(ok & ~m_)[0]
        te_all = np.where(m_)[0]                  # MOI bo gen cua thoi ky kiem, ke ca o I: khong dung nhan de loc
        lab = ok[te_all]; t = y[te_all][lab]
        mdl = F.make("L2").fit(Xm[tr], y[tr])
        p_all = mdl.predict_proba(Xm[te_all])[:, 1]
        pi0 = float(y[tr].mean()); pit = float(t.mean()); n_all = len(te_all)
        # du doan CV 5 phan ben trong thoi ky huan luyen (3 hat, lay trung binh TPR/FPR; Platt khop tren hat 0)
        tprs, fprs = [], []
        p_cv0 = None
        for seed in range(3):
            g = np.random.default_rng(7000 + seed)
            perm = g.permutation(tr); p_cv = np.full(len(y), np.nan)
            for f in range(5):
                tef = perm[f::5]; trf = np.setdiff1d(tr, tef)
                p_cv[tef] = F.make("L2").fit(Xm[trf], y[trf]).predict_proba(Xm[tef])[:, 1]
            yy = y[tr]; pp = p_cv[tr]
            tprs.append(float(((pp >= 0.5) & (yy == 1)).sum() / max((yy == 1).sum(), 1)))
            fprs.append(float(((pp >= 0.5) & (yy == 0)).sum() / max((yy == 0).sum(), 1)))
            if seed == 0:
                p_cv0 = pp.copy()
        tpr = float(np.mean(tprs)); fpr = float(np.mean(fprs))
        # (1) Platt tren diem CV roi EM
        platt = LogisticRegression(C=1e6, max_iter=5000).fit(logit(p_cv0).reshape(-1, 1), y[tr])
        p_cal = platt.predict_proba(logit(p_all).reshape(-1, 1))[:, 1]
        pem_cal, pi_emp, _ = M.em_prior_own(p_cal, pi0)
        # EM tho (nhu ban goc, nhung tren moi bo gen cua thoi ky kiem)
        _, pi_em, _ = M.em_prior_own(p_all, pi0)
        # (2) BBSE
        q = float((p_all >= 0.5).mean())
        pi_bbse = float(np.clip((q - fpr) / max(tpr - fpr, 1e-9), 0.0, 1.0))
        res = {}
        for nm, pi in (("that", pit), ("em", pi_em), ("emp", pi_emp), ("bbse", pi_bbse)):
            k = int(round(n_all * pi))
            o = np.argsort(-p_all, kind="mergesort"); call = np.zeros(n_all, bool); call[o[:k]] = True
            fn = int(((t == 1) & ~call[lab]).sum()); fp = int(((t == 0) & call[lab]).sum())
            res[nm] = (fn, fp); tot[nm][0] += fn; tot[nm][1] += fp
        a, b = M.counts_at(t, p_all[lab], 0.5); tot["05"][0] += a; tot["05"][1] += b
        a2, b2 = M.counts_at(t, pem_cal[lab], 0.5); tot["emp05"][0] += a2; tot["emp05"][1] += b2
        R_all += int(t.sum())
        errs["train"].append(abs(pi0 - pit)); errs["em"].append(abs(pi_em - pit)); errs["emp"].append(abs(pi_emp - pit)); errs["bbse"].append(abs(pi_bbse - pit))
        print(f"{d:4s} | {pi0:.4f} {pit:.4f} | {pi_em:.4f} {pi_emp:.4f} {pi_bbse:.4f} ({tpr:.3f} {fpr:.4f} {q:.4f}) | "
              f"{res['that'][0]:3d} {res['that'][1]:3d} | {res['em'][0]:3d} {res['em'][1]:3d} | {res['emp'][0]:3d} {res['emp'][1]:3d} | {res['bbse'][0]:3d} {res['bbse'][1]:3d} | {a2:3d} {b2:3d}")
    R = R_all
    print(f"gop (R {R}): nguong 0,5 FN {tot['05'][0]} ({tot['05'][0] / R:.4f}) FP {tot['05'][1]}")
    for nm, labn in (("that", "cat phan vi, ti le THAT (oracle mot con so)"), ("em", "cat phan vi, EM tho"),
                     ("emp", "cat phan vi, EM sau Platt (CV trong thoi ky huan luyen)"), ("bbse", "cat phan vi, BBSE"),
                     ("emp05", "Platt + EM roi cat o 0,5")):
        print(f"  {labn:58s}: FN {tot[nm][0]} ({tot[nm][0] / R:.4f}) FP {tot[nm][1]}")
    print(f"  sai so tuyet doi tb cua ti le uoc (7 thuoc): tap huan luyen {np.mean(errs['train']):.4f} | EM tho {np.mean(errs['em']):.4f} "
          f"| EM sau Platt {np.mean(errs['emp']):.4f} | BBSE {np.mean(errs['bbse']):.4f}")
print(f"\nxong, {time.time() - T0:.0f}s")
