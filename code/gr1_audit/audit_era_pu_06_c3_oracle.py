"""Kiem toan era_pu, C3 (bo sung 2): luat co con hon khi nhanh hoc duoc trao NGUONG THAN khong.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_06_c3_oracle.py > results/gr1_audit_20261208/era_pu_06_c3_oracle_console.txt

C3 so luat (khong co nguong) voi cac nhanh hoc cat o 0,5. Mot trong tai kho tinh se hoi: neu cho nhanh hoc
nguong tot nhat co the (chon tren chinh nhan tap kiem, rieng tung thuoc, tuc chan tren cua F1) thi luat con hon khong.
Nhanh ngau nhien: 3 hat dau cua part_s (1000..1002). Day la chan tren co loi cho mo hinh, khong phai cach dung duoc.
"""
import sys
import time
import warnings
from pathlib import Path
import numpy as np
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_era_pu_load as L  # noqa: E402

L.utf8()
D = L.load()
old = D["old"]; n = len(old)
ERA = {"cu": old, "moi": ~old}
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
XA = D["X"][:, D["band"]].astype(np.float64); XF = D["F"].astype(np.float64)
MODELS = {
    "accessory L2": (XA, dict(C=1.0, max_iter=3000)),
    "accessory L1": (XA, dict(penalty="l1", C=1.0, solver="liblinear", random_state=0, max_iter=5000)),
    "ho gene L2": (XF, dict(C=1.0, max_iter=3000)),
}
t0 = time.time()


def fitp(Xm, kw, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(**kw).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]


def best_counts(y, p):
    """Quet moi nguong (moi gia tri diem khac nhau), tra (TP, FN, FP) o nguong cho F1 cao nhat. Xu ly dung diem hoa."""
    best = (-1.0, 0, int(y.sum()), 0)
    for thr in np.unique(p):
        c = p >= thr
        tp = int((c & (y == 1)).sum()); fn = int((~c & (y == 1)).sum()); fp = int((c & (y == 0)).sum())
        f = 2 * tp / max(2 * tp + fn + fp, 1)
        if f > best[0]:
            best = (f, tp, fn, fp)
    return best[1:]


def pooled_f1(triples):
    tp = sum(t[0] for t in triples); fn = sum(t[1] for t in triples); fp = sum(t[2] for t in triples)
    return 2 * tp / (2 * tp + fn + fp), fn, fp


RULE = {}
for e in ("cu", "moi"):
    tr_ = []
    for d in L.PRIMARY:
        m = OKM[d] & ERA[e]; c = L.rule_call(D, d)[m]; y = YI[d][m]
        tr_.append((int((c & (y == 1)).sum()), int((~c & (y == 1)).sum()), int((c & (y == 0)).sum())))
    RULE[e] = pooled_f1(tr_)
    print(f"luat, {e}: F1 {RULE[e][0]:.4f} (FN {RULE[e][1]}, FP {RULE[e][2]})")

print("=" * 30, "F1 gop cua nhanh hoc: o nguong 0,5 va o NGUONG THAN rieng tung thuoc (chan tren)")
for name, (Xm, kw) in MODELS.items():
    # khac thoi ky
    P = {}
    for d in L.PRIMARY:
        p = np.zeros(n)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te] = fitp(Xm, kw, tr, te, YI[d])
        P[d] = p
    sets = [("khac thoi ky", P)]
    for seed in range(3):
        rng = np.random.default_rng(1000 + seed)
        Pr = {}
        for d in L.PRIMARY:
            idx = np.where(OKM[d])[0]; perm = rng.permutation(idx); p = np.zeros(n)
            for f in range(5):
                te = perm[f::5]
                p[te] = fitp(Xm, kw, np.setdiff1d(idx, te), te, YI[d])
            Pr[d] = p
        sets.append((f"ngau nhien, hat {1000 + seed}", Pr))
    for tag, PP in sets:
        for e in ("cu", "moi"):
            at05, orc = [], []
            for d in L.PRIMARY:
                m = OKM[d] & ERA[e]; y = YI[d][m]; p = PP[d][m]
                c = p >= 0.5
                at05.append((int((c & (y == 1)).sum()), int((~c & (y == 1)).sum()), int((c & (y == 0)).sum())))
                orc.append(best_counts(y, p))
            f05 = pooled_f1(at05); fo = pooled_f1(orc)
            verdict = "luat van hon" if RULE[e][0] > fo[0] else ("HOA" if RULE[e][0] == fo[0] else "NHANH HOC HON LUAT")
            print(f"  {name:<13} {tag:<22} {e:<3}: F1 o 0,5 {f05[0]:.4f} (FN {f05[1]}, FP {f05[2]}) | F1 o nguong than {fo[0]:.4f} "
                  f"(FN {fo[1]}, FP {fo[2]}) | luat {RULE[e][0]:.4f} -> {verdict}")
    print(f"   [{time.time() - t0:.0f} giay]", flush=True)
