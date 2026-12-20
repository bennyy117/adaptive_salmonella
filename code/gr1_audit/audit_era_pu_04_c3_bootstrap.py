"""Kiem toan era_pu, C3 (bo sung): luat hon moi nhanh hoc ve F1 gop, nhung cach biet co vung khong.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_04_c3_bootstrap.py > results/gr1_audit_20261208/era_pu_04_c3_bootstrap_console.txt

Bootstrap CAP DOI theo bo gen (mot bo gen dong gop toi 7 o, cac o do khong doc lap): lay mau lai cac bo gen
cua tap kiem, tinh F1 gop cua luat tru F1 gop cua nhanh hoc tren cung mau. Mo hinh giu nguyen (khong huan
luyen lai trong bootstrap), nen khoang nay chi phan anh sai so lay mau cua tap kiem.
Nhanh ngau nhien dung 10 cach chia cua part_s (hat 1000..1009); F1 tinh rieng tung hat roi lay trung binh.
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


def per_genome(calls):
    """calls: dict thuoc -> mang bool do dai n (goi khang). Tra (tp, fn, fp) moi bo gen, cong qua 7 thuoc."""
    tp = np.zeros(n); fn = np.zeros(n); fp = np.zeros(n)
    for d in L.PRIMARY:
        t = OKM[d] & (YI[d] == 1); s_ = OKM[d] & (YI[d] == 0); c = calls[d]
        tp += t & c; fn += t & ~c; fp += s_ & c
    return tp, fn, fp


RULE = per_genome({d: L.rule_call(D, d) for d in L.PRIMARY})
BR = {}
for name, (Xm, kw) in MODELS.items():
    calls = {}
    for d in L.PRIMARY:
        p = np.zeros(n)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p[te] = fitp(Xm, kw, tr, te, YI[d])
        calls[d] = p >= 0.5
    BR[(name, "khac thoi ky")] = [per_genome(calls)]
    seeds = []
    for seed in range(10):
        rng = np.random.default_rng(1000 + seed)
        calls = {}
        for d in L.PRIMARY:
            idx = np.where(OKM[d])[0]; perm = rng.permutation(idx)
            p = np.zeros(n)
            for f in range(5):
                te = perm[f::5]
                p[te] = fitp(Xm, kw, np.setdiff1d(idx, te), te, YI[d])
            calls[d] = p >= 0.5
        seeds.append(per_genome(calls))
    BR[(name, "ngau nhien")] = seeds
    print(f"  xong {name} [{time.time() - t0:.0f} giay]", flush=True)


def f1(tp, fn, fp):
    return 2 * tp / np.maximum(2 * tp + fn + fp, 1e-12)


g = np.random.default_rng(4242)
B = 4000
print("=" * 30, "F1 gop cua luat tru F1 gop cua nhanh hoc, bootstrap cap doi theo bo gen")
for e in ("cu", "moi"):
    ids = np.where(ERA[e])[0]
    draws = ids[g.integers(0, len(ids), size=(B, len(ids)))]
    r_tp, r_fn, r_fp = (a[ids].sum() for a in RULE)
    r_f1 = f1(r_tp, r_fn, r_fp)
    rb = f1(RULE[0][draws].sum(axis=1), RULE[1][draws].sum(axis=1), RULE[2][draws].sum(axis=1))
    print(f"  thoi ky {e}: luat TP {int(r_tp)} FN {int(r_fn)} FP {int(r_fp)} F1 {r_f1:.4f} | bootstrap 95% cua chinh F1 luat "
          f"[{np.percentile(rb, 2.5):.4f}; {np.percentile(rb, 97.5):.4f}]")
    for key, seeds in BR.items():
        pt = float(np.mean([f1(*(a[ids].sum() for a in s)) for s in seeds]))
        fnm = float(np.mean([s[1][ids].sum() for s in seeds])); fpm = float(np.mean([s[2][ids].sum() for s in seeds]))
        bb = np.mean([f1(s[0][draws].sum(axis=1), s[1][draws].sum(axis=1), s[2][draws].sum(axis=1)) for s in seeds], axis=0)
        diff = rb - bb
        lo, hi = np.percentile(diff, [2.5, 97.5])
        print(f"    so voi {key[0]:<13} {key[1]:<13}: F1 nhanh hoc {pt:.4f} (FN tb {fnm:.1f}, FP tb {fpm:.1f}) | luat hon {r_f1 - pt:+.4f} "
              f"| 95% [{lo:+.4f}; {hi:+.4f}] | ti le mau bootstrap ma luat KHONG hon: {float((diff <= 0).mean()):.3f}")
print(f"   [{time.time() - t0:.0f} giay]")
