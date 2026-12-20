"""Kiem toan era_pu, boi canh cho C2: muc phat co phu thuoc vao cho dat ranh gioi thoi ky khong.

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_09_cut_sensitivity.py > results/gr1_audit_20261208/era_pu_09_cut_sensitivity_console.txt

C2 noi ve MOT ranh gioi (2016 | 2017), chon tu truoc khi do. Day khong phai phep kiem cua claim, chi la boi canh:
dat ranh gioi o 2017 | 2018, 2018 | 2019, 2019 | 2020 thi hinh "chi doan nguoc moi bi phat" co con khong.
Nhanh ngau nhien khong phu thuoc ranh gioi nen tinh mot lan (3 hat cua part_s: 1000..1002) roi cham tren tung nua.
Mo hinh: accessory 4.073 cot, L2 C=1 (dung nhu dot P).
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
year = D["year"]; n = len(year)
M = D["X"][:, D["band"]].astype(np.float64)
OKM = {d: ~np.isnan(D["Y"][d]) for d in L.PRIMARY}
YI = {d: np.where(OKM[d], D["Y"][d], 0).astype(int) for d in L.PRIMARY}
t0 = time.time()


def fitp(tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]


RAND = []
for seed in range(3):
    rng = np.random.default_rng(1000 + seed)
    P = {}
    for d in L.PRIMARY:
        idx = np.where(OKM[d])[0]; perm = rng.permutation(idx); p = np.zeros(n)
        for f in range(5):
            te = perm[f::5]
            p[te] = fitp(np.setdiff1d(idx, te), te, YI[d])
        P[d] = p
    RAND.append(P)
print(f"nhanh ngau nhien xong [{time.time() - t0:.0f} giay]", flush=True)

print("ranh gioi | nua kiem | so bo gen | o khang | ti le khang gop | bo sot ngau nhien (tb 3 hat) | bo sot khac thoi ky | khoang cach | FP khac thoi ky")
for cut in (2016, 2017, 2018, 2019):
    early = year <= cut
    for tag, m_te in ((f"som (<= {cut})", early), (f"muon (> {cut})", ~early)):
        R = FNc = FPc = S = 0; FNr = [0, 0, 0]
        for d in L.PRIMARY:
            te = np.where(OKM[d] & m_te)[0]; tr = np.where(OKM[d] & ~m_te)[0]
            p = fitp(tr, te, YI[d]); t = YI[d][te] == 1
            R += int(t.sum()); S += int((~t).sum()); FNc += int((t & (p < 0.5)).sum()); FPc += int((~t & (p >= 0.5)).sum())
            for k, P in enumerate(RAND):
                FNr[k] += int((t & (P[d][te] < 0.5)).sum())
        r = float(np.mean(FNr)) / R
        print(f"  {cut} | {cut + 1} | kiem tren nua {tag:<15} | {int(m_te.sum()):>4} bo gen (huan luyen {int((~m_te).sum())}) | R {R} | ti le khang {R / (R + S):.4f} "
              f"| ngau nhien {r:.4f} | khac thoi ky {FNc / R:.4f} ({FNc} o) | khoang cach {FNc / R - r:+.4f} | FP {FPc}")
    print(f"   [{time.time() - t0:.0f} giay]", flush=True)
