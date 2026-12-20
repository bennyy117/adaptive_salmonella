"""Kiem toan thr_yab, C1 (dot W): bo gen thoi ky cu nam GAN dam may thoi ky moi hon 26 phan tram.

Duong doc lap: bo nap tho rieng, Jaccard/cosine tu tinh bang tich ma tran (khong goi
sklearn.pairwise_distances), doi chung cat co lap lai 20 lan voi dung hat cua ban goc VA 2.000 lan
voi hat khac, bootstrap theo bo gen, them thuoc do phu (trung binh, tu phan vi, toan bo 18.125 cot).
Kiem luon W2, W3 va hai doi chung X1, X2 cua part_w4.py vi chung dung chung ma tran khoang cach.

  /c/Python313/python.exe code/gr1_audit/audit_thr_yab_c1.py > results/gr1_audit_20261208/thr_yab_c1_console.txt
"""
import csv
import sys
import warnings
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_thr_yab_load as L      # noqa: E402
import audit_thr_yab_metrics as M   # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
D = L.load_raw()
old = D["old"]; Y = D["Y"]; keys = D["keys"]
i_cu = np.where(old)[0]; i_moi = np.where(~old)[0]
Bacc = D["X"][:, D["band"]] > 0

# ma tran ho gene 30 cot, doc thang tep
fam = {}
with open(L.ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", newline="", encoding="utf-8-sig") as fh:
    rd = csv.reader(fh); head = next(rd)
    for r in rd:
        if r[0] == "internal":
            fam[r[1]] = [int(v) for v in r[2:]]
assert set(fam) == set(keys), "khoa ho gene noi bo khong khop khoa npz"
Bfam = np.array([fam[k] for k in keys]) > 0
print(f"ho gene: {Bfam.shape}, bo gen khong mang ho nao: {int((Bfam.sum(1) == 0).sum())}")


def nn(Dm, rows, cols):
    return Dm[np.ix_(rows, cols)].min(axis=1)


print("\n" + "=" * 20, "C1 / W1: lang gieng gan nhat o thoi ky kia")
res = {}
for sp, B in (("accessory 4.073 cot", Bacc), ("ho gene 30 cot", Bfam)):
    for metric, fn in (("jaccard", M.jaccard_matrix), ("cosine", M.cosine_matrix)):
        Dm = fn(B)
        d_cu = nn(Dm, i_cu, i_moi); d_moi = nn(Dm, i_moi, i_cu)
        res[(sp, metric)] = (Dm, d_cu, d_moi)
        print(f"{sp:20s} {metric:8s} trung vi cu->moi(713) {np.median(d_cu):.4f} | moi->cu(454) {np.median(d_moi):.4f} "
              f"| ti so {np.median(d_cu) / max(np.median(d_moi), 1e-12):.4f}")

# doi chung cat co, DUNG hat va thu tu rut cua ban goc (rng dung chung, accessory/jaccard rut truoc)
rng0 = np.random.default_rng(20261208)
for sp, B in (("accessory 4.073 cot", Bacc), ("ho gene 30 cot", Bfam)):
    for metric in ("jaccard", "cosine"):
        Dm, d_cu, d_moi = res[(sp, metric)]
        ctrl = [float(np.median(nn(Dm, i_cu, rng0.choice(i_moi, size=len(i_cu), replace=False)))) for _ in range(20)]
        print(f"[hat goc, 20 lan] {sp:20s} {metric:8s} cu->moi cat co 454: tb {np.mean(ctrl):.4f} "
              f"(min {np.min(ctrl):.4f}, max {np.max(ctrl):.4f}) | ti so cat co {np.mean(ctrl) / max(np.median(d_moi), 1e-12):.4f}")

Dj, d_cu, d_moi = res[("accessory 4.073 cot", "jaccard")]
Dc, dc_cu, dc_moi = res[("accessory 4.073 cot", "cosine")]
rng1 = np.random.default_rng(777)
cj, cc, cj_mean = [], [], []
for _ in range(2000):
    sub = rng1.choice(i_moi, size=len(i_cu), replace=False)
    v = nn(Dj, i_cu, sub)
    cj.append(np.median(v)); cj_mean.append(v.mean()); cc.append(np.median(nn(Dc, i_cu, sub)))
cj = np.array(cj); cc = np.array(cc)
rj = cj / np.median(d_moi); rc = cc / np.median(dc_moi)
print(f"\n[hat khac, 2.000 lan] jaccard: trung vi cu->moi cat co tb {cj.mean():.4f} (2,5%..97,5%: {np.quantile(cj, .025):.4f}..{np.quantile(cj, .975):.4f})")
print(f"   ti so cat co tb {rj.mean():.4f} (min {rj.min():.4f}, 2,5% {np.quantile(rj, .025):.4f}, 97,5% {np.quantile(rj, .975):.4f}, max {rj.max():.4f})"
      f" -> gan hon {100 * (1 - rj.mean()):.1f} phan tram")
print(f"   cosine: ti so cat co tb {rc.mean():.4f} -> gan hon {100 * (1 - rc.mean()):.1f} phan tram")
print(f"   so lan ti so >= 1,20 (nguong W1) trong 2.000: {int((rj >= 1.20).sum())} | so lan ti so >= 1: {int((rj >= 1).sum())}")
print(f"   dung TRUNG BINH thay trung vi: cu->moi cat co {np.mean(cj_mean):.4f} | moi->cu {d_moi.mean():.4f} | ti so {np.mean(cj_mean) / d_moi.mean():.4f}")
for q in (0.25, 0.75, 0.9):
    sub_q = []
    rng2 = np.random.default_rng(5)
    for _ in range(300):
        sub = rng2.choice(i_moi, size=len(i_cu), replace=False)
        sub_q.append(np.quantile(nn(Dj, i_cu, sub), q))
    print(f"   phan vi {q}: cu->moi cat co {np.mean(sub_q):.4f} | moi->cu {np.quantile(d_moi, q):.4f} | ti so {np.mean(sub_q) / np.quantile(d_moi, q):.4f}")

# bootstrap theo bo gen truy van (dam may co dinh; moi lan rut lai mot mau con 454 cua dam may moi)
rng3 = np.random.default_rng(99)
bs = []
for _ in range(2000):
    sub = rng3.choice(i_moi, size=len(i_cu), replace=False)
    q_cu = rng3.choice(i_cu, size=len(i_cu), replace=True)
    q_moi = rng3.choice(i_moi, size=len(i_moi), replace=True)
    bs.append(np.median(nn(Dj, q_cu, sub)) / np.median(nn(Dj, q_moi, i_cu)))
bs = np.array(bs)
print(f"   bootstrap bo gen truy van (2.000): ti so cat co 2,5%..97,5% = {np.quantile(bs, .025):.4f}..{np.quantile(bs, .975):.4f}")

# toan bo 18.125 cot (khong loc dai) de xem ket luan co phu thuoc buoc loc
Dall = M.jaccard_matrix(D["X"] > 0)
rng4 = np.random.default_rng(11)
ca = [np.median(nn(Dall, i_cu, rng4.choice(i_moi, size=len(i_cu), replace=False))) for _ in range(300)]
print(f"   toan bo 18.125 cot, jaccard: cu->moi cat co {np.mean(ca):.4f} | moi->cu {np.median(nn(Dall, i_moi, i_cu)):.4f} "
      f"| ti so {np.mean(ca) / np.median(nn(Dall, i_moi, i_cu)):.4f}")

# boi canh: lang gieng CUNG thoi ky (bo chinh no) so voi lang gieng khac thoi ky, cung co dam may
Dj_self = Dj.copy(); np.fill_diagonal(Dj_self, np.inf)
rng5 = np.random.default_rng(13)
same_cu = np.median(Dj_self[np.ix_(i_cu, i_cu)].min(axis=1))                  # dam may 453 bo gen cu con lai
same_moi = np.mean([np.median(np.array([Dj_self[i, np.setdiff1d(rng5.choice(i_moi, size=454, replace=False), [i])].min()
                                        for i in i_moi])) for _ in range(20)])
print(f"   boi canh: bo gen cu toi bo gen CU khac (453) {same_cu:.4f} | cu toi moi (454) {cj.mean():.4f} "
      f"| bo gen moi toi bo gen MOI khac (~454) {same_moi:.4f} | moi toi cu (454) {np.median(d_moi):.4f}")

print("\n" + "=" * 20, "W2 va doi chung X1, X2 (part_w4.py)")
Xb = D["X"][:, D["band"]]
rows = []
for e_te, m_te in (("cu", old), ("moi", ~old)):
    for j, d in enumerate(L.DRUGS7):
        ok = ~np.isnan(Y[:, j]); y = np.where(ok, Y[:, j], 0).astype(int)
        te = np.where(ok & m_te)[0]; tr = np.where(ok & ~m_te)[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(Xb[tr], y[tr]).predict_proba(Xb[te])[:, 1]
        t = y[te] == 1
        miss = te[t & (p < 0.5)]; hit = te[t & (p >= 0.5)]
        r_tr = np.where(ok & ~m_te & (y == 1))[0]
        r_same = np.where(ok & m_te & (y == 1))[0]
        # (a) cach cua ban goc: bo CA NHOM truy van khoi dam may cung thoi ky
        a_m = np.median(nn(Dj, miss, np.setdiff1d(r_same, miss))); a_h = np.median(nn(Dj, hit, np.setdiff1d(r_same, hit)))
        # (b) cach dung theo loi chot truoc "bo chinh no": chi bo chinh bo gen do
        b_m = np.median(Dj_self[np.ix_(miss, r_same)].min(axis=1)); b_h = np.median(Dj_self[np.ix_(hit, r_same)].min(axis=1))
        rows.append((e_te, d, len(miss), len(hit), np.median(nn(Dj, miss, r_tr)) / np.median(nn(Dj, hit, r_tr)),
                     a_m / a_h, b_m / b_h, b_m, b_h))
print("thoi_ky thuoc n_bo_sot n_bat_duoc | ti_so_khac_tk | cung_tk_ban_goc(bo ca nhom) | cung_tk_bo_chinh_no | tv_bo_sot tv_bat_duoc (bo chinh no)")
for r in rows:
    print(f"{r[0]:4s} {r[1]:4s} {r[2]:3d} {r[3]:3d} | {r[4]:.4f} | {r[5]:.4f} | {r[6]:.4f} | {r[7]:.4f} {r[8]:.4f}")
for e in ("cu", "moi"):
    rr = [r for r in rows if r[0] == e]
    print(f"  kiem tren {e}: ti so khac thoi ky tb {np.mean([r[4] for r in rr]):.3f} | cung thoi ky, cach ban goc {np.mean([r[5] for r in rr]):.3f} "
          f"| cung thoi ky, bo chinh no {np.mean([r[6] for r in rr]):.3f}")

print("\n" + "=" * 20, "W3: 1 lang gieng gan nhat (Jaccard, accessory)")
for e, m_ in (("cu", old), ("moi", ~old)):
    R = FN = FP = 0
    for j, d in enumerate(L.DRUGS7):
        ok = ~np.isnan(Y[:, j]); y = np.where(ok, Y[:, j], 0).astype(int)
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        pred = y[tr[Dj[np.ix_(te, tr)].argmin(axis=1)]] == 1
        t = y[te] == 1
        R += int(t.sum()); FN += int((t & ~pred).sum()); FP += int((~t & pred).sum())
    print(f"  kiem tren {e}: R {R} FN {FN} FP {FP} bo sot {FN / R:.4f}")
