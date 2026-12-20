"""Kiem toan era_pu, dot R va T (khong nam trong C1..C6, chi de xem co gi sai va dem so du doan truot).

  /c/Python313/python.exe -u code/gr1_audit/audit_era_pu_05_r_t.py > results/gr1_audit_20261208/era_pu_05_r_t_console.txt

Ban goc: code/gr1_era/part_r.py, part_t.py va console tuong ung. Duong doc lap: bo nap rieng, vong tu viet;
dung lai dung dong so default_rng(20261208) cua ban goc de so duoc tung con so.
  R1: mo hinh chi dung dong K150 (mot nong), chia ngau nhien, lech duoi 0,05 so voi accessory (ban goc: 0,5323 so voi 0,1700 -> truot)
  R2: khoang cach vuot thoi ky cua mo hinh dong >= cua accessory (ban goc: -0,1327 so voi +0,1503 -> truot)
  R3: bon thuoc khong chenh ti le khang, ti le ca khang cu nam o dong khong co ca khang moi >= 0,25 (ban goc: 0,1281 -> truot)
  T1: 'giu lai' cua 20 dau accessory < 0,50 (ban goc 0,7770 -> truot)
  T2: 'giu lai' cua cot ho gene >= 0,80 (ban goc 0,8059 -> dat); chot truoc T doi bao khoang bootstrap, ban goc khong bao
  T3: trung vi tan suat dau trong nhom khang thap hon o thoi ky cu o >= 5 tren 7 thuoc (ban goc 7 -> dat)
"""
import csv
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
t0 = time.time()

k150, k300 = {}, {}
with open(L.ROOT / "results/gr1_gcn/lineage_20261116/folds.csv", newline="", encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        k150[r["genome_id"]] = int(r["cluster_L150"]); k300[r["genome_id"]] = int(r["cluster_L300"])
c150 = np.array([k150[g] for g in D["ids"]]); c300 = np.array([k300[g] for g in D["ids"]])


def onehot(c):
    u = np.unique(c)
    return (c[:, None] == u[None, :]).astype(np.float64)


L150, L300 = onehot(c150), onehot(c300)
print(f"{L150.shape[1]} cum K150 | {L300.shape[1]} cum K300 | cum K150 lon nhat {np.bincount(c150).max()} bo gen | "
      f"so cum K150 chi co 1 bo gen: {int((np.bincount(c150)[np.unique(c150)] == 1).sum())}")


def fitp(Xm, tr, te, y):
    if len(np.unique(y[tr])) < 2:
        return np.full(len(te), float(y[tr].mean()))
    return LogisticRegression(C=1.0, max_iter=3000).fit(Xm[tr], y[tr]).predict_proba(Xm[te])[:, 1]


print("=" * 30, "R1 va R2 (cung dong so voi part_r: accessory, K150, K300, ho gene)")
rng = np.random.default_rng(20261208)
RES = {}
for name, Xm in (("accessory 4.073 cot", XA), ("chi dong K150", L150), ("chi dong K300", L300), ("ho gene 30 cot", XF)):
    per = {("ngau nhien", "cu"): [], ("ngau nhien", "moi"): [], ("khac thoi ky", "cu"): [], ("khac thoi ky", "moi"): []}
    cnt = {k: [0, 0] for k in per}
    for d in L.PRIMARY:
        idx = np.where(OKM[d])[0]; y = YI[d]
        p_rand = np.full(n, np.nan); perm = rng.permutation(idx)
        for f in range(5):
            te = perm[f::5]
            p_rand[te] = fitp(Xm, np.setdiff1d(idx, te), te, y)
        for e in ("cu", "moi"):
            te = np.where(OKM[d] & ERA[e])[0]; tr = np.where(OKM[d] & ~ERA[e])[0]
            p_cross = fitp(Xm, tr, te, y)
            t = y[te] == 1
            for b, p in (("ngau nhien", p_rand[te]), ("khac thoi ky", p_cross)):
                fn = int((t & (p < 0.5)).sum())
                per[(b, e)].append(fn / max(int(t.sum()), 1)); cnt[(b, e)][0] += fn; cnt[(b, e)][1] += int(t.sum())
    RES[name] = {k: float(np.mean(v)) for k, v in per.items()}
    print(f"  {name}: bo sot tb 7 thuoc | ngau nhien cu {RES[name][('ngau nhien', 'cu')]:.4f} moi {RES[name][('ngau nhien', 'moi')]:.4f} "
          f"| khac thoi ky cu {RES[name][('khac thoi ky', 'cu')]:.4f} moi {RES[name][('khac thoi ky', 'moi')]:.4f} "
          f"| gop FN/R: " + ", ".join(f"{k[0]} {k[1]} {v[0]}/{v[1]}" for k, v in cnt.items()), flush=True)
acc_r = np.mean([RES["accessory 4.073 cot"][("ngau nhien", e)] for e in ("cu", "moi")])
lin_r = np.mean([RES["chi dong K150"][("ngau nhien", e)] for e in ("cu", "moi")])
print(f"R1: accessory {acc_r:.4f} | chi dong K150 {lin_r:.4f} | chenh {abs(lin_r - acc_r):.4f} -> {'dat' if abs(lin_r - acc_r) <= 0.05 else 'TRUOT'} (ban goc 0.1700, 0.5323, TRUOT)")
gap_acc = RES["accessory 4.073 cot"][("khac thoi ky", "cu")] - RES["accessory 4.073 cot"][("ngau nhien", "cu")]
gap_lin = RES["chi dong K150"][("khac thoi ky", "cu")] - RES["chi dong K150"][("ngau nhien", "cu")]
print(f"R2: khoang cach cu, accessory {gap_acc:+.4f} | chi dong {gap_lin:+.4f} -> {'dat' if gap_lin >= gap_acc else 'TRUOT'} (ban goc +0.1503, -0.1327, TRUOT)")
print(f"   [{time.time() - t0:.0f} giay]")

print("=" * 30, "R3 dong mang khang co thay giua hai thoi ky khong")
for kname, c in (("K150", c150), ("K300", c300)):
    vals = {}
    for d in L.PRIMARY:
        R = OKM[d] & (YI[d] == 1)
        new_cl = set(c[R & ~old].tolist())
        r_old = c[R & old]
        orphan = int(sum(1 for x in r_old if x not in new_cl))
        vals[d] = orphan / len(r_old)
    m4 = float(np.mean([vals[d] for d in ("AUG", "AXO", "CHL", "FOX")]))
    print(f"  {kname}: " + " ".join(f"{d} {v:.4f}" for d, v in vals.items()) + f" | tb 4 thuoc khong chenh {m4:.4f} "
          f"-> {'dat' if m4 >= 0.25 else 'TRUOT'} | tb 7 thuoc {np.mean(list(vals.values())):.4f}")
print("  ban goc: K150 0.1281 TRUOT (phep kiem chot truoc), K300 0.2956")

print("=" * 30, "T1, T2: 'giu lai' cua 20 dau chon o thoi ky moi")


def phi(Mx, y):
    y = y.astype(np.float64)
    px = Mx.mean(axis=0); py = y.mean()
    cov = (Mx * y[:, None]).mean(axis=0) - px * py
    return cov / np.sqrt(np.maximum(px * (1 - px) * py * (1 - py), 1e-12))


def retained(Mx, pick, test, y, top=20):
    if y[pick].sum() < 5 or y[test].sum() < 5:
        return None
    a = phi(Mx[pick], y[pick]); keep = np.argsort(-np.abs(a))[:top]
    b = phi(Mx[test], y[test])
    return float(np.abs(a[keep]).mean()), float(np.abs(b[keep]).mean()), keep


rng = np.random.default_rng(20261208)
T = {}
for name, Mx in (("accessory", XA), ("ho gene", XF)):
    rows = []
    for d in L.PRIMARY:
        y = (OKM[d] & (YI[d] == 1))
        i_moi = np.where(OKM[d] & ~old)[0]; i_cu = np.where(OKM[d] & old)[0]
        a_moi, a_cu, keep = retained(Mx, i_moi, i_cu, y)
        ctrl = []
        for _ in range(20):
            p = rng.permutation(i_moi); h1, h2 = p[:len(p) // 2], p[len(p) // 2:]
            c = retained(Mx, h1, h2, y)
            if c:
                ctrl.append(c[1] / max(c[0], 1e-9))
        # do nhay voi cach pha hoa: so cot co |phi| bang dung cot thu 20
        a = np.abs(phi(Mx[i_moi], y[i_moi])); srt = np.sort(a)[::-1]
        ties = int((np.isclose(a, srt[19])).sum())
        rows.append((d, a_moi, a_cu, a_cu / max(a_moi, 1e-9), float(np.mean(ctrl)), ties, int((a > 0).sum())))
    T[name] = rows
    for r in rows:
        print(f"  {name} {r[0]}: phi_moi {r[1]:.4f} phi_cu {r[2]:.4f} giu_lai {r[3]:.4f} doi_chung {r[4]:.4f} "
              f"| so cot hoa voi cot thu 20: {r[5]} | so cot co phi khac 0 o thoi ky moi: {r[6]}")
    gl = float(np.mean([r[3] for r in rows])); dc = float(np.mean([r[4] for r in rows]))
    print(f"  {name}: giu lai tb {gl:.4f} | doi chung {dc:.4f} | ti so tb {float(np.mean([r[3] / r[4] for r in rows])):.4f}")
gl_acc = float(np.mean([r[3] for r in T["accessory"]])); gl_fam = float(np.mean([r[3] for r in T["ho gene"]]))
print(f"T1: accessory giu lai {gl_acc:.4f} -> {'dat' if gl_acc < 0.50 else 'TRUOT'} (ban goc 0.7770 TRUOT)")
print(f"T2: ho gene giu lai {gl_fam:.4f} -> {'dat' if gl_fam >= 0.80 else 'TRUOT'} (ban goc 0.8059 dat)")
print(f"   [{time.time() - t0:.0f} giay]", flush=True)

print("=" * 30, "T1, T2: khoang bootstrap (chot truoc T doi phai bao; lay mau lai bo gen trong tung thoi ky, chon lai 20 cot moi lan)")
g = np.random.default_rng(31337)
for name, Mx, B in (("ho gene", XF, 1000), ("accessory", XA, 100)):
    stats = []
    for b in range(B):
        vals = []
        for d in L.PRIMARY:
            y = (OKM[d] & (YI[d] == 1))
            i_moi = np.where(OKM[d] & ~old)[0]; i_cu = np.where(OKM[d] & old)[0]
            bm = g.choice(i_moi, size=len(i_moi), replace=True); bc = g.choice(i_cu, size=len(i_cu), replace=True)
            r = retained(Mx, bm, bc, y)
            if r:
                vals.append(r[1] / max(r[0], 1e-9))
        stats.append(np.mean(vals))
    lo, hi = np.percentile(stats, [2.5, 97.5])
    thr = 0.50 if name == "accessory" else 0.80
    print(f"  {name}: giu lai, bootstrap {B} lan: trung vi {np.median(stats):.4f} | 95% [{lo:.4f}; {hi:.4f}] | "
          f"ti le mau bootstrap >= {thr}: {float((np.array(stats) >= thr).mean()):.3f}")
    print(f"   [{time.time() - t0:.0f} giay]", flush=True)

print("=" * 30, "T3 tan suat cua 20 dau accessory trong nhom khang")
k = 0
for d in L.PRIMARY:
    y = (OKM[d] & (YI[d] == 1))
    i_moi = np.where(OKM[d] & ~old)[0]; i_cu = np.where(OKM[d] & old)[0]
    a = phi(XA[i_moi], y[i_moi]); keep = np.argsort(-np.abs(a))[:20]
    f_moi = XA[np.ix_(i_moi[y[i_moi]], keep)].mean(axis=0); f_cu = XA[np.ix_(i_cu[y[i_cu]], keep)].mean(axis=0)
    lower = bool(np.median(f_cu) < np.median(f_moi)); k += lower
    print(f"  {d}: trung vi moi {np.median(f_moi):.4f} | cu {np.median(f_cu):.4f} | thap hon o cu: {lower}")
print(f"T3: {k} tren 7 thuoc -> {'dat' if k >= 5 else 'TRUOT'} (ban goc 7, dat)")
print(f"   [{time.time() - t0:.0f} giay]")
