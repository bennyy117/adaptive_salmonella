"""docs_b, buoc 5: ba cau cua deck 61 va ban chi muc ma khong co phep do nao dung sau, thu lai bang
du lieu tho va ma moi.

  /c/Python313/python.exe code/gr1_audit/audit_docs_b_05_mohinh.py > results/gr1_audit_20261208/docs_b_05_mohinh_console.txt

(1) "vai chuc nhan cua noi trien khai la du" (deck 61 slide 3, 11; deck 62 slide 10; ban chi muc muc AC va
    'Con treo' so 6). Phep do cua dot AC chon nguong tren MOT NUA tap kiem, tuc khoang 227 bo gen co
    nhan MOI THUOC, khong phai vai chuc. O day chon nguong tren n = 24, 36, 48, 100 bo gen roi doc tren
    phan con lai, cho nhanh vuot thoi ky (huan luyen 2017 toi 2022, kiem 2015 toi 2016).
(2) "L1 giu 60 cot va bo 4.006 cot" (deck 61 slide 10): dem lai so he so khac khong.
(3) AH5 chot truoc la Fisher HAI phia voi doi chung CUNG NAM; ma part_ah.py chay MOT phia va doi chung
    moi nam. Chay lai dung nhu da chot.

Chi 14 lan khop hoi quy logistic tren 4.073 cot (7 thuoc, 2 hinh phat), n_jobs mac dinh 1.
"""
import re
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from sklearn.linear_model import LogisticRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_docs_b_lib as L  # noqa: E402

warnings.filterwarnings("ignore")
L.utf8()
P = L.PRIMARY
t0 = time.time()

s, Xacc, genes, fam = L.load_internal_raw()
Y, TOK = L.internal_labels(s)
cat1 = L.catalog_revised()
old = s.nam.values <= 2016
freq = Xacc.mean(axis=0)
band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
M = Xacc[:, band].astype(np.float64)
print(f"{len(s)} bo gen | cot trong dai 1 toi 99 phan tram: {len(band)} | cu {int(old.sum())} | moi {int((~old).sum())}")
assert len(band) == 4073

PEN = {"L2": dict(penalty="l2", C=1.0, solver="lbfgs", max_iter=3000),
       "L1": dict(penalty="l1", C=1.0, solver="liblinear", random_state=0)}


def best_f1_threshold(y, p, tie="cao"):
    """Nguong cho F1 cao nhat, quet moi gia tri diem co mat. Goi khang khi p >= nguong.

    tie = 'cao': trong cac nguong cung F1, lay nguong CAO nhat (dung cach cua part_ac.oracle: argmax dau
                 tien tren day xep giam dan);
          'thap': lay nguong THAP nhat trong cac nguong cung F1 (rong tay nhat);
          'giua': lay diem giua nguong 'cao' va diem ke duoi no trong mau.
    """
    u = np.unique(p)[::-1]
    best, thr = -1.0, np.inf
    for t in u:
        pred = p >= t
        tp = int((pred & (y == 1)).sum())
        if tp == 0:
            continue
        fp = int((pred & (y == 0)).sum()); fn = int(((~pred) & (y == 1)).sum())
        f1 = 2 * tp / (2 * tp + fp + fn)
        if f1 > best + 1e-12 or (tie == "thap" and abs(f1 - best) <= 1e-12):
            best, thr = f1, float(t)
    if tie == "giua" and np.isfinite(thr):
        lower = u[u < thr]
        if len(lower):
            thr = float((thr + lower.max()) / 2)
    return thr


# ---------------------------------------------------------------- khop 14 mo hinh vuot thoi ky
PRED = {}
nz = {k: [] for k in PEN}
for pen, kw in PEN.items():
    for d in P:
        ok = Y[d].notna().to_numpy()
        y = np.where(ok, Y[d].fillna(0).to_numpy(), 0).astype(int)
        tr = np.where(ok & ~old)[0]; te = np.where(ok & old)[0]
        m = LogisticRegression(**kw).fit(M[tr], y[tr])
        PRED[(pen, d)] = (y[te], m.predict_proba(M[te])[:, 1], te)
        nz[pen].append(int((m.coef_[0] != 0).sum()))
    print(f"{pen}: da khop 7 thuoc sau {time.time() - t0:.0f} giay | so he so khac 0 tung thuoc: {nz[pen]}")

print("\n" + "=" * 30, "(2) so cot khac khong, huan luyen thoi ky moi")
for pen in PEN:
    print(f"  {pen}: trung binh {np.mean(nz[pen]):.1f} cot tren {len(band)} | tu {min(nz[pen])} toi {max(nz[pen])}")
print(f"  L1 bo di so voi 4.073 cot: {len(band) - np.mean(nz['L1']):.0f} | L1 it hon L2: {np.mean(nz['L2']) - np.mean(nz['L1']):.0f}")
print("  deck 61 slide 10 viet 'Tren 4.073 cot, L1 giu 60 cot va bo 4.006 cot': 60 + 4.006 = 4.066, khong phai 4.073.")

print("\n" + "=" * 30, "(1) nguong chon tren n bo gen co nhan, doc tren phan con lai (nhanh vuot thoi ky, kiem thoi ky cu)")
base = {}
for pen in PEN:
    R = fn05 = fp05 = fnor = fpor = 0
    for d in P:
        y, p, _ = PRED[(pen, d)]
        R += int(y.sum()); fn05 += int(((p < .5) & (y == 1)).sum()); fp05 += int(((p >= .5) & (y == 0)).sum())
        t = best_f1_threshold(y, p)
        fnor += int(((p < t) & (y == 1)).sum()); fpor += int(((p >= t) & (y == 0)).sum())
    base[pen] = (R, fn05, fp05, fnor, fpor)
    print(f"  {pen}: R {R} | nguong 0,5: bo sot {fn05} = {fn05 / R:.4f}, bao nham {fp05} | nguong than: bo sot {fnor} = {fnor / R:.4f}, bao nham {fpor}")

REPS = 400
rows = []
for tie in ("cao", "thap", "giua"):
  for pen in PEN:
    for n in (24, 36, 48, 100, "nua"):
        rng = np.random.default_rng(20261208)
        agg = dict(fn=0, R=0, fp=0, S=0, fn05=0, fp05=0, khong_dat=0, lan=0, fn_fb=0, fp_fb=0, R_fb=0, S_fb=0)
        per_rep = []
        for rep in range(REPS):
            fn_r = R_r = 0
            for d in P:
                y, p, _ = PRED[(pen, d)]
                N = len(y)
                k = N // 2 if n == "nua" else n
                idx = rng.permutation(N)
                a, b = idx[:k], idx[k:]
                agg["lan"] += 1
                enough = y[a].sum() >= 2
                t = best_f1_threshold(y[a], p[a], tie) if enough else 0.5
                fn_b = int(((p[b] < t) & (y[b] == 1)).sum()); fp_b = int(((p[b] >= t) & (y[b] == 0)).sum())
                # (b) phuong an trien khai that: khong du 2 ca khang thi lui ve 0,5
                agg["fn_fb"] += fn_b; agg["fp_fb"] += fp_b
                agg["R_fb"] += int(y[b].sum()); agg["S_fb"] += int((y[b] == 0).sum())
                fn_r += fn_b; R_r += int(y[b].sum())
                if enough:           # (a) nhu part_ac: bo luon lan rut khong du ca khang
                    agg["fn"] += fn_b; agg["fp"] += fp_b
                    agg["R"] += int(y[b].sum()); agg["S"] += int((y[b] == 0).sum())
                else:
                    agg["khong_dat"] += 1
                agg["fn05"] += int(((p[b] < .5) & (y[b] == 1)).sum()); agg["fp05"] += int(((p[b] >= .5) & (y[b] == 0)).sum())
            per_rep.append(fn_r / max(R_r, 1))
        per_rep = np.array(per_rep)
        rows.append(dict(hoa=tie, phat=pen, n_nhan_moi_thuoc=n,
                         nhan_tong_7_thuoc=(sum(len(PRED[(pen, d)][0]) // 2 for d in P) if n == "nua" else 7 * n),
                         lan_khong_du_2_ca_khang=round(agg["khong_dat"] / agg["lan"], 3),
                         bo_sot_chi_lan_dat_duoc=round(agg["fn"] / max(agg["R"], 1), 4),
                         bo_sot_lui_ve_05=round(agg["fn_fb"] / agg["R_fb"], 4),
                         bao_nham_lui_ve_05=round(agg["fp_fb"] / agg["S_fb"], 4),
                         pv10=round(float(np.percentile(per_rep, 10)), 4), pv90=round(float(np.percentile(per_rep, 90)), 4),
                         bo_sot_o_05_cung_phan=round(agg["fn05"] / agg["R_fb"], 4),
                         bao_nham_o_05_cung_phan=round(agg["fp05"] / agg["S_fb"], 4)))
T = pd.DataFrame(rows)
print(T.to_string(index=False))
T.to_csv(L.OUT / "docs_b_05_vai_chuc_nhan.csv", index=False)
print("  cot 'hoa': cach chon khi nhieu nguong cung F1 (cao = dung cach cua part_ac; thap va giua la hai cach rong tay hon, de thu do nhay).")
print("  doc: 'bo_sot_lui_ve_05' la ti le bo sot gop khi nguong chon tren n bo gen co nhan moi thuoc, va lui ve 0,5 khi mau co duoi 2 ca khang;")
print("       pv10 va pv90 la phan vi cua ti le bo sot gop qua 400 lan rut. So sanh voi 'bo_sot_o_05_cung_phan'.")
print("  so sanh them (console cua du an): cat o phan vi ung voi ti le khang that, khong nhan nao: L2 0,1453 (dot AA), L1 0,0969 (dot AF).")

# ---------------------------------------------------------------- (3) AH5 dung nhu chot truoc
print("\n" + "=" * 30, "(3) AH5: Fisher hai phia, doi chung cung nam (dung chu cua PREREGISTRATION_AH.md)")
det = s["Resistance Determinants"].fillna("").map(lambda x: [] if x.startswith("No ") or not x else x.split())


def has(tokens, pat):
    return any(re.search(pat, t) for t in tokens)


ampR = (s["AMP Concl"] == "R").to_numpy(); axoR = (s["AXO Concl"] == "R").to_numpy()
fnc = (ampR & ~det.map(lambda t: has(t, r"^bla")).to_numpy()) | (axoR & ~det.map(lambda t: has(t, r"^blaCMY|^blaCTX|^blaSHV|^blaFOX")).to_numpy())
for d, pat in (("CHL", r"^floR|^cmlA|^catA"), ("FIS", r"^sul"), ("TET", r"^tet\(")):
    fnc = fnc | ((s[f"{d} Concl"] == "R").to_numpy() & ~det.map(lambda t, p=pat: has(t, p)).to_numpy())
for tok, pat in (("Gen", r"^aac\(3\)|^ant\(2''\)"), ("Cot", r"^dfrA")):
    fnc = fnc | (TOK.map(lambda v, t=tok: t in v).to_numpy() & ~det.map(lambda t, p=pat: has(t, p)).to_numpy())
kt = fnc
assert int(kt.sum()) == 20
Mb = Xacc[:, band] > 0
alpha = 0.05 / len(band)
print(f"  muc Bonferroni {alpha:.3g} | 20 bo gen")
rows = []
for d in P:
    ok = Y[d].notna().to_numpy(); r = (Y[d] == 1).to_numpy()
    A = r & kt & ~L.rule(fam, cat1, d)
    if A.sum() < 3:
        rows.append(dict(thuoc=d, nA=int(A.sum()), ghi_chu="duoi 3 o, khong kiem duoc"))
        continue
    yrs = sorted(set(s.nam.values[A]))
    for ten, B in (("moi nam (nhu part_ah.py)", ok & ~r), ("cung nam (nhu da chot)", ok & ~r & np.isin(s.nam.values, yrs))):
        nA, nB = int(A.sum()), int(B.sum())
        a1 = Mb[A].sum(axis=0); b1 = Mb[B].sum(axis=0)
        p2 = np.ones(len(band)); pg = np.ones(len(band)); pl = np.ones(len(band))
        for j in range(len(band)):
            if a1[j] / nA == b1[j] / nB:
                continue
            tab = [[int(a1[j]), nA - int(a1[j])], [int(b1[j]), nB - int(b1[j])]]
            p2[j] = fisher_exact(tab, alternative="two-sided")[1]
            if a1[j] / nA > b1[j] / nB:
                pg[j] = fisher_exact(tab, alternative="greater")[1]
            else:
                pl[j] = fisher_exact(tab, alternative="less")[1]
        j2 = int(np.argmin(p2))
        rows.append(dict(thuoc=d, nA=nA, doi_chung=ten, nB=nB, nam_cua_A=str(yrs),
                         qua_mot_phia_giau=int((pg < alpha).sum()), p_nho_nhat_giau=float(pg.min()),
                         qua_mot_phia_ngheo=int((pl < alpha).sum()), p_nho_nhat_ngheo=float(pl.min()),
                         qua_hai_phia=int((p2 < alpha).sum()), p_nho_nhat_hai_phia=float(p2.min()),
                         cot_nho_nhat=str(genes[band][j2]), tan_suat_A=round(float(a1[j2] / nA), 3),
                         tan_suat_B=round(float(b1[j2] / nB), 3)))
F = pd.DataFrame(rows)
print(F.to_string(index=False))
F.to_csv(L.OUT / "docs_b_05_ah5_hai_phia.csv", index=False)
tot2 = int(F.qua_hai_phia.fillna(0).sum()) if "qua_hai_phia" in F else 0
print(f"  tong so cot qua Bonferroni, hai phia, moi thuoc va ca hai kieu doi chung: {tot2}")
print(f"\nxong sau {time.time() - t0:.0f} giay")
