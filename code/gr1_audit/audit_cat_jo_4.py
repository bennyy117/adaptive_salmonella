"""Kiem toan doc lap, ho claim cat_jo, phan 4: cac phep kiem bo sung cho C6, C7, C8 va bo gen trung.

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_4.py > results/gr1_audit_20261208/cat_jo_4_console.txt

(1) bo gen trung biosample trong cohort ngoai; (2) C6: kiem dinh dau va Wilcoxon thay cho bootstrap, va tai lap
chu so cua du an bang chinh Monte Carlo cua ho o FIS (cho C7); (3) C8: kiem dinh dau tren cac o khac nhau;
(4) nua noi bo cua dot AB (chia theo thoi ky), tu nap ma tran accessory va nhan tu tep goc.
"""
import sys
import re
import warnings
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, binomtest
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

import audit_cat_jo_lib as L

sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)

E = L.Ext()
ALL = np.ones(len(E.XA), bool)
ROOT = L.ROOT

# ============================================================================= (1) trung biosample
print("=" * 100)
print("(1) Bo gen trung biosample trong cohort ngoai 2.518")
calls = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
cr = calls[calls.cohort == "external"].set_index("key").loc[E.keys]
bs = cr.biosample_acc
grp = bs[bs.duplicated(keep=False)].reset_index().groupby("biosample_acc").key.apply(list)
print(f"biosample xuat hien hai lan: {len(grp)} (tuc {2 * len(grp)} ma bo gen) | kich thuoc nhom: {grp.map(len).value_counts().to_dict()}"
      f" | so chung phan lap that su khac nhau: {bs.nunique()}")
both = same = conf = 0
ss_ = 0
for b, ks in grp.items():
    a = E.Y.loc[ks[0]]; c = E.Y.loc[ks[1]]
    m = a.notna() & c.notna()
    both += int(m.sum()); same += int((a[m] == c[m]).sum()); conf += int((a[m] != c[m]).sum())
    ss_ += len(set(E.sero.loc[ks])) == 1
print(f"cap cung serovar: {ss_}/{len(grp)} | o ma ca hai ban deu co nhan: {both} | trung nhan: {same} | mau thuan: {conf}")
second = bs.duplicated(keep="first").to_numpy()
print(f"o co nhan bi dem lap (thuoc ban thu hai): {int(E.Y[second].notna().to_numpy().sum())} tren {int(E.Y.notna().to_numpy().sum())}")
print("nguon nhan AMP trong cac cap trung:", E.S.loc[[k for ks in grp for k in ks], "AMP"].value_counts().to_dict())
first = ~second
for name, cat in (("goc", L.ORIG), ("sua bon dong (trong mau)", L.REV)):
    fn = fp = R = n = 0
    for d in L.DRUGS:
        y = E.Y[d].to_numpy(); has = ~np.isnan(y) & first
        c = E.calls(cat, d)
        fn += int((has & (y == 1) & ~c).sum()); fp += int((has & (y == 0) & c).sum()); R += int((has & (y == 1)).sum()); n += int(has.sum())
    print(f"  moi biosample mot bo gen ({int(first.sum())}): danh muc {name}: o {n}, khang {R}, bo sot {fn}, bao nham {fp}")
# LOSO tren tap da bo trung
tot = {"goc": np.zeros(2, int), "loso": np.zeros(2, int)}
for s in E.serovars:
    te = (E.sero == s).to_numpy() & first
    tr = (E.sero != s).to_numpy() & first
    cat_lo = E.derive(tr)
    for name, cat in (("goc", L.ORIG), ("loso", cat_lo)):
        for d in L.DRUGS:
            y = E.Y[d].to_numpy(); has = ~np.isnan(y) & te
            c = E.calls(cat, d)
            tot[name] += np.array([int((has & (y == 1) & ~c).sum()), int((has & (y == 0) & c).sum())])
print(f"  LOSO tren tap da bo trung: goc bo sot {tot['goc'][0]}, bao nham {tot['goc'][1]} | sua LOSO bo sot {tot['loso'][0]}, bao nham {tot['loso'][1]}")
a = E.scan(first, L.ORIG)
sai, thieu = E.flags(a)
print("  soat lai 300 cap tren tap da bo trung: liet sai", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a[sai].iterrows()],
      "| thieu", [(r.ho, r.thuoc, int(r.n_don), int(r.R_don)) for _, r in a[thieu].iterrows()])

# ============================================================================= (2) C6 / C7 bo sung
print("\n" + "=" * 100)
print("(2) C6: kiem dinh khong dua vao bootstrap; C7: tai lap chu so bang Monte Carlo cua du an")
C = pd.read_csv(L.OUT / "cat_jo_c6_cells.csv")
d_goc = (C.ap_LR_nhom - C.ap_goc_nn).to_numpy()
d_lo = (C.ap_LR_nhom - C.ap_lo_nn).to_numpy()
for name, v in (("LR tru luat goc", d_goc), ("LR tru luat sua LOSO", d_lo)):
    nz = v[np.abs(v) > 1e-9]
    w = wilcoxon(nz, alternative="two-sided")
    b = binomtest(int((nz > 0).sum()), len(nz), 0.5)
    print(f"  {name}: trung binh {v.mean():+.4f} | trung vi {np.median(v):+.4f} | duong {int((nz > 0).sum())} am {int((nz < 0).sum())} hoa {len(v) - len(nz)}"
          f" | Wilcoxon hai phia p = {w.pvalue:.4f} | kiem dinh dau p = {b.pvalue:.4f}")
print("  o dong gop lon nhat vao +0,0598 (LR tru luat goc):")
C["d_goc"] = d_goc; C["d_lo"] = d_lo
print(C.sort_values("d_goc", ascending=False)[["thuoc", "serovar", "n", "R", "d_goc", "d_lo"]].head(8).round(4).to_string(index=False))
print("  tong dong gop theo thuoc vao hieu (luat sua LOSO tru luat goc), chia 41 o:",
      (C.assign(g=C.ap_lo_nn - C.ap_goc_nn).groupby("thuoc").g.sum() / len(C)).round(4).to_dict())
F = C[C.thuoc == "FIS"]
V = pd.read_csv(L.OUT / "cat_jo_c7_cells.csv")
VF = V[V.thuoc == "FIS"]
m1_mc = float((F.ap_LR_sk.to_numpy() - F.ap_in_mc_duan.to_numpy()).mean())
m2 = float((VF.ap_LR - VF.ap_dem_nhom).mean())
print(f"  FIS voi DUNG Monte Carlo 200 lan cua du an cho luat nhi phan: LR tru luat {m1_mc:+.4f} | LR tru luat co dem {m2:+.4f} | dong duoc {1 - m2 / m1_mc:.1%}"
      f"   [du an: +0.0365, +0.0177, 51.4%]")

# ============================================================================= (3) C8 kiem dinh dau
print("\n" + "=" * 100)
print("(3) C8: 41 o, mo hinh khop so o so voi luat")
for tag in ("trongmau", "loso"):
    A8 = pd.read_csv(L.OUT / f"cat_jo_c8_{tag}.csv")
    diff = (A8.FN_khop_duan - A8.FN_luat).to_numpy()
    nz = diff[diff != 0]
    b = binomtest(int((nz > 0).sum()), len(nz), 0.5) if len(nz) else None
    print(f"  danh muc {tag}: luat {int(A8.FN_luat.sum())} | mo hinh khop {int(A8.FN_khop_duan.sum())} | o mo hinh te hon {int((diff > 0).sum())}, tot hon {int((diff < 0).sum())}, bang {int((diff == 0).sum())}"
          f" | kiem dinh dau hai phia p = {b.pvalue:.4f}")

# ============================================================================= (4) nua noi bo cua AB
print("\n" + "=" * 100)
print("(4) Dot AB, cohort noi bo, chia theo thoi ky (du an bao: bo sot luat 0.0702 / 0.0177; mo hinh 0,5: 0.2639 / 0.1654; khop: 0.1622 / 0.1594)")
z = np.load(ROOT / "data/gr1_gcn/accessory_original.npz", allow_pickle=True)
genomes = [str(g) for g in z["genomes"]]
Xacc = z["X"]
freq = Xacc.mean(axis=0)
band = np.where((freq >= 0.01) & (freq <= 0.99))[0]
M = Xacc[:, band].astype(np.float64)
print(f"ma tran accessory {Xacc.shape} | cot trong dai 1-99%: {len(band)}")
uni = pd.read_csv(ROOT / "results/gr1_reannot_20261120/unified_family_amr.csv", dtype=str)
Xi = uni[uni.cohort == "internal"].set_index("key")[E.fams].astype(int).loc[genomes]
ss = pd.read_csv(ROOT / "data/gr1_gcn/source_samples.csv", dtype=str)
mp = pd.read_csv(ROOT / "data/gr1_gcn/SAMN2GCA.txt", sep="\t", dtype=str)
ss["gid"] = ss["NCBI Accession Number"].map(dict(zip(mp.BioSample, mp.GenBank)))
ss = ss.set_index("gid").loc[genomes]
year = ss["Data Year"].str.replace("*", "", regex=False).astype(int).to_numpy()
old = year <= 2016
print(f"thoi ky cu {int(old.sum())}, moi {int((~old).sum())}")
XIA = Xi.to_numpy()


def icalls(cat, d):
    out = np.zeros(len(XIA), bool)
    for f in cat[d]:
        if f in E.fidx:
            out |= XIA[:, E.fidx[f]] == 1
    return out


def match_project(p, k):
    if k <= 0:
        return np.zeros(len(p), bool)
    if k >= len(p):
        return np.ones(len(p), bool)
    thr = np.sort(p)[::-1][k - 1]
    out = p >= thr
    if out.sum() > k:
        idx = np.argsort(-p)[:k]
        out = np.zeros(len(p), bool)
        out[idx] = True
    return out


rows = []
for d in ["AMP", "AUG", "AXO", "CHL", "FIS", "FOX", "TET"]:
    c = ss[f"{d} Concl"].to_numpy()
    ok = np.isin(c, ["R", "S"])
    y = (c == "R").astype(int)
    r_all = icalls(L.REV, d)
    for e, m_ in (("cu", old), ("moi", ~old)):
        te = np.where(ok & m_)[0]; tr = np.where(ok & ~m_)[0]
        p = LogisticRegression(C=1.0, max_iter=3000).fit(M[tr], y[tr]).predict_proba(M[te])[:, 1]
        r = r_all[te]
        mt = match_project(p, int(r.sum()))
        t = y[te] == 1
        rows.append(dict(thuoc=d, thoi_ky=e, R=int(t.sum()), FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                         FN_05=int((t & (p < .5)).sum()), FP_05=int((~t & (p >= .5)).sum()),
                         FN_khop=int((t & ~mt).sum()), FP_khop=int((~t & mt).sum()), n_muc=int(len(np.unique(p)))))
B = pd.DataFrame(rows)
B.to_csv(L.OUT / "cat_jo_c8_internal.csv", index=False)
h = B.groupby("thoi_ky")[["R", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop", "FP_khop"]].sum()
for n in ("luat", "05", "khop"):
    h[f"bo_sot_{n}"] = (h[f"FN_{n}"] / h.R).round(4)
print(h.to_string())
