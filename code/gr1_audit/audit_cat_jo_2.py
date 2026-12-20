"""Kiem toan doc lap, ho claim cat_jo, phan 2: cac claim co MO HINH (C6, C7, C8).

  /c/Python313/python.exe code/gr1_audit/audit_cat_jo_2.py > results/gr1_audit_20261208/cat_jo_2_console.txt

Duong doc lap: nap du lieu bang audit_cat_jo_lib (doc thang tep goc), AP tu viet (nhom hoa kieu sklearn
va ky vong chinh xac khi pha hoa ngau nhien bang cong thuc dong), bootstrap tu viet voi nhieu hat.
Hoi quy logistic: sklearn LogisticRegression(C=1, lbfgs, max_iter=3000), n_jobs mac dinh (1 luong).
"""
import sys
import warnings
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score

import audit_cat_jo_lib as L

sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 60)
pd.set_option("display.max_rows", 500)

E = L.Ext()
ALL = np.ones(len(E.XA), bool)
CAT_IN = E.derive(ALL)                       # danh muc sua suy tren TOAN BO cohort ngoai (trong mau)
assert CAT_IN == L.REV
CAT_LO = {s: E.derive((E.sero != s).to_numpy()) for s in E.serovars}   # danh muc suy KHONG co serovar s
print("danh muc trong mau == bon dong:", CAT_IN == L.REV)
for s in E.serovars:
    print(f"  danh muc bo {s:12s} khac danh muc trong mau o:",
          {d: (sorted(set(CAT_LO[s][d]) - set(CAT_IN[d])), sorted(set(CAT_IN[d]) - set(CAT_LO[s][d])))
           for d in L.DRUGS if set(CAT_LO[s][d]) != set(CAT_IN[d])} or "khong")

Xf = E.XA.astype(float)
sero = E.sero.to_numpy()


def project_tiebreak(y, r, reps=200, seed=20261208):
    """Lap lai DUNG phep Monte Carlo cua du an (chi de doi chieu chu so; duong chinh la cong thuc dong)."""
    g = np.random.default_rng(seed)
    return float(np.mean([average_precision_score(y, r + 1e-3 * g.random(len(y))) for _ in range(reps)]))


# ============================================================================= 41 o LOSO
cells = []
store = {}
for d in L.DRUGS:
    y_all = E.Y[d].to_numpy()
    has = ~np.isnan(y_all)
    for held in E.serovars:
        te = np.where(has & (sero == held))[0]
        if len(te) == 0:
            continue
        yte = y_all[te].astype(int)
        if yte.sum() < 10 or (1 - yte).sum() < 10:
            continue
        tr = np.where(has & (sero != held))[0]
        ytr = y_all[tr].astype(int)
        if len(np.unique(ytr)) < 2:
            continue
        m = LogisticRegression(C=1.0, max_iter=3000).fit(Xf[tr], ytr)
        p = m.predict_proba(Xf[te])[:, 1]
        r_goc = E.calls(L.ORIG, d)[te].astype(float)
        r_lo = E.calls(CAT_LO[held], d)[te].astype(float)
        r_in = E.calls(CAT_IN, d)[te].astype(float)
        store[(d, held)] = dict(te=te, y=yte, p=p, r_goc=r_goc, r_lo=r_lo, r_in=r_in)
        cells.append(dict(thuoc=d, serovar=held, n=len(te), R=int(yte.sum()),
                          n_muc_diem_LR=int(len(np.unique(p))),
                          ap_LR_nhom=L.ap_grouped(yte, p), ap_LR_sk=average_precision_score(yte, p),
                          ap_LR_nn=L.ap_random_exact(yte, p),
                          ap_goc_nn=L.ap_random_exact(yte, r_goc), ap_goc_nhom=L.ap_grouped(yte, r_goc),
                          ap_lo_nn=L.ap_random_exact(yte, r_lo), ap_lo_nhom=L.ap_grouped(yte, r_lo),
                          ap_in_nn=L.ap_random_exact(yte, r_in), ap_in_nhom=L.ap_grouped(yte, r_in),
                          ap_goc_mc_duan=project_tiebreak(yte, r_goc), ap_lo_mc_duan=project_tiebreak(yte, r_lo),
                          ap_in_mc_duan=project_tiebreak(yte, r_in)))
C = pd.DataFrame(cells)
C.round(5).to_csv(L.OUT / "cat_jo_c6_cells.csv", index=False)
print(f"\n{len(C)} o du luc | theo thuoc {C.groupby('thuoc').size().to_dict()} | tong ca khang {int(C.R.sum())} | tong ca nhay {int((C.n - C.R).sum())}")
print("AP tu viet (nhom hoa) khop sklearn tren diem LR: sai lech lon nhat", float((C.ap_LR_nhom - C.ap_LR_sk).abs().max()))
# kiem cong thuc dong bang Monte Carlo hat rieng tren vai o
g = np.random.default_rng(777)
for key in [("FIS", "Montevideo"), ("GEN", "Saintpaul"), ("AMP", "Heidelberg")]:
    if key in store:
        s_ = store[key]
        print(f"  kiem cong thuc dong, o {key}: dong {L.ap_random_exact(s_['y'], s_['r_lo']):.5f} | MC 4000 lan hat rieng {L.ap_random_mc(s_['y'], s_['r_lo'], 4000, g):.5f}"
              f" | MC 200 lan cua du an {project_tiebreak(s_['y'], s_['r_lo']):.5f}")
print("so muc diem khac nhau cua LR trong moi o (30 cot nhi phan -> hoa hang loat): trung vi",
      int(C.n_muc_diem_LR.median()), "| nho nhat", int(C.n_muc_diem_LR.min()), "| lon nhat", int(C.n_muc_diem_LR.max()),
      "| trung vi n cua o", int(C.n.median()))

# ============================================================================= C6
print("\n" + "=" * 100)
print("C6. Phan hon cua LR so voi luat, truoc va sau khi sua danh muc (giao thuc K3)")


def rep(name, v, cl_s=None, cl_d=None):
    v = np.asarray(v, float)
    outs = [L.boot_mean(v, n=20000, seed=sd) for sd in (1, 2, 3)]
    m = outs[0][0]
    lo = [o[1] for o in outs]
    hi = [o[2] for o in outs]
    txt = f"{name}: {m:+.4f} | bootstrap theo o, 3 hat: lo {min(lo):+.4f}..{max(lo):+.4f}, hi {min(hi):+.4f}..{max(hi):+.4f} | chua 0: {min(lo) <= 0 <= max(hi)}"
    if cl_s is not None:
        a = L.cluster_boot(v, cl_s, n=20000, seed=1)
        b = L.cluster_boot(v, cl_d, n=20000, seed=1)
        txt += f" | theo cum serovar [{a[1]:+.4f}; {a[2]:+.4f}] | theo cum thuoc [{b[1]:+.4f}; {b[2]:+.4f}]"
    print(txt)
    return m


sv = C.serovar.to_numpy()
dr = C.thuoc.to_numpy()
print("-- (a) DUNG quy uoc cua du an: LR cham kieu sklearn (nhom hoa), luat pha hoa ngau nhien")
print("   [so du an bao: LR tru goc +0.0597 [+0.0169; +0.1197] | LR tru sua +0.0097 [-0.0038; +0.0256] | sua tru goc +0.0500]")
m_goc = rep("LR tru luat GOC          ", C.ap_LR_nhom - C.ap_goc_nn, sv, dr)
m_lo = rep("LR tru luat SUA (LOSO)   ", C.ap_LR_nhom - C.ap_lo_nn, sv, dr)
m_d = rep("luat sua (LOSO) tru goc  ", C.ap_lo_nn - C.ap_goc_nn, sv, dr)
print(f"   phan mat di: ({m_goc:+.4f} - {m_lo:+.4f}) / {m_goc:+.4f} = {(m_goc - m_lo) / m_goc:.1%}")
print("   doi chieu chu so voi Monte Carlo 200 lan cua du an (cung hat 20261208):",
      f"LR tru goc {float((C.ap_LR_sk - C.ap_goc_mc_duan).mean()):+.4f} | LR tru sua LOSO {float((C.ap_LR_sk - C.ap_lo_mc_duan).mean()):+.4f}"
      f" | sua tru goc {float((C.ap_lo_mc_duan - C.ap_goc_mc_duan).mean()):+.4f}")
m_in = rep("LR tru luat SUA (trong mau, nhu dot O va V)", C.ap_LR_nhom - C.ap_in_nn, sv, dr)
print(f"   phan mat di neu dung danh muc trong mau: {(m_goc - m_in) / m_goc:.1%}")
print("   so o LR hon luat sua LOSO:", int(((C.ap_LR_nhom - C.ap_lo_nn) > 1e-9).sum()), "| thua:", int(((C.ap_LR_nhom - C.ap_lo_nn) < -1e-9).sum()),
      "| hoa:", int(((C.ap_LR_nhom - C.ap_lo_nn).abs() <= 1e-9).sum()))

print("-- (b) quy uoc NHAT QUAN 1: ca LR lan luat deu pha hoa ngau nhien (ky vong chinh xac)")
b_goc = rep("LR tru luat GOC          ", C.ap_LR_nn - C.ap_goc_nn, sv, dr)
b_lo = rep("LR tru luat SUA (LOSO)   ", C.ap_LR_nn - C.ap_lo_nn, sv, dr)
print(f"   phan mat di: {(b_goc - b_lo) / b_goc:.1%} | LR duoc loi bao nhieu khi cung duoc pha hoa: {float((C.ap_LR_nn - C.ap_LR_nhom).mean()):+.4f} AP trung binh o")
print("-- (c) quy uoc NHAT QUAN 2: ca hai cham kieu sklearn (nhom hoa, khong pha hoa)")
c_goc = rep("LR tru luat GOC          ", C.ap_LR_nhom - C.ap_goc_nhom, sv, dr)
c_lo = rep("LR tru luat SUA (LOSO)   ", C.ap_LR_nhom - C.ap_lo_nhom, sv, dr)
print(f"   phan mat di: {(c_goc - c_lo) / c_goc:.1%}")

print("-- theo thuoc, quy uoc cua du an, LR tru luat sua LOSO (du an bao: AMP -0.0202, AUG +0.0095, AXO -0.0063, CHL +0.0274,")
print("   FIS +0.0365, FOX -0.0175, GEN +0.0645, NAL +0.0065, TET -0.0058) va cung phep do voi quy uoc (b):")
for d in sorted(C.thuoc.unique()):
    sub = C[C.thuoc == d]
    va = (sub.ap_LR_nhom - sub.ap_lo_nn).to_numpy()
    vb = (sub.ap_LR_nn - sub.ap_lo_nn).to_numpy()
    vi = (sub.ap_LR_nhom - sub.ap_in_nn).to_numpy()
    print(f"   {d}: o {len(sub)} | (a) {va.mean():+.4f} | (b) {vb.mean():+.4f} | (a) voi danh muc trong mau {vi.mean():+.4f}")
print("-- dem o: bo sot va bao nham tren 41 o (du an bao: bo sot LR 0.0536, luat goc 0.0298, luat sua 0.0306; bao nham 70 / 344 / 71 tren 7387)")
fn = dict(LR=0, goc=0, lo=0, inn=0)
fp = dict(LR=0, goc=0, lo=0, inn=0)
for k, s_ in store.items():
    t = s_["y"] == 1
    for nm, c in (("LR", s_["p"] >= 0.5), ("goc", s_["r_goc"] > 0), ("lo", s_["r_lo"] > 0), ("inn", s_["r_in"] > 0)):
        fn[nm] += int((t & ~c).sum())
        fp[nm] += int((~t & c).sum())
Rtot = int(C.R.sum())
print("   bo sot:", {k: (v, round(v / Rtot, 4)) for k, v in fn.items()}, "| bao nham:", fp, "| ca nhay:", int((C.n - C.R).sum()))

# ============================================================================= C7
print("\n" + "=" * 100)
print("C7 (dot V). Thang dem tam thuong dong duoc bao nhieu phan hon cua LR o FIS")
rows = []
for (d, held), s_ in store.items():
    te = s_["te"]
    other = [f for f in E.fams if f not in CAT_IN[d]]
    n_other = E.X.iloc[te][other].to_numpy().sum(axis=1).astype(float)
    grade = s_["r_in"] + n_other / (n_other.max() + 1.0) * 0.5
    rows.append(dict(thuoc=d, serovar=held, n=len(te), R=int(s_["y"].sum()),
                     ap_LR=L.ap_grouped(s_["y"], s_["p"]), ap_LR_nn=L.ap_random_exact(s_["y"], s_["p"]),
                     ap_luat_nn=L.ap_random_exact(s_["y"], s_["r_in"]), ap_luat_nhom=L.ap_grouped(s_["y"], s_["r_in"]),
                     ap_dem_nhom=L.ap_grouped(s_["y"], grade), ap_dem_nn=L.ap_random_exact(s_["y"], grade),
                     n_muc_dem=int(len(np.unique(grade)))))
V = pd.DataFrame(rows)
V.round(5).to_csv(L.OUT / "cat_jo_c7_cells.csv", index=False)
F = V[V.thuoc == "FIS"]
print(F[["serovar", "n", "R", "ap_LR", "ap_luat_nn", "ap_dem_nhom", "ap_dem_nn", "n_muc_dem"]].round(4).to_string(index=False))
m1 = float((F.ap_LR - F.ap_luat_nn).mean())
m2 = float((F.ap_LR - F.ap_dem_nhom).mean())
print(f"FIS, quy uoc cua du an: LR tru luat nhi phan {m1:+.4f} | LR tru luat co dem {m2:+.4f} | dong duoc {1 - m2 / m1:.1%}   [du an bao +0.0365, +0.0177, 51.4%]")
for sd in (1, 2, 3):
    print(f"   bootstrap 6 o, hat {sd}: LR tru luat co dem [{L.boot_mean((F.ap_LR - F.ap_dem_nhom).to_numpy(), seed=sd)[1]:+.4f}; {L.boot_mean((F.ap_LR - F.ap_dem_nhom).to_numpy(), seed=sd)[2]:+.4f}]")
m1b = float((F.ap_LR_nn - F.ap_luat_nn).mean())
m2b = float((F.ap_LR_nn - F.ap_dem_nn).mean())
print(f"FIS, ca ba deu pha hoa ngau nhien: LR tru nhi phan {m1b:+.4f} | LR tru co dem {m2b:+.4f} | dong duoc {1 - m2b / m1b:.1%}")
m1c = float((F.ap_LR - F.ap_luat_nhom).mean())
m2c = float((F.ap_LR - F.ap_dem_nhom).mean())
print(f"FIS, ca ba deu nhom hoa (sklearn): LR tru nhi phan {m1c:+.4f} | LR tru co dem {m2c:+.4f} | dong duoc {1 - m2c / m1c:.1%}")
print(f"loi cua thang dem so voi luat nhi phan o FIS (quy uoc du an): {float((F.ap_dem_nhom - F.ap_luat_nn).mean()):+.4f} AP")
print("bo tung o roi tinh lai ti le dong (do nhay voi mot serovar):")
for sv_ in F.serovar:
    G = F[F.serovar != sv_]
    a_ = float((G.ap_LR - G.ap_luat_nn).mean()); b_ = float((G.ap_LR - G.ap_dem_nhom).mean())
    print(f"   bo {sv_:11s}: LR tru nhi phan {a_:+.4f} | LR tru co dem {b_:+.4f} | dong duoc {1 - b_ / a_:.1%}")
print("phan dong gop cua tung o vao +0,0365:", {r.serovar: round((r.ap_LR - r.ap_luat_nn) / 6 / m1, 3) for r in F.itertuples()})
print("moi thuoc (quy uoc du an): LR tru nhi phan | LR tru co dem | dong duoc")
for d in sorted(V.thuoc.unique()):
    sub = V[V.thuoc == d]
    a_ = float((sub.ap_LR - sub.ap_luat_nn).mean()); b_ = float((sub.ap_LR - sub.ap_dem_nhom).mean())
    print(f"   {d}: o {len(sub)} | {a_:+.4f} | {b_:+.4f} | {(1 - b_ / a_) if abs(a_) > 1e-9 else float('nan'):+.3f}")

# --- con so +0,0191 la cua LR tren ma tran ALLELE (dot O3). Dung lai ma tran allele bang duong rieng.
raw = pd.read_csv(L.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
cr = raw[raw.cohort == "external"].set_index("key")
AL = {k: L.parse_alleles(cr.AMR_genotypes.get(k)) for k in E.keys}


def fam_of(t):
    """Anh xa allele -> ho, tu viet lai (se duoc kiem bang cach dung lai dung ma tran 30 ho)."""
    tl = t.lower()
    if tl.startswith("folp"):
        return None
    if tl.startswith("blapse"):
        return "blaCARB"
    for key, fam in (("tem", "blaTEM"), ("cmy", "blaCMY"), ("ampc", "blaCMY"), ("carb", "blaCARB"), ("ctx-m", "blaCTX-M"),
                     ("shv", "blaSHV"), ("fox", "blaFOX"), ("oxa", "blaOXA"), ("her", "blaHERA"), ("ndm", "blaNDM"),
                     ("vim", "blaVIM"), ("kpc", "blaKPC"), ("dha", "blaDHA"), ("acc", "blaACC")):
        if key in tl:
            return fam
    if tl == "bla":
        return None
    if "flor" in tl:
        return "floR"
    if tl.startswith("cat") or "cata" in tl or "catb" in tl:
        return "cat"
    if "cml" in tl:
        return "cmlA"
    if tl.startswith("sul"):
        return "sul"
    if tl.startswith("dfr"):
        return "dfrA"
    if tl.startswith("tet"):
        return "tet"
    if tl.startswith("qnr") or tl == "quinolone":
        return "qnr"
    if "aac(6')-ib-cr" in tl:
        return "aac6Ib-cr"
    for pre, fam in (("oqx", "oqx"), ("gyra", "gyrA"), ("gyrb", "gyrB"), ("parc", "parC"), ("pare", "parE")):
        if tl.startswith(pre):
            return fam
    if "acrb" in tl:
        return None
    if tl.startswith("aac"):
        return "aac"
    if tl.startswith("aada"):
        return "aadA"
    if tl.startswith("ant"):
        return "ant"
    if tl.startswith("aph") or tl in ("stra", "strb"):
        return "aph"
    for pre in ("mph", "msr", "ere", "erm", "mef", "lnu", "qac", "arr", "van"):
        if tl.startswith(pre):
            return pre
    if tl.startswith("fosa"):
        return "fosA"
    return None


vocab = sorted({t for k in E.keys for t in AL[k] if fam_of(t)})
A = np.zeros((len(E.keys), len(vocab)))
vi = {t: i for i, t in enumerate(vocab)}
for i, k in enumerate(E.keys):
    for t in AL[k]:
        if t in vi:
            A[i, vi[t]] = 1
# kiem: gop allele ve ho phai ra dung ma tran 30 ho da cho
rebuilt = np.zeros_like(E.XA)
for t, j in vi.items():
    f = fam_of(t)
    if f in E.fidx:
        rebuilt[:, E.fidx[f]] = np.maximum(rebuilt[:, E.fidx[f]], A[:, j].astype(int))
print(f"\nma tran allele tu dung: {A.shape} | gop ve ho co khop ma tran 30 ho da cho: {int((rebuilt == E.XA).sum())}/{E.XA.size} o")
rowsA = []
for (d, held), s_ in store.items():
    if d != "FIS":
        continue
    y_all = E.Y[d].to_numpy(); has = ~np.isnan(y_all)
    te = s_["te"]; tr = np.where(has & (sero != held))[0]
    pA = LogisticRegression(C=1.0, max_iter=3000).fit(A[tr], y_all[tr].astype(int)).predict_proba(A[te])[:, 1]
    other = [f for f in E.fams if f not in CAT_IN[d]]
    n_other = E.X.iloc[te][other].to_numpy().sum(axis=1).astype(float)
    grade = s_["r_in"] + n_other / (n_other.max() + 1.0) * 0.5
    rowsA.append(dict(serovar=held, ap_LR_allele=L.ap_grouped(s_["y"], pA), ap_LR_ho=L.ap_grouped(s_["y"], s_["p"]),
                      ap_luat_nn=L.ap_random_exact(s_["y"], s_["r_in"]), ap_dem=L.ap_grouped(s_["y"], grade)))
FA = pd.DataFrame(rowsA)
print(FA.round(4).to_string(index=False))
a1 = float((FA.ap_LR_allele - FA.ap_luat_nn).mean()); a2 = float((FA.ap_LR_allele - FA.ap_dem).mean())
print(f"FIS: LR ALLELE tru luat nhi phan {a1:+.4f}  [du an bao +0.0191 o dot O3] | LR ALLELE tru luat co dem {a2:+.4f} | dong duoc {1 - a2 / a1:.1%}")
print(f"FIS: LR HO tru luat nhi phan {m1:+.4f} | con lai sau thang dem {m2:+.4f}")
print(f"=> '51 phan tram' la cua {m1:+.4f} (LR tren 30 ho), KHONG phai cua +0,019 (LR tren allele). 51% cua 0,019 se de lai 0,009, khong phai 0,018.")

# ============================================================================= C8
print("\n" + "=" * 100)
print("C8 (dot AB). Mo hinh va luat o cung ngan sach goi khang, 41 o LOSO cua cohort ngoai")


def match_project(p, k):
    """Chep dung thu tuc cua part_ab.match_rule (de tai lap con so 60)."""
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


def match_stats(p, y, k):
    """Bo sot cua mo hinh khi goi dung k o: ky vong / it nhat / nhieu nhat qua moi cach pha hoa o bien."""
    t = y == 1
    R = int(t.sum())
    if k <= 0:
        return float(R), R, R, 0
    if k >= len(p):
        return 0.0, 0, 0, 0
    thr = np.sort(p)[::-1][k - 1]
    above = p > thr
    tie = p == thr
    need = k - int(above.sum())
    n_tie = int(tie.sum()); t_tie = int((tie & t).sum())
    tp_above = int((above & t).sum())
    e_tp = tp_above + need * t_tie / n_tie
    tp_min = tp_above + max(0, need - (n_tie - t_tie))
    tp_max = tp_above + min(t_tie, need)
    return R - e_tp, R - tp_max, R - tp_min, (n_tie if n_tie > need else 0)


for label, rk in (("danh muc sua TRONG MAU (nhu part_ab.py)", "r_in"), ("danh muc sua LOSO (suy khong co serovar bi cham)", "r_lo")):
    rows = []
    for (d, held), s_ in store.items():
        y = s_["y"]; p = s_["p"]; r = s_[rk] > 0
        t = y == 1
        k = int(r.sum())
        mp = match_project(p, k)
        e_fn, fn_min, fn_max, n_tie = match_stats(p, y, k)
        rows.append(dict(thuoc=d, serovar=held, n=len(y), R=int(t.sum()), goi_luat=k,
                         FN_luat=int((t & ~r).sum()), FP_luat=int((~t & r).sum()),
                         FN_05=int((t & (p < 0.5)).sum()), FP_05=int((~t & (p >= 0.5)).sum()), goi_05=int((p >= 0.5).sum()),
                         FN_khop_duan=int((t & ~mp).sum()), FP_khop_duan=int((~t & mp).sum()),
                         FN_khop_kyvong=e_fn, FN_khop_min=fn_min, FN_khop_max=fn_max, hoa_o_bien=n_tie))
    A8 = pd.DataFrame(rows)
    A8.round(3).to_csv(L.OUT / f"cat_jo_c8_{'trongmau' if rk == 'r_in' else 'loso'}.csv", index=False)
    g = A8[["R", "goi_luat", "goi_05", "FN_luat", "FP_luat", "FN_05", "FP_05", "FN_khop_duan", "FP_khop_duan", "FN_khop_kyvong", "FN_khop_min", "FN_khop_max"]].sum()
    print(f"-- {label}")
    print(f"   {len(A8)} o | ca khang {int(g.R)} | luat goi khang {int(g.goi_luat)} o | mo hinh o 0,5 goi khang {int(g.goi_05)} o")
    print(f"   luat: bo sot {int(g.FN_luat)} ({g.FN_luat / g.R:.4f}), bao nham {int(g.FP_luat)}")
    print(f"   mo hinh nguong 0,5: bo sot {int(g.FN_05)} ({g.FN_05 / g.R:.4f}), bao nham {int(g.FP_05)}")
    print(f"   mo hinh khop so o, thu tuc pha hoa cua du an (argsort): bo sot {int(g.FN_khop_duan)} ({g.FN_khop_duan / g.R:.4f}), bao nham {int(g.FP_khop_duan)}")
    print(f"   mo hinh khop so o, qua MOI cach pha hoa o bien: ky vong {g.FN_khop_kyvong:.1f} | it nhat {int(g.FN_khop_min)} | nhieu nhat {int(g.FN_khop_max)}"
          f" | so o co hoa o bien: {int((A8.hoa_o_bien > 0).sum())}")
    print(f"   cho thua cua mo hinh: nguong 0,5 {int(g.FN_05 - g.FN_luat)} o | khop so o {int(g.FN_khop_duan - g.FN_luat)} o (ky vong {g.FN_khop_kyvong - g.FN_luat:+.1f})"
          f" | phan con lai {(g.FN_khop_duan - g.FN_luat) / max(g.FN_05 - g.FN_luat, 1):.1%}")
    bad = A8[(A8.FN_khop_duan != A8.FN_luat)]
    print("   cac o hai ben khac nhau:")
    print(bad[["thuoc", "serovar", "R", "goi_luat", "FN_luat", "FN_05", "FN_khop_duan", "FN_khop_kyvong", "FN_khop_min", "FN_khop_max", "hoa_o_bien"]].round(2).to_string(index=False))
    if rk == "r_in":
        A_in = A8
    else:
        A_lo = A8
d_ = A_in.merge(A_lo, on=["thuoc", "serovar"], suffixes=("_in", "_lo"))
dd = d_[(d_.goi_luat_in != d_.goi_luat_lo) | (d_.FN_luat_in != d_.FN_luat_lo)]
print("o ma hai danh muc cho luat khac nhau:")
print(dd[["thuoc", "serovar", "R_in", "goi_luat_in", "goi_luat_lo", "FN_luat_in", "FN_luat_lo", "FP_luat_in", "FP_luat_lo",
          "FN_khop_duan_in", "FN_khop_duan_lo", "FN_khop_kyvong_in", "FN_khop_kyvong_lo"]].round(2).to_string(index=False))
