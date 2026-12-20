"""Kiem toan doc lap dot AE (khang dinh C1 va C2).

  /c/Python313/python.exe code/gr1_audit/audit_ae_af_1_ae.py > results/gr1_audit_20261208/ae_af_1_ae_console.txt

Duong doc lap: doc tep tho, tu phan tich chuoi AMRFinder, tu viet AP (hai quy uoc hoa), AUC, bootstrap.
Khong goi cat.py / common.py / verify.py.
"""
import itertools
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
import audit_ae_af_common as A

A.utf8()
warnings.simplefilter("error", ConvergenceWarning)      # khong giau canh bao hoi tu
SEED = 20261208

print("=" * 100)
print("PHAN 0. Nap du lieu tho va kiem tra hinh dang")
print("=" * 100)
print("danh muc chep tay khop FAM_DRUG trong canon.py:", A.check_catalog_against_canon())
CAT = A.catalog_revised()
X, Y, SRC, serovar, meta = A.load_external()
print(f"cohort ngoai: {X.shape[0]} bo gen x {X.shape[1]} ho | khoa trung: {int(X.index.duplicated().sum())}")
print("serovar:", serovar.value_counts().to_dict())
yF = Y["FIS"]
print(f"nhan FIS: co nhan {int(yF.notna().sum())} | khang {int((yF == 1).sum())} | nhay {int((yF == 0).sum())}")
print("nguon nhan FIS (chi cac bo gen trong ma tran):", SRC["FIS"].value_counts(dropna=False).to_dict())

# ----------------------------------------------------------------------------- dem allele sul
raw = pd.read_csv(A.ROOT / "results/gr1_reannot_20261120/unified_raw_calls.csv", dtype=str)
SUL = ("sul1", "sul2", "sul3")
DROP = {"HMM", "MISTRANSLATION"}


def tokens(cell):
    """Tu viet: tach chuoi AMR_genotypes, bo hau to HMM va MISTRANSLATION (quy tac A5), giu ten ky hieu."""
    if not isinstance(cell, str):
        return [], []
    kept, dropped = [], []
    for tok in cell.strip().strip('"').split(","):
        tok = tok.strip()
        if not tok or tok == "NULL":
            continue
        name, _, suf = tok.partition("=")
        (dropped if suf in DROP else kept).append(name)
    return kept, dropped


def sul_table(coh, index):
    r = raw[raw.cohort == coh].set_index("key")
    assert r.index.is_unique
    rows = {}
    for k in index:
        kept, dropped = tokens(r.AMR_genotypes.get(k, np.nan)) if k in r.index else ([], [])
        s_kept = [t for t in kept if t.lower().startswith("sul")]
        rows[k] = dict(n_sul=len(set(s_kept) & set(SUL)), n_sul_copies=len(s_kept),
                       sul_la=",".join(sorted(set(s_kept) - set(SUL))),
                       sul_bi_bo=",".join(t for t in dropped if t.lower().startswith("sul")),
                       folp=",".join(t for t in kept + dropped if t.lower().startswith("folp")),
                       alleles=",".join(sorted(set(s_kept))))
    return pd.DataFrame.from_dict(rows, orient="index")


ST = sul_table("external", X.index)
print(f"\nkhong co dong AMRFinder: {int((~X.index.isin(raw[raw.cohort == 'external'].key)).sum())} bo gen")
print("ky hieu sul ngoai sul1/2/3:", sorted(set(ST.sul_la) - {""}), "| sul bi bo vi hau to:",
      sorted(set(ST.sul_bi_bo) - {""}), "| folP:", sorted(set(ST.folp) - {""}))
print(f"mang sul theo ma tran ho: {int((X['sul'] > 0).sum())} | theo dem allele cua toi: {int((ST.n_sul > 0).sum())} "
      f"| hai cach khop tung bo gen: {bool(((X['sul'] > 0).to_numpy() == (ST.n_sul > 0).to_numpy()).all())}")
print("so allele sul rieng biet:", ST.n_sul.value_counts().sort_index().to_dict(),
      "| so BAN GHI sul (ke ca lap):", ST.n_sul_copies.value_counts().sort_index().to_dict())
print("to hop allele:", ST.alleles.value_counts().to_dict())

print()
print("=" * 100)
print("PHAN 1 (C2a). Co hieu ung lieu sul khong: ti le khang FIS theo so allele sul rieng biet")
print("=" * 100)
lab = yF.dropna().astype(int)
t = pd.DataFrame(dict(y=lab, n_sul=ST.n_sul.loc[lab.index], cop=ST.n_sul_copies.loc[lab.index],
                      ser=serovar.loc[lab.index], src=SRC["FIS"].loc[lab.index]))
g = t.groupby("n_sul").y.agg(n="size", R="sum")
g["p"] = g.R / g.n
g["lo"], g["hi"] = zip(*[A.wilson(int(r.R), int(r.n)) for r in g.itertuples()])
print(g.round(4).to_string())
print("BAN GOC: 0 -> 1453/11/0.0076 ; 1 -> 228/218/0.9561 [0.9212;0.9760] ; 2 -> 28/26/0.9286 [0.7735;0.9802]")
p1, p2 = g.at[1, "p"], g.at[2, "p"]
l1, u1 = A.wilson(int(g.at[1, "R"]), int(g.at[1, "n"])); l2, u2 = A.wilson(int(g.at[2, "R"]), int(g.at[2, "n"]))
dlo = (p2 - p1) - np.sqrt((p2 - l2) ** 2 + (u1 - p1) ** 2)
dhi = (p2 - p1) + np.sqrt((u2 - p2) ** 2 + (p1 - l1) ** 2)
fe = stats.fisher_exact([[int(g.at[2, "R"]), int(g.at[2, "n"] - g.at[2, "R"])],
                         [int(g.at[1, "R"]), int(g.at[1, "n"] - g.at[1, "R"])]])
print(f"hai allele tru mot allele: {p2 - p1:+.4f} | khoang Newcombe 95% [{dlo:+.4f}; {dhi:+.4f}] | "
      f"Fisher hai phia p = {fe[1]:.3f}")
print(f"tran: mot allele da {p1:.4f}, nen muc tang lon nhat co the la {1 - p1:+.4f} (< 0,05 chot truoc)")
print("\ntheo so BAN GHI sul (ke ca cung allele lap lai), phep thu them cua kiem toan:")
gc = t.groupby("cop").y.agg(n="size", R="sum"); gc["p"] = (gc.R / gc.n).round(4); print(gc.to_string())
print("\ntheo nguon nhan (MIC do that so voi kieu hinh co so du lieu cap):")
gs = t.groupby(["src", "n_sul"]).y.agg(n="size", R="sum"); gs["p"] = (gs.R / gs.n).round(4); print(gs.to_string())
print("\ntheo serovar (kiem nghich ly Simpson):")
gv = t[t.n_sul > 0].groupby(["ser", "n_sul"]).y.agg(n="size", R="sum"); gv["p"] = (gv.R / gv.n).round(4)
print(gv.to_string())

print()
print("=" * 100)
print("PHAN 2 (C1). Sau o giu lai mot serovar o FIS: mo hinh L2 tren 30 ho, luat, nam thang")
print("=" * 100)
SER = sorted(serovar.dropna().unique())


def fit_l2(Xtr, ytr, solver="lbfgs"):
    return LogisticRegression(C=1.0, max_iter=3000, random_state=0, solver=solver).fit(Xtr, ytr)


def loso(drug, bo=(), need=10):
    """Tra ve dict serovar -> (khoa kiem, y kiem, diem). bo = khoa loai khoi ca huan luyen lan kiem."""
    yall = Y[drug].dropna().astype(int)
    yall = yall[~yall.index.isin(bo)]
    out = {}
    for held in SER:
        te = yall.index[(serovar.loc[yall.index] == held).to_numpy()]
        tr = yall.index[(serovar.loc[yall.index] != held).to_numpy()]
        yte = yall.loc[te].to_numpy()
        if len(te) == 0 or yte.sum() < need or (1 - yte).sum() < need or yall.loc[tr].nunique() < 2:
            continue
        mdl = fit_l2(X.loc[tr].to_numpy(float), yall.loc[tr].to_numpy())
        out[held] = (te, yte, mdl.predict_proba(X.loc[te].to_numpy(float))[:, 1], mdl)
    return out


CELLS = loso("FIS")
print(f"so o FIS: {len(CELLS)} | khang {sum(int(v[1].sum()) for v in CELLS.values())} tren "
      f"{sum(len(v[1]) for v in CELLS.values())} nhan (ban goc: 6 o, 241 tren 1253)")

# so allele tong (cho thang dem_allele): can anh xa ky hieu -> ho. Dung dung ham canon cua du an
# (day la TU VUNG, khong phai phep phan tich) va hai ngoai le trong build_unified.family.
import importlib.util   # noqa: E402
spec = importlib.util.spec_from_file_location("canon_vocab", A.ROOT / "code/seqgraph_pipeline/canon.py")
canon_mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(canon_mod)


def fam_of(sym):
    low = sym.lower()
    if low.startswith("folp"):
        return None
    if low.startswith("blapse"):
        return "blaCARB"
    return canon_mod.canon(sym)


rr = raw[raw.cohort == "external"].set_index("key").AMR_genotypes
N_ALLELE = pd.Series({k: len({s_ for s_ in tokens(rr.get(k, np.nan))[0] if fam_of(s_)}) for k in X.index})
# doi chieu: so ho suy tu allele phai khop ma tran ho
fam_from_raw = pd.Series({k: len({fam_of(s_) for s_ in tokens(rr.get(k, np.nan))[0] if fam_of(s_)}) for k in X.index})
print("so ho suy lai tu chuoi tho khop tong hang cua ma tran ho:",
      bool((fam_from_raw.to_numpy() == X.sum(axis=1).to_numpy()).all()))


def scales(te, drug="FIS"):
    """Nam thang khong dung nhan, tu viet theo PREREGISTRATION_AE.md."""
    Xt = X.loc[te]
    r = A.rule_calls(Xt, CAT, drug).astype(float)
    other = [c for c in X.columns if c not in CAT[drug]]
    n_other = Xt[other].to_numpy().sum(axis=1).astype(float)
    n_all = Xt.to_numpy().sum(axis=1).astype(float)
    ns = ST.n_sul.loc[te].to_numpy(float)
    na = N_ALLELE.loc[te].to_numpy(float)
    f = lambda v: v / (v.max() + 1.0)          # noqa: E731
    return r, dict(dem_ho_khac=r + 0.5 * f(n_other), dem_sul=r + 0.5 * ns / 3.0,
                   dem_tat_ca=r + 0.5 * f(n_all), sul_roi_khac=r + 0.3 * ns / 3.0 + 0.2 * f(n_other),
                   dem_allele=r + 0.5 * f(na)), n_other


def ap_mc_goc(y, r, reps=200, seed=SEED):
    """Lap lai dung thu tuc MC cua ban goc (200 lan, hat 20261208) nhung bang AP tu viet."""
    gq = np.random.default_rng(seed)
    return float(np.mean([A.ap_grouped(y, r + 1e-3 * gq.random(len(y))) for _ in range(reps)]))


SC_NAMES = ["dem_ho_khac", "dem_sul", "dem_tat_ca", "sul_roi_khac", "dem_allele"]
rows = []
for held, (te, yte, p, _) in CELLS.items():
    r, sc, n_other = scales(te)
    # kiem AP tu viet voi sklearn
    assert abs(A.ap_grouped(yte, p) - average_precision_score(yte, p)) < 1e-12
    row = dict(serovar=held, n=len(te), R=int(yte.sum()), n_sul=int(r.sum()), R_sul=int(yte[r > 0].sum()),
               LR_g=A.ap_grouped(yte, p), LR_e=A.ap_expected(yte, p),
               luat_g=A.ap_grouped(yte, r), luat_e=A.ap_expected(yte, r), luat_mc=ap_mc_goc(yte, r),
               so_muc_diem_LR=len(np.unique(np.round(p, 12))))
    for k in SC_NAMES:
        row[k + "_g"] = A.ap_grouped(yte, sc[k]); row[k + "_e"] = A.ap_expected(yte, sc[k])
    rows.append(row)
V = pd.DataFrame(rows).set_index("serovar")
# kiem cong thuc ky vong bang mo phong (Montevideo, luat nhi phan)
te_m, y_m, p_m, mdl_m = CELLS["Montevideo"]
r_m = A.rule_calls(X.loc[te_m], CAT, "FIS").astype(float)
gq = np.random.default_rng(1)
sim = np.mean([A.ap_grouped(y_m, r_m + 1e-3 * gq.random(len(y_m))) for _ in range(20000)])
print(f"kiem cong thuc ky vong pha hoa (Montevideo, luat): chinh xac {A.ap_expected(y_m, r_m):.4f} | "
      f"mo phong 20.000 lan {sim:.4f} | MC 200 lan hat ban goc {ap_mc_goc(y_m, r_m):.4f} (ban goc in 0.8002)")
print("\nAP tung o. _g = hoa gop mot nguong (quy uoc sklearn); _e = ky vong chinh xac khi pha hoa ngau nhien;"
      " luat_mc = thu tuc cua ban goc")
print(V[["n", "R", "n_sul", "R_sul", "so_muc_diem_LR", "LR_g", "LR_e", "luat_g", "luat_e", "luat_mc"]].round(4).to_string())
print(V[[k + "_g" for k in SC_NAMES]].round(4).to_string())
print(V[[k + "_e" for k in SC_NAMES]].round(4).to_string())


def boot_mean(v, n=2000, seed=SEED):
    gq_ = np.random.default_rng(seed)
    v = np.asarray(v, float)
    d = gq_.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return float(v.mean()), float(np.quantile(d, .025)), float(np.quantile(d, .975))


def closing_table(lr, luat, suffix, title):
    base = (V[lr] - V[luat])
    m0, lo0, hi0 = boot_mean(base)
    print(f"\n--- {title}")
    print(f"mo hinh tru luat nhi phan: {m0:+.4f} [{lo0:+.4f}; {hi0:+.4f}] | tung o: "
          + ", ".join(f"{s}:{v:+.4f}" for s, v in base.items()))
    out = []
    for k in SC_NAMES:
        dlt = V[lr] - V[k + suffix]
        m, lo, hi = boot_mean(dlt)
        out.append(dict(thang=k, LR_tru_thang=m, lo=lo, hi=hi, dong_duoc=1 - m / m0,
                        duong=int((dlt > 1e-12).sum()), Montevideo=dlt["Montevideo"],
                        phan_Montevideo=dlt["Montevideo"] / dlt.sum()))
    T = pd.DataFrame(out).sort_values("LR_tru_thang")
    print(T.round(4).to_string(index=False))
    return base, T


b_goc, T_goc = closing_table("LR_g", "luat_mc", "_g", "QUY UOC BAN GOC: LR va thang = hoa gop, luat = MC pha hoa (hon hop)")
print("BAN GOC: +0.0365 [+0.0037;+0.0875] | sul_roi_khac 0.0137 (62.3%) | dem_allele 0.0151 (58.5%) | "
      "dem_tat_ca = dem_ho_khac 0.0177 (51.4%) | dem_sul 0.0427 (-17.0%)")
b_gx, T_gx = closing_table("LR_g", "luat_e", "_g", "HON HOP nhung luat dung ky vong CHINH XAC thay cho 200 lan MC")
b_g, T_g = closing_table("LR_g", "luat_g", "_g", "NHAT QUAN A: ca ba deu hoa gop (sklearn)")
b_e, T_e = closing_table("LR_e", "luat_e", "_e", "NHAT QUAN B: ca ba deu ky vong pha hoa ngau nhien")

# X2: 'dem sul lam luat TE DI' (AE2) la that hay la do tron hai quy uoc hoa
print()
print("--- X2: thang dem_sul so voi luat nhi phan, tung o (duong = thang TOT hon luat)")
print(pd.DataFrame({"hon hop ban goc (thang hoa gop - luat MC)": V.dem_sul_g - V.luat_mc,
                    "nhat quan A (hoa gop ca hai)": V.dem_sul_g - V.luat_g,
                    "nhat quan B (pha hoa ca hai)": V.dem_sul_e - V.luat_e}).round(4).to_string())
print(f"trung binh: hon hop {np.mean(V.dem_sul_g - V.luat_mc):+.4f} | A {np.mean(V.dem_sul_g - V.luat_g):+.4f} | "
      f"B {np.mean(V.dem_sul_e - V.luat_e):+.4f}  (ban goc ket luan: dem sul lam luat te di, cho hon tang +0,0365 -> +0,0427)")
gq_ = np.random.default_rng(3)
v1 = np.array([A.ap_grouped(y_m, r_m + 1e-3 * gq_.random(len(y_m))) for _ in range(5000)])
print(f"nhieu MC cua ap_tiebreak o Montevideo: do lech chuan mot lan {v1.std():.4f} -> sai so chuan cua 200 lan {v1.std() / np.sqrt(200):.4f}")

# do bat dinh cua ti le dong, va chon thang tot nhat tren chinh du lieu do
print("\n--- do bat dinh cua con so 62 phan tram (quy uoc ban goc)")
base = (V.LR_g - V.luat_mc).to_numpy(); best = (V.LR_g - V.sul_roi_khac_g).to_numpy()
gq = np.random.default_rng(SEED)
idx = gq.integers(0, len(base), size=(20000, len(base)))
num = best[idx].mean(axis=1); den = base[idx].mean(axis=1)
ok = den > 1e-9
frac = 1 - num[ok] / den[ok]
print(f"bootstrap ti so tren 6 o (20.000 lan, bo {int((~ok).sum())} lan mau so <= 0): "
      f"trung vi {np.median(frac):.3f}, khoang 95% [{np.quantile(frac, .025):.3f}; {np.quantile(frac, .975):.3f}]")
for s in V.index:
    keep = V.index != s
    print(f"  bo o {s:<11}: dong duoc {1 - best[keep].mean() / base[keep].mean():.3f} "
          f"(mo hinh tru luat {base[keep].mean():+.4f}, tru thang {best[keep].mean():+.4f})")
print(f"  chi rieng Montevideo: dong duoc {1 - best[V.index == 'Montevideo'][0] / base[V.index == 'Montevideo'][0]:.3f}")
# chon thang long nhau: chon tren 5 o, do tren o thu 6
D = np.column_stack([(V.LR_g - V[k + "_g"]).to_numpy() for k in SC_NAMES])
nested = []
for i in range(len(V)):
    keep = np.arange(len(V)) != i
    j = int(np.argmin(D[keep].mean(axis=0)))
    nested.append((V.index[i], SC_NAMES[j], D[i, j]))
nm = np.mean([x[2] for x in nested])
print("chon thang long nhau (chon tren 5 o, do tren o con lai):", [(a, b, round(float(c), 4)) for a, b, c in nested])
print(f"  mo hinh tru thang (long nhau) {nm:+.4f} -> dong duoc {1 - nm / base.mean():.3f} "
      f"(chon tren ca 6 o: {1 - best.mean() / base.mean():.3f})")
# kiem dinh don gian tren 6 o cho chinh cho hon +0,0365
tt = stats.ttest_1samp(base, 0.0)
se = base.std(ddof=1) / np.sqrt(len(base)); tcrit = stats.t.ppf(.975, len(base) - 1)
wz = stats.wilcoxon(base[np.abs(base) > 1e-12])
print(f"cho hon +0,0365 tren 6 o: khoang t 95% [{base.mean() - tcrit * se:+.4f}; {base.mean() + tcrit * se:+.4f}], "
      f"t-test p = {tt.pvalue:.3f}, Wilcoxon (bo o bang 0) p = {wz.pvalue:.3f}")
print(f"Montevideo chiem {base[V.index == 'Montevideo'][0] / base.sum():.1%} tong cho hon (ban goc viet 73 phan tram)")

print()
print("=" * 100)
print("PHAN 3 (C1). 'Phan con lai la bon bo gen o Montevideo': mo o Montevideo va thu bo bon bo gen")
print("=" * 100)
r_m, sc_m, no_m = scales(te_m)
M = pd.DataFrame(dict(y=y_m, sul=r_m.astype(int), diem=p_m, ho_khac=no_m.astype(int),
                      n_sul=ST.n_sul.loc[te_m].to_numpy(), thang=sc_m["sul_roi_khac"],
                      nguon=SRC["FIS"].loc[te_m].to_numpy(),
                      ho=[",".join(c for c in X.columns if X.at[k, c] and c != "sul") for k in te_m]), index=te_m)
print(f"Montevideo: n={len(M)} | khang {int(M.y.sum())} | mang sul {int(M.sul.sum())} | "
      f"mang sul ma nhay {int(((M.sul == 1) & (M.y == 0)).sum())} | khang ma khong sul {int(((M.sul == 0) & (M.y == 1)).sum())}")
print(M[M.sul == 1].sort_values(["y", "diem"]).round(4).to_string())
four = M.index[(M.sul == 1) & (M.y == 0)]
print("diem bon bo gen nhay mang sul:", np.round(np.sort(M.loc[four, "diem"].to_numpy()), 3).tolist(),
      "| ban goc: 0.776, 0.776, 0.956, 0.956")
kr = M[(M.sul == 1) & (M.y == 1)]
print(f"diem 12 bo gen khang: tu {kr.diem.min():.3f} toi {kr.diem.max():.3f} (ban goc: 0.897 toi 0.996)")
print("so ho khac: nhay", sorted(M.loc[four, "ho_khac"].tolist()), "| khang", sorted(kr.ho_khac.tolist()),
      "(ban goc: nhay 2,2,4,4; khang 3,3,3,3,3,3,3,5,5,6,9 = chi 11 so)")
n_below = [(int((kr.diem > v).sum()), int((kr.diem == v).sum())) for v in M.loc[four, "diem"]]
print("moi bo gen nhay: (so bo gen khang diem CAO hon, so bang diem) tren 12:", n_below)
print("nguon nhan cua bon bo gen:", M.loc[four, "nguon"].tolist(), "| nam:",
      meta.loc[four, "year"].tolist(), "| mlst:", meta.loc[four, "mlst"].tolist())
print("nguon nhan FIS toan o Montevideo:", M.nguon.value_counts().to_dict())
print(f"tuong quan hang (Spearman) giua diem mo hinh va so ho khac, trong 16 bo gen mang sul: "
      f"{stats.spearmanr(M[M.sul == 1].diem, M[M.sul == 1].ho_khac)[0]:.3f}")

print("\n--- bo bon bo gen ay ra khoi tap kiem cua Montevideo (huan luyen giu nguyen)")
keep = ~np.isin(te_m, four)
V2 = V.copy()
r2, sc2, _ = scales(te_m[keep])
V2.loc["Montevideo", ["LR_g", "luat_g", "luat_e", "sul_roi_khac_g", "dem_ho_khac_g"]] = [
    A.ap_grouped(y_m[keep], p_m[keep]), A.ap_grouped(y_m[keep], r2), A.ap_expected(y_m[keep], r2),
    A.ap_grouped(y_m[keep], sc2["sul_roi_khac"]), A.ap_grouped(y_m[keep], sc2["dem_ho_khac"])]
V2.loc["Montevideo", "luat_mc"] = ap_mc_goc(y_m[keep], r2)
d_rule = V2.LR_g - V2.luat_mc; d_sc = V2.LR_g - V2.sul_roi_khac_g
print("mo hinh tru luat, tung o:", {s: round(v, 4) for s, v in d_rule.items()})
print("mo hinh tru thang sul_roi_khac, tung o:", {s: round(v, 4) for s, v in d_sc.items()})
m_a, lo_a, hi_a = boot_mean(d_rule); m_b, lo_b, hi_b = boot_mean(d_sc)
print(f"mo hinh tru luat: {m_a:+.4f} [{lo_a:+.4f}; {hi_a:+.4f}] = {m_a / b_goc.mean():.1%} cua +0,0365 | "
      f"mo hinh tru thang: {m_b:+.4f} [{lo_b:+.4f}; {hi_b:+.4f}] = {m_b / b_goc.mean():.1%} cua +0,0365")

print("\n--- bo bon bo gen ay khoi CA huan luyen lan kiem (chay lai sau o)")
C3 = loso("FIS", bo=set(four))
dr, ds = {}, {}
for held, (te, yte, p, _) in C3.items():
    r, sc, _ = scales(te)
    dr[held] = A.ap_grouped(yte, p) - ap_mc_goc(yte, r); ds[held] = A.ap_grouped(yte, p) - A.ap_grouped(yte, sc["sul_roi_khac"])
print("mo hinh tru luat:", {k: round(float(v), 4) for k, v in dr.items()}, f"trung binh {np.mean(list(dr.values())):+.4f}")
print("mo hinh tru thang:", {k: round(float(v), 4) for k, v in ds.items()}, f"trung binh {np.mean(list(ds.values())):+.4f}")

print("\n--- phan ra cho hon +0,0365 (tong tren 6 o, quy uoc ban goc)")
tot = b_goc.sum(); res = (V.LR_g - V.sul_roi_khac_g)
print(f"tong cho hon {tot:.4f} = thang dong {tot - res.sum():.4f} ({(tot - res.sum()) / tot:.1%}) "
      f"+ con lai o Montevideo {res['Montevideo']:.4f} ({res['Montevideo'] / tot:.1%}) "
      f"+ con lai o nam o khac {res.sum() - res['Montevideo']:.4f} ({(res.sum() - res['Montevideo']) / tot:.1%})")
cl_m = b_goc["Montevideo"] - res["Montevideo"]
print(f"trong phan thang dong {tot - res.sum():.4f}, rieng o Montevideo la {cl_m:.4f} ({cl_m / (tot - res.sum()):.1%}); "
      f"tuc 'thang do' va 'bon bo gen Montevideo' la hai phan CHONG LEN NHAU chu khong tach roi")
five = V.index != "Montevideo"
m5, lo5, hi5 = boot_mean(b_goc[five]); m5s, lo5s, hi5s = boot_mean(res[five])
print(f"bo han o Montevideo: mo hinh tru luat {m5:+.4f} [{lo5:+.4f}; {hi5:+.4f}] (ban goc +0.0115 [+0.0001;+0.0223]) | "
      f"mo hinh tru thang {m5s:+.4f} [{lo5s:+.4f}; {hi5s:+.4f}]")

print()
print("=" * 100)
print("PHAN 4 (C2b). AUC cua mo hinh trong nhom KHONG mang sul")
print("=" * 100)
pk = np.concatenate([v[2] for v in CELLS.values()]); yk = np.concatenate([v[1] for v in CELLS.values()])
kk = np.concatenate([v[0] for v in CELLS.values()])
hk = (X.loc[kk, "sul"].to_numpy() > 0); ck = np.concatenate([[s] * len(v[0]) for s, v in CELLS.items()])
a_pool = A.auc_mw(yk[~hk], pk[~hk])
assert abs(a_pool - roc_auc_score(yk[~hk], pk[~hk])) < 1e-12
print(f"gop 6 o, khong mang sul: n={int((~hk).sum())} R={int(yk[~hk].sum())} AUC={a_pool:.4f} (ban goc 1009, 5, 0.5572)")
print(f"gop 6 o, mang sul:       n={int(hk.sum())} R={int(yk[hk].sum())} AUC={A.auc_mw(yk[hk], pk[hk]):.4f} (ban goc 244, 236, 0.6221)")
print("\ntung o, nhom khong mang sul:")
num = den = 0.0; per = []
for s in CELLS:
    m = (ck == s) & ~hk
    P = int(yk[m].sum()); N = int(m.sum()) - P
    a = A.auc_mw(yk[m], pk[m])
    print(f"  {s:<11} n={int(m.sum()):>4} R={P} AUC={a if not np.isnan(a) else float('nan'):.4f} "
          f"| muc diem khac nhau {len(np.unique(np.round(pk[m], 12)))} "
          f"| diem trung vi nhom nhay {np.median(pk[m & (yk == 0)]):.4f}, cao nhat {pk[m & (yk == 0)].max():.4f}")
    if P > 0:
        num += a * P * N; den += P * N; per.append(a)
print(f"AUC PHAN TANG theo o (chi so cap khang-nhay CUNG o, {int(den)} cap): {num / den:.4f} | "
      f"trung binh khong trong so cua 3 o co ca khang: {np.mean(per):.4f}")
print(f"AUC gop dung {int(yk[~hk].sum()) * int(((~hk) & (yk == 0)).sum())} cap, trong do "
      f"{int(yk[~hk].sum()) * int(((~hk) & (yk == 0)).sum()) - int(den)} cap la KHAC o (diem tu hai mo hinh khac nhau)")
# nam ca khang khong mang sul
print("\nnam ca khang khong mang sul trong sau o:")
for i in np.where((~hk) & (yk == 1))[0]:
    same = (ck == ck[i]) & ~hk & (yk == 0)
    allneg = (~hk) & (yk == 0)
    fams = ",".join(c for c in X.columns if X.at[kk[i], c])
    print(f"  {kk[i]:<14} {ck[i]:<11} diem {pk[i]:.4f} | cao hon {np.mean(pk[same] < pk[i]):.1%} va bang "
          f"{np.mean(pk[same] == pk[i]):.1%} nhom nhay CUNG o | cao hon {np.mean(pk[allneg] < pk[i]):.1%} nhom nhay GOP "
          f"| ho: {fams or '(khong ho nao)'} | nguon {SRC.at[kk[i], 'FIS']} | chuoi tho: {rr.get(kk[i])}")
# khoang tin cay: bootstrap theo bo gen, phan tang theo nhan
gq = np.random.default_rng(SEED)
posi = np.where((~hk) & (yk == 1))[0]; negi = np.where((~hk) & (yk == 0))[0]
bs = []
for _ in range(4000):
    bp = gq.choice(posi, len(posi)); bn = gq.choice(negi, len(negi))
    bs.append(A.auc_mw(np.r_[np.ones(len(bp)), np.zeros(len(bn))], np.r_[pk[bp], pk[bn]]))
print(f"\nAUC gop 0.557 voi 5 ca khang: bootstrap 95% [{np.quantile(bs, .025):.3f}; {np.quantile(bs, .975):.3f}] "
      f"| ti le lan bootstrap >= 0,70: {np.mean(np.array(bs) >= 0.70):.3f}")
# Hanley-McNeil
Aq = a_pool; n1 = len(posi); n2 = len(negi)
q1 = Aq / (2 - Aq); q2 = 2 * Aq * Aq / (1 + Aq)
se_hm = np.sqrt((Aq * (1 - Aq) + (n1 - 1) * (q1 - Aq * Aq) + (n2 - 1) * (q2 - Aq * Aq)) / (n1 * n2))
print(f"sai so chuan Hanley-McNeil {se_hm:.3f} -> khoang 95% [{Aq - 1.96 * se_hm:.3f}; {Aq + 1.96 * se_hm:.3f}]")
# hoan vi trong tung o cho AUC phan tang
obs = num / den
gq = np.random.default_rng(SEED + 1); cnt = 0; NPERM = 5000
strata = [np.where((ck == s) & ~hk)[0] for s in CELLS if yk[(ck == s) & ~hk].sum() > 0]
for _ in range(NPERM):
    nn = dd = 0.0
    for ix in strata:
        yy = gq.permutation(yk[ix]); P = yy.sum(); N = len(yy) - P
        nn += A.auc_mw(yy, pk[ix]) * P * N; dd += P * N
    cnt += (nn / dd) >= obs
print(f"AUC phan tang {obs:.4f}: hoan vi nhan trong tung o, p mot phia = {(cnt + 1) / (NPERM + 1):.4f}")

# ca cohort: 8 serovar, khong loc o
print("\n--- mo rong: giu lai tung serovar cho CA tam serovar (khong doi 10 khang/10 nhay), nhom khong mang sul")
ALL = loso("FIS", need=0)
pa = np.concatenate([v[2] for v in ALL.values()]); ya = np.concatenate([v[1] for v in ALL.values()])
ka = np.concatenate([v[0] for v in ALL.values()]); ca = np.concatenate([[s] * len(v[0]) for s, v in ALL.items()])
ha = X.loc[ka, "sul"].to_numpy() > 0
print(f"gop 8 serovar, khong mang sul: n={int((~ha).sum())} R={int(ya[~ha].sum())} AUC={A.auc_mw(ya[~ha], pa[~ha]):.4f}")
num8 = den8 = 0.0
for s in ALL:
    m = (ca == s) & ~ha
    P = int(ya[m].sum()); N = int(m.sum()) - P
    a = A.auc_mw(ya[m], pa[m])
    print(f"  {s:<11} n={int(m.sum()):>4} R={P} AUC={a:.4f}")
    if P > 0 and N > 0:
        num8 += a * P * N; den8 += P * N
print(f"AUC phan tang theo serovar, 8 serovar: {num8 / den8:.4f} ({int(den8)} cap cung serovar)")
print("11 ca khang khong mang sul cua ca cohort: co ky hieu sul bi bo vi hau to khong:",
      ST.loc[ka[(~ha) & (ya == 1)], "sul_bi_bo"].tolist(), "| folP:", ST.loc[ka[(~ha) & (ya == 1)], "folp"].tolist())
print("nguon nhan cua 11 ca do:", SRC.loc[ka[(~ha) & (ya == 1)], "FIS"].value_counts().to_dict())
print("so ho gene ho mang:", X.loc[ka[(~ha) & (ya == 1)]].sum(axis=1).tolist())

# kiem hoi tu: giai lai bang solver khac
print("\n--- kiem hoi tu L2: lbfgs so voi newton-cg, chenh diem lon nhat tren tap kiem")
for held, (te, yte, p, _) in CELLS.items():
    yall = Y["FIS"].dropna().astype(int)
    tr = yall.index[(serovar.loc[yall.index] != held).to_numpy()]
    p2_ = fit_l2(X.loc[tr].to_numpy(float), yall.loc[tr].to_numpy(), solver="newton-cg") \
        .predict_proba(X.loc[te].to_numpy(float))[:, 1]
    print(f"  {held:<11} max|dp| = {np.abs(p - p2_).max():.2e} | AP lbfgs {A.ap_grouped(yte, p):.4f} newton-cg {A.ap_grouped(yte, p2_):.4f}")


print()
print("=" * 100)
print("PHAN 5. He so cua mo hinh khi giu lai Montevideo: mo hinh co 'dem so ho di kem' khong")
print("=" * 100)
coef = pd.Series(mdl_m.coef_[0], index=X.columns).sort_values()
print("he so (giu lai Montevideo), am nhat va duong nhat:")
print(pd.concat([coef.head(6), coef.tail(8)]).round(3).to_string())
print(f"he so fosA = {coef['fosA']:+.3f} | he so sul = {coef['sul']:+.3f} | chan = {mdl_m.intercept_[0]:+.3f}")
print("hai bo gen nhay diem 0.956 mang aac,aadA,fosA (3 ho khac) xep DUOI tam bo gen khang mang aac,aadA (2 ho khac):"
      " thu tu nay NGUOC voi thang dem. Hai nhom chi khac nhau o fosA, he so am; va ba bo gen khang mang NHIEU ho nhat"
      " ngoai bo gen 8 ho (4, 4, 5 ho khac) lai co diem THAP hon (0.897, 0.900, 0.951) vi he so tet am.")
z = M[M.sul == 1]
print("thang dem xep hai bo gen nhay (3 ho khac) TREN bao nhieu bo gen khang:",
      int((z[z.y == 1].thang < z[(z.y == 0)].thang.max()).sum()), "tren 12 | mo hinh xep chung TREN:",
      int((z[z.y == 1].diem < z[(z.y == 0)].diem.max()).sum()), "tren 12")

print()
print("=" * 100)
print("PHAN 6. Bo gen TRUNG trong cohort ngoai (cung BioSample, cung ban lap rap, hai genome_id)")
print("=" * 100)
rx = raw[raw.cohort == "external"].set_index("key").loc[X.index]
bsm = rx.biosample_acc
assert bsm.notna().all()
vc = bsm.value_counts()
print(f"{len(bsm)} dong | {bsm.nunique()} BioSample khac nhau | kich thuoc nhom {vc.value_counts().to_dict()}")
dupk = bsm[bsm.duplicated(keep=False)]
pairs = [list(g.index) for _, g in dupk.groupby(dupk)]
print(f"so cap trung: {len(pairs)} | cung asm_acc: {sum(rx.asm_acc[a] == rx.asm_acc[b] for a, b in pairs)} | "
      f"ma tran ho giong het: {sum(bool((X.loc[a] == X.loc[b]).all()) for a, b in pairs)} | "
      f"cung serovar: {sum(serovar[a] == serovar[b] for a, b in pairs)}")
print("cap KHAC serovar:", [(a, serovar[a], b, serovar[b]) for a, b in pairs if serovar[a] != serovar[b]])
print("cap trung theo serovar:", pd.Series([serovar[a] for a, b in pairs]).value_counts().to_dict())
both = [(a, b) for a, b in pairs if pd.notna(Y.at[a, "FIS"]) and pd.notna(Y.at[b, "FIS"])]
print(f"FIS: cap ca hai dong co nhan {len(both)} | nhan khop {sum(Y.at[a, 'FIS'] == Y.at[b, 'FIS'] for a, b in both)} | "
      f"nguon: {pd.Series([tuple(sorted([SRC.at[a, 'FIS'], SRC.at[b, 'FIS']])) for a, b in both]).value_counts().to_dict()}")
print(f"FIS: {int(yF.notna().sum())} dong co nhan = {bsm[yF.notna()].nunique()} BioSample")
print("\nbon 'bo gen' Montevideo mang sul ma nhay:")
print(rx.loc[four, ["biosample_acc", "asm_acc", "target_acc", "AMR_genotypes"]].to_string())
print(f"-> so BioSample khac nhau trong bon dong: {rx.loc[four, 'biosample_acc'].nunique()}")
print("sul chi la ban PARTIAL (khong phai END_OF_CONTIG) o cohort ngoai:")
part = [k for k in X.index if isinstance(rr.get(k), str) and
        any(t.startswith("sul") and t.endswith("=PARTIAL") for t in rr.get(k).strip('"').split(","))]
for k in part:
    full = [t for t in rr.get(k).strip('"').split(",") if t.startswith("sul") and "=" not in t]
    print(f"  {k:<12} {serovar[k]:<11} BioSample {bsm[k]} | FIS {Y.at[k, 'FIS']} ({SRC.at[k, 'FIS']}) | "
          f"sul nguyen ven khac: {full or 'khong'} | {rr.get(k)}")

# khu trung: moi BioSample giu mot dong, uu tien dong co nhan FIS tu MIC
def pick(keys):
    sc_ = [(SRC.at[k, "FIS"] == "MIC") * 2 + pd.notna(Y.at[k, "FIS"]) * 1 for k in keys]
    return keys[int(np.argmax(sc_))]

keep_keys = [pick(list(g.index)) for _, g in bsm.groupby(bsm, sort=False)]
drop_keys = set(X.index) - set(keep_keys)
print(f"\nkhu trung: giu {len(keep_keys)} dong, bo {len(drop_keys)} dong")
labd = yF.loc[keep_keys].dropna().astype(int)
td = pd.DataFrame(dict(y=labd, n_sul=ST.n_sul.loc[labd.index]))
gd = td.groupby("n_sul").y.agg(n="size", R="sum"); gd["p"] = gd.R / gd.n
gd["lo"], gd["hi"] = zip(*[A.wilson(int(r.R), int(r.n)) for r in gd.itertuples()])
print("ti le khang FIS theo so allele sul, SAU khu trung:"); print(gd.round(4).to_string())

for need, lab_ in ((10, "loc o >= 10 khang va >= 10 nhay nhu ban goc"), (0, "ep giu du tam serovar roi lay sau o cu")):
    CD = loso("FIS", bo=drop_keys, need=need)
    if need == 0:
        CD = {k: v for k, v in CD.items() if k in CELLS}
    rws = []
    for held, (te, yte, p, _) in CD.items():
        r, sc, _ = scales(te)
        rws.append(dict(serovar=held, n=len(te), R=int(yte.sum()), n_sul=int(r.sum()), R_sul=int(yte[r > 0].sum()),
                        LR_g=A.ap_grouped(yte, p), LR_e=A.ap_expected(yte, p), luat_g=A.ap_grouped(yte, r),
                        luat_e=A.ap_expected(yte, r), thang_g=A.ap_grouped(yte, sc["sul_roi_khac"]),
                        thang_e=A.ap_expected(yte, sc["sul_roi_khac"]),
                        V_g=A.ap_grouped(yte, sc["dem_ho_khac"]), V_e=A.ap_expected(yte, sc["dem_ho_khac"])))
    VD = pd.DataFrame(rws).set_index("serovar")
    print(f"\n--- SAU khu trung, {lab_}: {len(VD)} o")
    print(VD.round(4).to_string())
    for nm, lr, lu, th in (("hon hop nhu ban goc (luat ky vong chinh xac)", "LR_g", "luat_e", "thang_g"),
                           ("nhat quan A (hoa gop)", "LR_g", "luat_g", "thang_g"),
                           ("nhat quan B (pha hoa ngau nhien)", "LR_e", "luat_e", "thang_e")):
        b0 = VD[lr] - VD[lu]; b1 = VD[lr] - VD[th]
        m0, lo0, hi0 = boot_mean(b0); m1, lo1, hi1 = boot_mean(b1)
        mont = b0.get("Montevideo", np.nan)
        print(f"  {nm}: mo hinh tru luat {m0:+.4f} [{lo0:+.4f}; {hi0:+.4f}] | tru thang sul_roi_khac {m1:+.4f} "
              f"[{lo1:+.4f}; {hi1:+.4f}] | dong duoc {1 - m1 / m0:.3f} | Montevideo chiem {mont / b0.sum():.1%}")
    if "Montevideo" in CD:
        te, yte, p, _ = CD["Montevideo"]
        r = A.rule_calls(X.loc[te], CAT, "FIS")
        print(f"  Montevideo sau khu trung: n={len(te)} khang {int(yte.sum())} mang sul {int(r.sum())} "
              f"mang sul ma nhay {int((r & (yte == 0)).sum())}")
    # AUC khong mang sul
    pk_ = np.concatenate([v[2] for v in CD.values()]); yk_ = np.concatenate([v[1] for v in CD.values()])
    kk_ = np.concatenate([v[0] for v in CD.values()]); hk_ = X.loc[kk_, "sul"].to_numpy() > 0
    ck_ = np.concatenate([[s_] * len(v[0]) for s_, v in CD.items()])
    nu = de = 0.0
    for s_ in CD:
        m = (ck_ == s_) & ~hk_; P = int(yk_[m].sum()); N = int(m.sum()) - P
        if P > 0 and N > 0:
            nu += A.auc_mw(yk_[m], pk_[m]) * P * N; de += P * N
    print(f"  AUC nhom khong mang sul: gop n={int((~hk_).sum())} R={int(yk_[~hk_].sum())} "
          f"AUC={A.auc_mw(yk_[~hk_], pk_[~hk_]):.4f} | phan tang theo o {nu / de:.4f}")

V.round(6).to_csv(A.OUT / "ae_af_1_ae_cells.csv")
M.round(6).to_csv(A.OUT / "ae_af_1_ae_montevideo.csv")
print("\nda ghi ae_af_1_ae_cells.csv, ae_af_1_ae_montevideo.csv")
